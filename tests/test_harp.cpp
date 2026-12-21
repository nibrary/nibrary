#include "helpers.h"

#include <random>

using namespace NIBR;

TEST_SUITE_BEGIN("harp");

// Each region is a box, which can be reached along a direction without touching the others
struct Region { XactLabel label; Point3D center; Point3D far; };

static const Region leftWM    {L_WM,   {-20,  0,  0}, {-120,   0,   0}};
static const Region rightWM   {R_WM,   { 20,  0,  0}, { 120,   0,   0}};
static const Region leftGM    {L_GM,   {-20,  0, 20}, { -20,   0, 120}};
static const Region rightGM   {R_GM,   { 20,  0, 20}, {  20,   0, 120}};
static const Region leftSub   {L_SUB,  {-20, 20,  0}, { -20, 120,   0}};
static const Region rightSub  {R_SUB,  { 20, 20,  0}, {  20, 120,   0}};
static const Region csf       {CSF,    {  0,  0, 40}, {   0,   0, 140}};
static const Region cerWM     {CER_WM, {  0,-20,-20}, { 100, -20, -20}};
static const Region cerGM     {CER_GM, {  0,-40,-20}, {   0,-140, -20}};
static const Region brainStem {BS,     {  0,  0,-20}, {   0,   0,-120}};

static const std::vector<Region> allRegions = {leftWM, rightWM, leftGM, rightGM, leftSub, rightSub, csf, cerWM, cerGM, brainStem};
static const std::vector<Region> endRegions = {leftGM, rightGM, leftSub, rightSub, cerGM, brainStem};

static Surface makeXact(const std::vector<Region>& regions, std::vector<int>& labels)
{
    Surface box = makeBox(4);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (const auto& r : regions) {
        const int first = int(vertices.size());
        for (int n = 0; n < box.nv; n++) {
            vertices.push_back({box.vertices[n][0] + r.center[0], box.vertices[n][1] + r.center[1], box.vertices[n][2] + r.center[2]});
            labels.push_back(r.label);
        }
        for (int n = 0; n < box.nf; n++) faces.push_back({first + box.faces[n][0], first + box.faces[n][1], first + box.faces[n][2]});
    }
    return Surface(vertices, faces);
}

static bool initHarp(Harp& harp, const std::vector<Region>& regions = allRegions)
{
    std::vector<int> labels;
    Surface xact       = makeXact(regions, labels);
    SurfaceField field = xact.makeVertField("xact", labels);
    const bool success = harp.init(xact, field);
    xact.clearField(field);
    return success;
}

static Streamline makePath(const std::vector<Point3D>& corners, float step)
{
    Streamline out = {corners[0]};
    for (std::size_t n = 1; n < corners.size(); n++) {
        const Point3D& a = corners[n-1];
        const Point3D& b = corners[n];
        const float length = std::sqrt((b[0]-a[0])*(b[0]-a[0]) + (b[1]-a[1])*(b[1]-a[1]) + (b[2]-a[2])*(b[2]-a[2]));
        const Streamline line = makeLine(a, b, std::max(2, int(length/step) + 1));
        out.insert(out.end(), line.begin() + 1, line.end());
    }
    return out;
}

// Connects two regions, and visits the others on the way
static Streamline connect(const Region& beg, const Region& end, const std::vector<Region>& visit = {}, float step = 0.7f)
{
    std::vector<Point3D> corners = {beg.center, beg.far};
    for (const auto& r : visit) corners.insert(corners.end(), {r.far, r.center, r.far});
    corners.insert(corners.end(), {end.far, end.center});
    return makePath(corners, step);
}

static void checkClass(const Harp& harp, Streamline s, HarpClass expected)
{
    INFO("expected: ", getHarpClassName(expected));
    CHECK(getHarpClassName(harp.classify(s)) == getHarpClassName(expected));
    std::reverse(s.begin(), s.end());
    CHECK(getHarpClassName(harp.classify(s)) == getHarpClassName(expected));
}

TEST_CASE("connections between regions")
{
    Harp harp;
    REQUIRE(initHarp(harp));

    int label = HARP_L2_LN_GM___LN_GM;
    for (std::size_t i = 0; i < endRegions.size(); i++)
        for (std::size_t j = i; j < endRegions.size(); j++)
            checkClass(harp, connect(endRegions[i], endRegions[j]), HarpClass(label++));
    CHECK(label == HARP_L2_IMPLAUSIBLE_TRJ1);
}

TEST_CASE("implausible streamlines")
{
    Harp harp;
    REQUIRE(initHarp(harp));

    // The last step size is larger than the regions, so there are no points in them
    for (float step : {0.3f, 2.0f, 17.0f}) {
        INFO("step: ", step);
        checkClass(harp, connect(rightGM,   rightGM,   {leftWM},             step), HARP_L2_IMPLAUSIBLE_TRJ1);
        checkClass(harp, connect(leftGM,    leftGM,    {rightWM},            step), HARP_L2_IMPLAUSIBLE_TRJ2);
        checkClass(harp, connect(leftGM,    brainStem, {rightWM},            step), HARP_L2_IMPLAUSIBLE_TRJ3);
        checkClass(harp, connect(rightGM,   brainStem, {leftWM},             step), HARP_L2_IMPLAUSIBLE_TRJ4);
        checkClass(harp, connect(rightGM,   rightGM,   {brainStem},          step), HARP_L2_IMPLAUSIBLE_TRJ5);
        checkClass(harp, connect(leftGM,    leftGM,    {brainStem},          step), HARP_L2_IMPLAUSIBLE_TRJ6);
        checkClass(harp, connect(leftGM,    rightGM,   {brainStem},          step), HARP_L2_IMPLAUSIBLE_TRJ7);
        checkClass(harp, connect(brainStem, brainStem, {leftWM},             step), HARP_L2_IMPLAUSIBLE_TRJ8);
        checkClass(harp, connect(brainStem, brainStem, {rightWM},            step), HARP_L2_IMPLAUSIBLE_TRJ9);
        checkClass(harp, connect(brainStem, brainStem, {cerWM},              step), HARP_L2_IMPLAUSIBLE_TRJ10);
        checkClass(harp, connect(leftGM,    rightGM,   {csf},                step), HARP_L1_IMPLAUSIBLE_CSF_ENTRY);
        checkClass(harp, connect(leftWM,    leftGM,    {},                   step), HARP_L1_IMPLAUSIBLE_WM_TERMINATION);
        checkClass(harp, connect(leftWM,    leftGM,    {csf},                step), HARP_L1_IMPLAUSIBLE_CSF_ENTRY_AND_WM_TERMINATION);

        // Several reasons: the first one is used
        checkClass(harp, connect(rightGM,   rightGM,   {brainStem, leftWM},  step), HARP_L2_IMPLAUSIBLE_TRJ1);
        checkClass(harp, connect(brainStem, brainStem, {cerWM, rightWM},     step), HARP_L2_IMPLAUSIBLE_TRJ9);

        // These are fine
        checkClass(harp, connect(leftGM,    leftGM,    {leftWM},             step), HARP_L2_LN_GM___LN_GM);
        checkClass(harp, connect(leftSub,   rightSub,  {leftWM, brainStem},  step), HARP_L2_L_SUB___R_SUB);
    }
}

TEST_CASE("same classes as with pathway rules")
{
    std::vector<int> labels;
    Surface xact       = makeXact(allRegions, labels);
    SurfaceField field = xact.makeVertField("xact", labels);

    Harp harp;
    REQUIRE(harp.init(xact, field));

    auto entry = [&](XactLabel label) {
        Surface surf;
        selectVertices(&surf, &xact, &field, label);
        PathwayRule rule;
        rule.src                      = surf_src;
        rule.surfaceSource            = "xact";
        rule.type                     = req_entry;
        rule.side                     = either;
        rule.surfaceUseDim            = surf_useDim_3D;
        rule.surfaceDiscretizationRes = 1;
        rule.surfSrc                  = new Surface(surf, true); // Deleted by the pathway
        auto pw = std::make_unique<Pathway>();
        pw->enableTracking(false);
        REQUIRE(pw->add(rule));
        return pw;
    };
    auto entersCSF = entry(CSF), entersLeft = entry(L_WM), entersRight = entry(R_WM), entersCer = entry(CER_WM), entersBS = entry(BS);

    auto is = [](const std::unique_ptr<Pathway>& pw, Streamline s) {return std::get<0>(pw->apply(s));};

    // Random walks that start and end in the regions. They cross and touch the boxes in all kinds of ways.
    std::mt19937 gen(1);
    std::normal_distribution<float> normal(0, 1);
    std::uniform_int_distribution<std::size_t> pick(0, endRegions.size()-1);
    std::uniform_int_distribution<std::size_t> pickAny(0, allRegions.size()-1);

    int plausible = 0, implausible = 0;

    for (int n = 0; n < 1500; n++) {

        std::size_t i = pick(gen), j = pick(gen);
        if (i > j) std::swap(i, j);

        const float step = (n % 3 == 0) ? 0.2f : ((n % 3 == 1) ? 1.5f : 9.0f);
        std::vector<Point3D> corners = {endRegions[i].center};
        for (int c = 0; c < 2; c++) {
            const Point3D& p = allRegions[pickAny(gen)].center;
            corners.push_back({p[0] + 5*normal(gen), p[1] + 5*normal(gen), p[2] + 5*normal(gen)});
        }
        corners.push_back(endRegions[j].center);

        Streamline s = makePath(corners, step);
        for (std::size_t l = 1; l + 1 < s.size(); l++)
            for (int m = 0; m < 3; m++) s[l][m] += 0.2f*step*normal(gen);

        int expected = HARP_L2_LN_GM___LN_GM;
        for (std::size_t a = 0; a < i; a++) expected += int(endRegions.size() - a);
        expected += int(j - i);

        const int lnln = HARP_L2_LN_GM___LN_GM, lnrn = HARP_L2_LN_GM___RN_GM, lnbs = HARP_L2_LN_GM___BS;
        const int rnrn = HARP_L2_RN_GM___RN_GM, rnbs = HARP_L2_RN_GM___BS,    bsbs = HARP_L2_BS___BS;

        const int pair = expected;
        if      (is(entersCSF, s))                    expected = HARP_L1_IMPLAUSIBLE_CSF_ENTRY;
        else if (pair == rnrn && is(entersLeft,  s))  expected = HARP_L2_IMPLAUSIBLE_TRJ1;
        else if (pair == lnln && is(entersRight, s))  expected = HARP_L2_IMPLAUSIBLE_TRJ2;
        else if (pair == lnbs && is(entersRight, s))  expected = HARP_L2_IMPLAUSIBLE_TRJ3;
        else if (pair == rnbs && is(entersLeft,  s))  expected = HARP_L2_IMPLAUSIBLE_TRJ4;
        else if (pair == rnrn && is(entersBS,    s))  expected = HARP_L2_IMPLAUSIBLE_TRJ5;
        else if (pair == lnln && is(entersBS,    s))  expected = HARP_L2_IMPLAUSIBLE_TRJ6;
        else if (pair == lnrn && is(entersBS,    s))  expected = HARP_L2_IMPLAUSIBLE_TRJ7;
        else if (pair == bsbs && is(entersLeft,  s))  expected = HARP_L2_IMPLAUSIBLE_TRJ8;
        else if (pair == bsbs && is(entersRight, s))  expected = HARP_L2_IMPLAUSIBLE_TRJ9;
        else if (pair == bsbs && is(entersCer,   s))  expected = HARP_L2_IMPLAUSIBLE_TRJ10;

        (expected == pair ? plausible : implausible)++;
        INFO("streamline ", n);
        CHECK(int(harp.classify(s)) == expected);
    }

    CHECK(plausible   > 100);
    CHECK(implausible > 100);

    xact.clearField(field);
}

TEST_CASE("many threads can use the same object")
{
    Harp harp;
    REQUIRE(initHarp(harp));

    const Streamline a = connect(leftGM, rightGM, {brainStem});
    const Streamline b = connect(leftSub, cerGM);

    std::atomic<int> wrong{0};
    MT::MTRUN(2000, [&](const MT::TASK& task) {
        const bool odd = task.no % 2;
        if (harp.classify(odd ? a : b) != (odd ? HARP_L2_IMPLAUSIBLE_TRJ7 : HARP_L2_L_SUB___CER_GM)) wrong++;
    });
    CHECK(wrong == 0);
}

TEST_CASE("unusual inputs")
{
    Harp harp;
    const Streamline s = connect(leftGM, rightGM);
    const auto previous = VERBOSE();

    CHECK_FALSE(harp.isReady());
    CHECK(harp.classify(s) == HARP_UNCLASSIFIED);

    SUBCASE("streamlines with few or repeated points") {
        REQUIRE(initHarp(harp));
        CHECK(harp.classify({})                                     == HARP_UNCLASSIFIED);
        CHECK(harp.classify({leftGM.center})                        == HARP_L2_LN_GM___LN_GM);
        CHECK(harp.classify({leftGM.center, leftGM.center})         == HARP_L2_LN_GM___LN_GM);
        CHECK(harp.classify({csf.center})                           == HARP_L1_IMPLAUSIBLE_CSF_ENTRY_AND_WM_TERMINATION);
        CHECK(harp.classify({{1000,1000,1000}, {-1000,1000,1000}})  == HARP_L1_IMPLAUSIBLE_WM_TERMINATION);
    }

    SUBCASE("missing regions are never entered") {
        VERBOSE() = VERBOSE_ERROR;
        CHECK(initHarp(harp, {leftGM, rightGM}));
        VERBOSE() = previous;
        CHECK(harp.classify(s)                                    == HARP_L2_LN_GM___RN_GM);
        CHECK(harp.classify(connect(leftGM, rightGM, {csf}))      == HARP_L2_LN_GM___RN_GM);
        CHECK(harp.classify(connect(leftGM, brainStem))           == HARP_L1_IMPLAUSIBLE_WM_TERMINATION);
    }

    SUBCASE("surfaces that can't be used") {
        VERBOSE() = VERBOSE_QUIET;
        TempDir dir;
        CHECK_FALSE(harp.init(dir / "missing.vtk"));
        Surface box = makeBox(4);
        REQUIRE(box.write(dir / "noField.vtk"));
        CHECK_FALSE(harp.init(dir / "noField.vtk"));
        CHECK_FALSE(initHarp(harp, {{ABN, {0,0,0}, {0,0,100}}}));
        VERBOSE() = previous;
        CHECK_FALSE(harp.isReady());
    }

    SUBCASE("surface is read from a file") {
        TempDir dir;
        std::vector<int> labels;
        Surface xact = makeXact(allRegions, labels);
        xact.fields.push_back(xact.makeVertField("xact", labels));
        REQUIRE(xact.write(dir / "xact.vtk"));
        REQUIRE(harp.init(dir / "xact.vtk"));
        CHECK(harp.classify(s) == HARP_L2_LN_GM___RN_GM);
        CHECK(harp.classify(connect(leftGM, rightGM, {csf})) == HARP_L1_IMPLAUSIBLE_CSF_ENTRY);
    }
}

TEST_CASE("coarse classes")
{
    CHECK(getHarpCoarseClass(HARP_UNCLASSIFIED)                                == HARP_COARSE_UNCLASSIFIED);
    CHECK(getHarpCoarseClass(HARP_L2_LN_GM___LN_GM)                            == HARP_L2_PLAUSIBLE);
    CHECK(getHarpCoarseClass(HARP_L2_BS___BS)                                  == HARP_L2_PLAUSIBLE);
    CHECK(getHarpCoarseClass(HARP_L2_IMPLAUSIBLE_TRJ1)                         == HARP_L2_IMPLAUSIBLE);
    CHECK(getHarpCoarseClass(HARP_L2_IMPLAUSIBLE_TRJ10)                        == HARP_L2_IMPLAUSIBLE);
    CHECK(getHarpCoarseClass(HARP_L1_IMPLAUSIBLE_CSF_ENTRY_AND_WM_TERMINATION) == HARP_L1_IMPLAUSIBLE);
    CHECK(getHarpCoarseClass(HARP_L1_IMPLAUSIBLE_WM_TERMINATION)               == HARP_L1_IMPLAUSIBLE);
    CHECK(int(HARP_L1_IMPLAUSIBLE_WM_TERMINATION)                              == 34);
}

TEST_CASE("memory is not leaked")
{
    checkNoLeak([]() {
        Harp harp;
        initHarp(harp);
        harp.classify(connect(leftGM, rightGM, {brainStem}));
    });
}

TEST_SUITE_END();
