#include "helpers.h"

#include <algorithm>
#include <random>
#include <set>

using namespace NIBR;

TEST_SUITE_BEGIN("harp");

using R = HarpRegion;

// Each region is a box, which can be reached along a direction without touching the others
struct Region { HarpRegion label; Point3D center; Point3D farPoint; };

static const Region leftWM    {R::LN_WM,   {-20,  0,  0}, {-120,   0,   0}};
static const Region rightWM   {R::RN_WM,   { 20,  0,  0}, { 120,   0,   0}};
static const Region leftGM    {R::LN_GM,   {-20,  0, 20}, { -20,   0, 120}};
static const Region rightGM   {R::RN_GM,   { 20,  0, 20}, {  20,   0, 120}};
static const Region leftSub   {R::L_SUB,  {-20, 20,  0}, { -20, 120,   0}};
static const Region rightSub  {R::R_SUB,  { 20, 20,  0}, {  20, 120,   0}};
static const Region csf       {R::CSF,    {  0,  0, 40}, {   0,   0, 140}};
static const Region cerWM     {R::CER_WM, {  0,-20,-20}, { 100, -20, -20}};
static const Region cerGM     {R::CER_GM, {  0,-40,-20}, {   0,-140, -20}};
static const Region brainStem {R::BS,     {  0,  0,-20}, {   0,   0,-120}};

static const std::vector<Region> allRegions = {leftWM, rightWM, leftGM, rightGM, leftSub, rightSub, csf, cerWM, cerGM, brainStem};
static const std::vector<Region> endRegions = {leftGM, rightGM, leftSub, rightSub, cerGM, brainStem};

// Label of a streamline
static HarpLabel L(int64_t a, int64_t b = 0) {return {{a, b}};}

static HarpLabel classify(const Harp& harp, const Streamline& s) {return harp.evaluate(s).getLabel();}

static Surface makeBoxes(const std::vector<Region>& regions, std::vector<int>& labels)
{
    Surface box = makeBox(4);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (const auto& r : regions) {
        const int first = int(vertices.size());
        for (int n = 0; n < box.nv; n++) {
            vertices.push_back({box.vertices[n][0] + r.center[0], box.vertices[n][1] + r.center[1], box.vertices[n][2] + r.center[2]});
            labels.push_back(int(r.label));
        }
        for (int n = 0; n < box.nf; n++) faces.push_back({first + box.faces[n][0], first + box.faces[n][1], first + box.faces[n][2]});
    }
    return Surface(vertices, faces);
}

static void writeHarp(const std::string& fname, Surface surf, const std::vector<int>& labels, const std::string& field = "harp")
{
    surf.fields.push_back(surf.makeVertField(field, labels));
    REQUIRE(surf.write(fname));
}

static bool initHarp(Harp& harp, const std::vector<Region>& regions = allRegions)
{
    TempDir dir;
    std::vector<int> labels;
    const Surface surf = makeBoxes(regions, labels);
    writeHarp(dir / "harp.vtk", surf, labels);
    return harp.init(dir / "harp.vtk");
}

using Rules = std::vector<int>;

static Rules used(const Harp& harp)
{
    Rules out;
    for (const auto& rule : harp.getUsedRules()) out.push_back(rule.no);
    return out;
}

static Rules skipped(const Harp& harp)
{
    Rules out;
    const Rules usedRules = used(harp);
    for (const auto& rule : getHarpDictionary().rules)
        if (std::count(usedRules.begin(), usedRules.end(), rule.no) == 0) out.push_back(rule.no);
    return out;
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
    std::vector<Point3D> corners = {beg.center, beg.farPoint};
    for (const auto& r : visit) corners.insert(corners.end(), {r.farPoint, r.center, r.farPoint});
    corners.insert(corners.end(), {end.farPoint, end.center});
    return makePath(corners, step);
}

static void checkLabel(const Harp& harp, Streamline s, HarpLabel expected)
{
    CHECK(classify(harp, s) == expected);
    std::reverse(s.begin(), s.end());
    CHECK(classify(harp, s) == expected);
}

TEST_CASE("connections between regions")
{
    Harp harp;
    REQUIRE(initHarp(harp));

    const std::vector<HarpLabel> labels = {L(201, 201), L(201, 202), L(201, 301), L(201, 302), L(201, 203), L(4, 201),     // leftGM
                                                  L(202, 202), L(202, 301), L(202, 302), L(202, 203), L(4, 202),     // rightGM
                                                         L(301, 301), L(301, 302), L(203, 301), L(4, 301),     // leftSub
                                                                L(302, 302), L(203, 302), L(4, 302),     // rightSub
                                                                       L(203, 203), L(4, 203),     // cerGM
                                                                              L(4, 4)};    // brainStem
    std::size_t n = 0;
    for (std::size_t i = 0; i < endRegions.size(); i++)
        for (std::size_t j = i; j < endRegions.size(); j++)
            checkLabel(harp, connect(endRegions[i], endRegions[j]), labels[n++]);
    CHECK(n == labels.size());

    // Same labels in the same order, followed by the rules
    std::vector<HarpLabel> all = labels;
    for (int no = 2; no <= 13; no++) all.push_back(L(-no));
    CHECK(harp.getPossibleLabels() == all);
}

TEST_CASE("implausible streamlines")
{
    Harp harp;
    REQUIRE(initHarp(harp));

    // The last step size is larger than the regions, so there are no points in them
    for (float step : {0.3f, 2.0f, 17.0f}) {
        INFO("step: ", step);
        checkLabel(harp, connect(rightGM,   rightGM,   {leftWM},             step), L(-4));
        checkLabel(harp, connect(leftGM,    leftGM,    {rightWM},            step), L(-5));
        checkLabel(harp, connect(leftGM,    brainStem, {rightWM},            step), L(-6));
        checkLabel(harp, connect(rightGM,   brainStem, {leftWM},             step), L(-7));
        checkLabel(harp, connect(rightGM,   rightGM,   {brainStem},          step), L(-8));
        checkLabel(harp, connect(leftGM,    leftGM,    {brainStem},          step), L(-9));
        checkLabel(harp, connect(leftGM,    rightGM,   {brainStem},          step), L(-10));
        checkLabel(harp, connect(brainStem, brainStem, {leftWM},             step), L(-11));
        checkLabel(harp, connect(brainStem, brainStem, {rightWM},            step), L(-12));
        checkLabel(harp, connect(brainStem, brainStem, {cerWM},              step), L(-13));
        checkLabel(harp, connect(leftGM,    rightGM,   {csf},                step), L(-2));
        checkLabel(harp, connect(leftWM,    leftGM,    {},                   step), L(-3));
        checkLabel(harp, connect(leftWM,    leftGM,    {csf},                step), L(-2, -3));

        // Several reasons: the first two are used
        checkLabel(harp, connect(rightGM,   rightGM,   {brainStem, leftWM},  step), L(-4, -8));
        checkLabel(harp, connect(brainStem, brainStem, {cerWM, rightWM},     step), L(-12, -13));
        checkLabel(harp, connect(brainStem, brainStem, {cerWM, rightWM, leftWM}, step), L(-11, -12));

        // These are fine
        checkLabel(harp, connect(leftGM,    leftGM,    {leftWM},             step), L(201, 201));
        checkLabel(harp, connect(leftSub,   rightSub,  {leftWM, brainStem},  step), L(301, 302));
    }
}

TEST_CASE("same classes as with pathway rules")
{
    std::vector<int> labels;
    Surface surf       = makeBoxes(allRegions, labels);
    SurfaceField field = surf.makeVertField("label", labels);

    Harp harp;
    REQUIRE(initHarp(harp));

    auto entry = [&](HarpRegion label) {
        Surface part;
        selectVertices(&part, &surf, &field, int(label));
        PathwayRule rule;
        rule.src                      = surf_src;
        rule.surfaceSource            = "box";
        rule.type                     = req_entry;
        rule.side                     = either;
        rule.surfaceUseDim            = surf_useDim_3D;
        rule.surfaceDiscretizationRes = 1;
        rule.surfSrc                  = new Surface(part, true); // Deleted by the pathway
        auto pw = std::make_unique<Pathway>();
        pw->enableTracking(false);
        REQUIRE(pw->add(rule));
        return pw;
    };
    auto entersCSF = entry(R::CSF), entersLeft = entry(R::LN_WM), entersRight = entry(R::RN_WM), entersCer = entry(R::CER_WM), entersBS = entry(R::BS);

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

        const std::vector<int> number = {201, 202, 301, 302, 203, 4};    // Same order as endRegions
        const HarpLabel pair = L(std::min(number[i], number[j]), std::max(number[i], number[j]));

        std::vector<int> broken;
        auto check = [&](int no, HarpLabel rulePair, const std::unique_ptr<Pathway>& region) { if (pair == rulePair && is(region, s)) broken.push_back(no); };

        if (is(entersCSF, s)) {
            broken.push_back(2);
        } else {
            check(4,  L(202, 202), entersLeft);
            check(5,  L(201, 201), entersRight);
            check(6,  L(4, 201),  entersRight);
            check(7,  L(4, 202),  entersLeft);
            check(8,  L(202, 202), entersBS);
            check(9,  L(201, 201), entersBS);
            check(10, L(201, 202), entersBS);
            check(11, L(4, 4),  entersLeft);
            check(12, L(4, 4),  entersRight);
            check(13, L(4, 4),  entersCer);
        }

        const HarpLabel expected = broken.empty() ? pair : L(-broken[0], (broken.size() == 1) ? 0 : -broken[1]);

        (expected == pair ? plausible : implausible)++;
        INFO("streamline ", n);
        CHECK(classify(harp, s) == expected);
    }

    CHECK(plausible   > 100);
    CHECK(implausible > 100);

    surf.clearField(field);
}

TEST_CASE("unfinished streamlines")
{
    Harp harp;
    CHECK(harp.evaluateUnfinished(makeLine({0,0,0}, {1,0,0}, 5), true).level == 0);     // Not ready
    REQUIRE(initHarp(harp));

    auto broken = [&](const Streamline& s, bool hasEnded) {return harp.evaluateUnfinished(s, hasEnded).brokenRules;};

    const Streamline toWM  = makePath({leftSub.center, leftSub.farPoint, leftWM.farPoint, leftWM.center}, 0.7f);
    const Streamline toCSF = makePath({leftWM.center, leftWM.farPoint, csf.farPoint, csf.center}, 0.7f);
    const Streamline toGM  = makePath({leftWM.center, leftWM.farPoint, leftGM.farPoint, leftGM.center}, 0.7f);
    const Streamline toOut = makePath({leftWM.center, leftWM.farPoint}, 0.7f);

    CHECK(broken(toWM,  true)  == Rules{3});
    CHECK(broken(toWM,  false) == Rules{});
    CHECK(broken(toCSF, false) == Rules{2});
    CHECK(broken(toCSF, true)  == Rules{2, 3});
    CHECK(broken(toGM,  true)  == Rules{});     // The first point is not an end
    CHECK(broken(toOut, true)  == Rules{});     // Not in any region
    CHECK(broken({},    true)  == Rules{});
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
        if (classify(harp, odd ? a : b) != (odd ? L(-10) : L(203, 301))) wrong++;
    });
    CHECK(wrong == 0);
}

TEST_CASE("unusual inputs")
{
    Harp harp;
    const Streamline s = connect(leftGM, rightGM);
    const auto previous = VERBOSE();

    CHECK_FALSE(harp.isReady());
    CHECK(classify(harp, s) == HARP_NOT_CHECKED);

    SUBCASE("streamlines with few or repeated points") {
        REQUIRE(initHarp(harp));
        CHECK(classify(harp, {})                                     == HARP_NOT_CHECKED);
        CHECK(classify(harp, {leftGM.center})                        == L(201, 201));
        CHECK(classify(harp, {leftGM.center, leftGM.center})         == L(201, 201));
        CHECK(classify(harp, {csf.center})                           == L(-2, -3));
        CHECK(classify(harp, {{1000,1000,1000}, {-1000,1000,1000}})  == L(99999, 99999)); // There is no background here, so it is not known what these are
    }

    SUBCASE("missing regions are never entered") {
        VERBOSE() = VERBOSE_ERROR;
        CHECK(initHarp(harp, {leftGM, rightGM, leftWM}));
        VERBOSE() = previous;
        CHECK(classify(harp, s)                                    == L(201, 202));
        CHECK(classify(harp, connect(leftGM, rightGM, {csf}))      == L(201, 202));
        CHECK(classify(harp, connect(leftGM, brainStem))           == L(201, 99999));
        CHECK(classify(harp, connect(brainStem, brainStem))        == L(99999, 99999));
        CHECK(classify(harp, connect(leftGM, leftWM))              == L(-3));
    }

    SUBCASE("surfaces that can't be used") {
        VERBOSE() = VERBOSE_QUIET;
        TempDir dir;
        CHECK_FALSE(harp.init(dir / "missing.vtk"));
        Surface box = makeBox(4);
        REQUIRE(box.write(dir / "noField.vtk"));
        CHECK_FALSE(harp.init(dir / "noField.vtk"));
        CHECK_FALSE(initHarp(harp, {{R::ABN, {0,0,0}, {0,0,100}}}));
        CHECK_FALSE(initHarp(harp, {leftGM, rightGM}));     // There is no rule that can be checked with these
        VERBOSE() = previous;
        CHECK_FALSE(harp.isReady());
    }

    SUBCASE("surface is read from a file") {
        TempDir dir;
        std::vector<int> labels;
        Surface surf = makeBoxes(allRegions, labels);
        writeHarp(dir / "harp.vtk", surf, labels);
        REQUIRE(harp.init(dir / "harp.vtk"));
        CHECK(classify(harp, s) == L(201, 202));
        CHECK(classify(harp, connect(leftGM, rightGM, {csf})) == L(-2));
    }
}

TEST_CASE("classes to keep")
{
    const auto previous = VERBOSE();
    VERBOSE() = VERBOSE_QUIET;

    Harp harp;
    REQUIRE(initHarp(harp));

    auto kept = [&](const Streamline& s) {return harp.isKept(harp.evaluate(s));};

    const Streamline lnln = connect(leftGM, leftGM), lnbs = connect(brainStem, leftGM), cerbs = connect(cerGM, brainStem), subs = connect(leftSub, rightSub);
    const Streamline trj1 = connect(rightGM, rightGM, {leftWM}), trj15 = connect(rightGM, rightGM, {leftWM, brainStem}), enters = connect(leftGM, leftGM, {csf});

    // The default
    CHECK(harp.getClassesToKeep() == "plausible");
    CHECK      (kept(lnln));
    CHECK      (kept(subs));
    CHECK_FALSE(kept(trj1));
    CHECK_FALSE(kept(enters));
    CHECK_FALSE(kept({}));

    REQUIRE(harp.setClassesToKeep("implausible"));
    CHECK_FALSE(kept(lnln));
    CHECK      (kept(trj1));

    REQUIRE(harp.setClassesToKeep("all"));
    CHECK      (kept(lnln));
    CHECK      (kept(trj1));

    // Regions include their parts, and their order is not important
    REQUIRE(harp.setClassesToKeep("GM-BS"));
    CHECK      (kept(lnbs));
    CHECK      (kept(cerbs));
    CHECK_FALSE(kept(lnln));
    CHECK_FALSE(kept(trj1));
    REQUIRE(harp.setClassesToKeep("BS-LN_GM"));
    CHECK      (kept(lnbs));
    CHECK_FALSE(kept(cerbs));
    REQUIRE(harp.setClassesToKeep("ANY-R_SUB"));
    CHECK      (kept(subs));
    CHECK_FALSE(kept(lnln));

    // Rules
    REQUIRE(harp.setClassesToKeep("LN_GM-LN_GM,trj5"));
    CHECK      (kept(lnln));
    CHECK      (kept(trj15));
    CHECK_FALSE(kept(trj1));
    CHECK_FALSE(kept(enters));
    REQUIRE(harp.setClassesToKeep("CSF"));
    CHECK      (kept(enters));
    CHECK_FALSE(kept(lnln));

    // Nothing changes if there is an error
    for (std::string list : {"1", "trj99", "LN_GM", "LN_GM-", "LN_GM-NOPE", "LN_GM-LN_GM-LN_GM", "CSF,", ",CSF", "lnln", "GM-NONE"}) {
        INFO(list);
        CHECK_FALSE(harp.setClassesToKeep(list));
        CHECK(harp.getClassesToKeep() == "CSF");
        CHECK(kept(enters));
    }

    // The selection can be made before init, and clear sets it back to default
    REQUIRE(initHarp(harp, {leftWM, leftGM, csf}));
    CHECK(harp.getClassesToKeep() == "CSF");
    CHECK(classify(harp, lnln) == L(201, 201));    // Labels have the finest regions, although only level 1 rules can be checked here
    CHECK(harp.getLevel()     == 1);
    REQUIRE(harp.setClassesToKeep("LN_GM-UNKNOWN"));
    CHECK      (kept(connect(leftGM, brainStem)));
    CHECK_FALSE(kept(lnln));
    harp.clear();
    CHECK(harp.getClassesToKeep() == "plausible");
    CHECK_FALSE(harp.isReady());
    CHECK(harp.getPossibleLabels().empty());

    VERBOSE() = previous;
}

TEST_CASE("names of labels")
{
    const HarpDictionary& d = getHarpDictionary();
    CHECK(d.getLabelName(L(201, 201))  == "LN_GM___LN_GM");
    CHECK(d.getLabelName(L(4, 201))   == "LN_GM___BS");      // Same order as in the paper
    CHECK(d.getLabelName(L(203, 301))  == "L_SUB___CER_GM");
    CHECK(d.getLabelName(L(7, 201))   == "LN_GM___ABN");
    CHECK(d.getLabelName(L(4, 99999))   == "BS___UNKNOWN");
    CHECK(d.getLabelName(L(99999, 99999)) == "UNKNOWN___UNKNOWN");
    CHECK(d.getLabelName(L(-4))     == "trj1");
    CHECK(d.getLabelName(L(-4, -8))  == "trj1+trj5");
    CHECK(d.getLabelName(L(-2, -3))  == "CSF+END");
    CHECK(d.getLabelName(L(-900))   == "unknown label");
    CHECK(d.getLabelName(L(0))      == "not checked");

    CHECK(getHarpLabel(HarpRegion::LN_GM, HarpRegion::BS)   == L(4, 201));
    CHECK(getHarpLabel(HarpRegion::UNKNOWN,  HarpRegion::BS)   == L(4, 99999));
    CHECK(getHarpLabel({8,4,9}) == L(-4, -8));

    CHECK(getHarpLabel(HarpRegion(80102), HarpRegion(80101)) == L(80101, 80102));
}

// --- Dictionary ---

using C = HarpCheck;

static std::vector<R> endsAtLevel(const HarpDictionary& d, int level)
{
    std::set<R> out;
    for (const auto& r : d.regions) if (r.canEnd && getHarpLevel(r.region) <= level) out.insert(r.region);
    // Regions that have parts at this level are replaced by their parts
    for (const auto& r : d.regions) for (const auto& whole : d.regions)
        if ((getHarpLevel(r.region) <= level) && (r.region != whole.region) && isHarpPartOf(r.region, whole.region)) out.erase(whole.region);
    return std::vector<R>(out.begin(), out.end());
}

TEST_CASE("published dictionary")
{
    const HarpDictionary& d = getHarpDictionary();
    CHECK(d.isValid());

    // Number of plausible connections is n(n+1)/2. Without BG and OTH, these are the same as in the paper: 10 and 28, or 6 and 21 without ABN.
    CHECK(endsAtLevel(d, 1) == std::vector<R>{R::BG, R::GM, R::SUB, R::BS, R::ABN, R::OTH});
    CHECK(endsAtLevel(d, 2) == std::vector<R>{R::BG, R::BS, R::ABN, R::OTH, R::LN_GM, R::RN_GM, R::CER_GM, R::L_SUB, R::R_SUB});

    // Rules 1-3 are checked in level 1, rules 4-13 are trj1-trj10 in level 2, and rule 14 is trj11 in level 3
    REQUIRE(d.rules.size() == 14);
    for (int n = 0; n < 14; n++) {
        const HarpRule& rule = d.rules[n];
        CHECK(rule.no == n + 1);
        CHECK(rule.level == (n < 3 ? 1 : (n < 13 ? 2 : 3)));
        if (n >= 3) CHECK(rule.name == "trj" + std::to_string(n - 2));
    }

    for (R region : {R::BG, R::GM, R::SUB, R::BS, R::WM, R::CSF, R::ABN, R::OTH}) CHECK((d.find(region) && (getHarpLevel(region) == 1)));
    CHECK(d.regions.size() == 17);
    CHECK(getHarpLevel(R::LN_GM)       == 2);
    CHECK(getHarpLevel(R::DCN_CER_WM)  == 3);
    CHECK(getHarpTissue(R::BS)         == R::BS);
    CHECK(getHarpTissue(R::LN_GM)      == R::GM);
    CHECK(getHarpTissue(R::DCN_CER_WM) == R::WM);
    CHECK(getHarpTissue(R::NONE)       == R::NONE);
    CHECK      (isHarpPartOf(R::LN_GM,      R::GM));
    CHECK      (isHarpPartOf(R::GM,         R::GM));
    CHECK      (isHarpPartOf(R::DCN_CER_WM, R::WM));
    CHECK      (isHarpPartOf(R::UNKNOWN,    R::ANY));
    CHECK_FALSE(isHarpPartOf(R::GM,         R::LN_GM));
    CHECK_FALSE(isHarpPartOf(R::LN_GM,      R::SUB));
    CHECK_FALSE(isHarpPartOf(R::NONE,       R::GM));
    CHECK_FALSE(isHarpPartOf(R::UNKNOWN,    R(9)));
    CHECK      (d.canEnd(R::DCN_CER_WM));
    CHECK_FALSE(d.canEnd(R::CER_WM));
    CHECK_FALSE(d.canEnd(R::NONE));
    CHECK(d.getName(R::CER_WM) == "CER_WM");
    CHECK(d.getName(R::UNKNOWN) == "UNKNOWN");
}

TEST_CASE("mistakes in dictionaries are found")
{
    Quiet quiet;
    const HarpDictionary& d = getHarpDictionary();
    const R NEW_CER = R(50302);

    auto withRegion = [&](const std::string& name, int number, bool canEnd = true, std::vector<R> priority = {}) {
        HarpDictionary changed = d;
        changed.regions.push_back({R(number), name, canEnd, ""});
        changed.endPriority.insert(changed.endPriority.begin(), priority.begin(), priority.end());
        return changed.isValid();
    };
    CHECK      (withRegion("NEW_CER_WM", 50302, false));
    CHECK      (withRegion("NEW_CER_WM", 50302, true));
    CHECK      (withRegion("NEW_CER_WM", 50302, true,  {NEW_CER}));
    CHECK_FALSE(withRegion("NEW_CER_WM", 50302, false, {NEW_CER}));

    // Names have the names of the parents, and numbers have two digits for each level
    CHECK      (withRegion("NEW",         9));
    CHECK_FALSE(withRegion("NEW",         0));
    CHECK_FALSE(withRegion("NEW",         10));
    CHECK      (withRegion("NEW_GM",      299));
    CHECK_FALSE(withRegion("NEW_GM",      300));
    CHECK_FALSE(withRegion("NEW_GM",      200));
    CHECK_FALSE(withRegion("NEW_GM",      399));        // Part of SUB
    CHECK_FALSE(withRegion("NEW_GM",      9));
    CHECK_FALSE(withRegion("NEW_SUB",     301));        // Already used
    CHECK      (withRegion("NEW_L_SUB",   30199));
    CHECK_FALSE(withRegion("NEW_L_SUB",   30200));
    CHECK_FALSE(withRegion("NEW_L_SUB",   30201));      // Part of R_SUB
    CHECK_FALSE(withRegion("NEW_L_SUB",   303));
    CHECK_FALSE(withRegion("NEW_NOPE",    901));        // There is no such parent
    CHECK_FALSE(withRegion("NEW_X_SUB",   30901));
    CHECK_FALSE(withRegion("_GM",         204));
    CHECK_FALSE(withRegion("NEW_",        9));
    CHECK_FALSE(withRegion("NEW__GM",     20401));
    CHECK      (withRegion("A_DCN_CER_WM", 5030101));

    HarpDictionary deep = d;
    std::string name = "DCN_CER_WM";
    int64_t number = 50301;
    for (int level = 4; level <= 9; level++) {
        name   = "A_" + name;
        number = 100*number + 99;
        deep.regions.push_back({R(number), name, false, ""});
        CHECK(deep.isValid() == (level <= 8));
    }

    HarpDictionary reserved = d;
    reserved.regions.push_back({R(9),   "A",   true, ""});
    reserved.regions.push_back({R(999), "B_A", true, ""});
    CHECK      (reserved.isValid());
    reserved.regions.push_back({R(99999), "C_B_A", true, ""});
    CHECK_FALSE(reserved.isValid());

    auto withRule = [&](int no, const std::string& name) {
        HarpDictionary changed = d;
        changed.rules.push_back({no, name, {{C::CONNECTS, {R::L_SUB, R::BS}}}, "", 2});
        return changed.isValid();
    };
    CHECK      (withRule(999,  "new"));
    CHECK_FALSE(withRule(1000, "new"));
    CHECK_FALSE(withRule(0,    "new"));
    CHECK_FALSE(withRule(4,    "new"));
    CHECK_FALSE(withRule(99,   "trj1"));

    // Parents must be after their parts in the priority list
    CHECK      (HarpDictionary{d.regions, d.rules, {R::GM, R::SUB, R::BS, R::ABN}}.isValid());
    CHECK_FALSE(HarpDictionary{d.regions, d.rules, {R::GM, R::LN_GM, R::SUB}}.isValid());
}

// --- Segmentations with different regions ---

struct RegionBox { R region; Point3D center; float half; };

static std::string writeParts(const TempDir& dir, const std::vector<RegionBox>& parts)
{
    Surface all;
    std::vector<int> labels;
    for (const auto& p : parts) {
        const auto& c = p.center;
        const Surface box = surfMakeBox({c[0]-p.half, c[0]+p.half, c[1]-p.half, c[1]+p.half, c[2]-p.half, c[2]+p.half});
        labels.insert(labels.end(), box.nv, int(p.region));
        all = surfMerge(all, box);
    }
    writeHarp(dir / "harp.vtk", all, labels);
    return dir / "harp.vtk";
}

static HarpSegmentation makeSegmentation(const std::vector<RegionBox>& parts)
{
    TempDir dir;
    HarpSegmentation out;
    REQUIRE(out.read(writeParts(dir, parts)));
    return out;
}

static bool initParts(Harp& harp, const std::vector<RegionBox>& parts)
{
    TempDir dir;
    return harp.init(writeParts(dir, parts));
}

static const float SIZE = 4;

static std::vector<int> brokenRules(const Harp& harp, Streamline s)
{
    const HarpResult a = harp.evaluate(s);
    std::reverse(s.begin(), s.end());
    const HarpResult b = harp.evaluate(s);
    CHECK(a.level       == b.level);
    CHECK(a.brokenRules == b.brokenRules);
    CHECK(a.ends[0]     == b.ends[1]);
    CHECK(a.ends[1]     == b.ends[0]);
    CHECK(a.isPlausible() == a.brokenRules.empty());
    return a.brokenRules;
}

TEST_CASE("results have all the broken rules of a level")
{
    Harp harp;
    REQUIRE(initHarp(harp));
    CHECK(harp.getLevel() == 2);
    CHECK(used(harp).size() == 12);
    CHECK(skipped(harp) == Rules{1,14});   // There is no background, and there are no deep cerebellar nuclei

    CHECK(brokenRules(harp, connect(rightGM,   rightGM,   {brainStem, leftWM}))       == Rules{4,8});
    CHECK(brokenRules(harp, connect(brainStem, brainStem, {cerWM, leftWM, rightWM}))  == Rules{11,12,13});
    CHECK(brokenRules(harp, connect(leftWM,    leftGM,    {csf}))                     == Rules{2,3});
    CHECK(brokenRules(harp, connect(rightGM,   rightGM,   {leftWM, csf}))             == Rules{2});   // Level 2 is not checked

    HarpResult result = harp.evaluate(connect(leftGM, rightSub));
    CHECK(result.isPlausible());
    CHECK(result.level   == 2);
    CHECK(result.ends[0] == R::LN_GM);
    CHECK(result.ends[1] == R::R_SUB);

    CHECK(harp.evaluate(connect(leftGM, leftGM, {csf})).level == 1);
    CHECK(harp.evaluate(connect(leftGM, leftGM, {csf})).getCoarseLabel()     == -1);
    CHECK(harp.evaluate(connect(leftGM, leftGM, {rightWM})).getCoarseLabel() == -2);
    CHECK(harp.evaluate(connect(leftGM, leftGM)).getCoarseLabel()            == 2);
    CHECK(harp.evaluate({}).getCoarseLabel()                                 == 0);
    CHECK(harp.evaluate({}).level == 0);
    CHECK_FALSE(harp.evaluate({}).isPlausible());
}

TEST_CASE("segmentation with only level 1 regions")
{
    Quiet quiet;
    Harp harp;
    REQUIRE(initParts(harp, {{R::GM, {0,0,20}, SIZE}, {R::SUB, {0,20,0}, SIZE}, {R::BS, {0,0,-20}, SIZE}, {R::WM, {0,0,0}, SIZE}, {R::CSF, {20,0,0}, SIZE}}));
    CHECK(harp.getLevel() == 1);
    CHECK(used(harp) == Rules{2,3});
    CHECK(skipped(harp).size() == 12);

    CHECK(brokenRules(harp, makePath({{0,0,20}, {0,20,0}}, 1))             == Rules{});
    CHECK(brokenRules(harp, makePath({{0,0,20}, {0,0,-20}, {0,0,20}}, 1))  == Rules{});
    CHECK(brokenRules(harp, makePath({{0,0,20}, {20,0,0}, {0,20,0}}, 1))   == Rules{2});
    CHECK(brokenRules(harp, makePath({{0,0,20}, {0,0,0}}, 1))              == Rules{3});
    CHECK(brokenRules(harp, makePath({{0,0,20}, {0,0,90}}, 1))             == Rules{});     // Can be in the background, which is missing
    CHECK(brokenRules(harp, makePath({{0,0,0}, {20,0,0}}, 1))              == Rules{2,3});

    CHECK(harp.evaluate(makePath({{0,0,20}, {0,20,0}}, 1)).ends[0] == R::GM);
    CHECK(classify(harp, makePath({{0,0,20}, {0,20,0}}, 1)) == L(2, 3));
}

TEST_CASE("streamlines are not implausible because of missing regions")
{
    Quiet quiet;
    Harp harp;

    SUBCASE("one hemisphere") {
        REQUIRE(initHarp(harp, {leftWM, leftGM, leftSub, csf, cerWM, cerGM, brainStem}));
        CHECK(harp.getLevel() == 2);
        CHECK(used(harp)    == Rules{2,3,9,11,13});
        CHECK(skipped(harp) == Rules{1,4,5,6,7,8,10,12,14});

        CHECK(brokenRules(harp, connect(leftGM,  rightGM))               == Rules{});   // This end isn't known
        CHECK(harp.evaluate(connect(leftGM, rightGM)).ends[1]            == R::UNKNOWN);
        CHECK(brokenRules(harp, connect(leftGM,  rightGM, {csf}))        == Rules{2});
        CHECK(brokenRules(harp, connect(leftGM,  leftWM))                == Rules{3});  // This is still wrong
        CHECK(brokenRules(harp, connect(leftGM,  csf))                   == Rules{2,3});
        CHECK(brokenRules(harp, connect(leftGM,  leftGM,  {brainStem}))  == Rules{9});
        CHECK(brokenRules(harp, connect(leftGM,  leftGM,  {rightWM}))    == Rules{});
    }

    SUBCASE("left subcortex is missing, e.g. because of a tumor") {
        auto regions = allRegions;
        regions.erase(std::find_if(regions.begin(), regions.end(), [](const Region& r) {return r.label == R::L_SUB;}));
        REQUIRE(initHarp(harp, regions));
        CHECK(skipped(harp) == Rules{1,14});
        CHECK(brokenRules(harp, connect(leftGM, leftSub))                == Rules{});
        CHECK(brokenRules(harp, connect(leftGM, rightWM))                == Rules{3});

        // Streamlines can end in the tumor
        regions.push_back({R::ABN, {-20, 20, 0}, {-20, 120, 0}});
        REQUIRE(initHarp(harp, regions));
        CHECK(harp.evaluate(connect(leftGM, leftSub)).ends[1]            == R::ABN);
        CHECK(brokenRules(harp, connect(leftGM, leftSub))                == Rules{});
        CHECK(classify(harp, connect(leftGM, leftSub))                    == L(7, 201));
    }
}

TEST_CASE("available and complete regions")
{
    const HarpSegmentation s = makeSegmentation({{R::LN_GM, {0,0,0}, SIZE}, {R::SUB, {0,20,0}, SIZE}, {R::ABN, {20,0,0}, SIZE}});
    CHECK      (s.isAvailable(R::LN_GM));
    CHECK      (s.isAvailable(R::GM));
    CHECK      (s.isComplete(R::LN_GM));
    CHECK_FALSE(s.isComplete(R::GM));       // The other parts are missing
    CHECK_FALSE(s.isLabelled(R::GM));
    CHECK      (s.isComplete(R::SUB));      // Doesn't need its parts
    CHECK_FALSE(s.isAvailable(R::L_SUB));
    CHECK      (s.isInside(R::GM,    {0,0,0}));
    CHECK_FALSE(s.isInside(R::RN_GM, {0,0,0}));
    CHECK      (s.findFinestPart(R::GM, {0,0,0}) == R::LN_GM);
    CHECK      (s.findFinestPart(R::GM, {0,20,0}) == R::NONE);

    const HarpSegmentation all = makeSegmentation({{R::LN_GM, {0,0,0}, SIZE}, {R::RN_GM, {0,20,0}, SIZE}, {R::CER_GM, {20,0,0}, SIZE}});
    CHECK(all.isComplete(R::GM));
}

// These regions and rules are made-up. They are not about anatomy, they only test that adding rows to the tables is enough.
TEST_CASE("dictionary can be extended with finer levels")
{
    Quiet quiet;

    HarpDictionary& d = const_cast<HarpDictionary&>(getHarpDictionary());
    struct Restore {HarpDictionary& d; HarpDictionary original; ~Restore() {d = original;}} restore{d, d};

    const R THAL = R(30101), DCN = R::DCN_CER_WM, EDEMA = R(701), NECROSIS = R(702);

    d.regions.push_back({THAL,     "THAL_L_SUB",    true,  "part of a region with ends"});
    d.regions.push_back({EDEMA,    "EDEMA_ABN",     false, "has no ends although its parent does"});
    d.regions.push_back({NECROSIS, "NECROSIS_ABN",  true,  "part of a region with ends"});
    d.rules.push_back({101, "enters", {{C::CONNECTS, {THAL, R::BS}}, {C::ENTERS,         {R::CER_WM}}}, "", 3});
    d.rules.push_back({102, "misses", {{C::CONNECTS, {THAL, R::GM}}, {C::DOES_NOT_ENTER, {R::LN_WM}}},  "", 3});
    d.rules.push_back({103, "always", {{C::CONNECTS, {NECROSIS, DCN}}}, "", 3});
    REQUIRE(d.isValid());

    std::vector<RegionBox> parts;
    for (const auto& r : allRegions)
        parts.push_back({r.label, r.center, SIZE});
    parts.push_back({R::ABN,   {60,0,0}, 9});

    // New rules are skipped without the new regions
    Harp harp;
    REQUIRE(initParts(harp, parts));
    CHECK(harp.getLevel() == 2);
    CHECK(skipped(harp) == Rules{1,14,101,102,103});

    // The new regions are inside of their parents
    const Region thalamus {R::L_SUB,  {-20,21,0},   {-20,120,0}};
    const Region nuclei   {R::CER_WM, {0,-20,-21},  {100,-20,-21}};
    parts.push_back({THAL,     thalamus.center, 1});
    parts.push_back({DCN,      nuclei.center,   1});
    parts.push_back({EDEMA,    {55,0,0}, 2});
    parts.push_back({NECROSIS, {65,0,0}, 2});
    REQUIRE(initParts(harp, parts));
    CHECK(harp.getLevel() == 3);
    CHECK(skipped(harp) == Rules{1});

    auto ends = [&](const Point3D& p) {return harp.evaluate({p}).ends[0];};
    CHECK(ends(thalamus.center)  == THAL);
    CHECK(ends({-20,17,0})       == R::L_SUB);      // Outside of the thalamus
    CHECK(ends(nuclei.center)    == DCN);
    CHECK(ends({0,-20,-17})      == R::UNKNOWN);       // Cerebellar white matter
    CHECK(ends({55,0,0})         == R::UNKNOWN);       // Edema
    CHECK(ends({65,0,0})         == NECROSIS);
    CHECK(ends({60,0,0})         == R::ABN);

    CHECK(harp.evaluate({{0,-20,-17}}).brokenRules == Rules{3});
    CHECK(harp.evaluate({{55,0,0}}).brokenRules    == Rules{3});

    CHECK(brokenRules(harp, connect(thalamus, brainStem))           == Rules{});
    CHECK(brokenRules(harp, connect(thalamus, brainStem, {cerWM}))  == Rules{101});
    CHECK(brokenRules(harp, connect(leftSub,  leftGM,    {leftWM})) == Rules{});
    CHECK(brokenRules(harp, connect(thalamus, leftGM,    {leftWM})) == Rules{});
    CHECK(brokenRules(harp, connect(thalamus, rightGM))             == Rules{102});             // Rules apply to the parts of GM
    CHECK(brokenRules(harp, {{65,0,0}, {100,-20,-21}, nuclei.center}) == Rules{103});
    CHECK(brokenRules(harp, connect(rightGM,  rightGM,   {leftWM})) == Rules{4});               // Published rules are still there
    CHECK(classify(harp, connect(thalamus, leftGM, {leftWM}))        == L(201, 30101));                  // Uses the finest regions
    CHECK(d.getLabelName(L(201, 30101))                              == "LN_GM___THAL_L_SUB");
    CHECK(classify(harp, connect(thalamus, rightGM))                 == L(-102));
    REQUIRE(harp.setClassesToKeep("L_SUB-GM"));
    CHECK(harp.isKept(harp.evaluate(connect(thalamus, leftGM, {leftWM}))));                     // Includes the parts
    REQUIRE(harp.setClassesToKeep("THAL_L_SUB-GM,DCN_CER_WM-ANY"));                                         // Names in this dictionary
    CHECK_FALSE(harp.isKept(harp.evaluate(connect(leftSub, leftGM))));
    CHECK(harp.isKept(harp.evaluate({nuclei.center})));
    const auto labels = harp.getPossibleLabels();
    CHECK(std::count(labels.begin(), labels.end(), L(201, 30101)) == 1);
    CHECK(std::count(labels.begin(), labels.end(), L(702, 50301)) == 1);
}

TEST_CASE("images can have regions up to level 8")
{
    Quiet quiet;
    TempDir dir;

    HarpDictionary& d = const_cast<HarpDictionary&>(getHarpDictionary());
    struct Restore {HarpDictionary& d; HarpDictionary original; ~Restore() {d = original;}} restore{d, d};

    // Two regions at level 8, which only differ in their last digit
    int64_t number = 201;
    std::string name = "LN_GM";
    for (int level = 3; level <= 7; level++) {
        number = 100*number + 99;
        name   = "A_" + name;
        d.regions.push_back({R(number), name, true, ""});
    }
    const R a = R(100*number + 98), b = R(100*number + 99);
    d.regions.push_back({a, "A_" + name, true, ""});
    d.regions.push_back({b, "B_" + name, true, ""});
    REQUIRE(d.isValid());
    CHECK(getHarpLevel(b)  == 8);
    CHECK(getHarpTissue(b) == R::GM);

    const std::vector<R> row = {a, R::LN_WM, b};
    Image<int64_t> img;
    makeImage(img, 15, 5, 5);
    for (int64_t k = 0; k < 5; k++) for (int64_t j = 0; j < 5; j++) for (int64_t i = 0; i < 15; i++) img.data[img.sub2ind(i,j,k)] = int64_t(row[i/5]);
    REQUIRE(img.write(dir / "harp.nii.gz"));

    checkNoLeak([&]() {
        Harp harp;
        REQUIRE(harp.init(dir / "harp.nii.gz"));
        CHECK(classify(harp, makeLine({2,2,2}, {12,2,2}, 20)) == L(int64_t(a), int64_t(b)));
        CHECK(classify(harp, makeLine({2,2,2}, {7,2,2},  20)) == L(-3));

        auto [success, seed, rules] = parseHarpInput(dir / "harp.nii.gz");
        REQUIRE(success);
        Pathway pw;
        pw.enableTracking(false);
        REQUIRE(pw.add(seed));
        for (const auto& rule : rules) REQUIRE(pw.add(rule));
    });
    CHECK(d.getLabelName(L(int64_t(a), int64_t(b))) == d.getName(a) + "___" + d.getName(b));
}

TEST_CASE("deep cerebellar nuclei")
{
    Quiet quiet;

    // The nuclei are inside of the cerebellar white matter
    const Region nuclei {R::CER_WM, {0,-20,-21}, {100,-20,-21}};

    auto getParts = [&](const std::vector<HarpRegion>& skip) {
        std::vector<RegionBox> parts = {{R::DCN_CER_WM, nuclei.center, 1}};
        for (const auto& r : allRegions)
            if (std::find(skip.begin(), skip.end(), r.label) == skip.end()) parts.push_back({r.label, r.center, SIZE});
        return parts;
    };

    Harp harp;
    REQUIRE(initParts(harp, getParts({})));
    CHECK(harp.getLevel()        == 3);
    CHECK(skipped(harp) == Rules{1});

    for (float step : {0.3f, 2.0f, 17.0f}) {
        INFO("step: ", step);
        for (const auto& cortex : {leftGM, rightGM}) {
            CHECK(brokenRules(harp, connect(nuclei,    cortex, {}, step))                  == Rules{14});
            CHECK(brokenRules(harp, connect(nuclei,    cortex, {brainStem}, step))         == Rules{14});
            CHECK(brokenRules(harp, connect(nuclei,    cortex, {leftSub}, step))           == Rules{});
            CHECK(brokenRules(harp, connect(nuclei,    cortex, {rightSub}, step))          == Rules{});
            CHECK(brokenRules(harp, connect(cerGM,     cortex, {nuclei}, step))            == Rules{14});  // Doesn't end in the nuclei
            CHECK(brokenRules(harp, connect(cerGM,     cortex, {nuclei, leftSub}, step))   == Rules{});
            CHECK(brokenRules(harp, connect(leftSub,   cortex, {nuclei}, step))            == Rules{});    // Ends in the subcortex
            CHECK(brokenRules(harp, connect(cerGM,     cortex, {}, step))                  == Rules{});    // Isn't in the nuclei
        }
        CHECK(brokenRules(harp, connect(nuclei, cerGM,     {}, step))                      == Rules{});    // Doesn't end in the neocortex
        CHECK(brokenRules(harp, connect(nuclei, brainStem, {}, step))                      == Rules{});
    }
    CHECK(brokenRules(harp, connect(rightGM, rightGM, {leftWM, nuclei})) == Rules{4});                      // Level 3 is not checked

    CHECK(classify(harp, connect(nuclei, leftGM))                         == L(-14));
    CHECK(getHarpDictionary().getLabelName(L(-14))                          == "trj11");
    CHECK(classify(harp, connect(nuclei, leftGM, {leftSub}))              == L(201, 50301));
    CHECK(getHarpDictionary().getLabelName(L(201, 50301))                     == "LN_GM___DCN_CER_WM");
    CHECK(harp.evaluate(connect(nuclei, leftGM)).getCoarseLabel()            == -3);
    CHECK(harp.evaluate(connect(nuclei, leftGM, {leftSub})).getCoarseLabel() == 3);

    // The rule is skipped if the subcortex is not complete
    REQUIRE(initParts(harp, getParts({R::R_SUB})));
    CHECK(skipped(harp) == Rules{1,14});
    CHECK(brokenRules(harp, connect(nuclei, leftGM)) == Rules{});

    // It is used for one hemisphere, because either of the neocortical regions is enough
    REQUIRE(initParts(harp, getParts({R::RN_GM})));
    CHECK(brokenRules(harp, connect(nuclei, leftGM))  == Rules{14});
    CHECK(brokenRules(harp, connect(nuclei, rightGM)) == Rules{});
}

TEST_CASE("inputs are used as they are")
{
    Quiet quiet;

    // Left white matter with a hole, which is made with a box that has normals pointing inwards
    Surface big = makeBox(20), smallBox = makeBox(5);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (int n = 0; n < big.nv;   n++) vertices.push_back({big.vertices[n][0],   big.vertices[n][1],   big.vertices[n][2]});
    for (int n = 0; n < smallBox.nv; n++) vertices.push_back({smallBox.vertices[n][0], smallBox.vertices[n][1], smallBox.vertices[n][2]});
    for (int n = 0; n < big.nf;   n++) faces.push_back({big.faces[n][0], big.faces[n][1], big.faces[n][2]});
    for (int n = 0; n < smallBox.nf; n++) faces.push_back({big.nv + smallBox.faces[n][0], big.nv + smallBox.faces[n][2], big.nv + smallBox.faces[n][1]});

    Surface hollow(vertices, faces);
    TempDir dir;
    writeHarp(dir / "hollow.vtk", hollow, std::vector<int>(hollow.nv, int(R::LN_WM)));

    HarpSegmentation s;
    REQUIRE(s.read(dir / "hollow.vtk"));

    CHECK      (s.isInside(R::LN_WM, {10,0,0}));
    CHECK_FALSE(s.isInside(R::LN_WM, {0,0,0}));
    CHECK_FALSE(s.isInside(R::LN_WM, {30,0,0}));
    CHECK_FALSE(s.isEntering(R::LN_WM, makeLine({-3,0,0}, {3,0,0}, 5)));
    CHECK      (s.isEntering(R::LN_WM, makeLine({0,0,0},  {8,0,0}, 5)));

    // Without a hole, all of the inside is white matter
    const HarpSegmentation filled = makeSegmentation({{R::LN_WM, {0,0,0}, 20}});
    CHECK(filled.isInside(R::LN_WM, {0,0,0}));
}

TEST_CASE("segmentation images")
{
    Quiet quiet;
    TempDir dir;

    // Regions along x, each is 5 voxels thick. Voxels are 1 mm, and the first one is at 0.
    const std::vector<R> row = {R::NONE, R::LN_GM, R::LN_GM, R::LN_WM, R::RN_WM, R::RN_GM, R::BS, R::NONE};
    Image<int> img;
    makeImage(img, 40, 5, 5);
    for (int64_t k = 0; k < 5; k++) for (int64_t j = 0; j < 5; j++) for (int64_t i = 0; i < 40; i++) img.data[img.sub2ind(i,j,k)] = int(row[i/5]);
    REQUIRE(img.write(dir / "harp.nii.gz"));

    auto at = [](int n) {return Point3D{n*5.0f + 2, 2, 2};};

    checkNoLeak([&]() {
        HarpSegmentation s;
        REQUIRE(s.read(dir / "harp.nii.gz"));
        CHECK_FALSE(s.isAvailable(R::CSF));
        CHECK(s.isInside(R::LN_GM, at(1)));
        CHECK(s.isInside(R::LN_GM, at(2)));
        CHECK_FALSE(s.isInside(R::LN_GM, at(3)));

        Harp harp;
        REQUIRE(harp.init(dir / "harp.nii.gz"));
        CHECK(brokenRules(harp, makeLine(at(1), at(2), 20)) == Rules{});
        CHECK(brokenRules(harp, makeLine(at(1), at(5), 20)) == Rules{});
        CHECK(brokenRules(harp, makeLine(at(1), at(3), 20)) == Rules{3});
        CHECK(brokenRules(harp, makeLine(at(1), at(7), 20)) == Rules{});                    // The last one isn't in any region
        CHECK(brokenRules(harp, makePath({at(1), at(4), at(1)}, 1)) == Rules{5});
        CHECK(brokenRules(harp, makePath({at(1), at(6), at(1)}, 1)) == Rules{5,9});
        CHECK(brokenRules(harp, makeLine(at(1), at(6), 2)) == Rules{6});                    // One long segment
    });
}

TEST_CASE("label images must have region numbers")
{
    Quiet quiet;
    TempDir dir;

    auto canRead = [&](float value) {
        Image<float> img;
        makeImage(img, 4, 4, 4);
        for (int64_t n = 0; n < img.numel; n++) img.data[n] = float((n % 3) * 2);
        img.data[10] = value;
        REQUIRE(img.write(dir / "labels.nii.gz"));
        return HarpSegmentation().read(dir / "labels.nii.gz");
    };
    CHECK      (canRead(1));            // The data type is not important, only the values
    CHECK      (canRead(50301));
    CHECK_FALSE(canRead(-3));
    CHECK_FALSE(canRead(9));
    CHECK_FALSE(canRead(0.5f));
    CHECK_FALSE(canRead(1.001f));
    CHECK_FALSE(canRead(1e12f));
    CHECK_FALSE(canRead(NAN));
    CHECK_FALSE(canRead(INFINITY));
}

TEST_CASE("streamlines that are never in the brain")
{
    Quiet quiet;
    TempDir dir;

    // Background is a large box with a hole, which has the brain
    Surface big = makeBox(40), smallBox = makeBox(10);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (int n = 0; n < big.nv;   n++) vertices.push_back({big.vertices[n][0],   big.vertices[n][1],   big.vertices[n][2]});
    for (int n = 0; n < smallBox.nv; n++) vertices.push_back({smallBox.vertices[n][0], smallBox.vertices[n][1], smallBox.vertices[n][2]});
    for (int n = 0; n < big.nf;   n++) faces.push_back({big.faces[n][0], big.faces[n][1], big.faces[n][2]});
    for (int n = 0; n < smallBox.nf; n++) faces.push_back({big.nv + smallBox.faces[n][0], big.nv + smallBox.faces[n][2], big.nv + smallBox.faces[n][1]});
    Surface outside(vertices, faces);

    const Point3D left = {-30,0,0}, right = {30,0,0}, top = {0,30,0}, center = {0,0,0};

    auto check = [&](const Harp& harp) {
        CHECK(harp.getLevel() == 1);
        for (float step : {0.5f, 7.0f, 100.0f}) {
            INFO("step: ", step);
            CHECK(brokenRules(harp, makePath({left, top, right}, step))        == Rules{1});
            CHECK(brokenRules(harp, makePath({left, center, right}, step))     == Rules{});     // e.g. crosses the brain
            CHECK(brokenRules(harp, makePath({left, center, left}, step))      == Rules{});
            CHECK(brokenRules(harp, makePath({left, top, {0,8,0}}, step))      == Rules{});     // One end is in the brain
        }
        CHECK(brokenRules(harp, {left, right})           == Rules{});                           // The points are outside, but the segment crosses the brain
        CHECK(brokenRules(harp, {left})                  == Rules{1});
        CHECK(brokenRules(harp, {left, left, top, top})  == Rules{1});
        CHECK(classify(harp, {left, top})                 == L(-1));
        CHECK(classify(harp, {left, right})               == L(1, 1));
        CHECK(harp.evaluate({left, top}).getCoarseLabel() == -1);
        const auto labels = harp.getPossibleLabels();
        CHECK(std::count(labels.begin(), labels.end(), L(-1)) == 1);
    };

    SUBCASE("surface") {
        writeHarp(dir / "harp.vtk", outside, std::vector<int>(outside.nv, int(R::BG)));
        HarpSegmentation s;
        REQUIRE(s.read(dir / "harp.vtk"));
        CHECK      (s.isStayingIn(R::BG, {left, top}));
        CHECK_FALSE(s.isStayingIn(R::BG, {left, right}));
        CHECK_FALSE(s.isStayingIn(R::BG, {center, left}));
        CHECK_FALSE(s.isStayingIn(R::GM, {left, top}));
        CHECK_FALSE(s.isStayingIn(R::BG, {}));
        Harp harp;
        REQUIRE(harp.init(dir / "harp.vtk"));
        check(harp);
        CHECK(getHarpDictionary().getLabelName(L(-1)) == "MASK");
        REQUIRE(harp.setClassesToKeep("MASK"));
        CHECK      (harp.isKept(harp.evaluate({left, top})));
        CHECK_FALSE(harp.isKept(harp.evaluate({left, right})));
    }

    SUBCASE("image") {
        Image<int> img;
        makeImage(img, 81, 81, 81);     // Voxels are 1 mm, and the first one is at 0
        for (int64_t k = 0; k < 81; k++) for (int64_t j = 0; j < 81; j++) for (int64_t i = 0; i < 81; i++)
            img.data[img.sub2ind(i,j,k)] = (std::abs(i-40) > 10 || std::abs(j-40) > 10 || std::abs(k-40) > 10) ? 1 : 0;
        REQUIRE(img.write(dir / "labels.nii.gz"));
        Harp harp;
        REQUIRE(harp.init(dir / "labels.nii.gz"));
        CHECK(brokenRules(harp, {{10,40,40}, {40,70,40}, {70,40,40}}) == Rules{1});
        CHECK(brokenRules(harp, {{10,40,40}, {70,40,40}})             == Rules{});
    }

    SUBCASE("streamline must stay in one part") {
        const HarpSegmentation s = makeSegmentation({{R::LN_GM, {0,0,0}, SIZE}, {R::RN_GM, {20,0,0}, SIZE}});
        CHECK      (s.isStayingIn(R::GM,    {{-2,0,0}, {2,0,0}}));
        CHECK      (s.isStayingIn(R::GM,    {{18,0,0}, {22,0,0}}));
        CHECK_FALSE(s.isStayingIn(R::GM,    {{0,0,0},  {20,0,0}}));
        CHECK_FALSE(s.isStayingIn(R::LN_GM, {{18,0,0}, {22,0,0}}));
    }
}

TEST_CASE("streamlines can end in the background")
{
    Quiet quiet;
    const Region outside {R::BG, {60,0,0}, {60,120,0}};    // Rest of the space isn't in any region

    auto regions = allRegions;
    regions.push_back(outside);

    Harp harp;
    REQUIRE(initHarp(harp, regions));
    CHECK(skipped(harp) == Rules{14});

    CHECK(brokenRules(harp, connect(leftGM, outside))               == Rules{});
    CHECK(brokenRules(harp, connect(outside, outside))              == Rules{});
    CHECK(classify(harp, connect(leftGM, outside))                   == L(1, 201));
    CHECK(classify(harp, connect(brainStem, outside))                == L(1, 4));
    CHECK(getHarpDictionary().getLabelName(L(1, 4))                    == "BS___BG");
    CHECK(brokenRules(harp, connect(leftGM, outside, {csf}))        == Rules{2});
    CHECK(brokenRules(harp, connect(leftWM, outside))               == Rules{3});  // White matter end is still wrong

    // Ends in the gaps between the regions are kept, because it is not known what is there
    CHECK(brokenRules(harp, makePath({leftGM.center, leftGM.farPoint}, 1)) == Rules{});
    CHECK(classify(harp, makePath({leftGM.center, leftGM.farPoint}, 1))     == L(201, 99999));

    // The rest of the regions outside of the brain, e.g. eyes
    regions.push_back({R::OTH, {90,0,0}, {90,120,0}});
    Harp other;
    REQUIRE(initHarp(other, regions));
    CHECK(classify(other, connect(outside, regions.back()))          == L(1, 8));
    CHECK(getHarpDictionary().getLabelName(L(1, 8))                  == "OTH___BG");
    CHECK(brokenRules(other, connect(leftGM, regions.back()))       == Rules{});
    regions.pop_back();

    // Other regions are used first if they overlap with the background
    regions.back() = {R::BG, brainStem.center, outside.farPoint};
    REQUIRE(initHarp(harp, regions));
    CHECK(harp.evaluate({brainStem.center}).ends[0] == R::BS);
    regions.back() = {R::BG, leftWM.center, outside.farPoint};
    REQUIRE(initHarp(harp, regions));
    CHECK(harp.evaluate({leftWM.center}).ends[0]    == R::BG);
}

TEST_CASE("segmentation images from FreeSurfer")
{
    Quiet quiet;
    TempDir dir;

    // FreeSurfer labels along x, each is one voxel. Left and right white matter have voxels without a side between them.
    const std::vector<std::pair<int, HarpRegion>> row = {
        {0, R::BG}, {85, R::BG}, {1001, R::LN_GM}, {3, R::LN_GM}, {2, R::LN_WM}, {77, R::LN_WM}, {251, R::LN_WM}, {255, R::RN_WM}, {77, R::RN_WM}, {41, R::RN_WM},
        {2035, R::RN_GM}, {42, R::RN_GM}, {10, R::L_SUB}, {60, R::R_SUB}, {16, R::BS}, {4, R::CSF}, {24, R::CSF}, {7, R::CER_WM}, {47, R::CER_GM}, {30, R::OTH}, {9999, R::NONE}};
    const int64_t N = int64_t(row.size());

    Image<int> aseg;
    makeImage(aseg, N, 3, 3);
    for (int64_t k = 0; k < 3; k++) for (int64_t j = 0; j < 3; j++) for (int64_t i = 0; i < N; i++) aseg.data[aseg.sub2ind(i,j,k)] = row[i].first;

    std::filesystem::create_directories(dir / "fs/mri");
    REQUIRE(aseg.write(dir / "fs/mri/aparc+aseg.mgz"));
    checkNoLeak([&]() {
        Image<int> L1, L2;
        REQUIRE(prepHarpL1img(L1, dir / "fs"));
        REQUIRE(prepHarpL2img(L2, dir / "fs"));
        REQUIRE(L2.numel == aseg.numel);
        for (int64_t i = 0; i < N; i++) {
            INFO("FreeSurfer label ", row[i].first);
            CHECK(L2(i,1,1) == int(row[i].second));
            CHECK(L1(i,1,1) == int(getHarpTissue(row[i].second)));
        }
    });

    // The abnormality covers everything, but the regions with higher priority stay
    Surface tumor = surfMakeBox({-5, float(N) + 5, -5, 8, -5, 8});
    Image<int> withTumor;
    REQUIRE(prepHarpL2img(withTumor, dir / "fs", &tumor));
    for (int64_t i = 0; i < N; i++) {
        INFO("FreeSurfer label ", row[i].first);
        const HarpRegion whole = getHarpTissue(row[i].second);
        const bool stays = (whole == R::GM) || (whole == R::SUB) || (whole == R::BS);
        CHECK(withTumor(i,1,1) == int(stays ? row[i].second : R::ABN));
    }

    // Written images can be used directly
    Image<int> L1, L2;
    REQUIRE(prepHarpL1img(L1, dir / "fs"));
    REQUIRE(prepHarpL2img(L2, dir / "fs"));
    REQUIRE(L1.write(dir / "L1.nii.gz"));
    REQUIRE(L2.write(dir / "L2.nii.gz"));

    HarpSegmentation s1, s2;
    REQUIRE(s1.read(dir / "L1.nii.gz"));
    REQUIRE(s2.read(dir / "L2.nii.gz"));
    CHECK      (s1.isInside  (R::GM,    {2,1,1}));
    CHECK      (s2.isInside  (R::LN_GM, {2,1,1}));
    CHECK      (s2.isInside  (R::GM,    {2,1,1}));
    CHECK      (s2.isInside  (R::BG,    {0,1,1}));
    CHECK_FALSE(s1.isLabelled(R::LN_GM));

    // Errors
    Image<int> out, other;
    makeImage(other, 3, 3, 3);
    for (int64_t n = 0; n < other.numel; n++) other.data[n] = 0;
    REQUIRE(other.write(dir / "fs/mri/aparc+aseg.mgz"));
    CHECK_FALSE(prepHarpL2img(out, dir / "fs"));
    for (int64_t n = 0; n < other.numel; n++) other.data[n] = (n == 0) ? 16 : 251;
    REQUIRE(other.write(dir / "fs/mri/aparc+aseg.mgz"));
    CHECK_FALSE(prepHarpL1img(out, dir / "fs"));     // There is nothing to find the sides with
    CHECK_FALSE(prepHarpL1img(out, dir / "missing"));
    CHECK_FALSE(prepHarpL2img(out, dir / "missing"));

    Surface surf;
    CHECK_FALSE(prepHarpL1surf(surf, dir / "missing"));
    CHECK_FALSE(prepHarpL2surf(surf, dir / "missing"));
    CHECK(surf.nv == 0);
}

TEST_CASE("files created with prepHarp")
{
    Quiet quiet;
    TempDir dir;

    // One box for each region, next to each other along x. Boxes have a gap between them.
    const std::vector<HarpRegion> L1 = {R::BG, R::GM, R::SUB, R::BS, R::WM, R::CSF, R::ABN};
    const std::vector<HarpRegion> L2 = {R::BG, R::LN_GM, R::RN_GM, R::CER_GM, R::L_SUB, R::R_SUB, R::BS, R::LN_WM, R::RN_WM, R::CER_WM, R::CSF, R::ABN};
    const std::vector<HarpRegion> L3 = {R::LN_GM, R::SUB, R::CER_WM, R::DCN_CER_WM};

    auto at = [](std::size_t n) {return Point3D{n*10.0f + 5, 5, 5};};

    auto writeSurface = [&](const std::string& fname, const std::vector<int>& numbers, const std::string& fieldName = "harp") {
        Surface all;
        std::vector<int> labels;
        for (std::size_t n = 0; n < numbers.size(); n++) {
            const float x = n*10.0f;
            Surface box = surfMakeBox({x + 1, x + 9, 1, 9, 1, 9});
            labels.insert(labels.end(), box.nv, numbers[n]);
            all = surfMerge(all, box);
        }
        all.fields.push_back(all.makeVertField(fieldName, labels));
        REQUIRE(all.write(fname));
    };

    auto writeImage = [&](const std::string& fname, const std::vector<int>& numbers) {
        Image<int> img;
        makeImage(img, int64_t(numbers.size())*10, 10, 10);
        for (int64_t k = 0; k < 10; k++) for (int64_t j = 0; j < 10; j++) for (int64_t i = 0; i < img.imgDims[0]; i++) img.data[img.sub2ind(i,j,k)] = numbers[i/10];
        REQUIRE(img.write(fname));
    };

    auto toNumbers = [](const std::vector<HarpRegion>& list) {
        std::vector<int> out;
        for (HarpRegion r : list) out.push_back(int(r));
        return out;
    };

    int level = 0;
    for (const auto& list : {L1, L2, L3}) {
        level++;
        for (const std::string name : {"seg.vtk", "zipped.nii.gz", "plain.nii"}) {
            INFO("level ", level, ", ", name);
            const std::string fname = dir / name;
            if (name == "seg.vtk") writeSurface(fname, toNumbers(list));
            else                   writeImage  (fname, toNumbers(list));

            checkNoLeak([&]() {
                HarpSegmentation s;
                REQUIRE(s.read(fname));
                for (const auto& r : getHarpDictionary().regions)
                    CHECK(s.isLabelled(r.region) == (std::count(list.begin(), list.end(), r.region) > 0));
                for (std::size_t n = 0; n < list.size(); n++)
                    for (std::size_t m = 0; m < list.size(); m++) CHECK(s.isInside(list[n], at(m)) == isHarpPartOf(list[m], list[n]));

                Harp harp;
                REQUIRE(harp.init(fname));
                CHECK(harp.getLevel() == level);

                // The fast inside test gives the same results
                HarpSegmentation fast;
                Harp             fastHarp;
                REQUIRE(fast.read(fname, true));
                REQUIRE(fastHarp.init(fname, true));
                std::mt19937 gen(1);
                std::uniform_real_distribution<float> x(0, list.size()*10.0f), yz(0, 10);
                for (int n = 0; n < 200; n++) {
                    const Point3D a = {x(gen), yz(gen), yz(gen)}, b = {x(gen), yz(gen), yz(gen)};
                    for (HarpRegion r : list) CHECK(fast.isInside(r, a) == s.isInside(r, a));
                    const Streamline line = makeLine(a, b, 50);
                    CHECK(fastHarp.evaluate(line).getLabel() == harp.evaluate(line).getLabel());
                }
            });
        }
    }

    // Everything else is an error, instead of using the wrong regions
    auto isAdded = [&](const std::string& fname) {
        bool out = true;
        checkNoLeak([&]() {HarpSegmentation s; out = s.read(fname);});
        return out;
    };

    writeSurface(dir / "otherField.vtk", {1, 2, 3}, "label");
    CHECK_FALSE(isAdded(dir / "otherField.vtk"));                     // Field has a different name
    writeSurface(dir / "unknown.vtk", {2, 5, 13});
    CHECK_FALSE(isAdded(dir / "unknown.vtk"));                  // 13 is not a region
    writeImage(dir / "aseg.nii.gz", {0, 2, 3, 4, 41, 1001});
    CHECK_FALSE(isAdded(dir / "aseg.nii.gz"));                  // Some FreeSurfer labels are the same as the region numbers
    writeImage(dir / "empty.nii.gz", {0, 0});
    CHECK_FALSE(isAdded(dir / "empty.nii.gz"));
    writeImage(dir / "zeros.nii.gz", {0, 2, 5});
    CHECK      (isAdded(dir / "zeros.nii.gz"));                 // 0 is not in any region

    Surface open = makeOpenBox(4);
    open.fields.push_back(open.makeVertField("harp", std::vector<int>(open.nv, 2)));
    REQUIRE(open.write(dir / "open.vtk"));
    CHECK_FALSE(isAdded(dir / "open.vtk"));

    Surface floats = makeBox(4);
    floats.fields.push_back(floats.makeVertField("harp", std::vector<float>(floats.nv, 2.0f)));
    REQUIRE(floats.write(dir / "floats.vtk"));
    CHECK_FALSE(isAdded(dir / "floats.vtk"));

    CHECK_FALSE(isAdded(dir / "missing.vtk"));
    CHECK_FALSE(isAdded(dir / "missing.nii.gz"));
    std::ofstream(dir / "seg.txt") << "2";
    CHECK_FALSE(isAdded(dir / "seg.txt"));
}

TEST_CASE("filtering with files created with prepHarp")
{
    Quiet quiet;
    TempDir dir;

    // Boxes along x, next to each other. Other regions are above: CSF, SUB and OTH
    struct Region {HarpRegion region; std::array<float,6> box;};
    const std::vector<Region> regions = {
        {R::BG,    { 0,10, 0,10,0,10}}, {R::LN_GM, {10,20, 0,10,0,10}}, {R::LN_WM, {20,30, 0,10,0,10}}, {R::RN_WM, {30,40, 0,10,0,10}}, {R::RN_GM, {40,50, 0,10,0,10}},
        {R::CSF,   {20,30,10,20,0,10}}, {R::L_SUB, {30,40,10,20,0,10}}, {R::OTH,   {30,40,-10,0,0,10}}};

    auto writeSurface = [&](const std::string& fname, const std::string& field, const std::function<int(const Region&)>& getLabel) {
        Surface all;
        std::vector<int> labels;
        for (const auto& r : regions) {
            if (getLabel(r) == 0) continue;
            Surface box = surfMakeBox({r.box[0], r.box[1], r.box[2], r.box[3], r.box[4], r.box[5]});
            labels.insert(labels.end(), box.nv, getLabel(r));
            all = surfMerge(all, box);
        }
        all.fields.push_back(all.makeVertField(field, labels));
        REQUIRE(all.write(fname));
    };

    auto writeImage = [&](const std::string& fname, const std::function<int(const Region&)>& getLabel) {
        // Voxel faces are at the integers
        Image<int> img;
        const int64_t imgDims[7]    = {54, 34, 14, 1, 1, 1, 1};
        const float   pixDims[7]    = {1, 1, 1, 1, 1, 1, 1};
        const float   ijk2xyz[3][4] = {{1,0,0,-1.5f}, {0,1,0,-11.5f}, {0,0,1,-1.5f}};
        img.create(3, imgDims, pixDims, ijk2xyz, true);
        for (int64_t n = 0; n < img.numel; n++) {
            float p[3];
            img.to_xyz(n, p);
            img.data[n] = 0;
            for (const auto& r : regions)
                if ((p[0] > r.box[0]) && (p[0] < r.box[1]) && (p[1] > r.box[2]) && (p[1] < r.box[3]) && (p[2] > r.box[4]) && (p[2] < r.box[5])) img.data[n] = getLabel(r);
        }
        REQUIRE(img.write(fname));
    };

    auto L1 = [](const Region& r) {return int(getHarpTissue(r.region));};
    auto L2 = [](const Region& r) {return int(r.region);};

    writeSurface(dir / "otherField.vtk", "label", L2);
    writeSurface(dir / "L1.vtk", "harp", L1);
    writeSurface(dir / "L2.vtk", "harp", L2);
    writeImage(dir / "L1.nii.gz", L1);
    writeImage(dir / "L2.nii.gz", L2);

    const Tractogram input = {
        makeLine({5.3f,5.2f,5.1f},  {47.3f,5.2f,5.1f},  85),            // from BG to RN_GM: cropped to the gray matter on both sides
        makeLine({22.3f,5.2f,5.1f}, {47.3f,5.2f,5.1f},  51),            // one end is in WM
        makeLine({35.2f,5.3f,5.1f}, {35.2f,16.3f,5.1f}, 23),            // from WM to L_SUB
        makePath({{12.3f,5.2f,5.1f}, {25.1f,5.3f,5.1f}, {25.1f,14.3f,5.1f}, {25.4f,5.3f,5.1f}, {47.3f,5.2f,5.1f}}, 0.5f),   // enters CSF
        makePath({{35.2f,-5.3f,5.1f}, {35.2f,5.3f,5.1f}, {47.3f,5.2f,5.1f}}, 0.5f)                                          // from OTH to RN_GM
    };

    auto apply = [&](const std::string& name, int options) {
        auto [success, seed, rules] = parseHarpInput(dir / name, options);
        REQUIRE(success);
        Pathway pw;
        pw.enableTracking(false);
        REQUIRE(pw.add(seed));
        REQUIRE(pw.setSeedTrials(100));   // Random seeds that are very close to the edge of the region are not used
        for (const auto& r : rules) REQUIRE(pw.add(r));
        Tractogram batch = input;
        auto out = pw.apply(batch, false);
        return std::make_pair(std::get<0>(out), std::get<1>(out));
    };

    // Ends are allowed only in these regions. Cropped ends are very close to the surfaces, so there is a tolerance.
    auto canEndAt = [&](const Point3D& p) {
        for (const auto& r : regions) {
            bool isIn = getHarpDictionary().canEnd(r.region);
            for (int i = 0; i < 3; i++) isIn = isIn && (p[i] > r.box[2*i] - 0.01f) && (p[i] < r.box[2*i+1] + 0.01f);
            if (isIn) return true;
        }
        return false;
    };

    for (int options : {0, int(TRACK_INTRACORTICAL), int(TRACK_INTRACORTICAL) | int(TRACK_CRANIAL)}) {
        for (const std::string name : {"L1.vtk", "L2.vtk", "L1.nii.gz", "L2.nii.gz"}) {
            INFO(name, ", options ", options);
            checkNoLeak([&]() {
                const auto [kept, indices] = apply(name, options);
                const std::set<int> found(indices.begin(), indices.end());
                CHECK(kept.size() == indices.size());
                CHECK(kept.size() > 0);
                for (const auto& streamline : kept) {
                    CHECK(canEndAt(streamline.front()));
                    CHECK(canEndAt(streamline.back()));
                }

                // With the other options, seeds can be in many regions. So the results depend on the seed, which is random.
                if (options != 0) return;
                CHECK(found.count(1) == 0);
                CHECK(found.count(2) == 0);
                CHECK(found.count(3) == 0);
                REQUIRE(found.count(0) == 1);
                const Streamline& first = kept[std::find(indices.begin(), indices.end(), 0) - indices.begin()];
                CHECK(std::fabs(std::min(first.front()[0], first.back()[0]) - 20) < 0.01f);     // cropped where it enters the gray matter
                CHECK(std::fabs(std::max(first.front()[0], first.back()[0]) - 40) < 0.01f);
                CHECK(found.count(4) == 1);     // Streamlines can end in OTH
            });
        }
    }

    // HARP can also be applied by the pathway. The log has the number of streamlines that are discarded because of each rule.
    for (const std::string name : {"L2.vtk", "L2.nii.gz"}) {
        for (const std::string keep : {"plausible", "RN_GM-OTH", "all"}) {
            INFO(name, ", keep ", keep);
            Harp harp;
            REQUIRE(harp.setClassesToKeep(keep));
            REQUIRE(harp.init(dir / name));
            auto [success, seed, rules] = parseHarpInput(dir / name, 0);
            REQUIRE(success);
            Pathway pw;
            pw.enableTracking(false);
            REQUIRE(pw.add(seed));
            REQUIRE(pw.setSeedTrials(100));
            for (const auto& r : rules) REQUIRE(pw.add(r));
            pw.setHarp(&harp);
            const auto& log  = pw.pathwayLog;
            decltype(pw.apply(std::declval<Tractogram&>(), true)) out;
            do { // Repeated in the rare case that the last seed is very close to the edge of the region
                pw.startLogger(int(input.size()));
                Tractogram batch = input;
                out = pw.apply(batch, true);
                pw.stopLogger();
            } while (log.log_discard_IMPROPER_SEED > 0);

            const bool isAll = (keep == "all");
            CHECK(std::get<0>(out).size() == (keep == "RN_GM-OTH" ? 1 : 2));
            CHECK(std::get<0>(out).size() + std::get<2>(out).size() == input.size());
            CHECK(log.log_discard_HARP_RULE[2] == (isAll ? 0 : 1));
            CHECK(log.log_discard_HARP_RULE[3] == (isAll ? 0 : 2));
            CHECK(log.log_discard_HARP_L1      == (isAll ? 0 : 3));
            CHECK(log.log_discard_HARP_L2      == 0);
            CHECK(log.log_discard_HARP_UNKEEP  == (keep == "RN_GM-OTH" ? 1 : 0));
            CHECK(log.log_discard_DISCARD_ROI_REACHED  == (isAll ? 1 : 0));
            CHECK(log.log_discard_REQUIRED_ROI_NOT_MET == (isAll ? 2 : 0));
        }
    }

    // Errors
    for (const std::string name : {"otherField.vtk", "missing.vtk", "missing.nii.gz", "seg.txt"}) {
        INFO(name);
        checkNoLeak([&]() {CHECK_FALSE(std::get<0>(parseHarpInput(dir / name, 0)));});
    }

    // Options can only be used if their region is available. This doesn't have ABN, and the second one only has GM and WM.
    auto L1small = [&](const Region& r) {return ((L1(r) == int(R::GM)) || (L1(r) == int(R::WM))) ? L1(r) : 0;};
    writeSurface(dir / "small.vtk", "harp", L1small);
    writeImage(dir / "small.nii.gz", L1small);
    auto isPossible = [&](const std::string& name, int options) {
        bool out = false;
        checkNoLeak([&]() {
            auto [success, seed, rules] = parseHarpInput(dir / name, options);
            out = success;
            std::set<Surface*>       surfaces = {seed.surfSrc};     // Some rules share the same source
            std::set<Image<int8_t>*> masks    = {seed.imgMaskSrc};
            for (const auto& r : rules) {surfaces.insert(r.surfSrc); masks.insert(r.imgMaskSrc);}
            for (auto p : surfaces) delete p;
            for (auto p : masks)    delete p;
        });
        return out;
    };
    for (const std::string ext : {".vtk", ".nii.gz"}) {
        INFO(ext);
        for (const std::string name : {"L1", "L2"}) {
            CHECK      (isPossible(name + ext, TRACK_INTRACORTICAL));
            CHECK      (isPossible(name + ext, TRACK_CRANIAL));
            CHECK      (isPossible(name + ext, TRACK_SUBCORTICAL_DEADEND));
            CHECK_FALSE(isPossible(name + ext, TRACK_ABNORMALITY_DEADEND));
        }
        CHECK      (isPossible("small" + ext, 0));
        CHECK      (isPossible("small" + ext, TRACK_INTRACORTICAL));
        CHECK_FALSE(isPossible("small" + ext, TRACK_CRANIAL));
        CHECK_FALSE(isPossible("small" + ext, TRACK_SUBCORTICAL_DEADEND));
        CHECK_FALSE(isPossible("small" + ext, TRACK_INTRACORTICAL | TRACK_CRANIAL));
    }

    Surface open = makeOpenBox(4);
    open.fields.push_back(open.makeVertField("harp", std::vector<int>(open.nv, 2)));
    REQUIRE(open.write(dir / "open.vtk"));
    checkNoLeak([&]() {CHECK_FALSE(std::get<0>(parseHarpInput(dir / "open.vtk", 0)));});
}

TEST_CASE("names of rules can be long in the report")
{
    TempDir dir;
    const std::string name = "a_rule_with_a_name_that_is_much_longer_than_the_column_of_the_report";
    AddHarpRule add({500, name, {{HarpCheck::ENTERS, {R::CSF}}}, "", 1});

    std::vector<int> labels;
    const Surface surf = makeBoxes(allRegions, labels);
    writeHarp(dir / "harp.vtk", surf, labels);
    Harp harp;
    REQUIRE(harp.init(dir / "harp.vtk"));

    auto [success, seed, rules] = parseHarpInput(dir / "harp.vtk", 0);
    REQUIRE(success);
    Pathway pw;
    pw.enableTracking(false);
    REQUIRE(pw.add(seed));
    for (const auto& r : rules) REQUIRE(pw.add(r));
    pw.setHarp(&harp);

    std::string text;
    {
        CaptureOutput output;
        Tractogram batch = {connect(leftGM, csf, {leftWM})};
        pw.startLogger(1);
        pw.showLogger();
        pw.apply(batch, false);
        pw.stopLogger();
        text = output.text.str();
    }
    CHECK(pw.pathwayLog.log_discard_HARP_RULE[500] == 1);
    CHECK(text.find("rule 500 (" + name + ")") != std::string::npos);
}

TEST_CASE("streamlines that are discarded at their seed")
{
    TempDir dir;

    // Boxes along y, which are thin along x. Points are 5 mm apart.
    Surface surf;
    std::vector<int> labels;
    for (const auto& [region, box] : std::vector<std::pair<R, Surface>>{{R::L_SUB, surfMakeBox({-1,1,0,20,-1,1})}, {R::LN_WM, surfMakeBox({-1,1,20,40,-1,1})}, {R::RN_WM, surfMakeBox({-1,1,-20,0,-1,1})}}) {
        labels.insert(labels.end(), box.nv, int(region));
        surf = surfMerge(surf, box);
    }
    writeHarp(dir / "harp.vtk", surf, labels);
    Harp harp;
    REQUIRE(harp.init(dir / "harp.vtk"));

    auto [success, seed, rules] = parseHarpInput(dir / "harp.vtk", 0);
    REQUIRE(success);
    Pathway pw;
    pw.enableTracking(false);
    REQUIRE(pw.add(seed));
    REQUIRE(pw.oneSided(true));     // The seed is also an end
    REQUIRE(pw.setSeedTrials(5));
    for (const auto& r : rules) REQUIRE(pw.add(r));
    pw.setHarp(&harp);

    // Seeds are random. Both ends are in white matter, so all of these break rule 3, regardless of the seed.
    Tractogram batch(1000, makeLine({0,-18,0}, {0,37,0}, 12));
    pw.startLogger(int(batch.size()));
    pw.apply(batch, false);
    pw.stopLogger();
    CHECK(pw.pathwayLog.log_discard_HARP_RULE[3]         >  900);
    CHECK(pw.pathwayLog.log_discard_HARP_RULE[3] + pw.pathwayLog.log_discard_IMPROPER_SEED == 1000); // Seeds can also be very close to an edge
    CHECK(pw.pathwayLog.log_discard_REQUIRED_ROI_NOT_MET == 0);
}

TEST_CASE("ends that are slightly outside of a region")
{
    TempDir dir;

    // Gray matter shares a face with the white matter, and there is nothing next to the subcortex. The faces are at x = 0, where coordinates are precise.
    Surface surf;
    std::vector<int> labels;
    for (const auto& [region, x0, x1] : std::vector<std::tuple<R, float, float>>{{R::LN_GM, -4, 0}, {R::LN_WM, 0, 4}, {R::L_SUB, -4, 0}}) {
        const float y = (region == R::L_SUB) ? 10 : 0;
        const Surface box = surfMakeBox({x0, x1, y-2, y+2, -2, 2});
        labels.insert(labels.end(), box.nv, int(region));
        surf = surfMerge(surf, box);
    }
    writeHarp(dir / "harp.vtk", surf, labels);

    for (bool isFast : {false, true}) {
        INFO("fast: ", isFast);
        Harp harp;
        REQUIRE(harp.init(dir / "harp.vtk", isFast));
        auto evaluate = [&](float x, float y) {return harp.evaluate({{-2,0.1f,0.2f}, {x,y,0.2f}});};

        CHECK(evaluate(-0.00005f, 10.1f).ends[1] == R::L_SUB);
        CHECK(evaluate( 0.00005f, 10.1f).ends[1] == R::UNKNOWN);

        // This end is in the white matter
        CHECK(evaluate( 0.00005f, 0.1f).ends[1] == R::UNKNOWN);
        CHECK(evaluate( 0.00005f, 0.1f).brokenRules == std::vector<int>{3});
    }
}

TEST_CASE("seeds of the pathway with HARP")
{
    TempDir dir;

    // Regions are next to each other along x, so what is left of a streamline depends on its seed
    Surface surf;
    std::vector<int> labels;
    for (const auto& [region, x0, x1] : std::vector<std::tuple<R, float, float>>{{R::RN_GM, 0, 10}, {R::BS, 10, 20}, {R::RN_GM, 20, 30}, {R::RN_WM, 30, 34}, {R::LN_GM, 34, 50}}) {
        const Surface box = surfMakeBox({x0, x1, -2, 2, -2, 2});
        labels.insert(labels.end(), box.nv, int(region));
        surf = surfMerge(surf, box);
    }
    writeHarp(dir / "harp.vtk", surf, labels);
    Harp harp;
    REQUIRE(harp.init(dir / "harp.vtk"));

    auto apply = [&](const Streamline& line, int options, int seedTrials, const std::string& keep = "plausible") {
        auto [success, seed, rules] = parseHarpInput(dir / "harp.vtk", options);
        REQUIRE(success);
        REQUIRE(harp.setClassesToKeep(keep));
        Pathway pw;
        pw.enableTracking(false);
        REQUIRE(pw.add(seed));
        REQUIRE(pw.setSeedTrials(seedTrials));
        for (const auto& r : rules) REQUIRE(pw.add(r));
        pw.setHarp(&harp);
        Tractogram batch(500, line);
        pw.startLogger(int(batch.size()));
        pw.hideLogger();
        const Tractogram out = std::get<0>(pw.apply(batch, false));
        pw.stopLogger();
        CHECK(batch[0].size() == line.size());                                                  // The input does not change
        CHECK(pw.pathwayLog.log_discard_HARP_RULE[8] == pw.pathwayLog.log_discard_HARP_L2);     // Each streamline is counted once
        return out;
    };

    // Only a small part is in the white matter, but the gray matter is not used for the seeds
    const Streamline through = makeLine({21.37f,0.1f,0.2f}, {47.37f,0.1f,0.2f}, 27);
    Tractogram out = apply(through, TRACK_INTRACORTICAL, 100);
    CHECK(out.size() == 500);
    for (const auto& s : out) CHECK(s.size() == through.size());

    // These are only in the gray matter
    const Streamline within = makeLine({36.37f,0.1f,0.2f}, {47.37f,0.1f,0.2f}, 12);
    out = apply(within, TRACK_INTRACORTICAL, 100);
    CHECK(out.size() == 500);
    for (const auto& s : out) CHECK(s.size() == within.size());
    CHECK(apply(within, 0, 100).empty());

    // With a seed in the brain stem, both ends are in RN_GM. This is implausible (rule 8), but there are other seeds.
    const Streamline longer = makeLine({2.37f,0.1f,0.2f}, {47.37f,0.1f,0.2f}, 46);
    const size_t once = apply(longer, 0, 1).size();
    CHECK(once > 50);
    CHECK(once < 450);
    CHECK(apply(longer, 0, 100).size() == 500);
    CHECK(apply(longer, 0, 100, "trj5").size() < 500);      // Other seeds are not used to find an implausible part
}

TEST_CASE("anatomical rules without any region are left out")
{
    Quiet quiet;
    TempDir dir;

    auto writeBoxes = [&](const std::string& name, const std::vector<Region>& regions) {
        std::vector<int> labels;
        Surface surf = makeBoxes(regions, labels);
        surf.fields.push_back(surf.makeVertField("harp", labels));
        REQUIRE(surf.write(dir / name));
    };

    auto countRules = [&](const std::string& name, int options) {
        int count = -1;
        checkNoLeak([&]() {
            auto [success, seed, rules] = parseHarpInput(dir / name, options);
            if (!success) return;
            Pathway pw;
            pw.enableTracking(false);
            REQUIRE(pw.add(seed));
            for (const auto& r : rules) REQUIRE(pw.add(r));
            count = int(rules.size());
        });
        return count;
    };

    const Region background {R::BG, {90,0,0}, {90,120,0}};

    writeBoxes("all.vtk",    {leftWM, leftGM, csf, background});
    writeBoxes("noCSF.vtk",  {leftWM, leftGM});
    writeBoxes("noEnd.vtk",  {leftWM, csf});
    writeBoxes("noSeed.vtk", {leftGM, csf});

    CHECK(countRules("all.vtk", 0)                     == 7);   // discard_seed, and three rules for each side
    CHECK(countRules("all.vtk", TRACK_INTRACORTICAL)                 == 9);
    CHECK(countRules("all.vtk", TRACK_INTRACORTICAL | TRACK_CRANIAL) == 6);   // seeds are allowed in all regions, and nothing stops at the entry
    CHECK(countRules("noCSF.vtk", 0)                   == 5);
    CHECK(countRules("noEnd.vtk", 0)                   == -1);
    CHECK(countRules("noSeed.vtk", 0)                  == -1);
}

TEST_CASE("surfaces that can't be used for tracking are reported")
{
    Quiet quiet;
    TempDir dir;

    auto canParse = [&](const std::string& fname) {
        bool out = false;
        checkNoLeak([&]() {
            auto [success, seed, rules] = parseHarpInput(fname, 0);
            std::set<Surface*> surfaces = {seed.surfSrc};       // Some rules share the same surface
            for (const auto& r : rules) surfaces.insert(r.surfSrc);
            for (auto p : surfaces) delete p;
            out = success;
        });
        return out;
    };

    // Regions can have several parts, but all of them must be closed
    struct Part {Surface surf; HarpRegion region;};
    const Surface open = makeOpenBox(), closed = makeBox(1);
    auto write = [&](const std::string& name, const std::vector<Part>& parts) {
        std::vector<std::vector<float>> vertices;
        std::vector<std::vector<int>>   faces;
        std::vector<int>                labels;
        for (const auto& p : parts) {
            const int first = int(vertices.size());
            for (int n = 0; n < p.surf.nv; n++) vertices.push_back({p.surf.vertices[n][0] + first*10, p.surf.vertices[n][1], p.surf.vertices[n][2]});
            for (int n = 0; n < p.surf.nf; n++) faces.push_back({first + p.surf.faces[n][0], first + p.surf.faces[n][1], first + p.surf.faces[n][2]});
            labels.insert(labels.end(), p.surf.nv, int(p.region));
        }
        Surface all(vertices, faces);
        all.fields.push_back(all.makeVertField("harp", labels));
        REQUIRE(all.write(dir / name));
        return canParse(dir / name);
    };

    CHECK      (write("good.vtk", {{closed, R::LN_WM}, {closed, R::LN_GM}, {closed, R::CSF}}));
    for (const auto& r : getHarpDictionary().regions) {
        INFO(r.name);
        CHECK      (write("parts.vtk", {{closed, R::LN_WM}, {closed, R::LN_GM}, {closed, r.region}, {closed, r.region}}));
        CHECK_FALSE(write("parts.vtk", {{closed, R::LN_WM}, {closed, R::LN_GM}, {closed, r.region}, {open,   r.region}}));
    }

    // A closed mesh is not enough: here, some of the faces are between two regions
    std::vector<int> labels(closed.nv, int(R::LN_WM));
    labels[0] = int(R::LN_GM);
    Surface mixed = makeBox(1);
    mixed.fields.push_back(mixed.makeVertField("harp", labels));
    REQUIRE(mixed.write(dir / "mixed.vtk"));

    Surface ofFaces = makeBox(1);
    ofFaces.fields.push_back(ofFaces.makeFaceField("harp", std::vector<int>(ofFaces.nf, int(R::LN_WM))));
    REQUIRE(ofFaces.write(dir / "ofFaces.vtk"));

    Surface noField = makeBox(1);
    REQUIRE(noField.write(dir / "noField.vtk"));
    writeText(dir / "empty.vtk", "");
    writeText(dir / "text.vtk", "This is not a surface\n");

    for (const std::string name : {"mixed.vtk", "ofFaces.vtk", "noField.vtk", "empty.vtk", "text.vtk"}) {
        INFO(name);
        CHECK_FALSE(canParse(dir / name));
    }
    CHECK_FALSE(canParse(""));
}

TEST_SUITE_END();
