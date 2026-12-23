#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("pathway");

static PathwayRule sphere(Pathway_Type type, float x, float y, float z, float r)
{
    PathwayRule rule;
    rule.src       = sph_src;
    rule.type      = type;
    rule.center[0] = x;
    rule.center[1] = y;
    rule.center[2] = z;
    rule.radius    = r;
    return rule;
}

// Goes along x from 0 to 10
static Streamline line() { return makeLine({0,0,0}, {10,0,0}, 21); }

static std::pair<bool,Streamline> apply(Pathway& pw)
{
    Streamline s = line();
    auto [kept, out] = pw.apply(s);
    return {kept, out};
}

TEST_CASE("streamlines are not changed without rules")
{
    Pathway pw;
    REQUIRE(pw.verify());
    auto [kept, out] = apply(pw);
    CHECK(kept);
    checkSameStreamlines({out}, {line()});
}

TEST_CASE("length limits")
{
    Pathway pw;
    REQUIRE(pw.setMinLength(5));
    REQUIRE(pw.setMaxLength(15));
    CHECK(apply(pw).first);
    REQUIRE(pw.setMinLength(12));
    CHECK_FALSE(apply(pw).first);
    REQUIRE(pw.setMinLength(0));
    REQUIRE(pw.setMaxLength(8));
    CHECK_FALSE(apply(pw).first);
}

TEST_CASE("rules with a sphere on the streamline and with a sphere away from it")
{
    struct Expected { Pathway_Type type; bool keptIfOnLine; bool keptIfAway; };
    for (auto e : {Expected{req_entry,         true,  false},
                   Expected{req_exit,          true,  false},
                   Expected{discard_if_enters, false, true},
                   Expected{discard_if_exits,  false, true}}) {
        INFO("type: ", int(e.type));
        Pathway on, away;
        REQUIRE(on.add(sphere(e.type, 5.2f, 0, 0, 1)));
        REQUIRE(on.verify());
        CHECK(apply(on).first == e.keptIfOnLine);
        REQUIRE(away.add(sphere(e.type, 5, 5, 0, 1)));
        REQUIRE(away.verify());
        CHECK(apply(away).first == e.keptIfAway);
    }
}

TEST_CASE("rules about where the streamline ends")
{
    for (float x : {0.0f, 5.0f, 10.0f}) {
        INFO("x: ", x);
        Pathway pw;
        CHECK_FALSE(pw.add(sphere(req_end_inside, x, 0, 0, 1))); // Needs a side when there is no seed
        auto rule = sphere(req_end_inside, x, 0, 0, 1);
        rule.side = rule.orig_side = side_A;
        REQUIRE(pw.add(rule));
        REQUIRE(pw.verify());
        CHECK(apply(pw).first == (x != 5)); // Only the ends
    }
    for (float x : {0.0f, 5.0f, 10.0f}) {
        INFO("x: ", x);
        Pathway pw;
        REQUIRE(pw.add(sphere(discard_if_ends_inside, x, 0, 0, 1)));
        REQUIRE(pw.verify());
        CHECK(apply(pw).first == (x == 5));
    }
}

TEST_CASE("all requirements have to be met")
{
    Pathway pw;
    REQUIRE(pw.add(sphere(req_entry, 3, 0, 0, 1)));
    REQUIRE(pw.add(sphere(req_entry, 7, 0, 0, 1)));
    REQUIRE(pw.verify());
    CHECK(apply(pw).first);
    REQUIRE(pw.add(sphere(req_entry, 7, 7, 0, 1)));
    REQUIRE(pw.verify());
    CHECK_FALSE(apply(pw).first);
    REQUIRE(pw.remove(2));
    REQUIRE(pw.verify());
    CHECK(apply(pw).first);
}

TEST_CASE("order of the requirements")
{
    for (bool isOrdered : {true, false}) {
        INFO("isOrdered: ", isOrdered);
        Pathway pw;
        auto seedRule = sphere(seed, 0.5f, 0, 0, 0.4f);
        auto near     = sphere(req_entry, 3, 0, 0, 1);
        auto far      = sphere(req_entry, 7, 0, 0, 1);
        REQUIRE(pw.add(seedRule));
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.setSeedTrials(100)); // Random seeds that are very close to the edge of the region are not used
        REQUIRE(pw.add(isOrdered ? near : far));
        REQUIRE(pw.add(isOrdered ? far  : near));
        REQUIRE(pw.inOrder(true));
        CHECK(apply(pw).first == isOrdered);
    }
}

TEST_CASE("stop rules shorten the streamline")
{
    struct Expected { Pathway_Type type; float min; float max; };
    for (auto e : {Expected{stop_before_entry, 4.19f,  4.2f},
                   Expected{stop_at_entry,     4.199f, 4.201f},
                   Expected{stop_after_entry,  4.2f,   4.21f},
                   Expected{stop_before_exit,  6.19f,  6.2f},
                   Expected{stop_at_exit,      6.199f, 6.201f},
                   Expected{stop_after_exit,   6.2f,   6.21f}}) {
        INFO("type: ", int(e.type));
        Pathway pw;
        REQUIRE(pw.add(sphere(seed, 0.5f, 0, 0, 0.4f)));
        CHECK_FALSE(pw.add(sphere(e.type, 5.2f, 0, 0, 1))); // Can't be used for both sides together
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.setSeedTrials(100)); // Random seeds that are very close to the edge of the region are not used
        REQUIRE(pw.add(sphere(e.type, 5.2f, 0, 0, 1)));
        REQUIRE(pw.verify());
        auto [kept, out] = apply(pw);
        REQUIRE(kept);
        REQUIRE(out.size() > 1);
        const float end = std::max(out.front()[0], out.back()[0]);
        CHECK(end >= e.min);
        CHECK(end <= e.max);
    }
}

// Rejected seeds should be counted as trials, otherwise this never ends
TEST_CASE("number of seed trials is limited when there is no valid seed")
{
    for (bool isOneSided : {true, false})
        for (int trials : {0, 5})
            for (auto type : {discard_seed, discard_if_enters, discard_if_ends_inside}) {
                INFO("one-sided: ", isOneSided, ", trials: ", trials, ", type: ", int(type));
                Pathway pw;
                REQUIRE(pw.add(sphere(seed, 0.5f, 0, 0, 0.4f)));
                REQUIRE(pw.oneSided(isOneSided));
                REQUIRE(pw.setSeedTrials(trials));
                REQUIRE(pw.add(sphere(type, 0.5f, 0, 0, 20))); // Covers the whole streamline
                REQUIRE(pw.verify());
                CHECK_FALSE(apply(pw).first);
            }
}

// Seeds between the two required regions fail in both directions
TEST_CASE("one-sided filtering tries another seed when the streamline fails the rules")
{
    auto countKept = [](int trials) {
        Pathway pw;
        REQUIRE(pw.add(sphere(seed, 5, 0, 0, 4.9f)));
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.setSeedTrials(trials));
        REQUIRE(pw.add(sphere(req_entry, 3, 0, 0, 0.6f)));
        REQUIRE(pw.add(sphere(req_entry, 7, 0, 0, 0.6f)));
        REQUIRE(pw.verify());
        int kept = 0;
        for (int n=0; n<1000; n++) kept += apply(pw).first;
        return kept;
    };
    const int one = countKept(1);
    CHECK(one > 200);
    CHECK(one < 900);
    CHECK(countKept(50) == 1000);
}

TEST_CASE("image and surface rules")
{
    TempDir dir;
    Image<int8_t> mask;
    makeImage(mask, 12, 5, 5);
    *mask.at(5,0,0) = 1;
    REQUIRE(mask.write(dir / "mask.nii.gz"));
    REQUIRE(surfMakeBox({4,6,-1,1,-1,1}).write(dir / "box.vtk"));
    REQUIRE(surfMakeBox({4,6, 3,5,-1,1}).write(dir / "away.vtk"));

    auto keeps = [&](std::vector<std::string> rule) {
        auto rules = parsePathwayInput(rule);
        REQUIRE(rules.size() == 1);
        Pathway pw;
        REQUIRE(pw.add(rules[0]));
        REQUIRE(pw.verify());
        return apply(pw).first;
    };

    CHECK(keeps({"require_entry",     dir / "mask.nii.gz"}));
    CHECK_FALSE(keeps({"discard_if_enters", dir / "mask.nii.gz"}));
    CHECK(keeps({"require_entry",     dir / "box.vtk"}));
    CHECK_FALSE(keeps({"require_entry",     dir / "away.vtk"}));
    CHECK_FALSE(keeps({"discard_if_enters", dir / "box.vtk"}));
    CHECK(keeps({"require_entry",     "5,0,0,1"}));
}

TEST_CASE("checking the region of a single rule")
{
    TempDir dir;
    Image<int8_t> mask;
    makeImage(mask, 12, 5, 5);
    *mask.at(5,2,2) = 1;
    REQUIRE(mask.write(dir / "mask.nii.gz"));
    REQUIRE(surfMakeBox({4.5f,5.5f,1.5f,2.5f,1.5f,2.5f}).write(dir / "box.vtk"));

    // The same region around (5,2,2) as a sphere, an image and a surface
    for (std::string region : {std::string("5,2,2,0.5"), dir / "mask.nii.gz", dir / "box.vtk"}) {
        INFO("region: ", region);
        auto rules = parsePathwayInput({"require_entry", region});
        REQUIRE(rules.size() == 1);
        rules[0].surfaceUseDim = surf_useDim_3D;
        Pathway pw;
        REQUIRE(pw.add(rules[0]));
        REQUIRE(pw.verify());

        Point3D in = {5,2,2}, out = {8,2,2};
        CHECK(pw.isPointInsideRule(in.data(), 0));
        CHECK_FALSE(pw.isPointInsideRule(out.data(), 0));

        const std::vector<std::pair<Streamline,bool>> streamlines = {
            {makeLine({1,2,2},    {9,2,2},    17), true},   // Goes through
            {makeLine({1,2,2},    {9,2,2},     2), true},   // Goes through with a single segment, no point is inside
            {makeLine({5,2,2},    {9,2,2},     9), true},   // Starts inside
            {makeLine({1,2,2},    {5,2,2},     9), true},   // Ends inside
            {makeLine({1,3.5f,2}, {9,3.5f,2}, 17), false},  // Passes by
            {makeLine({1,2,2},    {3,2,2},     5), false},  // Ends before
            {{{5,2,2}},                            true},
            {{{8,2,2}},                            false},
            {{},                                   false}
        };

        for (std::size_t n = 0; n < streamlines.size(); n++) {
            INFO("streamline: ", n);
            const auto& [s, enters] = streamlines[n];
            CHECK(pw.isStreamlineEntering(s, 0) == enters);
            if (s.size() > 1) {
                Streamline copy = s;
                CHECK(std::get<0>(pw.apply(copy)) == enters);  // Same as when the rule is applied
            }
        }
    }
}

TEST_CASE("segments that can't reach a surface are skipped without changing the result")
{
    // Thin closed plate, and an open sheet without any thickness
    Surface plate = surfMakeBox({-30,30,-30,30,-0.05f,0.05f});
    std::vector<std::vector<float>> vertices = {{-30,-30,0.2f},{30,-30,0.2f},{30,30,0.2f},{-30,30,0.2f}};
    std::vector<std::vector<int>>   faces    = {{0,1,2},{0,2,3}};
    Surface sheet(vertices, faces);

    std::mt19937 gen(1);
    std::uniform_real_distribution<float> unit(0,1);
    std::normal_distribution<float>       normal;

    for (Surface* surf : {&plate, &sheet}) {
        INFO("plate: ", surf == &plate);

        Pathway all, fast;
        for (Pathway* pw : {&all, &fast}) {
            PathwayRule rule;
            rule.src           = surf_src;
            rule.type          = req_entry;
            rule.surfaceSource = "surface";
            rule.surfaceUseDim = surf_useDim_3D;
            rule.surfSrc       = new Surface(*surf);
            REQUIRE(pw->add(rule));
        }
        all.prules[0].surfSrc->distImage.clear();   // Nothing is skipped without this
        REQUIRE_FALSE(fast.prules[0].surfSrc->distImage.empty());

        // Single segments that are 100 voxels long, with both ends far away from the surface
        CHECK(fast.isStreamlineEntering({{1.2f,2.3f,50},  {1.2f,2.3f,-50}}, 0));
        CHECK(fast.isStreamlineEntering({{-20,-15,50},    {18,22,-50}},     0));
        CHECK_FALSE(fast.isStreamlineEntering({{60,0,50}, {60,0,-50}},      0));    // Passes by
        CHECK_FALSE(fast.isStreamlineEntering({{0,0,50},  {0,0,3}},         0));    // Ends before

        int different = 0, entering = 0;
        for (int n = 0; n < 5000; n++) {
            Point3D center, dir;
            for (int m = 0; m < 3; m++) {
                center[m] = (m < 2) ? 80*unit(gen)-40 : normal(gen);
                dir[m]    = normal(gen);
            }
            normalize(dir);
            const float length   = 1 + 149*unit(gen);
            const float shift    = unit(gen);
            const int   segments = 1 << int(8*unit(gen));   // 1 to 128
            Streamline s;
            for (int k = 0; k <= segments; k++) {
                const float t = length*(float(k)/segments - shift);
                s.push_back({center[0]+t*dir[0], center[1]+t*dir[1], center[2]+t*dir[2]});
            }
            const bool expected = all.isStreamlineEntering(s, 0);
            entering  += expected;
            different += (fast.isStreamlineEntering(s, 0) != expected);
        }
        CHECK(different == 0);
        CHECK(entering  > 500);
        CHECK(entering  < 4500);
    }
}

TEST_CASE("wrong rules are refused")
{
    CHECK(parsePathwayInput({"unknown_rule", "1,2,3,4"}).empty());
    CHECK(parsePathwayInput({"require_entry", "1,2,3"}).empty());
    CHECK(parseSeedInput({"1,2,3"}).src == undef_src);
    CHECK(parseSeedInput({"1,2,3,4"}).src == sph_src);

    Pathway pw;
    CHECK_FALSE(pw.add(sphere(req_entry, 0, 0, 0, -1)));
    CHECK_FALSE(pw.setMinLength(-5));
    for (auto r : parsePathwayInput({"require_entry", "missing.nii.gz"})) CHECK_FALSE(pw.add(r)); // Files are read when the rule is added
    CHECK(pw.prules.empty());
}

TEST_CASE("batches")
{
    Pathway pw;
    REQUIRE(pw.add(sphere(req_entry, 5, 0, 0, 1)));
    REQUIRE(pw.verify());

    StreamlineBatch batch;
    for (int n = 0; n < 100; n++) batch.push_back(makeLine({0,float(n%2)*5,0}, {10,float(n%2)*5,0}, 21)); // Odd ones are away

    pw.startLogger(100);
    auto [kept, indices, discarded] = pw.apply(batch, true);
    CHECK(kept.size()      == 50);
    CHECK(discarded.size() == 50);
    int odd = 0;
    for (int i : indices) odd += i%2;
    CHECK(odd == 0);
    CHECK(pw.pathwayLog.numberOfStreamlinesProcessed.load()     == 100);
    CHECK(pw.pathwayLog.log_discard_REQUIRED_ROI_NOT_MET.load() == 50);
}

TEST_CASE("seeders")
{
    float p[3];

    SUBCASE("sphere") {
        SeedSphere seeder;
        REQUIRE(seeder.setSeed(1, 2, 3, 0.5f));
        seeder.reset();
        int wrong = 0;
        for (int n = 0; n < 500; n++) {
            if (seeder.getSeed(p,0) != SEED_OK) wrong++;
            const float center[3] = {1,2,3};
            if (dist(p, center) > 0.5001) wrong++;
        }
        CHECK(wrong == 0);
    }
    SUBCASE("list") {
        std::vector<Point3D> points = {{1,2,3},{4,5,6}};
        SeedList seeder;
        REQUIRE(seeder.setSeed(points));
        seeder.reset();
        CHECK(seeder.getSeed(p,0) == SEED_OK);
        CHECK(seeder.getSeed(p,0) == SEED_OK);
        checkPoint({p[0],p[1],p[2]}, 4, 5, 6);
        CHECK(seeder.getSeed(p,0) == SEED_REACHED_MAX_COUNT);

        std::vector<Point3D> dirs = {{1,0,0}};
        CHECK_FALSE(seeder.setSeed(points, dirs));
    }
    SUBCASE("image mask") {
        Image<int8_t> mask;
        makeImage(mask, 5, 5, 5, 1, 2.0f);
        *mask.at(1,2,3) = 1;
        SeedImage seeder;
        REQUIRE(seeder.setSeed(&mask));
        seeder.reset();
        int wrong = 0;
        for (int n = 0; n < 500; n++) {
            seeder.getSeed(p,0);
            int32_t ijk[3];
            mask.to_ijk(p, ijk);
            if ((ijk[0] != 1) || (ijk[1] != 2) || (ijk[2] != 3)) wrong++;
        }
        CHECK(wrong == 0);
    }
    SUBCASE("inside surface") {
        Surface box = makeBox();
        SeedInsideSurface seeder;
        REQUIRE(seeder.setSeed(&box, 0.25f));
        seeder.reset();
        int wrong = 0;
        for (int n = 0; n < 200; n++) {
            seeder.getSeed(p,0);
            if ((std::fabs(p[0]) > 1) || (std::fabs(p[1]) > 1) || (std::fabs(p[2]) > 1)) wrong++;
        }
        CHECK(wrong == 0);
    }
}

TEST_CASE("seeds on open surfaces")
{
    float   p[3];
    Surface plane = makePlane(4);
    SeedSurface seeder;
    REQUIRE(seeder.setSeed(&plane));
    seeder.reset();
    int wrong = 0;
    for (int n = 0; n < 500; n++) {
        seeder.getSeed(p,0);
        if ((std::fabs(p[2]) > 1e-3f) || (p[0] < -1e-3f) || (p[0] > 3.001f) || (p[1] < -1e-3f) || (p[1] > 3.001f)) wrong++;
    }
    CHECK(wrong == 0);
}

TEST_CASE("a surface is first used by a rule and then as the seed")
{
    TempDir dir;
    REQUIRE(makeBox().write(dir / "box.vtk"));
    Pathway pw;
    for (auto r : parsePathwayInput({"require_entry", dir / "box.vtk"})) REQUIRE(pw.add(r));
    REQUIRE(pw.add(parseSeedInput({dir / "box.vtk"})));
}

TEST_CASE("memory: an open surface is used by two rules and as the seed")
{
    TempDir dir;
    REQUIRE(makePlane(4).write(dir / "plane.vtk"));
    checkNoLeak([&]{
        Pathway pw;
        for (int n = 0; n < 2; n++)
            for (auto r : parsePathwayInput({"require_entry", dir / "plane.vtk"})) REQUIRE(pw.add(r));
        REQUIRE(pw.add(parseSeedInput({dir / "plane.vtk"})));
        REQUIRE(pw.remove(0));
    });
}

TEST_CASE("memory: pathway")
{
    TempDir dir;
    Image<int8_t> mask;
    makeImage(mask, 12, 5, 5);
    *mask.at(5,0,0) = 1;
    REQUIRE(mask.write(dir / "mask.nii.gz"));
    Image<float> pvf;
    pvf = mask;
    REQUIRE(pvf.write(dir / "pvf.nii.gz"));
    REQUIRE(surfMakeBox({4,6,-1,1,-1,1}).write(dir / "box.vtk"));

    auto runRule = [&](std::vector<std::string> rule) {
        Pathway pw;
        for (auto r : parsePathwayInput(rule)) pw.add(r);
        pw.verify();
        apply(pw);
    };

    SUBCASE("sphere")      { checkNoLeak([&]() { runRule({"require_entry", "5,0,0,1"}); }); }
    SUBCASE("mask")        { checkNoLeak([&]() { runRule({"require_entry", dir / "mask.nii.gz"}); }); }
    SUBCASE("pvf")         { checkNoLeak([&]() { runRule({"require_entry", dir / "pvf.nii.gz"}); }); }
    SUBCASE("surface")     { checkNoLeak([&]() { runRule({"require_entry", dir / "box.vtk"}); }); }
    SUBCASE("wrong rule")  { checkNoLeak([&]() { runRule({"require_entry", dir / "missing.vtk"}); }); }
    SUBCASE("removed rules") {
        checkNoLeak([&]() {
            Pathway pw;
            for (const std::string& src : {dir / "mask.nii.gz", dir / "pvf.nii.gz", dir / "box.vtk"})
                for (auto r : parsePathwayInput({"require_entry", src})) REQUIRE(pw.add(r));
            while (!pw.prules.empty()) REQUIRE(pw.remove(0));
        });
    }
    SUBCASE("seeds") {
        for (const std::string& src : {dir / "mask.nii.gz", dir / "pvf.nii.gz", dir / "box.vtk", std::string("5,0,0,1")}) {
            INFO("source: ", src);
            checkNoLeak([&]() { Pathway pw; pw.enableTracking(true); REQUIRE(pw.add(parseSeedInput({src}))); });
        }
    }
}

TEST_SUITE_END();
