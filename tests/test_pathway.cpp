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

TEST_CASE("repeated points don't change the results")
{
    TempDir dir;
    Surface box = surfMakeBox({3,6,-2,2,-2,2}), awayBox = surfMakeBox({3,6,50,54,-2,2});
    REQUIRE(box.write(dir / "on.vtk"));
    REQUIRE(awayBox.write(dir / "away.vtk"));

    Image<int> img;
    img.createFromBoundingBox(3, std::vector<float>{-5,15,-5,60,-5,5}, 1.0f, true);
    for (int64_t n = 0; n < img.numel; n++) {
        int64_t ijk[3]; float xyz[3];
        img.ind2sub(n, ijk[0], ijk[1], ijk[2]);
        img.to_xyz(ijk, xyz);
        const bool inX = (xyz[0] > 3) && (xyz[0] < 6) && (std::fabs(xyz[2]) < 2);
        img.data[n] = (inX && (std::fabs(xyz[1]) < 2)) ? 1 : (inX && (xyz[1] > 50) && (xyz[1] < 54)) ? 2 : 0;
    }
    REQUIRE(img.write(dir / "img.nii.gz"));

    const std::vector<std::vector<std::string>> regions = {
        {"5,0,0,1.3"}, {"500,500,500,1"}, {dir / "on.vtk"}, {dir / "away.vtk"}, {dir / "on.vtk", "2D"}, {dir / "img.nii.gz", "label", "1"}, {dir / "img.nii.gz", "label", "2"},
        {"0,0,0,1"}, {"10,0,0,1"}};

    for (const auto& region : regions)
        for (std::string type : {"require_entry", "require_exit", "require_end_inside_A", "discard_if_enters", "discard_if_exits", "discard_if_ends_inside"}) {
            std::vector<std::string> input = {type};
            input.insert(input.end(), region.begin(), region.end());
            Pathway pw;
            const auto rules = parsePathwayInput(input);
            REQUIRE(rules.size() == 1);
            REQUIRE(pw.add(rules[0]));
            REQUIRE(pw.verify());
            const bool expected = apply(pw).first;

            for (int n = 0; n < 21; n++) {
                INFO(type, " ", region[0], ", repeated point: ", n);
                Streamline s = line();
                s.insert(s.begin() + n, s[n]);
                CHECK(std::get<0>(pw.apply(s)) == expected);
            }
        }
}

TEST_CASE("repeated points don't change where streamlines stop")
{
    for (std::string type : {"stop_at_entry", "stop_at_exit", "stop_before_entry", "stop_before_exit", "stop_after_entry", "stop_after_exit"})
        for (std::string region : {"8,0,0,1.3", "2,0,0,1.3"}) {
            Pathway pw;
            PathwayRule seedRule = parseSeedInput({"5,0,0,0.6"});
            pw.enableTracking(false);
            REQUIRE(pw.add(seedRule));
            REQUIRE(pw.setSeedTrials(100)); // Random seeds that are very close to the edge of the region are not used
            for (auto r : parsePathwayInput({type + "_A", region, type + "_B", (region[0] == '8') ? "2,0,0,1.3" : "8,0,0,1.3"})) REQUIRE(pw.add(r));
            REQUIRE(pw.verify());
            const auto [kept, out] = apply(pw);
            REQUIRE(kept);

            for (int n = 0; n < 21; n++) {
                INFO(type, " ", region, ", repeated point: ", n);
                Streamline s = line();
                s.insert(s.begin() + n, s[n]);
                auto [keptAgain, outAgain] = pw.apply(s);
                REQUIRE(keptAgain);
                checkPoint(outAgain.front(), out.front()[0], 0, 0);
                checkPoint(outAgain.back(),  out.back()[0],  0, 0);
            }
        }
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

TEST_CASE("ends that are slightly outside of a region are not inside")
{
    // Regions end at x = 0, where coordinates are precise. The border of a surface is on its inner side and SURFTHICKNESS thick.
    TempDir dir;
    Surface box = surfMakeBox({-4,0,-2,2,-2,2});
    REQUIRE(box.write(dir / "box.vtk"));

    struct Expected { std::vector<std::string> region; float x; bool isInside; };
    for (const auto& e : {Expected{{"-3,0,0,3"},            -0.00005f,  true}, Expected{{"-3,0,0,3"},            0.00005f,  false},
                          Expected{{dir / "box.vtk"},       -0.00005f,  true}, Expected{{dir / "box.vtk"},       0.00005f,  false},
                          Expected{{dir / "box.vtk"},       -0.0000005f,true}, Expected{{dir / "box.vtk"},       0.0000005f,false},
                          Expected{{dir / "box.vtk", "2D"}, -0.0000005f,true}, Expected{{dir / "box.vtk", "2D"}, 0.0000005f,false},
                          Expected{{dir / "box.vtk", "2D"}, -0.0015f,   true}, Expected{{dir / "box.vtk", "2D"}, -0.0025f,   false}})
        for (std::string type : {"require_end_inside_A", "discard_if_ends_inside"})
            for (bool isSeeded : {false, true}) {
                INFO(type, " ", e.region[0], ", x: ", e.x, ", 2D: ", e.region.back() == "2D", ", seeded: ", isSeeded);
                Pathway pw;
                pw.enableTracking(false);
                if (isSeeded) {
                    REQUIRE(pw.add(parseSeedInput({"-7,0,0,0.6"})));
                    REQUIRE(pw.setSeedTrials(100));
                }
                std::vector<std::string> input = {type};
                input.insert(input.end(), e.region.begin(), e.region.end());
                for (auto r : parsePathwayInput(input)) REQUIRE(pw.add(r));
                REQUIRE(pw.verify());
                Streamline s = makeLine({-10,0.1f,0.2f}, {e.x,0.1f,0.2f}, 21);
                if (e.region[0] == "-3,0,0,3") s = makeLine({-10,0,0}, {e.x,0,0}, 21);
                const bool expected = e.isInside == (type == "require_end_inside_A");
                CHECK(std::get<0>(pw.apply(s)) == expected);
                std::reverse(s.begin(), s.end());
                CHECK(std::get<0>(pw.apply(s)) == expected);
            }
}

// The line goes from x = 0 to 10, and the seed is in the middle. Regions are at one of its ends, or away from it.
// Regions of the rules about exits are close to the ends, so that the line passes through them.
struct SidedRule { Pathway_Type type; Tracking_Side side; float x; };

static bool isKept(const std::vector<SidedRule>& rules, bool isReversed)
{
    Pathway pw;
    pw.enableTracking(false);
    REQUIRE(pw.add(parseSeedInput({"5,0,0,0.6"})));
    for (const auto& r : rules) {
        const bool isExit = (r.type == req_exit) || (r.type == discard_if_exits);
        PathwayRule rule  = sphere(r.type, !isExit ? r.x : (r.x == 0) ? 2 : (r.x == 10) ? 8 : r.x, 0, 0, 0.7f);
        rule.side         = r.side;
        REQUIRE(pw.add(rule));
    }
    REQUIRE(pw.setSeedTrials(20));
    REQUIRE(pw.verify());
    Streamline s = line();
    if (isReversed) std::reverse(s.begin(), s.end());
    return std::get<0>(pw.apply(s));
}

TEST_CASE("sides don't depend on the order of the rules or on the direction of the streamline")
{
    auto isDiscard = [](const SidedRule& r) {return (r.type == discard_if_ends_inside) || (r.type == discard_if_enters) || (r.type == discard_if_exits);};
    auto isStop    = [](const SidedRule& r) {return r.type == stop_after_entry;};

    std::vector<SidedRule> all;
    for (auto type : {req_end_inside, req_entry, req_exit, discard_if_ends_inside, discard_if_enters, discard_if_exits, stop_after_entry})
        for (auto side : {side_A, side_B})
            for (float x : {0.0f, 10.0f, 500.0f})
                all.push_back({type, side, x});

    // A streamline is kept if the rules are met when one of its ends is on side A and the other one is on side B.
    // Stop rules are always met, because they only shorten the streamline.
    auto isExpected = [&](const std::vector<SidedRule>& rules) {
        if (std::all_of(rules.begin(), rules.end(), isDiscard))         // Nothing tells which end is on which side, so the rules are used for both ends
            return std::all_of(rules.begin(), rules.end(), [](const SidedRule& r) {return r.x == 500;});
        for (float xA : {0.0f, 10.0f})
            if (std::all_of(rules.begin(), rules.end(), [&](const SidedRule& r) {
                    const bool isReached = r.x == ((r.side == side_A) ? xA : 10 - xA);
                    return isStop(r) || (isReached != isDiscard(r));}))
                return true;
        return false;
    };

    auto check = [&](const std::vector<SidedRule>& rules) {
        std::string info;
        for (const auto& r : rules) info += " type " + std::to_string(r.type) + ", side " + std::to_string(r.side) + ", x " + std::to_string(int(r.x)) + ";";
        INFO(info);
        for (bool isReversed : {false, true}) CHECK(isKept(rules, isReversed) == isExpected(rules));
    };

    for (const auto& a : all) {
        check({a});
        for (const auto& b : all) {
            // An end that reaches a stop rule gets the side of that rule. If the other rule needs it to be on the other side,
            // i.e., same side for a discard rule and other side for a require rule, then the result depends on which rule is met first.
            if ((a.x == b.x) && (isStop(a) != isStop(b)) && ((a.side == b.side) == (isDiscard(a) || isDiscard(b)))) continue;
            check({a, b});
        }
    }

    // Both ends are in the same region, so one of them always breaks the discard rule
    for (auto type : {discard_if_ends_inside, discard_if_enters})
        for (auto need : {req_end_inside, req_entry})
            for (bool isDiscardFirst : {false, true}) {
                Pathway pw;
                pw.enableTracking(false);
                REQUIRE(pw.add(parseSeedInput({"5,0,0,0.6"})));
                std::vector<PathwayRule> rules = {sphere(need, 0, 0, 0, 1), sphere(type, 0, 0, 0, 1)};
                rules[0].side = side_A;
                rules[1].side = side_B;
                if (isDiscardFirst) std::swap(rules[0], rules[1]);
                for (const auto& r : rules) REQUIRE(pw.add(r));
                REQUIRE(pw.setSeedTrials(20));
                REQUIRE(pw.verify());
                Streamline s = makeLine({0,0,0}, {5,0,0}, 11), back = makeLine({5,0.5f,0}, {0,0.5f,0}, 11);
                s.insert(s.end(), back.begin(), back.end());
                CHECK_FALSE(std::get<0>(pw.apply(s)));
            }
}

TEST_CASE("discard rules without a side are used for both ends when requirements are in order")
{
    for (float xDiscard : {8.0f, 500.0f}) {
        Pathway pw;
        pw.enableTracking(false);
        REQUIRE(pw.add(sphere(discard_if_enters, xDiscard, 0, 0, 0.7f)));
        REQUIRE(pw.add(parseSeedInput({"5,0,0,0.6"})));
        REQUIRE(pw.add(sphere(req_entry, 10, 0, 0, 0.7f)));
        REQUIRE(pw.inOrder(true));
        REQUIRE(pw.setSeedTrials(20));
        REQUIRE(pw.verify());
        INFO("x: ", xDiscard);
        CHECK(apply(pw).first == (xDiscard == 500));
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
        auto seedRule   = sphere(seed, 0.5f, 0, 0, 0.4f);
        auto nearSphere = sphere(req_entry, 3, 0, 0, 1);
        auto farSphere  = sphere(req_entry, 7, 0, 0, 1);
        REQUIRE(pw.add(seedRule));
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.setSeedTrials(100)); // Random seeds that are very close to the edge of the region are not used
        REQUIRE(pw.add(isOrdered ? nearSphere : farSphere));
        REQUIRE(pw.add(isOrdered ? farSphere  : nearSphere));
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

TEST_CASE("length limits are correct when a stop rule cuts the streamline")
{
    // Enters the sphere at x = 7.2, which is between two points. So the length is 7.2 mm.
    auto applyLimits = [](float minLength, float maxLength, bool stopAtMax)->std::pair<bool,float> {
        PathwayRule stop = sphere(stop_at_entry, 8.2f, 0, 0, 1);
        stop.side = stop.orig_side = side_A;
        Pathway pw;
        REQUIRE(pw.add(sphere(seed, 3, 0, 0, 1)));
        REQUIRE(pw.add(stop));
        REQUIRE(pw.setMinLength(minLength));
        REQUIRE(pw.setMaxLength(maxLength));
        REQUIRE(pw.stopAtMax(stopAtMax));
        auto [kept, out] = apply(pw);
        return {kept, kept ? getStreamlineLength(out) : 0};
    };

    CHECK(applyLimits(0,    100,  false).second == Approx(7.2).epsilon(0.001));
    CHECK(applyLimits(7.1f, 100,  false).first);
    CHECK_FALSE(applyLimits(7.3f, 100, false).first);
    CHECK(applyLimits(0,    7.3f, false).first);
    CHECK_FALSE(applyLimits(0, 7.1f, false).first);
    CHECK(applyLimits(0,    7.3f, true).second == Approx(7.2).epsilon(0.001));
    CHECK(applyLimits(0,    7.1f, true).second == Approx(7.1).epsilon(0.001));
}

TEST_CASE("streamlines that already end at the stop are kept as they are")
{
    TempDir dir;
    REQUIRE(surfMakeBox({4.2f, 6.2f, -1, 1, -1, 1}).write(dir / "box.vtk"));

    struct Expected { Pathway_Type type; float edge; };
    for (auto e : {Expected{stop_after_entry, 4.2f}, Expected{stop_after_exit, 6.2f}})
        for (bool isSurface : {false, true})
            for (float depth : {0.0002f, 0.0005f, 0.001f, 0.002f}) {
                INFO("type: ", int(e.type), ", surface: ", isSurface, ", depth: ", depth);
                PathwayRule rule = sphere(e.type, 5.2f, 0, 0, 1);
                if (isSurface) {
                    rule               = PathwayRule();
                    rule.type          = e.type;
                    rule.src           = surf_src;
                    rule.surfaceSource = dir / "box.vtk";
                }
                Pathway pw;
                REQUIRE(pw.add(sphere(seed, 0.5f, 0, 0, 0.4f)));
                REQUIRE(pw.oneSided(true));
                REQUIRE(pw.setSeedTrials(100));
                REQUIRE(pw.add(rule));
                Streamline s = makeLine({0,0,0}, {e.edge + depth,0,0}, 21);
                auto [kept, out] = pw.apply(s);
                REQUIRE(kept);
                const float end = std::max(out.front()[0], out.back()[0]);
                CHECK(end >  e.edge);
                CHECK(end <= e.edge + depth + 1e-6f);
            }
}

TEST_CASE("parts of a surface that are inside out are skipped")
{
    auto flipped = [](Surface s) {s.flipNormalsOfFaces(); return s;};
    const Surface wrong = flipped(surfMakeBox({3.2f,4.2f,-1,1,-1,1}));
    const Surface right = surfMakeBox({6.2f,9.2f,-2,2,-2,2});

    auto applyRule = [](const Surface& surf, Pathway_Type type, bool isFast, Streamline s)->std::pair<bool,Streamline> {
        PathwayRule rule;
        rule.src           = surf_src;
        rule.type          = type;
        rule.surfaceSource = "surface";
        rule.surfaceUseDim = surf_useDim_3D;
        rule.surfSrc       = new Surface(surf);
        Pathway pw;
        REQUIRE(pw.useFastInsideTest(isFast));
        REQUIRE(pw.add(sphere(seed, 0.5f, 0, 0, 0.4f)));
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.setSeedTrials(100));
        REQUIRE(pw.add(rule));
        auto [kept, out] = pw.apply(s);
        return {kept, out};
    };
    auto endOf = [](const std::pair<bool,Streamline>& result)->float {
        return result.first ? std::max(result.second.front()[0], result.second.back()[0]) : NAN;
    };

    for (bool isFast : {false, true})
        for (int count : {21, 5, 2}) {      // With fewer points, one segment crosses both boxes
            INFO("fast: ", isFast, ", points: ", count);
            const Streamline s = makeLine({0,0.1f,0.2f}, {10,0.1f,0.2f}, count);
            const Surface  both = surfMerge(wrong, right);

            auto stopped = applyRule(both, stop_after_entry, isFast, s);
            CHECK(endOf(stopped) == Approx(6.201).epsilon(1e-5));
            CHECK(endOf(applyRule(both, stop_after_entry, !isFast, stopped.second)) == Approx(6.201).epsilon(1e-5)); // Output can be filtered again
            if (count > 2) CHECK(endOf(applyRule(both, stop_after_exit, isFast, s)) == Approx(9.201).epsilon(1e-5)); // Only the entry is found when a segment has both

            // Surfaces that are completely inside out are used as before, since this is what flipNormals is for
            if (count == 21) CHECK(endOf(applyRule(wrong, stop_after_entry, isFast, s)) == Approx(4.201).epsilon(1e-5));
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

TEST_CASE("rules give the same results with the fast inside test")
{
    Surface surf = surfMerge(makeSphere(6, 48), surfMakeBox({-2,12,-3,3,-3,3}));

    std::mt19937 gen(1);
    std::normal_distribution<float> normal(0, 1);
    StreamlineBatch input;
    for (int n = 0; n < 1000; n++) {
        Point3D p, dir;
        for (int m = 0; m < 3; m++) {
            p[m]   = 7*normal(gen);
            dir[m] = normal(gen);
        }
        Streamline s = {p};
        for (int k = 0; k < 40; k++) {
            for (int m = 0; m < 3; m++) dir[m] += 0.2f*normal(gen);
            normalize(dir);
            for (int m = 0; m < 3; m++) p[m] += 0.5f*dir[m];
            s.push_back(p);
        }
        input.push_back(s);
    }

    for (Pathway_Type type : {req_entry, req_exit, req_end_inside, discard_if_enters, discard_if_exits, discard_if_ends_inside}) {
        INFO("type: ", int(type));
        std::vector<int> kept[2];
        for (bool isFast : {false, true}) {
            Pathway pw;
            PathwayRule rule;
            rule.src           = surf_src;
            rule.type          = type;
            if (type == req_end_inside) rule.side = side_A;     // Needed when there is no seed
            rule.surfaceSource = "surface";
            rule.surfaceUseDim = surf_useDim_3D;
            rule.surfSrc       = new Surface(surf);
            REQUIRE(pw.add(rule));
            CHECK_FALSE(pw.fastInsideTest);
            REQUIRE(pw.useFastInsideTest(isFast));
            StreamlineBatch batch = input;
            kept[isFast] = std::get<1>(pw.apply(batch));
            std::sort(kept[isFast].begin(), kept[isFast].end());    // Threads finish in any order
        }
        CHECK(kept[0] == kept[1]);
        CHECK(kept[0].size() > 50);
        CHECK(kept[0].size() < 950);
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

    // Seeds are 0.001 mm deep on the inner side, also far from the origin, and for faces that are parallel to the axes
    for (float x : {0.0f, 90.0f}) {
        Surface box = surfMakeBox({x-2,x+2,-2,2,-2,2});
        box.make2D();
        SeedSurface boxSeeder;
        REQUIRE(boxSeeder.setSeed(&box));
        boxSeeder.reset();
        int notInMiddle = 0, notInside = 0;
        for (int n = 0; n < 1000; n++) {
            boxSeeder.getSeed(p,0);
            const float depth = 2 - std::max({std::fabs(p[0]-x), std::fabs(p[1]), std::fabs(p[2])});
            notInMiddle += (std::fabs(depth - 0.001f) > 0.00001f);
            notInside   += !box.isPointInside(p);
        }
        CHECK(notInMiddle < 15);    // Few seeds are next to the edges of the box, where another face is closer
        CHECK(notInside == 0);
    }
}

// The mesh is at x = 0 and its inner side is x < 0, so the sheet is between -SURFTHICKNESS and 0
static void writeSheet(const std::string& name)
{
    std::vector<std::vector<float>> vertices = {{0,-20,-20},{0,20,-20},{0,20,20},{0,-20,20}};
    std::vector<std::vector<int>>   faces    = {{0,1,2},{0,2,3}};
    Surface sheet(vertices, faces);
    sheet.calcNormalsOfFaces();
    REQUIRE(sheet.normalsOfFaces[0][0] > 0.9f);
    REQUIRE(sheet.write(name));
}

TEST_CASE("open surfaces are sheets: all crossings are found")
{
    TempDir dir;
    writeSheet(dir / "sheet.vtk");
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> pos(-4,4), shift(0,1);

    for (std::string grid : {"0.1", "0.5", "1", "3"}) for (float step : {0.03f, 0.25f, 1.0f, 5.0f}) {
        INFO("grid: ", grid, ", step: ", step);
        int notEntered = 0, notExited = 0, notDiscarded = 0;
        Pathway entry, exit, discard;
        for (auto r : parsePathwayInput({"require_entry",    dir / "sheet.vtk", grid})) REQUIRE(entry.add(r));
        for (auto r : parsePathwayInput({"require_exit",     dir / "sheet.vtk", grid})) REQUIRE(exit.add(r));
        for (auto r : parsePathwayInput({"discard_if_exits", dir / "sheet.vtk", grid})) REQUIRE(discard.add(r));
        for (Pathway* pw : {&entry, &exit, &discard}) REQUIRE(pw->verify());
        for (int n = 0; n < 100; n++) {
            // Crossing can be in any segment, also in the last one
            const int   count = 2 + n%5;
            const float x     = -step*(count-1) + step*(0.1f + 0.8f*shift(gen)), dy = 0.1f*step*pos(gen);
            Streamline  s;
            const float y = pos(gen), z = pos(gen);
            for (int i = 0; i < count; i++) s.push_back({x + i*step, y + i*dy, z});
            for (int isReversed : {0,1}) {
                (void)isReversed;
                notEntered   += !std::get<0>(entry.apply(s));
                notExited    += !std::get<0>(exit.apply(s));
                notDiscarded +=  std::get<0>(discard.apply(s));
                std::reverse(s.begin(), s.end());
            }
        }
        CHECK(notEntered   == 0);
        CHECK(notExited    == 0);
        CHECK(notDiscarded == 0);
    }
}

TEST_CASE("open surfaces are sheets: where streamlines stop")
{
    TempDir dir;
    writeSheet(dir / "sheet.vtk");
    const float T = SURFTHICKNESS;

    // Ends when the surface is reached from the outer side, i.e. walking towards -x, and from the inner side
    struct Expected { std::string type; float fromOuter; float fromInner; };
    for (const auto& e : {Expected{"stop_before_entry",  0.001f,    -T-0.001f}, Expected{"stop_at_entry",  0, -T}, Expected{"stop_after_entry", -0.001f,   -T+0.001f},
                          Expected{"stop_before_exit",  -T+0.001f,  -0.001f},   Expected{"stop_at_exit",  -T,  0}, Expected{"stop_after_exit",  -T-0.001f, 0.001f}})
        for (bool isFromOuter : {true, false})
            for (float step : {0.1f, 0.33f, 1.0f, 2.7f}) {
                INFO(e.type, ", from the outer side: ", isFromOuter, ", step: ", step);
                const float side = isFromOuter ? 1 : -1;
                Streamline s;
                for (float x = 3.03f; x > -3; x -= step) s.push_back({side*x,0.1f,0.2f});

                auto getEnd = [&](const Streamline& inp, std::vector<std::vector<std::string>> rules)->std::pair<bool,Streamline> {
                    Pathway pw;
                    pw.enableTracking(false);
                    REQUIRE(pw.add(parseSeedInput({std::to_string(side*3.0f) + ",0.1,0.2,0.2"})));
                    REQUIRE(pw.setSeedTrials(100));
                    for (const auto& rule : rules) for (auto r : parsePathwayInput(rule)) REQUIRE(pw.add(r));
                    REQUIRE(pw.verify());
                    Streamline copy = inp;
                    auto [kept, out] = pw.apply(copy);
                    if (kept && (std::fabs(out.front()[0]) < std::fabs(out.back()[0]))) std::reverse(out.begin(), out.end());
                    return std::make_pair(kept, out);
                };

                const std::vector<std::string> stop = {e.type + "_A", dir / "sheet.vtk"};
                const auto [kept, out] = getEnd(s, {stop});
                REQUIRE(kept);
                CHECK(std::fabs(out.back()[0] - (isFromOuter ? e.fromOuter : e.fromInner)) < 0.00001f);

                if (e.type.find("_at_") != std::string::npos) continue;     // Ends are on the edge

                const bool isInside = (e.type == "stop_after_entry") || (e.type == "stop_before_exit");
                CHECK(getEnd(s, {stop, {"require_end_inside_A",     dir / "sheet.vtk"}}).first == isInside);
                CHECK(getEnd(s, {stop, {"discard_if_ends_inside_A", dir / "sheet.vtk"}}).first != isInside);
            }
}

TEST_CASE("seeds in filtering are in the sheet of open surfaces")
{
    TempDir dir;
    writeSheet(dir / "sheet.vtk");
    for (float x : {-3.0f, 3.0f}) for (int count : {2, 7, 60}) {
        INFO("x: ", x, ", points: ", count);
        Pathway pw;
        pw.enableTracking(false);
        REQUIRE(pw.add(parseSeedInput({dir / "sheet.vtk"})));
        REQUIRE(pw.oneSided(true));
        REQUIRE(pw.verify());
        Streamline s = makeLine({x,0.1f,0.2f}, {-x*1.1f,0.1f,0.2f}, count);
        auto [kept, out] = pw.apply(s);
        REQUIRE(kept);
        // One-sided streamlines begin from the seed
        const float seedPos = std::max(-std::fabs(out.front()[0]), -std::fabs(out.back()[0]));
        CHECK(std::fabs(seedPos + 0.001f) < 0.00001f);
    }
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
