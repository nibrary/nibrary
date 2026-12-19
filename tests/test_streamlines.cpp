#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("streamlines");

static Streamline makeArc(float radius, int N)
{
    Streamline out;
    for (int n = 0; n < N; n++) {
        const float a = PI*n/(N-1);
        out.push_back({radius*std::cos(a), radius*std::sin(a), 0});
    }
    return out;
}

TEST_CASE("getStreamlineLength")
{
    Streamline line   = makeLine({0,0,0}, {3,4,0}, 11);
    Streamline arc    = makeArc(10, 50);
    Streamline single = {{1,2,3}};
    Streamline empty;
    CHECK(getStreamlineLength(line)   == Approx(5));
    CHECK(getStreamlineLength(arc)    == Approx(PI*10).epsilon(1e-3));
    CHECK(getStreamlineLength(single) == 0);
    CHECK(getStreamlineLength(empty)  == 0);
    CHECK(getStreamlineLength_hermite(line, 10) == Approx(5));
    CHECK(getStreamlineLength_hermite(arc,  10) == Approx(PI*10).epsilon(1e-3));
}

TEST_CASE("distances between streamlines")
{
    Streamline a = makeLine({0,0,0}, {10,0,0}, 11);
    Streamline b = makeLine({0,3,0}, {10,3,0}, 11);
    Streamline c(b.rbegin(), b.rend());
    CHECK(getMDFDistance(a, b)       == Approx(3));
    CHECK(getMDFDistance(a, c)       == Approx(3)); // Direction doesn't matter
    CHECK(getHausdorffDistance(a, b) == Approx(3));
    CHECK(getHausdorffDistance(a, a) == Approx(0));
    CHECK(areStreamlinesIdentical(a, a));
    CHECK_FALSE(areStreamlinesIdentical(a, b));
    CHECK_FALSE(areStreamlinesIdentical(a, Streamline(a.begin(), a.end()-1)));
}

TEST_CASE("resampling")
{
    Streamline arc = makeArc(10, 50);

    SUBCASE("step count") {
        for (int N : {2, 3, 10, 200}) {
            INFO("N: ", N);
            Streamline out = resampleStreamline_withStepCount(arc, N);
            REQUIRE(out.size() == std::size_t(N));
            checkPoint(out.front(),  10, 0, 0);
            checkPoint(out.back(),  -10, 0, 0);
            if (N < 10) continue;
            // Points have equal distances, and they are on the arc
            const double chord = 2*10*std::sin(PI/(N-1)/2);
            int wrong = 0;
            for (int n = 1; n < N; n++) {
                if (std::fabs(dist(out[n],out[n-1]) - chord) > 0.05*chord) wrong++;
                if (std::fabs(norm(out[n]) - 10) > 0.01)                   wrong++;
            }
            CHECK(wrong == 0);
        }
    }
    SUBCASE("step size") {
        Streamline line = makeLine({0,0,0}, {10,0,0}, 4);
        Streamline out  = resampleStreamline_withStepSize(line, 1);
        checkPoint(out.front(),  0, 0, 0);
        checkPoint(out.back(),  10, 0, 0);
        int wrong = 0;
        for (std::size_t n = 2; n+1 < out.size(); n++) if (std::fabs(dist(out[n],out[n-1]) - 1) > 1e-3) wrong++;
        CHECK(wrong == 0);
        CHECK(getStreamlineLength(out) == Approx(10));
    }
    SUBCASE("wrong inputs") {
        CHECK(resampleStreamline_withStepCount(arc, 1).empty());
        CHECK(resampleStreamline_withStepSize(arc, 0).empty());
        CHECK(resampleStreamline_withStepSize(arc, -1).empty());
    }
    SUBCASE("batch") {
        StreamlineBatch batch = {arc, makeLine({0,0,0},{5,0,0},3)};
        StreamlineBatch out   = resampleTractogram_withStepCount(batch, 20);
        REQUIRE(out.size() == 2);
        checkSameStreamlines({out[1]}, {resampleStreamline_withStepCount(batch[1], 20)});
    }
}

TEST_CASE("resampling streamlines that have a single point or no points")
{
    for (const Streamline& s : {Streamline(), Streamline{{1,2,3}}}) {
        INFO("number of points: ", s.size());
        CHECK(resampleStreamline_withStepCount(s, 5).size() == s.size());
        CHECK(resampleStreamline_withStepSize(s, 1).size()  == s.size());
    }
}

TEST_CASE("resampling a streamline without length")
{
    Streamline s = {{1,2,3},{1,2,3},{1,2,3}};
    checkSameStreamlines({resampleStreamline_withStepCount(s, 5)}, {Streamline(5, Point3D{1,2,3})});
    for (auto& p : resampleStreamline_withStepSize(s, 1)) CHECK(p == Point3D{1,2,3});
}

TEST_CASE("tractogramTransform")
{
    float M[4][4] = {{0,-1,0,1}, {1,0,0,2}, {0,0,2,3}, {0,0,0,1}};
    auto out = tractogramTransform({{{1,0,0},{0,1,1}}}, M);
    REQUIRE(out.size() == 1);
    checkPoint(out[0][0], 1, 3, 3);
    checkPoint(out[0][1], 0, 2, 5);
    CHECK(tractogramTransform({}, M).empty());
}

TEST_CASE("tractogramDiff")
{
    const Tractogram t = makeTractogram();
    CHECK(tractogramDiff(t, {t[1]}) == std::vector<bool>{true,false,true});
}

TEST_CASE("getTractogramBBox")
{
    TempDir dir;
    SUBCASE("positive and negative") {
        REQUIRE(writeTractogram(dir / "t.tck", makeTractogram()));
        TractogramReader reader(dir / "t.tck");
        CHECK(getTractogramBBox(&reader) == std::vector<float>{-1.5f,9,-5,4,-3,6.5f});
    }
    SUBCASE("only positive") {
        REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({5,6,7}, {2,3,4}, 4)}));
        TractogramReader reader(dir / "t.tck");
        CHECK(getTractogramBBox(&reader) == std::vector<float>{2,5,3,6,4,7});
    }
}

TEST_CASE("getTractogramBBox when all coordinates are negative")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({-5,-6,-7}, {-2,-3,-4}, 4)}));
    TractogramReader reader(dir / "t.tck");
    CHECK(getTractogramBBox(&reader) == std::vector<float>{-5,-2,-6,-3,-7,-4});
}

TEST_CASE("getTractogramStats")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({0,0,0},{9,0,0},10), makeLine({0,0,0},{0,4,0},5)}));
    TractogramReader reader(dir / "t.tck");
    auto [corrupted, lengths, points, meanStep, stdStep] = getTractogramStats(&reader);
    CHECK_FALSE(corrupted);
    CHECK(lengths == std::vector<float>{9,4});
    CHECK(points   == 15);
    CHECK(meanStep == Approx(1));
    CHECK(std::fabs(stdStep) < 1e-3f);
}

TEST_CASE("parallel streamlines have the requested distance")
{
    const Streamline line = makeLine({0,0,0}, {20,0,0}, 41);
    auto out = getParallelStreamlines(line, 2, 2, 5, 0);
    REQUIRE(out.size() == 11);
    checkSameStreamlines({out[0]}, {line});

    int inner = 0, outer = 0;
    for (std::size_t s = 1; s < out.size(); s++) {
        REQUIRE(out[s].size() == line.size());
        const float r = std::sqrt(out[s][20][1]*out[s][20][1] + out[s][20][2]*out[s][20][2]);
        if (std::fabs(r-1) < 1e-3f) inner++;
        if (std::fabs(r-2) < 1e-3f) outer++;
    }
    CHECK(inner == 5);
    CHECK(outer == 5);
}

TEST_CASE("segmentSphereIntersectionLength")
{
    Segment seg;
    seg.p[0]   = -5; seg.p[1]   = 0; seg.p[2]   = 0;
    seg.dir[0] =  1; seg.dir[1] = 0; seg.dir[2] = 0;
    seg.length = 10;
    float center[4] = {0,0,0,2};
    float side[4]   = {0,1,0,2};
    float away[4]   = {0,5,0,2};
    CHECK(segmentSphereIntersectionLength(seg, center) == Approx(4));
    CHECK(segmentSphereIntersectionLength(seg, side)   == Approx(2*std::sqrt(3.0)));
    CHECK(segmentSphereIntersectionLength(seg, away)   == Approx(0));
    seg.length = 5; // Ends at the center
    CHECK(segmentSphereIntersectionLength(seg, center) == Approx(2));
}

TEST_CASE("purify removes the streamlines with the lowest values")
{
    auto idx = purify({5,1,4,2,3,9,8,7,6,0}, 20);
    std::sort(idx.begin(), idx.end());
    CHECK(idx == std::vector<size_t>{0,2,3,4,5,6,7,8});
    CHECK(purify({}, 20).empty());
}

TEST_CASE("colorTractogram uses the direction")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({0,0,0},{0,-5,0},6)}));
    TractogramReader reader(dir / "t.tck");
    TractogramField color = colorTractogram(&reader);
    float* c = reinterpret_cast<float***>(color.data)[0][3];
    CHECK(c[0] == Approx(0));
    CHECK(c[1] > 0.9f);
    CHECK(c[2] == Approx(0));
    clearField(color, reader);
}

TEST_CASE("memory: streamline operations")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeTractogram()));
    SUBCASE("color") { checkNoLeak([&]() { TractogramReader r(dir / "t.tck"); auto c = colorTractogram(&r); clearField(c, r); }); }
    SUBCASE("fico")  { checkNoLeak([&]() { TractogramReader r(dir / "t.tck", true); getFico(&r, 10, 4, std::make_tuple(1.0f,3)); }); }
    SUBCASE("parallel streamlines") { checkNoLeak([&]() { TractogramReader r(dir / "t.tck"); Tractogram out; getParallelStreamlines(out, &r, 1, 2, 5); }); }
}

TEST_SUITE_END();
