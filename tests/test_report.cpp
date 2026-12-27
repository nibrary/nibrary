#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("report");

// A plane at x, in the y-z plane between -size/2 and size/2, made of n x n squares
static void addPlane(std::vector<std::vector<float>>& v, std::vector<std::vector<int>>& f, float x, float size, int n)
{
    const int first = int(v.size());
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) v.push_back({x, size*(float(i)/n - 0.5f), size*(float(j)/n - 0.5f)});
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const int a = first + i*(n+1) + j, b = a + 1, c = a + n + 1, d = c + 1;
            f.push_back({a,c,d});
            f.push_back({a,d,b});
        }
}

static Surface makePlanes(int n)
{
    std::vector<std::vector<float>> v;
    std::vector<std::vector<int>>   f;
    addPlane(v, f, -10, 8, n);
    addPlane(v, f,  10, 8, n);
    return Surface(v, f);
}

// Lengths are 6, 6, 40 and 8 mm. The first two cross the left plane, the third crosses both, and the last one crosses the right plane with 30 degrees.
static Tractogram makeLines()
{
    const float y = 4*std::cos(PI/6), x = 4*std::sin(PI/6);
    return {makeLine({-13,1.13f,1.31f}, {-7,1.13f,1.31f}, 7), makeLine({-13,-1.13f,1.31f}, {-7,-1.13f,1.31f}, 7), makeLine({-20,1.13f,-2.29f}, {20,1.13f,-2.29f}, 41),
            makeLine({10-x,0.13f-y,0.31f}, {10+x,0.13f+y,0.31f}, 9)};
}

TEST_CASE("base64")
{
    CHECK(toBase64("", 0)     == "");
    CHECK(toBase64("a", 1)    == "YQ==");
    CHECK(toBase64("ab", 2)   == "YWI=");
    CHECK(toBase64("abc", 3)  == "YWJj");
    CHECK(toBase64("\xff\xfe\xfd\xfc", 4) == "//79/A==");
    CHECK(compress2Base64("aaaaaaaaaaaaaaaaaaaa", 20) != "");
    CHECK(compress2Base64(nullptr, 0) != "");
}

TEST_CASE("features of faces")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeLines()));
    TractogramReader reader(dir / "t.tck");
    Surface surf = makePlanes(1);           // Four faces with 32 mm2

    std::vector<std::vector<streamline2faceMap>> mapping;
    tractogram2surfaceMapper(&reader, &surf, mapping, true);

    const auto count = getFaceFeature(&surf, mapping, "streamlineCount");
    const auto dens  = getFaceFeature(&surf, mapping, "streamlineDensity");
    const auto angle = getFaceFeature(&surf, mapping, "contactAngle");
    const auto dirs  = getFaceFeature(&surf, mapping, "contactDirection");
    REQUIRE(count.size() == 1);
    REQUIRE(count[0].size() == 4);
    REQUIRE(dirs.size() == 3);

    float sum[2] = {0,0}, largest = 0;
    for (int n = 0; n < 4; n++) {
        sum[n/2] += count[0][n];
        CHECK(dens[0][n] == Approx(count[0][n]/32));
        if (count[0][n] == 0) CHECK(angle[0][n] == 0);
        largest = std::max(largest, std::sqrt(dirs[0][n]*dirs[0][n] + dirs[1][n]*dirs[1][n] + dirs[2][n]*dirs[2][n]));
    }
    CHECK(sum[0]  == 3);
    CHECK(sum[1]  == 2);
    CHECK(largest == Approx(1));
    CHECK(getFaceFeature(&surf, mapping, "unknown").empty());

    // No streamlines
    for (auto& m : mapping) m.clear();
    for (const std::string feature : {"streamlineCount", "streamlineDensity", "contactAngle", "contactDirection"})
        for (const auto& component : getFaceFeature(&surf, mapping, feature))
            for (float v : component) CHECK(v == 0);
}

TEST_CASE("report without HARP")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeLines()));
    Surface surf = makePlanes(40);          // Faces have an area of 0.02 mm2
    REQUIRE(surf.write(dir / "s.vtk"));

    TractogramReport::Options options;
    options.cortex = dir / "s.vtk";
    SUBCASE("original surface is shown") {}
    SUBCASE("simplified surface is shown") {options.cortexVertexCount = 300;}

    TractogramReport report;
    REQUIRE(report.run(dir / "t.tck", options));

    CHECK_FALSE(report.hasHarp);
    REQUIRE(report.lengths.size() == 1);
    const auto& all = report.lengths.at("all");
    CHECK(all.count     == 4);
    CHECK(all.mean      == Approx(15));
    CHECK(all.median    == Approx(7));
    CHECK(all.longest   == Approx(40));
    CHECK(all.below10mm == Approx(0.75));
    CHECK(std::accumulate(all.histogram.begin(), all.histogram.end(), std::size_t(0)) == 4);
    CHECK(all.histogram[1] == 3);

    // Measurements don't depend on what is shown
    REQUIRE(report.surfaces.count("cortex") == 1);
    const auto& map = report.surfaces.at("cortex");
    CHECK(map.faceCount       == 6400);
    CHECK(map.left.area       == Approx(64));
    CHECK(map.right.area      == Approx(64));
    CHECK(map.left.crossings  == 3);
    CHECK(map.right.crossings == 2);
    CHECK(map.left.density    == Approx(3./64));
    CHECK(map.left.reached    == Approx(3*0.02/64));
    CHECK(map.left.angle      == Approx(90));
    CHECK(map.right.angle     == Approx(60));

    // The shown values represent the measured ones
    const auto& mesh = map.mesh;
    REQUIRE(map.density.size()  == mesh.faces.size());
    REQUIRE(map.unfolded.size() == mesh.vertices.size());
    CHECK((mesh.faces.size() == 6400) == (options.cortexVertexCount > 300));
    double crossings[2] = {0,0};
    int    onWrongSide  = 0;
    for (std::size_t n = 0; n < mesh.faces.size(); n++) {
        const auto& a = mesh.vertices[mesh.faces[n][0]];
        const auto& b = mesh.vertices[mesh.faces[n][1]];
        const auto& c = mesh.vertices[mesh.faces[n][2]];
        const double area = 0.5*std::fabs((b[1]-a[1])*(c[2]-a[2]) - (b[2]-a[2])*(c[1]-a[1]));
        crossings[int(n) >= map.leftFaceCount] += map.density[n]*area;
        onWrongSide += ((a[0] < 0) != (int(n) < map.leftFaceCount));
        if (map.density[n] == 0) CHECK(map.angle[n] == 0);
    }
    CHECK(onWrongSide  == 0);
    CHECK(crossings[0] == Approx(3).epsilon(0.35));
    CHECK(crossings[1] == Approx(2).epsilon(0.35));

    // Images
    double total = 0;
    for (int64_t n = 0; n < report.direction.numel; n++) total += report.direction.data[n];
    CHECK(total == Approx(6 + 6 + 40 + 8*(std::cos(PI/6) + std::sin(PI/6))).epsilon(1e-2));
    uint32_t most = 0;
    for (int64_t n = 0; n < report.streamlineCount.numel; n++) most = std::max(most, report.streamlineCount.data[n]);
    CHECK(most >= 1);
    CHECK(most <= 4);

    // Samples
    REQUIRE(report.samples.size() == 1);
    CHECK(report.samples.at("all").count == 4);
    REQUIRE(report.streamlines.size() == 4);
    for (const auto& s : report.streamlines) CHECK(s.size() == 30);
    CHECK_FALSE(report.outline.faces.empty());
}

TEST_CASE("report has random samples that are always the same")
{
    TempDir dir;
    Tractogram lines;
    for (int n = 0; n < 1000; n++) lines.push_back(makeLine({float(n),0,0}, {float(n),0,5}, 3));
    REQUIRE(writeTractogram(dir / "t.tck", lines));

    TractogramReport::Options options;
    options.streamlineCount = 100;
    options.voxDim          = 5;
    TractogramReport a, b;
    REQUIRE(a.run(dir / "t.tck", options));
    REQUIRE(b.run(dir / "t.tck", options));
    REQUIRE(a.streamlines.size() == 100);
    checkSameStreamlines(a.streamlines, b.streamlines, 0);
    CHECK(a.surfaces.empty());

    std::set<float> x;
    double mean = 0;
    for (const auto& s : a.streamlines) {x.insert(s[0][0]); mean += s[0][0]/100;}
    CHECK(x.size() == 100);
    CHECK(mean > 400);
    CHECK(mean < 600);
}

TEST_CASE("report with HARP")
{
    // Left and right subcortex are boxes in white matter
    using R = HarpRegion;
    Surface surf;
    std::vector<int> labels;
    auto add = [&](R region, const std::vector<float>& bbox) {
        Surface box = surfMakeBox(bbox);
        surf = (surf.nv < 1) ? box : surfMerge(surf, box);
        labels.insert(labels.end(), box.nv, int(region));
    };
    add(R::L_SUB, {-10,-6,-2,2,-2,2});
    add(R::R_SUB, {6,10,-2,2,-2,2});
    add(R::LN_WM, {-20,-0.1f,-10,10,-10,10});
    add(R::RN_WM, {0.1f,20,-10,10,-10,10});

    TempDir dir;
    SurfaceField field = surf.makeVertField("harp", labels);
    surf.fields.push_back(field);
    REQUIRE(surf.write(dir / "harp.vtk"));

    // Two connect the left and right subcortex, and the third one ends in white matter
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({-7.1f,0.3f,0.1f}, {7.1f,0.3f,0.1f}, 30), makeLine({-7.1f,0.7f,0.1f}, {7.1f,0.7f,0.1f}, 30), makeLine({-7.1f,0.3f,0.7f}, {-3,0.3f,0.7f}, 10)}));

    TractogramReport::Options options;
    options.harp = dir / "harp.vtk";
    SUBCASE("ordinary inside test") {}
    SUBCASE("fast inside test") {options.fastInsideTest = true;}

    TractogramReport report;
    REQUIRE(report.run(dir / "t.tck", options));

    CHECK(report.hasHarp);
    CHECK(report.lengths.at("all").count         == 3);
    CHECK(report.lengths.at("plausible").count   == 2);
    CHECK(report.lengths.at("implausible").count == 1);
    CHECK(report.lengths.at("plausible").mean    == Approx(14.2));

    REQUIRE(report.harpCounts.size() == 2);
    CHECK(report.harpCounts[0].label == HarpLabel{-3,0});
    CHECK(report.harpCounts[0].count == 1);
    CHECK(report.harpCounts[1].label == HarpLabel{301,302});
    CHECK(report.harpCounts[1].count == 2);

    CHECK(report.samples.at("301,302").count == 2);
    CHECK(report.samples.at("-3,0").count    == 1);
    CHECK(report.streamlines.size()          == 6);
    checkPoint(report.streamlines[report.samples.at("-3,0").begin][0], -7.1f, 0.3f, 0.7f);

    // Subcortex and outline are from the HARP surface
    REQUIRE(report.surfaces.size() == 1);
    const auto& map = report.surfaces.at("subcortex");
    CHECK(map.left.area       == Approx(96));
    CHECK(map.left.crossings  == 3);
    CHECK(map.right.crossings == 2);
    CHECK(map.unfolded.empty());
    CHECK(report.outline.faces.size() == 24);
}

TEST_CASE("cortex from the HARP surface")
{
    // Gray matter is only on one side of each white matter box, so the other sides are not cortex
    using R = HarpRegion;
    Surface surf;
    std::vector<int> labels;
    auto add = [&](R region, const std::vector<float>& bbox) {
        Surface box = surfRemesh(surfMakeBox(bbox), 3000, 1, 0);
        surf = (surf.nv < 1) ? box : surfMerge(surf, box);
        labels.insert(labels.end(), box.nv, int(region));
    };
    add(R::LN_WM, {-20,-1,-10,10,-10,10});
    add(R::RN_WM, {1,20,-10,10,-10,10});
    add(R::LN_GM, {-23,-20,-10,10,-10,10});
    add(R::RN_GM, {20,23,-10,10,-10,10});

    TempDir dir;
    SurfaceField field = surf.makeVertField("harp", labels);
    surf.fields.push_back(field);
    REQUIRE(surf.write(dir / "harp.vtk"));

    // The first two cross the medial sides, and only the first one also crosses the cortex, on both sides
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({-22.1f,0.3f,0.1f}, {22.1f,0.3f,0.1f}, 50), makeLine({-7.1f,0.7f,0.1f}, {7.1f,0.7f,0.1f}, 30), makeLine({-22.1f,3.3f,0.7f}, {-15,3.3f,0.7f}, 10)}));

    TractogramReport::Options options;
    options.harp = dir / "harp.vtk";

    TractogramReport report;
    REQUIRE(report.run(dir / "t.tck", options));
    REQUIRE(report.surfaces.size() == 1);
    const auto& map = report.surfaces.at("cortex");
    CHECK(map.left.area       == Approx(400).epsilon(0.1));
    CHECK(map.right.area      == Approx(400).epsilon(0.1));
    CHECK(map.left.crossings  == 2);
    CHECK(map.right.crossings == 1);
    CHECK(map.unfolded.size() == map.mesh.vertices.size());
}

TEST_CASE("report errors")
{
    TempDir dir;
    Quiet   quiet;
    REQUIRE(writeTractogram(dir / "t.tck", makeLines()));
    REQUIRE(writeTractogram(dir / "empty.tck", Tractogram{}));

    TractogramReport report;
    TractogramReport::Options options;
    CHECK_FALSE(report.run(dir / "empty.tck", options));

    options.cortex = dir / "missing.vtk";
    CHECK_FALSE(report.run(dir / "t.tck", options));

    options.cortex = "";
    options.voxDim = 0;
    CHECK_FALSE(report.run(dir / "t.tck", options));
    options.voxDim = 0.01f;
    CHECK_FALSE(report.run(dir / "t.tck", options));
}

TEST_CASE("report doesn't leak memory")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeLines()));
    REQUIRE(makePlanes(20).write(dir / "s.vtk"));
    TractogramReport::Options options;
    options.cortex = dir / "s.vtk";
    checkNoLeak([&]() {
        TractogramReport report;
        CHECK(report.run(dir / "t.tck", options));
    });
}

TEST_SUITE_END();
