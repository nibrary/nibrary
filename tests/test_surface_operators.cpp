#include "helpers.h"
#include <map>

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("surface_operators");

static float areaOf(Surface s)   { s.calcArea();   return s.area;   }
static float volumeOf(Surface s) { s.calcVolume(); return s.volume; }

TEST_CASE("surfBbox")
{
    CHECK(surfBbox(surfMakeBox({-1,2,-3,4,-5,6})) == std::vector<float>{-1,2,-3,4,-5,6});
}

TEST_CASE("surfDiff removes the shared part")
{
    Surface a    = makeBox();
    Surface b    = surfMakeBox({10,11,10,11,10,11});
    Surface both = surfMerge(a, b);
    Surface diff = surfDiff(both, b);
    CHECK(diff.nv == 8);
    CHECK(areaOf(diff) == Approx(24));
}

TEST_CASE("holes can be filled")
{
    Surface filled = surfFillHoles(makeOpenBox(), 100);
    CHECK(filled.isClosed());
    CHECK(areaOf(filled)               == Approx(24));
    CHECK(std::fabs(volumeOf(filled))  == Approx(8));

    Surface untouched = surfFillHoles(makeOpenBox(), 1); // Hole is larger than the limit
    CHECK_FALSE(untouched.isClosed());
}

TEST_CASE("surfMakeItWatertight")
{
    Surface open   = makeOpenBox();
    Surface closed = surfMakeItWatertight(open);
    CHECK(closed.isClosed());
    CHECK(closed.isManifold());
    CHECK(std::fabs(volumeOf(closed)) == Approx(8).epsilon(0.05));
}

TEST_CASE("surfRemesh has the requested size and the same shape")
{
    Surface sphere = surfMakeItSingleClosed(makeCylinder(std::vector<float>{0,0,0}.data(), std::vector<float>{0,0,10}.data(), 5, 64));
    const float area = areaOf(sphere);
    Surface remeshed = surfRemesh(sphere, 500);
    CHECK(remeshed.nv == Approx(500).epsilon(0.2));
    CHECK(areaOf(remeshed) == Approx(area).epsilon(0.1));
}

TEST_CASE("splitWithPlane")
{
    const float point[3] = {0.5f,0,0}, normal[3] = {1,0,0};
    auto [front, behind] = splitWithPlane(makeBox(), point, normal);

    // Cuts are open, so only the sides are counted
    CHECK(areaOf(front)  == Approx(4 + 4*2*0.5));
    CHECK(areaOf(behind) == Approx(4 + 4*2*1.5));
    CHECK(surfBbox(front)[0]  == Approx(0.5));
    CHECK(surfBbox(behind)[1] == Approx(0.5));
}

TEST_CASE("normals of vertices")
{
    Surface plane = makePlane(4);
    Surface moved = surfMoveVerticesAlongNormal(plane, 0.5f);
    plane.calcNormalsOfVertices();
    int wrong = 0;
    for (int n = 0; n < moved.nv; n++) {
        const float* normal = plane.normalsOfVertices[n];
        if ((std::fabs(normal[0]) > 1e-5f) || (std::fabs(normal[1]) > 1e-5f) || (std::fabs(normal[2] - 1) > 1e-5f)) wrong++;
        if (dist(moved.vertices[n], std::vector<float>{plane.vertices[n][0], plane.vertices[n][1], 0.5f}) > 1e-5f)  wrong++;
    }
    CHECK(wrong == 0);
}

TEST_CASE("faces with zero area don't make the normals NAN")
{
    // Vertices of the last face are on the same line
    std::vector<std::vector<float>> vertices = {{0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}, {2,0,0}};
    std::vector<std::vector<int>>   faces    = {{0,1,2}, {0,2,3}, {0,1,4}};
    Surface surf(vertices, faces);
    Surface moved = surfMoveVerticesAlongNormal(surf, 0.5f);
    REQUIRE(moved.nv == 5);
    for (int n = 0; n < 4; n++) CHECK(dist(moved.vertices[n], std::vector<float>{vertices[n][0], vertices[n][1], 0.5f}) < 1e-5f);
    CHECK(dist(moved.vertices[4], vertices[4]) < 1e-5f); // This one is only on the face with zero area
}

TEST_CASE("surfGlueBoundaries makes a closed surface")
{
    // Two halves of a box with a gap between them
    const float point[3] = {0,0,0}, normal[3] = {0,0,1};
    auto [top, bottom] = splitWithPlane(makeBox(), point, normal);
    for (int n = 0; n < top.nv; n++) top.vertices[n][2] += 0.5f;
    Surface glued = surfGlueBoundaries(top, bottom);
    CHECK(glued.isClosed());
    CHECK(areaOf(glued) == Approx(28).epsilon(0.02));
}

TEST_CASE("surfGlueBoundaries makes a short bridge when the vertices are not evenly spaced")
{
    // Boundaries of two cones, where one has most of its vertices on one side
    auto makeCone = [](const std::vector<float>& angles, float z, float tip) {
        std::vector<std::vector<float>> vertices = {{0,0,tip}};
        std::vector<std::vector<int>>   faces;
        const int n = angles.size();
        for (int i = 0; i < n; i++) {
            vertices.push_back({10*std::cos(angles[i]), 10*std::sin(angles[i]), z});
            if (tip > z) faces.push_back({0, 1+i, 1+(i+1)%n});
            else         faces.push_back({0, 1+(i+1)%n, 1+i});
        }
        return Surface(vertices, faces);
    };
    std::vector<float> even, uneven;
    for (int i = 0; i < 60; i++) even.push_back(i*2*M_PI/60);
    for (int i = 0; i < 80; i++) uneven.push_back((i < 60) ? i*M_PI/60 : M_PI + (i-60)*M_PI/20);

    Surface top = makeCone(even, 0.5, 5), bottom = makeCone(uneven, 0, -5);
    Surface glued = surfGlueBoundaries(top, bottom);
    CHECK(glued.nv == top.nv + bottom.nv);
    CHECK(glued.nf == top.nf + bottom.nf + 140);
    CHECK(surfCalcAreasOfHoles(glued).empty());
    double longest = 0;
    for (int n = top.nf + bottom.nf; n < glued.nf; n++)
        for (int i = 0; i < 3; i++) longest = std::max(longest, double(dist(glued.vertices[glued.faces[n][i]], glued.vertices[glued.faces[n][(i+1)%3]])));
    CHECK(longest < 2.5);
}

// Number of edges that are used in the same direction by two faces, which means that the faces have different sides outside
static int wrongEdges(const Surface& s)
{
    std::map<std::pair<int,int>,int> edges;
    for (int n = 0; n < s.nf; n++)
        for (int i = 0; i < 3; i++) edges[{s.faces[n][i], s.faces[n][(i+1)%3]}]++;
    int wrong = 0;
    for (const auto& e : edges) wrong += (e.second > 1);
    return wrong;
}

TEST_CASE("surfGlueBoundaries doesn't flip the new faces")
{
    const float point[3] = {0,0,0}, normal[3] = {0,0,1};
    auto [top, bottom] = splitWithPlane(makeBox(), point, normal);
    for (int n = 0; n < top.nv; n++) top.vertices[n][2] += 0.5f;
    REQUIRE(wrongEdges(top)    == 0);
    REQUIRE(wrongEdges(bottom) == 0);

    // Each edge of a face can be at the boundary, so the same faces are written in three different ways
    auto rotateFaces = [](Surface& s) {
        for (int n = 0; n < s.nf; n++) std::rotate(s.faces[n], s.faces[n]+1, s.faces[n]+3);
    };

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            INFO("rotations ", i, " and ", j);
            Surface glued = surfGlueBoundaries(top, bottom);
            CHECK(wrongEdges(glued)    == 0);
            CHECK(surfCalcAreasOfHoles(glued).empty());
            CHECK(volumeOf(glued)      == Approx(volumeOf(makeBox()) * 1.25).epsilon(0.02)); // The sign shows which side is outside
            rotateFaces(bottom);
        }
        rotateFaces(top);
    }
}

TEST_CASE("surfFixNormals")
{
    Surface box = makeBox();
    std::swap(box.faces[3][0], box.faces[3][1]);
    Surface fixed = surfFixNormals(box);
    CHECK(std::fabs(volumeOf(fixed)) == Approx(8));
}

TEST_CASE("applyMask")
{
    Surface plane = makePlane(3);
    std::vector<bool> mask(9, true);
    mask[8] = false; // A corner, which is used by two faces
    Surface out = applyMask(plane, mask);
    CHECK(out.nv == 8);
    CHECK(out.nf == 6);
}

TEST_CASE("vertex selections")
{
    Surface plane = makePlane(4); // 16 vertices, where x goes from 0 to 3
    std::vector<int> labels;
    for (int n = 0; n < plane.nv; n++) labels.push_back(int(plane.vertices[n][0]));
    SurfaceField field = plane.makeVertField("label", labels);

    Surface out;

    SUBCASE("selectVertices") {
        SurfaceField mask = plane.copyField(field); // Zero is not selected
        selectVertices(&out, &plane, &mask);
        CHECK(out.nv == 12);
        CHECK(areaOf(out) == Approx(6));
        plane.clearField(mask);
    }
    SUBCASE("selectVerticesByLabels") {
        selectVerticesByLabels(&out, &plane, &field, {2,3});
        CHECK(out.nv == 8);
        CHECK(surfBbox(out)[0] == 2);
        CHECK(areaOf(out) == Approx(3));
        CHECK(plane.readIntFieldData(field, 0) == labels); // Input is not changed
    }
    SUBCASE("a label that does not exist") {
        selectVerticesByLabels(&out, &plane, &field, {9});
        CHECK(out.nv == 0);
    }
    SUBCASE("removeVertices") {
        removeVertices(&out, &plane, &field, 3);
        CHECK(out.nv == 12);
        CHECK(surfBbox(out)[1] == 2);
    }
    SUBCASE("extractDisc") {
        extractDisc(&out, &plane, 1, 1, 0, 1.1f);
        CHECK(out.nv >= 4);
        CHECK(out.nv <= 5);
    }

    plane.clearField(field);
}

TEST_CASE("surfaceFieldThreshold and surfaceFieldMatchLabels")
{
    Surface plane = makePlane(2);
    SurfaceField a = plane.makeVertField("a", std::vector<int>{1,2,3,4});
    surfaceFieldThreshold(&plane, &a, 2, 3);
    CHECK(plane.readIntFieldData(a, 0) == std::vector<int>{0,1,1,0});

    SurfaceField b = plane.makeVertField("b", std::vector<int>{1,2,3,4});
    surfaceFieldMatchLabels(&plane, &b, {4,1});
    CHECK(plane.readIntFieldData(b, 0) == std::vector<int>{1,0,0,1});

    plane.clearField(a);
    plane.clearField(b);
}

TEST_CASE("vertices with NAN are removed")
{
    Surface plane = makePlane(3);
    plane.vertices[0][1] = NAN;
    Surface out = surfRemoveVerticesWithNAN(plane);
    CHECK(out.nv == 8);
    CHECK(out.nf == 6);
}

TEST_CASE("mapSurface2Image")
{
    Surface box = makeBox(3);

    Image<bool> mask;
    makeImage(mask, 21, 21, 21, 1, 0.5f);
    for (int i = 0; i < 3; i++) { mask.ijk2xyz[i][3] = -5; mask.xyz2ijk[i][3] = 10; }
    REQUIRE(mapSurface2Image(&box, &mask, 0, nullptr, nullptr, MASK));

    int wrong = 0;
    for (int64_t n = 0; n < mask.voxCnt; n++) {
        float p[3];
        mask.to_xyz(n, p);
        const float d = std::max(std::fabs(p[0]), std::max(std::fabs(p[1]), std::fabs(p[2])));
        if (std::fabs(d-3) < 0.26f) continue; // Boundary voxels
        if (mask.data[n] != (d < 3)) wrong++;
    }
    CHECK(wrong == 0);
}

TEST_CASE("partial volume fraction adds up to the volume")
{
    Surface box = surfMakeBox({-3.1f,3.1f,-3.1f,3.1f,-3.1f,3.1f});
    Image<float> pvf;
    REQUIRE(mapSurface2Image(&box, &pvf, 0.5f, nullptr, nullptr, PARTIAL_VOLUME));
    double sum = 0;
    for (int64_t n = 0; n < pvf.voxCnt; n++) sum += pvf.data[n];
    CHECK(sum*0.125 == Approx(std::pow(6.2,3)).epsilon(0.05));
}

TEST_CASE("memory: surface operators")
{
    Surface box  = makeBox();
    Surface open = makeOpenBox();
    const float point[3] = {0.5f,0,0}, normal[3] = {1,0,0};

    SUBCASE("merge, diff, mask") {
        checkNoLeak([&]() {
            Surface m = surfMerge(box, open);
            Surface d = surfDiff(m, open);
            std::vector<bool> mask(box.nv, true);
            mask[0] = false;
            Surface a = applyMask(box, mask);
        });
    }
    SUBCASE("split")     { checkNoLeak([&]() { auto parts = splitWithPlane(box, point, normal); }); }
    SUBCASE("plane intersection") { checkNoLeak([&]() { Surface s = surfacePlaneIntersection(box, point, normal); }); }
    SUBCASE("fill")      { checkNoLeak([&]() { Surface s = surfFillHoles(open, 100); }); }
    SUBCASE("remesh")    { checkNoLeak([&]() { Surface s = surfRemesh(box, 100); }); }
    SUBCASE("smooth")    { checkNoLeak([&]() { Surface s = surfSmooth(box, 2); }); }
    SUBCASE("repair")    { checkNoLeak([&]() { Surface s = surfRepair(box); }); }
    SUBCASE("normals")   { checkNoLeak([&]() { Surface s = surfMoveVerticesAlongNormal(box, 0.1f); Surface f = surfFixNormals(box); }); }
    SUBCASE("single")    { checkNoLeak([&]() { Surface a = surfMakeItSingleClosed(box); Surface b = surfMakeItSingleOpen(open); }); }
    SUBCASE("voxelize")  {
        checkNoLeak([&]() {
            Surface s(box);
            Image<int8_t> mask;
            std::vector<std::vector<std::vector<std::vector<int>>>> grid;
            mapSurface2Image(&s, &mask, 0.5f, nullptr, &grid, MASK_WITH_BOUNDARY);
        });
    }
}

TEST_CASE("memory: output of selectVertices can be used again")
{
    Surface box = makeBox();
    checkNoLeak([&]() {
        auto field = box.makeVertField("label", std::vector<int>{0,1,2,3,0,1,2,3});
        Surface out;
        selectVertices(&out, &box, &field, 1);
        selectVertices(&out, &box, &field, 1);
        box.clearField(field);
    });
}

TEST_CASE("memory: selecting vertices")
{
    Surface box = makeBox();
    auto field  = box.makeVertField("label", std::vector<int>{0,1,2,3,0,1,2,3});
    SUBCASE("selectVerticesByLabels") { checkNoLeak([&]() { Surface out; selectVerticesByLabels(&out, &box, &field, {1,2}); }); }
    SUBCASE("selectVertices")         { checkNoLeak([&]() { Surface out; selectVertices(&out, &box, &field, 1); }); }
    SUBCASE("removeVertices")         { checkNoLeak([&]() { Surface out; removeVertices(&out, &box, &field, 1); }); }
    SUBCASE("extractDisc")            { checkNoLeak([&]() { Surface out; extractDisc(&out, &box, 1, 1, 1, 2.1f); }); }
    box.clearField(field);
}

TEST_SUITE_END();
