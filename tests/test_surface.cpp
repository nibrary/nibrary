#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("surface");

static bool isInside(Surface& s, float x, float y, float z) { float p[3] = {x,y,z}; return s.isPointInside(p); }

TEST_CASE("geometry of a box")
{
    Surface box = makeBox();
    box.calcArea();
    box.calcVolume();
    CHECK(box.area   == Approx(24));
    CHECK(box.volume == Approx(8));
    CHECK(box.isClosed());
    CHECK(box.isManifold());

    box.calcNormalsOfFaces();
    box.calcCentersOfFaces();
    int inwards = 0;
    for (int n = 0; n < box.nf; n++) if (dot(box.normalsOfFaces[n], box.centersOfFaces[n]) <= 0) inwards++;
    CHECK(inwards == 0);
}

TEST_CASE("geometry of an open box")
{
    Surface box = makeOpenBox();
    CHECK_FALSE(box.isClosed());

    auto holes = surfCalcAreasOfHoles(box);
    REQUIRE(holes.size() == 1);
    CHECK(holes[0] == Approx(4));

    box.computeBoundaries();
    REQUIRE(box.boundaries.size() == 1);
    CHECK(box.boundaryLengths[0] == Approx(8));

    box.categorizeEdges();
    CHECK(box.boundaryEdges.size() == 4);
    CHECK(box.overconnectedEdges.empty());
}

TEST_CASE("shape primitives")
{
    Surface sphere = makeSphere(5, 64);
    sphere.calcArea();
    CHECK(sphere.area == Approx(4*PI*25).epsilon(0.01));

    float a[3] = {0,0,0}, b[3] = {0,0,10};
    Surface cylinder = makeCylinder(a, b, 2, 64);
    cylinder.calcArea();
    cylinder.calcVolume();
    CHECK(cylinder.isClosed());
    CHECK(cylinder.area   == Approx(2*PI*4 + 2*PI*2*10).epsilon(0.01));
    CHECK(cylinder.volume == Approx(PI*4*10).epsilon(0.01));
}

TEST_CASE("spheres are closed surfaces")
{
    Surface sphere = makeSphere(5, 64);
    CHECK(sphere.isClosed());
    sphere.calcVolume();
    CHECK(sphere.volume == Approx(4.0/3.0*PI*125).epsilon(0.01));
}

TEST_CASE("neighbors")
{
    Surface plane = makePlane(3);
    plane.getNeighboringVertices();
    plane.getNeighboringFaces();
    CHECK(plane.neighboringVertices[0] == std::set<int>{1,3,4});
    CHECK(plane.neighboringVertices[4].size() == 6); // Vertex in the middle
    CHECK(plane.neighboringFaces[4].size()    == 6);
    CHECK(plane.neighboringFaces[0]           == std::set<int>{0,1});
}

TEST_CASE("connected components")
{
    Surface small = makeBox(1);
    Surface big   = surfMakeBox({10,16,10,16,10,16});
    Surface both  = surfMerge(small, big);
    CHECK(both.nv == 16);
    CHECK(both.nf == 24);

    both.getConnectedComponents();
    CHECK(both.comp.size() == 2);

    auto areas = both.calcAreasOfConnectedComponents();
    std::sort(areas.begin(), areas.end());
    REQUIRE(areas.size() == 2);
    CHECK(areas[0] == Approx(24));
    CHECK(areas[1] == Approx(216));

    Surface largest = surfRemoveAllButLargestComponent(both);
    largest.calcArea();
    CHECK(largest.area == Approx(216));
}

TEST_CASE("isPointInside")
{
    Surface box = makeBox();
    CHECK_FALSE(isInside(box, 0, 0, 0)); // Always false before enablePointCheck
    box.enablePointCheck(0.25f);
    CHECK(isInside(box, 0, 0, 0));
    CHECK(isInside(box, 0.9f, -0.9f, 0.5f));
    CHECK_FALSE(isInside(box, 1.1f, 0, 0));
    CHECK_FALSE(isInside(box, 0, 0, -50));

    // Compare with the equation of a box
    RandomDoer random;
    int wrong = 0;
    for (int n = 0; n < 2000; n++) {
        float p[3];
        for (int i = 0; i < 3; i++) p[i] = random.uniform_m1_p1()*2;
        const float d = std::max(std::fabs(p[0]), std::max(std::fabs(p[1]), std::fabs(p[2])));
        if (std::fabs(d-1) < 1e-3f) continue;
        if (box.isPointInside(p) != (d < 1)) wrong++;
    }
    CHECK(wrong == 0);
}

TEST_CASE("distance to a point")
{
    Surface box = makeBox();
    box.enablePointCheck(0.25f);
    int   face;
    float closest[3], p[3] = {4,0.5f,0.25f};
    CHECK(std::fabs(box.distToPoint(p, face, closest)) == Approx(3));
    checkPoint({closest[0],closest[1],closest[2]}, 1, 0.5f, 0.25f);
    CHECK(box.squaredDistToPoint(p) == Approx(9));
}

TEST_CASE("intersectSegment")
{
    Surface box = makeBox();
    box.enablePointCheck(0.25f);

    auto intersect = [&](Point3D beg, Point3D end) {
        LineSegment seg;
        seg.beg = beg.data();
        seg.end = end.data();
        seg.len = dist(beg, end);
        for (int i = 0; i < 3; i++) seg.dir[i] = (end[i]-beg[i])/seg.len;
        return box.intersectSegment(&seg);
    };

    auto [begInside, endInside, distance, face, insideToOutside, boundary] = intersect({-3,0.3f,0.2f}, {0,0.3f,0.2f});
    CHECK_FALSE(begInside);
    CHECK(endInside);
    CHECK(distance == Approx(2));
    CHECK_FALSE(insideToOutside);
    box.calcCentersOfFaces();
    REQUIRE(face >= 0);
    CHECK(box.centersOfFaces[face][0] == Approx(-1));
    (void)boundary;

    auto leaving = intersect({0,0.3f,0.2f}, {0,0.3f,5});
    CHECK(std::get<0>(leaving));
    CHECK_FALSE(std::get<1>(leaving));
    CHECK(std::get<2>(leaving) == Approx(0.8));
    CHECK(std::get<4>(leaving));

    auto missing = intersect({-3,5,0}, {3,5,0});
    CHECK_FALSE(std::get<0>(missing));
    CHECK_FALSE(std::get<1>(missing));
    CHECK(std::isnan(std::get<2>(missing)));
}

TEST_CASE("findSegmentTriangleIntersection")
{
    Surface plane = makePlane(2);
    plane.calcNormalsOfFaces();
    plane.calcTriangleVectors();
    float  beg[3] = {0.75f,0.25f,-1}, end[3] = {0.75f,0.25f,1};
    double pos[3], distance;
    CHECK(findSegmentTriangleIntersection(&plane, 0, beg, end, pos, &distance) == Approx(90));
    CHECK(distance == Approx(1));
    CHECK(pos[2]   == Approx(0));
    CHECK(findSegmentTriangleIntersection(&plane, 1, beg, end, pos, &distance) == 0);
}

TEST_CASE("copies have their own fields")
{
    Surface box = makeBox();
    box.fields.push_back(box.makeVertField("values", std::vector<float>{0,1,2,3,4,5,6,7}));
    box.calcNormalsOfFaces();

    Surface copied(box);
    Surface assigned;
    assigned = box;
    Surface meshOnly(box, true);

    box.vertices[0][0]        = 100;
    box.fields[0].fdata[3][0] = 100;

    for (Surface* s : {&copied, &assigned}) {
        CHECK(s->vertices[0][0] == -1);
        REQUIRE(s->fields.size() == 1);
        CHECK(s->fields[0].fdata[3][0] == 3);
    }
    CHECK(meshOnly.nf == 12);
    CHECK(meshOnly.fields.empty());
}

TEST_CASE("fields")
{
    Surface plane = makePlane(2); // Faces: {0,1,3}, {0,3,2}

    SurfaceField vert = plane.makeVertField("v", std::vector<int>{5,5,7,5});
    CHECK(plane.readIntFieldData(vert, 0) == std::vector<int>{5,5,7,5});

    SurfaceField onFaces = plane.copyField(vert);
    plane.convert2FaceField(onFaces);
    CHECK(onFaces.owner == FACE);
    CHECK(plane.readIntFieldData(onFaces, 0) == std::vector<int>{5,5}); // Most of the vertices have 5

    SurfaceField asFloat = plane.copyField(vert);
    plane.convert2FloatField(asFloat);
    CHECK(plane.readFloatFieldData(asFloat, 0) == std::vector<float>{5,5,7,5});

    plane.fields.push_back(plane.copyField(vert));
    plane.deleteField("v");
    CHECK(plane.fields.empty());

    plane.clearField(vert);
    plane.clearField(onFaces);
    plane.clearField(asFloat);
    CHECK(vert.idata == nullptr);
}

TEST_CASE("surfaces are the same after they are written and read")
{
    TempDir dir;
    Surface box = makeBox(1.25f);
    box.fields.push_back(box.makeVertField("vertField", std::vector<float>{0,1,2,3,4,5,6,7.5f}));
    box.fields.push_back(box.makeFaceField("faceField", std::vector<int>{0,1,2,3,4,5,6,7,8,9,10,11}));

    for (const std::string ext : {".vtk", ".gii"}) {
        INFO("extension: ", ext);
        REQUIRE(box.write(dir / ("box" + ext)));

        Surface read(dir / ("box" + ext));
        REQUIRE(read.readMesh());
        REQUIRE(read.nv == 8);
        REQUIRE(read.nf == 12);
        int wrong = 0;
        for (int n = 0; n < 8;  n++) for (int i = 0; i < 3; i++) if (read.vertices[n][i] != box.vertices[n][i]) wrong++;
        for (int n = 0; n < 12; n++) for (int i = 0; i < 3; i++) if (read.faces[n][i]    != box.faces[n][i])    wrong++;
        CHECK(wrong == 0);
    }

    Surface read(dir / "box.vtk");
    read.readMesh();
    REQUIRE(read.readFields());
    REQUIRE(read.fields.size() == 2);
    SurfaceField vert = read.readField("vertField");
    SurfaceField face = read.readField("faceField");
    CHECK(read.readFloatFieldData(vert, 0).at(7) == 7.5f);
    CHECK(read.readIntFieldData  (face, 0).at(11) == 11);
    read.clearField(vert);
    read.clearField(face);
}

TEST_CASE("files that can't be read")
{
    TempDir dir;
    Surface missing;
    CHECK_FALSE(missing.readHeader(dir / "missing.vtk"));

    Surface unknown;
    CHECK_FALSE(unknown.readHeader(dir / "unknown.ext"));
}

TEST_CASE("vtk files that are not surfaces")
{
    TempDir dir;
    writeText(dir / "text.vtk", "This is not a surface");
    Surface text(dir / "text.vtk");
    CHECK_FALSE(text.readHeader(dir / "text.vtk"));
    CHECK_FALSE(text.readMesh());
}

TEST_CASE("memory: writing gii files")
{
    TempDir dir;
    checkNoLeak([&]() { makeBox().write(dir / "box.gii"); });
}

TEST_CASE("enablePointCheck for open surfaces")
{
    Surface plane = makePlane(4);
    plane.enablePointCheck(1);
    float p[3] = {1,1,2};
    CHECK(plane.squaredDistToPoint(p) == Approx(4));
}

TEST_CASE("memory: reading gii files")
{
    TempDir dir;
    REQUIRE(makeBox().write(dir / "box.gii"));
    checkNoLeak([&]() { Surface a(dir / "box.gii"); a.readMesh(); });
}

TEST_CASE("memory: reading a surface again")
{
    TempDir dir;
    for (const std::string ext : {".vtk", ".gii"}) {
        INFO("extension: ", ext);
        REQUIRE(makePlane(4).write(dir / ("plane" + ext)));
        REQUIRE(surfMakeBox({-1,1,-1,1,-1,1}).write(dir / ("box" + ext)));
        checkNoLeak([&]() {
            Surface surf(dir / ("plane" + ext));
            for (int n = 0; n < 2; n++) REQUIRE(surf.readMesh());
            CHECK(surf.nv == 16);
            CHECK(surf.nf == 18);
            REQUIRE(surf.readHeader(dir / ("box" + ext)));
            REQUIRE(surf.readMesh());
            CHECK(surf.nv == 8);
            CHECK(surf.nf == 12);
        });
    }
}

TEST_CASE("surfaces without a file are not changed by readMesh")
{
    Surface box = surfMakeBox({-1,1,-1,1,-1,1});
    CHECK_FALSE(box.readMesh());
    CHECK(box.nv == 8);
    CHECK(box.vertices != nullptr);
}

TEST_CASE("memory: Freesurfer labels")
{
    TempDir dir;
    { std::ofstream file(dir / "a.label"); file << "#!ascii label\n2\n1  0 0 0 0\n3  0 0 0 0\n"; }
    { std::ofstream file(dir / "bad.label"); file << "#!ascii label\n1\n100  0 0 0 0\n"; }
    Surface box = surfMakeBox({-1,1,-1,1,-1,1});
    checkNoLeak([&]() {
        SurfaceField label = box.readFreesurferLabel(dir / "a.label");
        REQUIRE(label.idata != nullptr);
        for (int n = 0; n < box.nv; n++) CHECK(label.idata[n][0] == ((n == 1) || (n == 3)));
        box.clearField(label);
        CHECK(box.readFreesurferLabel(dir / "bad.label").idata == nullptr);
    });
}

TEST_CASE("memory: surfaces")
{
    TempDir dir;
    Surface box = makeBox();
    box.fields.push_back(box.makeVertField("values", std::vector<float>(8, 1)));
    REQUIRE(box.write(dir / "box.vtk"));
    REQUIRE(box.write(dir / "box.gii"));

    SUBCASE("copy")     { checkNoLeak([&]() { Surface a(box); Surface b; b = a; b = box; Surface c(box, true); c.copyMeshFrom(a); }); }
    SUBCASE("geometry") {
        checkNoLeak([&]() {
            Surface a(box);
            for (int i = 0; i < 2; i++) { // Everything should be calculated again without losing the previous memory
                a.calcCentersOfFaces();     a.calcNormalsOfFaces();      a.calcAreasOfFaces();       a.calcNormalsOfVertices();
                a.calcTriangleVectors();    a.getNeighboringVertices();  a.getNeighboringFaces();    a.calcGaussianCurvature();
                a.getConnectedComponents(); a.computeBoundaries();       a.getClosedAndOpenComponents();
                a.calcArea();               a.calcVolume();              a.isClosed();               a.isManifold();
            }
            Surface copied(a);
        });
    }
    SUBCASE("areas before normals") { checkNoLeak([&]() { Surface a(box); a.calcAreasOfFaces(); a.calcNormalsOfFaces(); }); }
    SUBCASE("mean curvature") { checkNoLeak([&]() { Surface a = makeSphere(2, 16); a.calcMeanCurvature(); }); }
    SUBCASE("points")   { checkNoLeak([&]() { Surface a(box); a.enablePointCheck(0.5f); isInside(a,0,0,0); a.enablePointCheck(0.25f); }); }
    SUBCASE("write")    { checkNoLeak([&]() { box.write(dir / "out.vtk"); }); }
    SUBCASE("read vtk") { checkNoLeak([&]() { Surface a(dir / "box.vtk"); a.readMesh(); a.readFields(); }); }
    SUBCASE("readField"){ checkNoLeak([&]() { Surface a(dir / "box.vtk"); a.readMesh(); auto f = a.readField("values"); a.clearField(f); }); }
    SUBCASE("fields")   {
        checkNoLeak([&]() {
            Surface a(box);
            auto f = a.copyField("values");
            a.convert2FaceField(f);
            a.convert2IntField(f);
            a.convert2VertField(f);
            a.clearField(f);
            a.deleteField("values");
        });
    }
}

TEST_SUITE_END();
