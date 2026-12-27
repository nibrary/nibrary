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

TEST_CASE("closedness of surfaces with several parts")
{
    // Results must be the same when they are asked again
    auto check = [](Surface s, bool expected, OpenOrClosed state) {
        for (int n = 0; n < 2; n++) {
            CHECK(s.isClosed()     == expected);
            CHECK(s.openOrClosed   == state);
            CHECK(s.comp.size()    == 2);
        }
    };

    const Surface closed = makeBox(1), open = makeOpenBox();
    Surface farClosed = makeBox(1), farOpen = makeOpenBox();
    for (int n = 0; n < farClosed.nv; n++) farClosed.vertices[n][0] += 10;
    for (int n = 0; n < farOpen.nv;   n++) farOpen.vertices[n][0]   += 10;

    check(surfMerge(closed, farClosed), true,  CLOSED);
    check(surfMerge(open,   farOpen),   false, OPEN);
    check(surfMerge(closed, farOpen),   false, OPENANDCLOSED);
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
    Surface smallBox = makeBox(1);
    Surface big      = surfMakeBox({10,16,10,16,10,16});
    Surface both     = surfMerge(smallBox, big);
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

TEST_CASE("point check of closed, open and mixed surfaces")
{
    float in[3] = {0.1f, 0.2f, 0.3f}, nearBorder[3] = {0.95f, 0.3f, 0.2f}, out[3] = {1.05f, 0.3f, 0.2f}, moved[3] = {10.95f, 0.3f, 0.2f};

    auto check = [&](Surface& s) {
        CHECK(s.isPointInside(in));
        CHECK(s.isPointInside(nearBorder));   // In a voxel at the boundary
        CHECK_FALSE(s.isPointInside(out));
        CHECK(s.distToPoint(nearBorder) == Approx(0.05).epsilon(0.01));
        CHECK(s.distToPoint(out)  == Approx(-0.05).epsilon(0.01));
    };

    Surface box = makeBox();
    box.enablePointCheck(0.25f);

    SUBCASE("closed surfaces are not copied") {
        check(box);
        CHECK(&box.getClosedPart()   == &box);
        CHECK(box.getOpenPart().nv   == 0);
        CHECK(box.neighboringVertices == NULL);
    }

    SUBCASE("open surfaces are not copied") {
        Surface open = makeOpenBox();
        open.enablePointCheck(0.25f);
        CHECK(&open.getOpenPart()    == &open);
        CHECK(open.getClosedPart().nv == 0);
        CHECK_FALSE(open.isPointInside(in));
    }

    SUBCASE("surfaces with closed and open parts") {
        Surface shifted = makeOpenBox();
        for (int n = 0; n < shifted.nv; n++) shifted.vertices[n][0] += 10;
        Surface both = surfMerge(makeBox(), shifted);
        both.enablePointCheck(0.25f);
        check(both);
        CHECK_FALSE(both.isPointInside(moved));
        CHECK(both.getClosedPart().nf == 12);
        CHECK(both.getOpenPart().nf   == 10);
        Surface copy = both;
        check(copy);
    }

    SUBCASE("copies can be used the same way") {
        Surface copy = box;
        check(copy);
        Surface assigned = makeOpenBox();
        assigned.enablePointCheck(0.25f);
        assigned = box;
        check(assigned);
    }

    SUBCASE("surfaces that are changed after a reset") {
        box.reset();
        for (int n = 0; n < box.nv; n++) box.vertices[n][0] += 10;
        box.enablePointCheck(0.25f);
        CHECK(box.isPointInside(moved));
        CHECK_FALSE(box.isPointInside(nearBorder));
    }

    SUBCASE("surfaces that are changed before enabling the point check") {
        Surface s = makeBox();
        s.prepIglAABBTree();
        float r0[4] = {1,0,0,10}, r1[4] = {0,1,0,0}, r2[4] = {0,0,1,0};
        float* shift[3] = {r0, r1, r2};
        s.applyAffineTransform(shift);
        s.enablePointCheck(0.25f);
        CHECK(s.isPointInside(moved));
        CHECK_FALSE(s.isPointInside(nearBorder));
    }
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

TEST_CASE("intersectSegment knows where the end is, after passing voxels without the surface")
{
    // Segments start close to the first box and end in the second one, or the other way around. Voxels in between are outside.
    Surface surf = surfMerge(surfMakeBox({0,2,-2,2,-2,2}), surfMakeBox({5,8,-2,2,-2,2}));
    for (bool isFast : {false, true}) {
        surf.useFastInsideTest(isFast);
        surf.enablePointCheck(0.5f);
        for (float x : {5.001f, 5.1f, 6.5f}) {
            INFO("fast: ", isFast, ", x: ", x);
            Point3D beg = {2.05f,0.1f,0.2f}, end = {x,0.1f,0.2f};
            LineSegment seg;
            seg.beg = beg.data();
            seg.end = end.data();
            seg.len = dist(beg, end);
            for (int i = 0; i < 3; i++) seg.dir[i] = (end[i]-beg[i])/seg.len;
            auto [begInside, endInside, distance, face, insideToOutside, boundary] = surf.intersectSegment(&seg);
            CHECK_FALSE(begInside);
            CHECK(endInside);
            CHECK(distance == Approx(2.95));
            (void)face; (void)insideToOutside; (void)boundary;
        }
    }
}

TEST_CASE("sheets: points and segments")
{
    // The mesh is at the edge of the voxels for some of the grids. Sheets are then in voxels without a face.
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> pos(-3.5f,3.5f), unit(0,1);
    for (float gridRes : {0.25f, 0.5f, 1.0f, 2.0f}) for (float half : {1.0f, 1.25f, 1.5f, 2.0f, 2.5f, 1.37f}) for (bool isMixed : {false, true}) {

        INFO("grid: ", gridRes, ", half: ", half, ", mixed: ", isMixed);
        Surface box = surfMakeBox({-half,half,-half,half,-half,half});
        if (isMixed) box = surfMerge(surfMakeBox({10,12,-1,1,-1,1}), makeOpenBox(half));
        else         box.make2D();
        box.enablePointCheck(gridRes);
        REQUIRE(box.hasSheet());

        auto isIn = [&](const double* p) {
            const double depth = half - std::max({std::fabs(p[0]), std::fabs(p[1]), std::fabs(p[2])});
            return (depth >= 0) && (depth <= SURFTHICKNESS);
        };

        int wrongPoint = 0, wrongSegment = 0, crossing = 0;
        for (int n = 0; n < 500; n++) {
            // Points around the face at y = half, which both surfaces have
            const float y = half + (unit(gen) - 0.7f)*0.005f;
            float  p[3]   = {0.8f*half*(2*unit(gen)-1), y, 0.8f*half*(2*unit(gen)-1)};
            double pd[3]  = {p[0],p[1],p[2]};
            const double depth = double(half) - y;
            if ((std::fabs(depth) > 1e-6) && (std::fabs(depth-SURFTHICKNESS) > 1e-6)) wrongPoint += (box.isPointInside(p) != isIn(pd));

            // Segments through the same face
            Point3D beg = {0.7f*half*(2*unit(gen)-1), half + 0.6f*unit(gen) + 0.01f, 0.7f*half*(2*unit(gen)-1)}, end = beg;
            end[0] += 0.1f*pos(gen)*half/3.5f;
            end[1]  = half - 0.6f*unit(gen) - 0.01f;
            if (n % 2) std::swap(beg, end);
            LineSegment seg;
            seg.beg = beg.data();
            seg.end = end.data();
            vec3sub(seg.dir, seg.end, seg.beg);
            seg.len = norm(seg.dir);
            normalize(seg.dir);
            const auto   out   = box.intersectSegment(&seg);
            const double entry = std::get<5>(out), exit = box.findSheetTransition(&seg, false, entry + 1e-6);
            const double slope = std::fabs(seg.dir[1]);
            const double outer = std::fabs(beg[1]-half)/slope, inner = std::fabs(beg[1]-half+SURFTHICKNESS)/slope;
            crossing++;
            wrongSegment += std::get<0>(out) || std::get<1>(out) || !(std::fabs(entry - std::min(outer,inner)) < 1e-5) || !(std::fabs(exit - std::max(outer,inner)) < 1e-5);
        }
        CHECK(wrongPoint   == 0);
        CHECK(wrongSegment == 0);
        CHECK(crossing     == 500);
    }
}

TEST_CASE("sheets: the side is correct at sharp edges and vertices")
{
    // Spikes that point outwards and inwards. All points of a sheet are in (or out of) the volume of the same surface.
    std::vector<std::vector<int>> faces = {{0,2,1},{0,3,2},{0,1,4},{1,2,4},{2,3,4},{3,0,4}};
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> unit(0,1);
    std::normal_distribution<float> normal;

    for (float height : {5.0f, 0.3f}) for (bool isInsideOut : {false, true}) {
        INFO("height: ", height, ", inside out: ", isInsideOut);
        std::vector<std::vector<float>> vertices = {{-1,-0.2f,0},{1,-0.2f,0},{1,0.2f,0},{-1,0.2f,0},{0.1f,0,height}};
        Surface volume(vertices, faces);
        volume.enablePointCheck(0.5f);
        Surface sheet(vertices, faces);
        if (isInsideOut) sheet.flipNormalsOfFaces();
        sheet.make2D();
        sheet.enablePointCheck(0.5f);

        const std::vector<std::pair<int,int>> edges = {{0,1},{1,2},{2,3},{3,0},{0,4},{1,4},{2,4},{3,4}};
        int wrong = 0, inside = 0;
        for (int n = 0; n < 40000; n++) {
            const auto [a, b] = edges[n % edges.size()];
            const float t = (n % 3) ? unit(gen) : 0;
            float p[3];
            for (int m = 0; m < 3; m++) p[m] = vertices[a][m] + t*(vertices[b][m]-vertices[a][m]) + 0.0007f*normal(gen);
            const double dist = std::sqrt(volume.squaredDistToPoint(p));
            if ((dist < 1e-6) || (std::fabs(dist-SURFTHICKNESS) < 1e-6)) continue;
            const bool expected = (volume.isPointInside_basedOnWindingNumber(p) != isInsideOut) && (dist < SURFTHICKNESS);
            wrong  += (sheet.isPointInside(p) != expected);
            inside += expected;
        }
        CHECK(wrong  == 0);
        CHECK(inside > 1000);
    }
}

TEST_CASE("intersectSegment finds the closest face")
{
    // Large faces are in many voxels, so a segment can hit them after leaving the voxel, and there can be a closer face in between
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> pos(-3,3), shift(-0.7f,0.7f);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (int n = 0; n < 40; n += 4) {
        for (int i = 0; i < 4; i++) vertices.push_back({pos(gen),pos(gen),pos(gen)});
        for (const auto& f : std::vector<std::vector<int>>{{0,1,2},{0,3,1},{1,3,2},{0,2,3}}) faces.push_back({n+f[0],n+f[1],n+f[2]});
    }

    for (bool is2D : {false, true}) {
        Surface surf(vertices, faces);
        surf.interpretAs2D = is2D;
        surf.enablePointCheck(1);
        int hits = 0, wrong = 0;
        for (int n = 0; n < 20000; n++) {
            Point3D beg = {pos(gen),pos(gen),pos(gen)}, end;
            for (int i = 0; i < 3; i++) end[i] = beg[i] + shift(gen);
            LineSegment seg;
            seg.beg = beg.data();
            seg.end = end.data();
            seg.len = dist(beg, end);
            for (int i = 0; i < 3; i++) seg.dir[i] = (end[i]-beg[i])/seg.len;

            double closest = DBL_MAX, d;
            for (int k = 0; k < surf.nf; k++) {
                d = NAN;
                findSegmentTriangleIntersection(&surf, k, seg.beg, seg.end, NULL, &d);
                if (!std::isnan(d)) closest = std::min(closest, d);
            }
            const double found = std::get<2>(surf.intersectSegment(&seg));
            hits  += (closest < DBL_MAX);
            wrong += (closest < DBL_MAX) ? !(std::abs(found-closest) < 1e-5) : !std::isnan(found);
        }
        INFO("2D: ", is2D);
        CHECK(hits > 1000);
        CHECK(wrong == 0);
    }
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

TEST_CASE("distance image")
{
    Surface box = surfMakeBox({-3,3,-2,2,-0.05f,0.05f});
    double corner[3] = {0,0,0};
    CHECK(box.getVoxelDist(corner) == 0);   // Not computed yet
    box.enablePointCheck(0.5f);

    const auto& dims = box.maskAndBoundary.imgDims;
    REQUIRE(int64_t(box.distImage.size()) == dims[0]*dims[1]*dims[2]);

    std::vector<std::array<int64_t,3>> region;
    for (int64_t k = 0; k < dims[2]; k++)
        for (int64_t j = 0; j < dims[1]; j++)
            for (int64_t i = 0; i < dims[0]; i++)
                if (box.maskAndBoundary(i,j,k) != OUTSIDE) region.push_back({i,j,k});
    REQUIRE_FALSE(region.empty());

    // Compare with the distance to all voxels of the region, also for voxels that are not in the image. These can be closer than what they are.
    int wrong = 0;
    for (int64_t k = -3; k < dims[2]+3; k++)
        for (int64_t j = -3; j < dims[1]+3; j++)
            for (int64_t i = -3; i < dims[0]+3; i++) {
                int64_t expected = INT64_MAX;
                for (const auto& r : region) expected = std::min(expected, std::max({std::abs(r[0]-i), std::abs(r[1]-j), std::abs(r[2]-k)}));
                const double ijk[3]  = {double(i), double(j), double(k)};
                const bool   inImage = (i >= 0) && (j >= 0) && (k >= 0) && (i < dims[0]) && (j < dims[1]) && (k < dims[2]);
                const double dist    = box.getVoxelDist(ijk);
                wrong += inImage ? (dist != expected) : ((dist > expected) || (dist < 0));
            }
    CHECK(wrong == 0);

    const double notFinite[3] = {NAN, 0, INFINITY};
    CHECK(box.getVoxelDist(notFinite) == 0);

    Surface copy(box);
    CHECK(copy.distImage == box.distImage);
    box.reset();
    CHECK(box.distImage.empty());
}

TEST_CASE("intersectSegment gives the same output when it skips segments that can't reach the surface")
{
    std::vector<std::vector<float>> vertices = {{-10,-10,0.2f},{10,-10,0.2f},{10,10,0.2f},{-10,10,0.2f}};
    std::vector<std::vector<int>>   faces    = {{0,1,2},{0,2,3}};

    std::mt19937 gen(1);
    std::uniform_real_distribution<float> unit(0,1);
    std::normal_distribution<float>       normal;

    auto same = [](double a, double b) {return (std::isnan(a) && std::isnan(b)) || (a == b);};

    for (int type = 0; type < 3; type++) {
        INFO("closed box, thin closed plate, open sheet: ", type);

        Surface fast = (type == 0) ? surfMakeBox({-10,10,-10,10,-10,10}) :
                       (type == 1) ? surfMakeBox({-10,10,-10,10,-0.05f,0.05f}) : Surface(vertices, faces);
        fast.isClosed();
        if (type == 2) fast.make2D(); else fast.make3D();
        fast.enablePointCheck(1);
        REQUIRE_FALSE(fast.distImage.empty());

        Surface all(fast);
        all.distImage.clear();      // Nothing is skipped without this

        int different = 0, intersecting = 0;
        for (int n = 0; n < 20000; n++) {
            Point3D beg, end;
            const float length = std::pow(100.0f, unit(gen)); // 1 to 100 mm
            for (int m = 0; m < 3; m++) {
                beg[m] = 60*unit(gen) - 30;
                end[m] = normal(gen);
            }
            normalize(end);
            for (int m = 0; m < 3; m++) end[m] = beg[m] + length*end[m];

            LineSegment seg;
            seg.beg = beg.data();
            seg.end = end.data();
            vec3sub(seg.dir, seg.end, seg.beg);
            seg.len = norm(seg.dir);
            normalize(seg.dir);

            const auto [aBeg, aEnd, aDist, aFace, aOut, aTrans] = all.intersectSegment(&seg);
            const auto [fBeg, fEnd, fDist, fFace, fOut, fTrans] = fast.intersectSegment(&seg);

            intersecting += !std::isnan(aDist);
            different    += !((aBeg == fBeg) && (aEnd == fEnd) && same(aDist, fDist) && (aFace == fFace) && (aOut == fOut) && same(aTrans, fTrans));
        }
        CHECK(different == 0);
        CHECK(intersecting > 200);
    }
}

// Points of a streamline are shared between its segments
TEST_CASE("segments that use the result of the previous segment give the same results")
{
    Surface surf = surfMakeBox({-20,20,-15,15,-10,10});
    surf.enablePointCheck(1);

    std::mt19937 gen(1);
    std::normal_distribution<float> normal(0, 1);
    auto same = [](double a, double b) {return (a == b) || (std::isnan(a) && std::isnan(b));};

    int different = 0, inside = 0;
    for (int repeat = 0; repeat < 200; repeat++) {
        Surface::LastPoint lastPoint;
        Point3D beg = {10*normal(gen), 10*normal(gen), 10*normal(gen)};
        for (int n = 0; n < 100; n++) {
            Point3D end = {beg[0] + 0.5f*normal(gen), beg[1] + 0.5f*normal(gen), beg[2] + 0.5f*normal(gen)};
            LineSegment seg;
            seg.beg = beg.data();
            seg.end = end.data();
            vec3sub(seg.dir, seg.end, seg.beg);
            seg.len = norm(seg.dir);
            normalize(seg.dir);

            const auto [aBeg, aEnd, aDist, aFace, aOut, aTrans] = surf.intersectSegment(&seg);
            const auto [bBeg, bEnd, bDist, bFace, bOut, bTrans] = surf.intersectSegment(&seg, &lastPoint);
            different += !((aBeg == bBeg) && (aEnd == bEnd) && same(aDist, bDist) && (aFace == bFace) && (aOut == bOut) && same(aTrans, bTrans));
            inside    += aEnd;
            beg = end;
        }
    }
    CHECK(different == 0);
    CHECK(inside > 1000);
}

TEST_CASE("mask with boundary has the winding number of each voxel")
{
    // Closed parts that overlap, that are in each other, and that are separate, and one with an open part
    Surface closed = surfMerge(surfMerge(surfMakeBox({-10,10,-8,8,-6,6}), surfMakeBox({4,14,-3,3,-3,3})), surfMakeBox({18,24,-5,5,-4,4}));
    Surface inner  = surfMakeBox({-6,-1,-3,3,-3,3});
    inner.flipNormalsOfFaces();
    closed = surfMerge(closed, inner);

    for (int type = 0; type < 3; type++) {
        INFO("type: ", type);
        Surface surf = (type == 1) ? surfMerge(closed, makeOpenBox(4)) : closed;
        if (type == 2) surf.make2D(); else surf.make3D();

        Image<int8_t> mask;
        std::vector<std::vector<std::vector<std::vector<int>>>> grid;
        REQUIRE(mapSurface2Image(&surf, &mask, 0.7f, NULL, &grid, MASK_WITH_BOUNDARY));

        closed.prepIglAABBTree();
        int wrong = 0, inside = 0, boundary = 0, unordered = 0;
        for (int64_t n = 0; n < mask.numel; n++) {
            int64_t ijk[3];
            float   p[3];
            mask.ind2sub(n, ijk[0], ijk[1], ijk[2]);
            mask.to_xyz(n, p);
            const auto& faces = grid[ijk[0]][ijk[1]][ijk[2]];
            const int expected = !faces.empty() ? BOUNDARY : (((type != 2) && closed.isPointInside_basedOnWindingNumber(p)) ? INSIDE : OUTSIDE);
            wrong     += (mask.data[n] != expected);
            inside    += (mask.data[n] == INSIDE);
            boundary  += (mask.data[n] == BOUNDARY);
            unordered += !std::is_sorted(faces.begin(), faces.end());
        }
        CHECK(wrong     == 0);
        CHECK(unordered == 0);
        CHECK(boundary  > 1000);
        CHECK((inside > 1000) == (type != 2));
    }
}

TEST_CASE("fast inside test gives the same results")
{
    Surface box = surfMakeBox({-10,10,-8,8,-6,6});

    // Points can be in several parts at once
    Surface overlapping = surfMerge(surfMerge(box, surfMakeBox({-3,15,-3,3,-3,3})), surfMerge(makeSphere(7, 64), surfMakeBox({10,14,-8,8,-6,6})));

    // Normals point inwards
    Surface flipped = box;
    flipped.flipNormalsOfFaces();

    // A box with a hole inside, and a separate box with normals that point inwards
    Surface hole = surfMakeBox({-5,5,-5,5,-4,4}), away = surfMakeBox({12,20,-8,8,-6,6});
    hole.flipNormalsOfFaces();
    away.flipNormalsOfFaces();
    Surface hollow = surfMerge(surfMerge(box, hole), away);

    Surface open = surfMerge(box, makeOpenBox());
    Surface sheet = box;
    sheet.make2D();

    std::mt19937 gen(1);
    std::normal_distribution<float> normal(0, 1);
    auto same = [](double a, double b) {return (a == b) || (std::isnan(a) && std::isnan(b));};

    const std::vector<std::pair<std::string,Surface*>> surfaces = {{"box", &box}, {"overlapping", &overlapping}, {"flipped", &flipped}, {"hollow", &hollow}, {"open", &open}, {"2D", &sheet}};
    for (const auto& [name, original] : surfaces) for (float gridRes : {1.0f, 2.5f}) for (bool useGrid : {false, true}) {

        const std::string surfaceName = name;
        INFO("surface: ", surfaceName, ", grid ", gridRes, ", points on a grid: ", useGrid);

        Surface surf = *original;
        surf.enablePointCheck(gridRes);
        Surface fast = surf;
        fast.useFastInsideTest(true);

        // Many of the points on the grid are exactly on the faces, the edges and the corners
        auto move = [&](Point3D p, float scale) {
            for (float& x : p) {
                x += scale*normal(gen);
                if (useGrid) x = std::round(x*2)/2;
            }
            return p;
        };

        int different = 0, inside = 0, crossing = 0;
        const int repeats = 100;
        for (int repeat = 0; repeat < repeats; repeat++) {
            Surface::LastPoint lastPoint;
            Point3D beg = move({0,0,0}, 6);
            for (int n = 0; n < 50; n++) {
                Point3D end = move(beg, (n % 10 == 0) ? 4 : 0.7f);
                LineSegment seg;
                seg.beg = beg.data();
                seg.end = end.data();
                vec3sub(seg.dir, seg.end, seg.beg);
                seg.len = norm(seg.dir);
                if (seg.len == 0) continue;
                normalize(seg.dir);

                const auto [aBeg, aEnd, aDist, aFace, aOut, aTrans] = surf.intersectSegment(&seg);
                const auto [bBeg, bEnd, bDist, bFace, bOut, bTrans] = fast.intersectSegment(&seg, (repeat % 4 == 0) ? NULL : &lastPoint);
                different += !((aBeg == bBeg) && (aEnd == bEnd) && same(aDist, bDist) && (aFace == bFace) && (aOut == bOut) && same(aTrans, bTrans));
                different += (surf.isPointInside(end.data()) != fast.isPointInside(end.data())) || (surf.isCloserThan(end.data(), 0.3f) != fast.isCloserThan(end.data(), 0.3f));
                inside    += aEnd;
                crossing  += !std::isnan(aDist);
                beg = end;
            }
        }
        CHECK(different == 0);
        CHECK(crossing > 100);
        if ((original == &box) || (original == &overlapping)) CHECK(inside > 500);
    }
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
