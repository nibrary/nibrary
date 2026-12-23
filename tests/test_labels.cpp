#include "helpers.h"
#include <set>

using namespace NIBR;

TEST_SUITE_BEGIN("labels");

static void makeGrid(Image<bool>& img, const int64_t* dims)
{
    const float pixDims[3] = {1,1,1};
    const float ijk2xyz[3][4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0}};
    img.create(3, dims, pixDims, ijk2xyz, true);
}

struct Topology { int pieces; int cavities; int tunnels; };

// Pieces are 27-connected, and the outside is 6-connected
template<typename F>
static Topology topology(const int64_t* dims, F inside)
{
    Image<bool> img, outside;
    int64_t imgDims[3] = {dims[0]+2, dims[1]+2, dims[2]+2};
    makeGrid(img, imgDims);
    makeGrid(outside, imgDims);

    // Voxels are cubes that share their faces, edges and corners. Euler number = corners - edges + faces - cubes
    std::set<std::array<int64_t,3>> parts;
    for (int64_t n = 0; n < img.voxCnt; n++) {
        int64_t i,j,k;
        img.ind2sub(n,i,j,k);
        const bool isEdge = (i==0) || (j==0) || (k==0) || (i==imgDims[0]-1) || (j==imgDims[1]-1) || (k==imgDims[2]-1);
        img.data[n]     = !isEdge && inside(i-1,j-1,k-1);
        outside.data[n] = !img.data[n];
        if (!img.data[n]) continue;
        for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int z = 0; z < 3; z++) parts.insert({2*i+x, 2*j+y, 2*k+z});
    }
    int euler = 0;
    for (const auto& p : parts) euler += ((p[0] + p[1] + p[2]) % 2 == 0) ? 1 : -1;

    Topology t;
    t.pieces   = int(std::get<1>(imgConnectedComponents(img,    CONN27)).size()) - 1;
    t.cavities = int(std::get<1>(imgConnectedComponents(outside,CONN6 )).size()) - 2;
    t.tunnels  = t.pieces + t.cavities - euler;
    return t;
}

static Topology topology(Image<bool>& img)
{
    return topology(img.imgDims, [&](int64_t i, int64_t j, int64_t k) { return bool(img.data[img.sub2ind(i,j,k)]); });
}

static void checkTopology(const Topology& t, int pieces, int cavities, int tunnels)
{
    CHECK(t.pieces   == pieces);
    CHECK(t.cavities == cavities);
    CHECK(t.tunnels  == tunnels);
}

template<typename F>
static void fill(Image<bool>& img, F f)
{
    int64_t dims[3] = {11,11,11};
    makeGrid(img, dims);
    for (int64_t n = 0; n < img.voxCnt; n++) {
        int64_t i,j,k;
        img.ind2sub(n,i,j,k);
        img.data[n] = f(i-5,j-5,k-5);
    }
}

static int count(Image<bool>& img)
{
    int c = 0;
    for (int64_t n = 0; n < img.voxCnt; n++) c += img.data[n];
    return c;
}

TEST_CASE("peeling does not change the topology")
{
    Image<bool> mask, keep;
    Image<float> order;
    auto cube  = [](int64_t x, int64_t y, int64_t z) { return std::max({std::abs(x),std::abs(y),std::abs(z)}) <= 5; }; // Touches the edges of the image
    auto ring  = [](int64_t x, int64_t y, int64_t z) { return (z == 0) && (std::max(std::abs(x),std::abs(y)) == 3); };
    auto shell = [](int64_t x, int64_t y, int64_t z) { return std::max({std::abs(x),std::abs(y),std::abs(z)}) == 3; };

    fill(mask, cube);
    order.createFromTemplate(mask, true);

    SUBCASE("a cube becomes a single voxel")
    {
        fill(keep, [](int64_t, int64_t, int64_t) { return false; });
        REQUIRE(imgPeel(mask, keep, order));
        CHECK(count(mask) == 1);
    }

    SUBCASE("a ring is closed with a membrane")
    {
        fill(keep, ring);
        checkTopology(topology(keep), 1, 0, 1);
        for (int64_t n = 0; n < order.voxCnt; n++) { int64_t i,j,k; order.ind2sub(n,i,j,k); order.data[n] = -float(std::abs(k-5)); }
        REQUIRE(imgPeel(mask, keep, order));
        checkTopology(topology(mask), 1, 0, 0);
        CHECK(count(mask) > count(keep));
        CHECK(count(mask) < 60); // 24 voxels of the ring, and around 25 to close it
    }

    SUBCASE("a cavity is filled")
    {
        fill(keep, shell);
        checkTopology(topology(keep), 1, 1, 0);
        REQUIRE(imgPeel(mask, keep, order));
        checkTopology(topology(mask), 1, 0, 0);
        CHECK(count(mask) == 7*7*7);
    }

    SUBCASE("separate pieces are joined")
    {
        fill(keep, [](int64_t x, int64_t y, int64_t z) { return (std::abs(x) == 4) && (y == 0) && (z == 0); });
        for (int64_t n = 0; n < order.voxCnt; n++) { int64_t i,j,k; order.ind2sub(n,i,j,k); order.data[n] = -float(std::abs(j-5) + std::abs(k-5)); }
        REQUIRE(imgPeel(mask, keep, order));
        checkTopology(topology(mask), 1, 0, 0);
        CHECK(count(mask) == 9);
    }

    SUBCASE("tunnels and cavities of the mask stay")
    {
        fill(keep, [](int64_t, int64_t, int64_t) { return false; });
        fill(mask, ring);
        REQUIRE(imgPeel(mask, keep, order));
        checkTopology(topology(mask), 1, 0, 1);
        fill(mask, shell);
        REQUIRE(imgPeel(mask, keep, order));
        checkTopology(topology(mask), 1, 1, 0);
    }

    SUBCASE("voxels with large order values stay when there is a choice")
    {
        fill(keep, [](int64_t, int64_t, int64_t) { return false; });
        for (int64_t n = 0; n < order.voxCnt; n++) { int64_t i,j,k; order.ind2sub(n,i,j,k); order.data[n] = float(i); }
        REQUIRE(imgPeel(mask, keep, order));
        REQUIRE(count(mask) == 1);
        for (int64_t n = 0; n < mask.voxCnt; n++) if (mask.data[n]) CHECK(order.data[n] == 10);
    }

    SUBCASE("dimensions must match")
    {
        int64_t dims[3] = {5,5,5};
        makeGrid(keep, dims);
        CHECK_FALSE(imgPeel(mask, keep, order));
    }
}

TEST_CASE("growing does not change the topology")
{
    Image<bool> mask, limit;
    Image<float> order;
    fill(mask,  [](int64_t x, int64_t y, int64_t z) { return (x == 3) && (y == 0) && (z == 0); });
    order.createFromTemplate(mask, true);

    SUBCASE("a cube is filled")
    {
        fill(limit, [](int64_t, int64_t, int64_t) { return true; });
        REQUIRE(imgGrow(mask, limit, order));
        CHECK(count(mask) == 11*11*11);
    }

    SUBCASE("a ring is not closed")
    {
        fill(limit, [](int64_t x, int64_t y, int64_t z) { return (z == 0) && (std::max(std::abs(x),std::abs(y)) == 3); });
        REQUIRE(imgGrow(mask, limit, order));
        checkTopology(topology(mask), 1, 0, 0);
        CHECK(count(mask) < count(limit));
        CHECK(count(mask) >= count(limit) - 2);
    }
}

TEST_CASE("defects of a mask are removed")
{
    // A thick ring with a thin part at x < 0, a cavity, and a separate voxel
    Image<bool> mask;
    Image<float> order;
    fill(mask, [](int64_t x, int64_t y, int64_t z) {
        if ((x ==  4) && (y == 0) && (z == 0)) return false;
        if ((x == -5) && (y == 5) && (z == 5)) return true;
        const int64_t r = std::max(std::abs(x),std::abs(y));
        if ((x < 0) && (y == 0)) return (r == 4) && (z == 0);
        return (r >= 3) && (std::abs(z) <= 1);
    });
    order.createFromTemplate(mask, true);
    for (int64_t n = 0; n < order.voxCnt; n++) { int64_t i,j,k; order.ind2sub(n,i,j,k); order.data[n] = (i < 5 && j == 5) ? 1 : 2; }

    checkTopology(topology(mask), 2, 1, 1);
    const int before = count(mask);
    REQUIRE(imgMakeSolid(mask, order));
    checkTopology(topology(mask), 1, 0, 0);
    CHECK(count(mask) == before - 1); // Cavity is filled, the separate voxel is removed, and the thin part is cut
    CHECK(mask.data[mask.sub2ind(int64_t(9),int64_t(5),int64_t(5))]);
    CHECK_FALSE(mask.data[mask.sub2ind(int64_t(1),int64_t(5),int64_t(5))]);

    fill(mask, [](int64_t, int64_t, int64_t) { return false; });
    CHECK(imgMakeSolid(mask, order));
    CHECK(count(mask) == 0);
}

struct Labels {
    Image<int8_t> label;
    Image<float>  dist, depth;
    bool          success = false;

    // Cortex covers the mesh except where x > open
    Labels(Surface surf, float open, float minSup, float maxSup)
    {
        std::vector<int> cortex;
        for (int n = 0; n < surf.nv; n++) cortex.push_back(surf.vertices[n][0] <= open);
        SurfaceField  field = surf.makeVertField("cortex", cortex);
        Image<int8_t> noTemplate;
        Surface       openWm, openDeepWm;
        success = wmSurf2wmLabel(label, dist, depth, false, openWm, openDeepWm, surf, field, noTemplate, 1, 5, 1, minSup, maxSup);
        surf.clearField(field);
    }

    bool isDeep(int64_t i, int64_t j, int64_t k) { return label.data[label.sub2ind(i,j,k)] == WM_DEEP; }
    Topology deep() { return topology(label.imgDims, [&](int64_t i, int64_t j, int64_t k) { return isDeep(i,j,k); }); }

    bool touchesOutside(int64_t n)
    {
        int64_t i,j,k;
        label.ind2sub(n,i,j,k);
        for (const auto& o : N6) if (!label.isInside(i+o[0],j+o[1],k+o[2]) || (label.data[label.sub2ind(i+o[0],j+o[1],k+o[2])] == OUTSIDE)) return true;
        return false;
    }
};

TEST_CASE("minimum thickness of superficial white matter is used")
{
    // All voxels in a sphere have the same large depth, so here only the minimum thickness makes superficial white matter
    for (float minSup : {2.0f, 4.0f}) {
        Labels wm(makeSphere(12, 64), 100, minSup, 1);
        REQUIRE(wm.success);
        int tooClose = 0, deep = 0, superficial = 0;
        for (int64_t n = 0; n < wm.label.voxCnt; n++) {
            if (wm.label.data[n] == WM_DEEP)        { deep++; tooClose += (wm.dist.data[n] <= minSup); }
            if (wm.label.data[n] == WM_SUPERFICIAL) { superficial++; }
        }
        INFO("minimum thickness ", minSup);
        CHECK(tooClose == 0);
        CHECK(superficial > 0);
        CHECK(deep == doctest::Approx(4.0/3.0*PI*std::pow(12-minSup,3)).epsilon(0.1));
        checkTopology(wm.deep(), 1, 0, 0);
    }
}

TEST_CASE("white matter depth is the biggest sphere that includes the voxel")
{
    // Many voxels in a box have the same distance to the surface
    Labels wm(surfMakeBox({-10,10,-10,10,-5,5}), 100, 1, 3);
    REQUIRE(wm.success);

    int wrong = 0, inside = 0;
    for (int64_t n = 0; n < wm.label.voxCnt; n++) {
        if (wm.dist.data[n] <= 0) continue;
        inside++;
        float p[3], q[3], depth = 0;
        wm.label.to_xyz(n,p);
        for (int64_t m = 0; m < wm.label.voxCnt; m++) {
            if (wm.dist.data[m] <= depth) continue;
            wm.label.to_xyz(m,q);
            if (dist(p,q) <= wm.dist.data[m]) depth = wm.dist.data[m];
        }
        wrong += std::fabs(depth - wm.depth.data[n]) > 1e-3;
    }
    CHECK(inside > 3000);
    CHECK(wrong == 0);
}

TEST_CASE("deep white matter has no holes, and covers the open part of the surface")
{
    for (float open : {3.0f, 6.0f, 9.0f}) {

        // Rough edge for the open part
        Surface surf = makeSphere(12, 96);
        Labels wm(surf, open, 1, 3);
        REQUIRE(wm.success);
        INFO("open above ", open);
        checkTopology(wm.deep(), 1, 0, 0);

        int exposed = 0, sheet = 0;
        for (int64_t n = 0; n < wm.label.voxCnt; n++) {
            exposed += (wm.label.data[n] == WM_SUPERFICIAL) && wm.touchesOutside(n);
            sheet   += (wm.label.data[n] == WM_DEEP)        && wm.touchesOutside(n);
        }
        CHECK(exposed == 0);
        CHECK(sheet > 0);
    }
}

TEST_CASE("deep white matter has no holes when the mask has")
{
    // A thick letter C, with ends that are closer than a voxel. So they touch each other in the mask, which makes a tunnel.
    Surface surf = makeSphere(1, 96);
    for (int n = 0; n < surf.nv; n++) {
        float* v = surf.vertices[n];
        const float s     = std::sqrt(v[1]*v[1] + v[2]*v[2]);
        const float thick = (s > 0) ? 4*std::min(1.0f, 100*(1-std::fabs(v[0])))/s : 0;
        const float angle = v[0]*float(PI)*0.995f + 0.35f; // Oblique, so the gap misses some voxel centers
        const float r     = 10 + thick*v[1];
        const float z     = -thick*v[2]; // Keeps the normals outwards
        v[0] = r*std::cos(angle);
        v[1] = r*std::sin(angle);
        v[2] = z;
    }
    Labels wm(surf, 100, 0.5f, 1);
    REQUIRE(wm.success);
    const Topology mask = topology(wm.label.imgDims, [&](int64_t i, int64_t j, int64_t k) {
        const int8_t v = wm.label.data[wm.label.sub2ind(i,j,k)];
        return (v > OUTSIDE) && (v < WM_BOUNDARY);
    });
    REQUIRE(mask.pieces == 1);
    REQUIRE(mask.tunnels > 0);
    checkTopology(wm.deep(), 1, 0, 0);
}

TEST_CASE("thick parts of white matter are deep, and they are connected when the part between them is thin")
{
    // Two balls with 9 mm radius, and a 4 mm thick neck between them
    Surface surf = makeSphere(1, 96);
    for (int n = 0; n < surf.nv; n++) {
        float* v = surf.vertices[n];
        const float s = std::sqrt(v[1]*v[1] + v[2]*v[2]);
        const float x = 21*v[0];
        const float c = std::fabs(x) - 12;
        const float r = (std::fabs(x) > 12) ? std::sqrt(std::max(0.0f, 81-c*c)) : std::max(2.0f, std::sqrt(std::max(0.0f, 81-c*c)));
        v[0]  = x;
        v[1] *= (s > 0) ? r/s : 0;
        v[2] *= (s > 0) ? r/s : 0;
    }
    Labels wm(surf, 100, 1, 4);
    REQUIRE(wm.success);
    checkTopology(wm.deep(), 1, 0, 0);

    int left = 0, right = 0, neck = 0, neckSuperficial = 0;
    for (int64_t n = 0; n < wm.label.voxCnt; n++) {
        float p[3];
        wm.label.to_xyz(n,p);
        const bool deep = wm.label.data[n] == WM_DEEP;
        if (p[0] < -6) left  += deep;
        if (p[0] >  6) right += deep;
        if (std::fabs(p[0]) < 1.5f) {
            neck            += deep;
            neckSuperficial += (wm.label.data[n] > WM_DEEP) && (wm.label.data[n] < WM_BOUNDARY);
        }
    }
    CHECK(left  > 500);
    CHECK(right > 500);
    CHECK(neck  > 0);
    CHECK(neckSuperficial > 3*neck);
}

TEST_CASE("deep white matter of a ball matches the exact solution")
{
    // The map is u(r) = 1 - (R*sinh(r/L))/(r*sinh(R/L)) in a ball with radius R, where L is the maximum thickness
    const double R = 14, L = 5;
    double r = R; // Radius of deep white matter
    while (1 - (R*std::sinh(r/L))/(r*std::sinh(R/L)) < 0.21) r -= 0.001;

    Labels wm(makeSphere(R, 96), 100, 1, L);
    REQUIRE(wm.success);
    int deep = 0;
    for (int64_t n = 0; n < wm.label.voxCnt; n++) deep += (wm.label.data[n] == WM_DEEP);
    CHECK(deep == doctest::Approx(4.0/3.0*PI*r*r*r).epsilon(0.03));
}

TEST_CASE("thin white matter is superficial")
{
    Labels thin (surfMakeBox({-15,15,-15,15,-2,2}), 100, 1, 4);
    Labels thick(surfMakeBox({-15,15,-15,15,-6,6}), 100, 1, 4);
    REQUIRE(thin.success);
    REQUIRE(thick.success);

    auto countDeep = [](Labels& wm)->int { int c = 0; for (int64_t n = 0; n < wm.label.voxCnt; n++) c += (wm.label.data[n] == WM_DEEP); return c; };
    CHECK(countDeep(thin)  == 1); // Deep WM is never empty
    CHECK(countDeep(thick) > 1000);
}

TEST_CASE("superpeaks are correct at the tip of a thin gyrus")
{
    // Gyrus is 3 voxels thick and 25 voxels long. It is on top of deep white matter, and it is symmetric around i=10 and j=10.
    Image<int8_t> label;
    makeImage(label, 21, 21, 36);
    auto inGyrus = [](int64_t i, int64_t j, int64_t k)->bool { return (std::abs(i-10) <= 1) && (std::abs(j-10) <= 6) && (k >= 5) && (k < 30); };
    for (int64_t n = 0; n < label.voxCnt; n++) {
        int64_t i,j,k;
        label.ind2sub(n,i,j,k);
        const bool deep = (std::abs(i-10) <= 8) && (std::abs(j-10) <= 8) && (k >= 2) && (k < 5);
        label.data[n]   = inGyrus(i,j,k) ? WM_SUPERFICIAL : (deep ? WM_DEEP : 0);
    }

    Image<double> solution;
    Image<float>  peaks;
    REQUIRE(superpeaks(label, solution, peaks));

    int empty = 0, wrongRange = 0;
    for (int64_t n = 0; n < label.voxCnt; n++) {
        int64_t i,j,k;
        label.ind2sub(n,i,j,k);
        const float peak[3] = {*peaks.at(i,j,k,0), *peaks.at(i,j,k,1), *peaks.at(i,j,k,2)};
        if (inGyrus(i,j,k)) {
            empty      += (norm(peak) == 0);
            wrongRange += !((solution.data[n] > 0) && (solution.data[n] <= 1));
        } else {
            CHECK(norm(peak) == 0);
        }
    }
    CHECK(empty      == 0);
    CHECK(wrongRange == 0);

    // In the middle of the gyrus, peaks point from deep white matter to the tip, even though they get much shorter
    for (int64_t k = 5; k < 29; k++) {
        INFO("k = ", k);
        const float peak[3] = {*peaks.at(10,10,k,0), *peaks.at(10,10,k,1), *peaks.at(10,10,k,2)};
        CHECK(peak[2] / norm(peak) > 0.999);
    }
    CHECK(*peaks.at(10,10,5,2)  > 1e-2f);
    CHECK(*peaks.at(10,10,28,2) < 1e-7f);
}

TEST_CASE("superbias is 1 on the surface")
{
    // Between two spheres with the radii a and b, the solution is (1/a-1/r)/(1/a-1/b). Peaks are along the radius.
    const double a = 6, b = 10;
    const float  c = 13; // Center of the spheres
    Surface sphere = makeSphere(b, 96);
    for (int v = 0; v < sphere.nv; v++) for (int i = 0; i < 3; i++) sphere.vertices[v][i] += c;

    Image<int8_t> label;
    makeImage(label, 27, 27, 27);
    for (int64_t n = 0; n < label.voxCnt; n++) label.data[n] = 0;

    mapSurface2Image(&sphere,&label,0,NULL,NULL,ONLY_BOUNDARY);
    for (int64_t n = 0; n < label.voxCnt; n++) {
        float p[3];
        label.to_xyz(n,p);
        for (int i = 0; i < 3; i++) p[i] -= c;
        const double r = norm(p);
        label.data[n] = (r <= a) ? WM_DEEP : ((r < b) ? WM_SUPERFICIAL : (label.data[n] ? WM_BOUNDARY : 0));
    }

    auto meanOnSurface = [&](Image<double>& solution)->double {
        double sum = 0;
        for (int v = 0; v < sphere.nv; v++) sum += solution(sphere.vertices[v]);
        return sum/sphere.nv;
    };

    Image<double> solution, solutionNoSurf;
    Image<float>  peaks, peaksNoSurf;
    REQUIRE(superpeaks(label, solution, peaks, &sphere));
    REQUIRE(superpeaks(label, solutionNoSurf, peaksNoSurf));
    CHECK(meanOnSurface(solution)       == doctest::Approx(1).epsilon(0.01));
    CHECK(meanOnSurface(solutionNoSurf) <  0.9);

    float smallest = 2, largest = 0;
    for (int v = 0; v < sphere.nv; v++) {
        const float val = solution(sphere.vertices[v]);
        smallest = std::min(smallest,val);
        largest  = std::max(largest, val);
    }
    CHECK(smallest > 0.95f);
    CHECK(largest  < 1.05f);

    int    wrongPeak = 0;
    double maxError  = 0;
    for (int64_t n = 0; n < label.voxCnt; n++) {
        if (label.data[n] <= WM_DEEP) continue;
        int64_t i,j,k;
        float   p[3];
        label.ind2sub(n,i,j,k);
        label.to_xyz(n,p);
        for (int d = 0; d < 3; d++) p[d] -= c;
        const double r       = norm(p);
        const float  peak[3] = {*peaks.at(i,j,k,0), *peaks.at(i,j,k,1), *peaks.at(i,j,k,2)};
        if (r < 8) continue; // Deep white matter is made of voxels, so the solution is not exact next to it
        wrongPeak += !((p[0]*peak[0] + p[1]*peak[1] + p[2]*peak[2]) / (r*norm(peak)) > 0.998);
        if (r < b) maxError = std::max(maxError, std::fabs(solution.data[n] - (1/a-1/r)/(1/a-1/b)));
        if (label.data[n] == WM_BOUNDARY) CHECK(solution.data[n] >= 1);
    }
    CHECK(wrongPeak == 0);
    CHECK(maxError  <  0.06);
}

TEST_CASE("superpeaks are extended to gray matter")
{
    const float c = 15; // Center of the spheres
    const float b = 8;  // Radius of white matter

    Surface wm = makeSphere(b, 48);
    for (int v = 0; v < wm.nv; v++) for (int i = 0; i < 3; i++) wm.vertices[v][i] += c;

    // There is no cortex below z = -4
    std::vector<int> cortex;
    for (int v = 0; v < wm.nv; v++) cortex.push_back(wm.vertices[v][2] > c-4);
    SurfaceField cortexLabels = wm.makeVertField("cortex", cortex);

    Image<int8_t> wmLabel;
    Image<float>  wmPeaks;
    makeImage(wmLabel, 31, 31, 31);
    const int64_t peakDims[4]   = {31,31,31,3};
    const float   peakPixDims[4] = {1,1,1,1};
    wmPeaks.create(4, peakDims, peakPixDims, wmLabel.ijk2xyz, true);

    auto radius = [&](int64_t n, float* p)->float {
        wmLabel.to_xyz(n,p);
        for (int i = 0; i < 3; i++) p[i] -= c;
        return norm(p);
    };

    // Peaks are along z in white matter, and their length is 0.1
    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        float p[3];
        const float r = radius(n,p);
        int64_t i,j,k;
        wmLabel.ind2sub(n,i,j,k);
        wmLabel.data[n] = (r <= 4) ? WM_DEEP : ((r < b) ? WM_SUPERFICIAL : 0);
        for (int d = 0; d < 3; d++) *wmPeaks.at(i,j,k,d) = ((d == 2) && (r < b+2)) ? 0.1f : 0.0f;
        if (wmLabel.data[n] == 0) for (int d = 0; d < 3; d++) *wmPeaks.at(i,j,k,d) = 0.0f;
    }

    Surface pial(wm);

    SUBCASE("between two spheres, peaks are along the radius")
    {
        const float thickness = 3;
        for (int v = 0; v < wm.nv; v++) for (int i = 0; i < 3; i++) pial.vertices[v][i] = c + (wm.vertices[v][i]-c)*(b+thickness)/b;

        Image<int8_t> label(wmLabel);
        Image<float>  peaks(wmPeaks);
        REQUIRE(extendSuperpeaksToGM(label, &peaks, wm, pial, cortexLabels));

        int missing = 0, extra = 0, changed = 0, longPeak = 0, gmCount = 0;
        double worst = 1, sum = 0;
        for (int64_t n = 0; n < label.voxCnt; n++) {
            float p[3];
            const float r = radius(n,p);
            int64_t i,j,k;
            label.ind2sub(n,i,j,k);
            const float peak[3] = {*peaks.at(i,j,k,0), *peaks.at(i,j,k,1), *peaks.at(i,j,k,2)};
            if (wmLabel.data[n] != 0) {
                changed += (label.data[n] != wmLabel.data[n]) || (peak[0] != 0) || (peak[1] != 0) || (peak[2] != 0.1f);
                continue;
            }
            const bool isGM = (label.data[n] == WM_CORTICAL_GM);
            gmCount += isGM;
            if ((r > b+0.1f) && (r < b+thickness-0.1f) && (p[2]/r > -0.35f)) missing += !isGM;
            if ((r > b+thickness+0.87f) || (p[2]/r < -0.7f))                 extra   +=  isGM;
            if (isGM) {
                const double cosine = (p[0]*peak[0] + p[1]*peak[1] + p[2]*peak[2]) / (r*norm(peak));
                worst      = std::min(worst,cosine);
                sum       += cosine;
                longPeak  += (norm(peak) > 0.1001f);
            } else {
                changed += (label.data[n] != 0) || (norm(peak) != 0);
            }
        }
        CHECK(gmCount   >  1000);
        CHECK(missing   == 0);
        CHECK(extra     == 0);
        CHECK(changed   == 0);
        CHECK(worst       > 0.98);  // Voxels that are partly outside are not exact
        CHECK(sum/gmCount > 0.999);
        CHECK(longPeak  == 0);

        // Labels are the same without the peaks
        Image<int8_t> labelOnly(wmLabel);
        REQUIRE(extendSuperpeaksToGM(labelOnly, NULL, wm, pial, cortexLabels));
        int different = 0;
        for (int64_t n = 0; n < label.voxCnt; n++) different += (label.data[n] != labelOnly.data[n]);
        CHECK(different == 0);
    }

    SUBCASE("peaks are along the lines between the matching vertices, which can be oblique")
    {
        for (int v = 0; v < wm.nv; v++) pial.vertices[v][0] += 3;

        Image<int8_t> label(wmLabel);
        Image<float>  peaks(wmPeaks);
        REQUIRE(extendSuperpeaksToGM(label, &peaks, wm, pial, cortexLabels));

        int gmCount = 0, wrongPeak = 0;
        for (int64_t n = 0; n < label.voxCnt; n++) {
            if (label.data[n] != WM_CORTICAL_GM) continue;
            int64_t i,j,k;
            label.ind2sub(n,i,j,k);
            gmCount++;
            wrongPeak += !((*peaks.at(i,j,k,0) > 0) && (std::fabs(*peaks.at(i,j,k,1)) < 1e-6f) && (std::fabs(*peaks.at(i,j,k,2)) < 1e-6f));
        }
        CHECK(gmCount   >  300);
        CHECK(wrongPeak == 0);
    }

    SUBCASE("surfaces outside the image, and surfaces that do not match")
    {
        for (int v = 0; v < wm.nv; v++) for (int i = 0; i < 3; i++) pial.vertices[v][i] = c + (wm.vertices[v][i]-c)*3;

        Image<int8_t> label(wmLabel);
        Image<float>  peaks(wmPeaks);
        CHECK(extendSuperpeaksToGM(label, &peaks, wm, pial, cortexLabels));

        Surface other = makeSphere(b+3, 32);
        Image<int8_t> sameLabel(wmLabel);
        CHECK_FALSE(extendSuperpeaksToGM(sameLabel, &peaks, wm, other, cortexLabels));
        int changed = 0;
        for (int64_t n = 0; n < sameLabel.voxCnt; n++) changed += (sameLabel.data[n] != wmLabel.data[n]);
        CHECK(changed == 0);
    }

    wm.clearField(cortexLabels);
}

TEST_CASE("Laplace's equation is solved")
{
    // A line between 0 and 1, a piece without any boundary values, and a single voxel
    Image<double> problem, solution;
    makeImage(problem, 11, 5, 5);
    for (int64_t n = 0; n < problem.numel; n++) problem.data[n] = FDM_EXTERIOR;
    for (int64_t i = 1; i < 10; i++) *problem.at(i,0,0) = FDM_INTERIOR;
    *problem.at(0,0,0)  = 0;
    *problem.at(10,0,0) = 1;
    *problem.at(3,4,4)  = FDM_INTERIOR;
    *problem.at(4,4,4)  = FDM_INTERIOR;
    *problem.at(8,4,4)  = FDM_INTERIOR;

    REQUIRE(FDMsolveLaplacianWithDirichletBC(problem, solution));
    for (int64_t i = 0; i < 11; i++) CHECK(*solution.at(i,0,0) == doctest::Approx(0.1*i).epsilon(1e-10));
    CHECK(*solution.at(3,4,4) == 0);
    CHECK(*solution.at(4,4,4) == 0);
    CHECK(*solution.at(8,4,4) == 0);
    CHECK(std::isnan(*solution.at(5,2,2)));
}

TEST_CASE("Laplace's equation is solved with a boundary between the voxel centers")
{
    // Solution is 0 at x=0.3, and 1 at x=10
    Image<double> problem, solution;
    Image<float>  dist;
    makeImage(problem, 11, 3, 3);
    makeImage(dist,    11, 3, 3);
    for (int64_t n = 0; n < problem.numel; n++) {
        problem.data[n] = FDM_EXTERIOR;
        dist.data[n]    = NAN;
    }
    for (int64_t i = 1; i < 10; i++) *problem.at(i,1,1) = FDM_INTERIOR;
    *problem.at(0,1,1)  = 0;
    *problem.at(10,1,1) = 1;
    *dist.at(0,1,1)     = 0.3f;
    *dist.at(1,1,1)     = 0.7f;

    REQUIRE(FDMsolveLaplacianWithDirichletBC(problem, solution, &dist));
    for (int64_t i = 1; i < 11; i++) CHECK(*solution.at(i,1,1) == doctest::Approx((i-0.3)/9.7).epsilon(1e-6));
}

TEST_CASE("white matter labels do not depend on the number of threads")
{
    Surface box = surfMakeBox({-10,10,-10,10,-5,5});
    auto run = [&](int threads) { ThreadCount t(threads); return Labels(box, 5, 1, 3); };
    Labels a = run(1);
    Labels b = run(8);
    REQUIRE(a.label.voxCnt == b.label.voxCnt);
    int different = 0;
    for (int64_t n = 0; n < a.label.voxCnt; n++) different += (a.label.data[n] != b.label.data[n]) || (a.depth.data[n] != b.depth.data[n]);
    CHECK(different == 0);
}

TEST_CASE("memory: white matter labels")
{
    Surface sphere = makeSphere(6, 24);
    checkNoLeak([&]() { Labels wm(sphere, 3, 1, 2); });
}

TEST_SUITE_END();
