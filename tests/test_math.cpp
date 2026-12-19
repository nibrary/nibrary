#include "helpers.h"
#include "math/rotation.h"
#include "math/sphericalHarmonics_aux.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("math");

TEST_CASE("vector operations")
{
    const float x[3] = {1,0,0}, y[3] = {0,1,0};
    float z[3];
    cross(z, x, y);
    checkPoint({z[0],z[1],z[2]}, 0, 0, 1);
    CHECK(dot(x, y)          == Approx(0));
    CHECK(distS2(x, y)       == Approx(PI/2));
    CHECK(dist(x, y)         == Approx(SQRT2));
    CHECK(squared_dist(x, y) == Approx(2));

    float v[3] = {3,0,4};
    CHECK(norm(v) == Approx(5));
    normalize(v);
    checkPoint({v[0],v[1],v[2]}, 0.6f, 0, 0.8f);

    const float o[3] = {0,0,0};
    CHECK(angle(o, x, y) == Approx(PI/2)); // Angle at the first point

    CHECK(getSign(-2.5f) == -1);
    CHECK(getSign(0)     ==  0);
    CHECK(getSign(7u)    ==  1);
    CHECK(rad2deg(PI)     == Approx(180));
    CHECK(deg2rad(180.0)  == Approx(PI));
}

TEST_CASE("inverseAffine")
{
    const float M[4][4] = {{0,-2,0,5}, {3,0,1,-1}, {0,0,4,2}, {0,0,0,1}};
    float Q[4][4];
    REQUIRE(inverseAffine(M, Q));

    Point3D p = {1.5f,-2,7};
    applyTransform(p, M);
    applyTransform(p, Q);
    checkPoint(p, 1.5f, -2, 7);

    const float singular[4][4] = {{1,0,0,0}, {2,0,0,0}, {0,0,1,0}, {0,0,0,1}};
    CHECK_FALSE(inverseAffine(singular, Q));
}

TEST_CASE("applyTransform for a list of points")
{
    const float shift[4][4] = {{1,0,0,10}, {0,1,0,20}, {0,0,1,30}, {0,0,0,1}};
    std::vector<Point3D> points = {{1,2,3}};
    applyTransform(points, shift);
    checkPoint(points[0], 11, 22, 33);
}

TEST_CASE("rayTraceVoxel")
{
    int    voxel[3] = {2,2,2};
    double p[3]     = {2,2,2};
    double t;

    double right[3] = {1,0,0};
    CHECK(rayTraceVoxel(voxel, p, right, t));
    CHECK(t == Approx(0.5));

    double diagonal[3] = {-std::sqrt(0.5), -std::sqrt(0.5), 0};
    CHECK(rayTraceVoxel(voxel, p, diagonal, t));
    CHECK(t == Approx(std::sqrt(0.5)));

    double outside[3] = {0,9,2};
    CHECK_FALSE(rayTraceVoxel(voxel, outside, right, t));
    CHECK(std::isnan(t));
}

TEST_CASE("rotations")
{
    // 90 degrees around z moves x to y
    float axis[3] = {0,0,1}, x[3] = {1,0,0}, out[3];
    float R[3][4], q[4];

    axisangle2Rotation(axis, PI/2, R);
    rotate(out, x, R);
    checkPoint({out[0],out[1],out[2]}, 0, 1, 0);

    axisangle2Quaternion(axis, PI/2, q);
    rotateWithQuaternion(out, x, q);
    checkPoint({out[0],out[1],out[2]}, 0, 1, 0);

    rotateWithAxisAngle(out, x, axis, PI/2);
    checkPoint({out[0],out[1],out[2]}, 0, 1, 0);
}

TEST_CASE("inverseRotation")
{
    float axis[3] = {0,0,1}, out[3] = {0,1,0};
    float R[3][4], invR[3][4];
    axisangle2Rotation(axis, PI/2, R);
    inverseRotation(R, invR);
    float back[3];
    rotate(back, out, invR);
    checkPoint({back[0],back[1],back[2]}, 1, 0, 0);
}

TEST_CASE("random rotations are the same when they are converted to quaternions and back")
{
    RandomDoer random;
    for (int n = 0; n < 200; n++) {
        float R[3][4], q[4], R2[3][4];
        random.getARandomRotationMatrix(R);
        rotation2Quaternion(R, q);
        quaternion2Rotation(q, R2);
        float maxDiff = 0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                maxDiff = std::max(maxDiff, std::fabs(R[i][j]-R2[i][j]));
            }
        CHECK(maxDiff < 1e-4f);
    }
}

TEST_CASE("random points are inside the requested shapes")
{
    RandomDoer random;
    float p[3], a[3] = {0,0,0}, b[3] = {2,0,0}, c[3] = {0,2,0}, bb[6] = {-1,1,5,6,-3,-2};
    int wrong = 0;
    for (int n = 0; n < 1000; n++) {
        random.getARandomPointWithinSphere(p, 2);
        if (norm(p) >= 2) wrong++;

        random.getARandomPointWithinTriangle(p, a, b, c);
        if ((p[0] < -1e-5f) || (p[1] < -1e-5f) || (p[0]+p[1] > 2+1e-5f) || (p[2] != 0)) wrong++;

        random.getARandomPointWithinBoundingBox(p, bb);
        for (int i = 0; i < 3; i++) if ((p[i] < bb[2*i]) || (p[i] > bb[2*i+1])) wrong++;

        random.getAUnitRandomVector(p);
        if (std::fabs(norm(p)-1) > 1e-5) wrong++;

        float perp[3];
        random.getAUnitRandomPerpVector(perp, p);
        if (std::fabs(dot(perp, p)) > 1e-4) wrong++;
    }
    CHECK(wrong == 0);
}

TEST_CASE("getNRandomPointsWithinBoundingBox")
{
    RandomDoer random;
    float bb[6] = {0,1,0,1,0,1};
    std::vector<float*> points;
    random.getNRandomPointsWithinBoundingBox(points, bb, 10);
    CHECK(points.size() == 10);
    for (auto p : points) delete[] p;
}

TEST_CASE("gaussian1D integrates to 1")
{
    double sum = 0;
    for (double x = -10; x <= 10; x += 0.01) sum += gaussian1D(x, 1.5)*0.01;
    CHECK(sum == Approx(1).epsilon(1e-4));
    CHECK(gaussian3D(0.7, 1.5) == Approx(gaussian3D_var(0.7, 2.25)));

    Gaussian3D_evaluator_4squaredDist G(9, 1.5, 10000);
    CHECK(G.eval(4) == Approx(gaussian3D(2.0, 1.5)).epsilon(1e-3)); // Input is squared distance
}

TEST_CASE("number of spherical harmonics coefficients")
{
    CHECK(getNumberOfSHCoeffs(8, true)  == 45);
    CHECK(getNumberOfSHCoeffs(8, false) == 81);
    for (int order : {0, 2, 4, 8, 12}) {
        INFO("order: ", order);
        if (order > 0) CHECK(getSHOrderFromNumberOfCoeffs(getNumberOfSHCoeffs(order, true)) == std::make_tuple(order, true));
        CHECK(getSHOrderFromNumberOfCoeffs(getNumberOfSHCoeffs(order, false)) == std::make_tuple(order, false));
    }
}

TEST_CASE("spherical harmonics are orthonormal")
{
    // Points with equal areas, along a spiral
    const int N = 20000;
    std::vector<Point3D> dirs;
    for (int n = 0; n < N; n++) {
        const double z   = 1 - (2.0*n+1)/N;
        const double phi = n*PI*(3-std::sqrt(5.0));
        const double r   = std::sqrt(1-z*z);
        dirs.push_back({float(r*std::cos(phi)), float(r*std::sin(phi)), float(z)});
    }

    for (bool ignoreOdd : {true, false}) {
        std::vector<std::vector<float>> B;
        SH_basis(B, dirs, 4, ignoreOdd);
        REQUIRE(B.size() == dirs.size());
        const int M = getNumberOfSHCoeffs(4, ignoreOdd);
        double maxError = 0;
        for (int a = 0; a < M; a++)
            for (int b = 0; b < M; b++) {
                double sum = 0;
                for (int n = 0; n < N; n++) sum += double(B[n][a])*double(B[n][b]);
                sum *= 4*PI/N;
                maxError = std::max(maxError, std::fabs(sum - ((a == b) ? 1.0 : 0.0)));
            }
        CHECK(maxError < 1e-2);
    }
}

TEST_CASE("SH::toSF has the same values with the basis functions")
{
    const int order = 6;
    SH sh(order, true, XYZ, 4096);
    REQUIRE(sh.getCoeffCount() == 28);

    RandomDoer random;
    std::vector<float> coeffs;
    for (int n = 0; n < 28; n++) coeffs.push_back(random.uniform_m1_p1());

    double maxError = 0;
    for (int n = 0; n < 100; n++) {
        Point3D dir;
        random.getAUnitRandomVector(dir.data());
        std::vector<Point3D> dirs = {dir};
        std::vector<std::vector<float>> B;
        SH_basis(B, dirs, order, true);
        double expected = 0;
        for (int c = 0; c < 28; c++) expected += B[0][c]*coeffs[c];
        expected = std::max(expected, 0.0); // toSF never returns negative values
        maxError = std::max(maxError, std::fabs(expected - sh.toSF(coeffs.data(), dir.data())));
    }
    CHECK(maxError < 0.05);
}

TEST_CASE("order of directions")
{
    float v[3] = {1,2,3};
    reorientFun("xYZ")(v);
    checkPoint({v[0],v[1],v[2]}, -1, 2, 3);

    float w[3] = {1,2,3};
    reorientFun("ZXY")(w);
    checkPoint({w[0],w[1],w[2]}, 3, 1, 2);
}

TEST_CASE("spherical function index returns the closest direction")
{
    SF::init(false, 15);
    auto& coords = SF::getSFCoords();
    REQUIRE(coords.size() > 100);
    int wrong = 0;
    for (std::size_t n = 0; n < coords.size(); n++) {
        Point3D c = coords[n];
        if (distS2(coords[SF::coordinate2index(c.data())], c) > 0.1) wrong++;
    }
    CHECK(wrong == 0);
    SF::clean();
    CHECK(SF::getSFCoords().empty());
}

TEST_CASE("3D neighbors")
{
    CHECK(get3DNeighbors(CONN6).size()  == 6);
    CHECK(get3DNeighbors(CONN18).size() == 18);

}

TEST_CASE("CONN27 doesn't include the voxel itself")
{
    auto N = get3DNeighbors(CONN27);
    std::set<std::vector<int>> unique(N.begin(), N.end());
    CHECK(unique.size() == N.size());
    CHECK(unique.count({0,0,0}) == 0);
    CHECK(unique.size() == 26);
}

TEST_CASE("Clusterer finds separate groups")
{
    RandomDoer random;
    std::vector<Eigen::VectorXf> points;
    for (int n = 0; n < 300; n++) {
        Eigen::VectorXf p(2);
        p << 20.0f*(n%3) + random.uniform_m05_p05(), random.uniform_m05_p05();
        points.push_back(p);
    }

    Clusterer clusterer(2, 5);
    clusterer.process(points);
    clusterer.updateCenters();
    auto centers = clusterer.getClusterCenters();
    REQUIRE(centers.size() == 3);

    std::sort(centers.begin(), centers.end(), [](const auto& a, const auto& b) { return a(0) < b(0); });
    for (int n = 0; n < 3; n++) {
        CHECK(std::fabs(centers[n](0) - 20.0f*n) < 0.5f);
        CHECK(std::fabs(centers[n](1))           < 0.5f);
    }
}

TEST_CASE("point cloud alignment finds the transform that was applied")
{
    Eigen::MatrixXf source = Eigen::MatrixXf::Random(50, 3);

    ND_Transformation transform(3);
    const float a = 0.5f;
    transform.Linear << std::cos(a), -std::sin(a), 0,  std::sin(a), std::cos(a), 0,  0, 0, 1;
    transform.Translation << 1, -2, 3;

    SUBCASE("rigid") {
        Eigen::MatrixXf target = transform.apply(source);
        CHECK((alignSimilarity(source, target).apply(source) - target).norm() < 1e-3f);
    }
    SUBCASE("similarity") {
        transform.Linear *= 2.5f;
        Eigen::MatrixXf target = transform.apply(source);
        CHECK((alignSimilarity(source, target, true).apply(source)  - target).norm() < 1e-3f);
        CHECK((alignSimilarity(source, target, false).apply(source) - target).norm() > 1);
    }
    SUBCASE("affine") {
        transform.Linear(0,1) += 0.7f;
        transform.Linear(2,2)  = 3;
        Eigen::MatrixXf target = transform.apply(source);
        CHECK((alignAffine(source, target).apply(source) - target).norm() < 1e-2f);
    }
}

TEST_CASE("memory: math classes")
{
    SUBCASE("RandomDoer") { checkNoLeak([]() { RandomDoer r; r.init_uniform_int(5); r.uniform_int(); }); }
    SUBCASE("SH")         { checkNoLeak([]() { SH sh(4, true); }); }
    SUBCASE("SF")         { checkNoLeak([]() { SF::init(true, 9); SF::init(false, 9); SF::clean(); }); }
    SUBCASE("Clusterer")  {
        checkNoLeak([]() {
            Clusterer clusterer(2, 1);
            clusterer.process({Eigen::VectorXf::Zero(2), Eigen::VectorXf::Constant(2, 9)});
            clusterer.updateCenters();
        });
    }
}

TEST_CASE("memory: init_uniform_int can be called again")
{
    checkNoLeak([]() { RandomDoer r; r.init_uniform_int(5); r.init_uniform_int(9); });
}

TEST_SUITE_END();
