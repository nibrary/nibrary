#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("image");

// Values change linearly, so linear interpolation should be exact
static float ramp(float i, float j, float k) { return 1 + 2*i - 3*j + 0.5f*k; }

static void makeRamp(Image<float>& img, int64_t nx = 5, int64_t ny = 6, int64_t nz = 7)
{
    makeImage(img, nx, ny, nz);
    for (int64_t k = 0; k < nz; k++)
        for (int64_t j = 0; j < ny; j++)
            for (int64_t i = 0; i < nx; i++)
                *img.at(i,j,k) = ramp(i,j,k);
}

TEST_CASE("dimensions and indices")
{
    Image<int> img;
    makeImage(img, 3, 4, 5, 2);
    CHECK(img.numberOfDimensions == 4);
    CHECK(img.voxCnt == 60);
    CHECK(img.valCnt == 2);
    CHECK(img.numel  == 120);

    int wrong = 0;
    for (int64_t n = 0; n < img.numel; n++) {
        int64_t sub[7];
        img.ind2sub(n, sub);
        if (img.sub2ind(sub) != n) wrong++;
        if (img.sub2ind(sub[0],sub[1],sub[2],sub[3]) != n) wrong++;
    }
    CHECK(wrong == 0);

    CHECK(img.isInside(int32_t(2), int32_t(3), int32_t(4)));
    CHECK_FALSE(img.isInside(int32_t(3), int32_t(0), int32_t(0)));
    CHECK_FALSE(img.isInside(int32_t(0), int32_t(-1), int32_t(0)));
    CHECK(img.at(int64_t(0), int64_t(0), int64_t(5)) == nullptr);
}

TEST_CASE("image and real coordinates")
{
    Image<float> img;
    const int64_t imgDims[7]    = {10,11,12,1,1,1,1};
    const float   pixDims[7]    = {2,2,2,1,1,1,1};
    const float   ijk2xyz[3][4] = {{0,-2,0,20}, {2,0,0,-5}, {0,0,2,1}}; // Rotated 90 degrees around z
    img.create(3, imgDims, pixDims, ijk2xyz, false);

    float ijk[3] = {1,2,3}, xyz[3], back[3];
    img.to_xyz(ijk, xyz);
    checkPoint({xyz[0],xyz[1],xyz[2]}, 16, -3, 7);
    img.to_ijk(xyz, back);
    checkPoint({back[0],back[1],back[2]}, 1, 2, 3);

    int32_t voxel[3];
    xyz[2] += 0.9f; // Still in the same voxel
    img.to_ijk(xyz, voxel);
    CHECK(voxel[2] == 3);
    xyz[2] += 0.2f;
    img.to_ijk(xyz, voxel);
    CHECK(voxel[2] == 4);
}

TEST_CASE("interpolation")
{
    Image<float> img;
    makeRamp(img);
    img.setOutsideVal(-99);

    float p[3] = {1.25f, 2.5f, 3.75f};

    img.setInterpolationMethod(LINEAR);
    CHECK(img(p) == Approx(ramp(1.25f,2.5f,3.75f)));

    img.setInterpolationMethod(NEAREST);
    float q[3] = {1.25f, 2.6f, 3.75f};
    CHECK(img(q) == Approx(ramp(1,3,4)));

    float outside[3] = {1, 2, 30};
    for (auto method : {NEAREST, LINEAR, CUBIC}) {
        img.setInterpolationMethod(method);
        float center[3] = {2,2,3};
        CHECK(img(center)  == Approx(ramp(2,2,3))); // Voxel centers keep their values
        CHECK(img(outside) == Approx(-99));
    }
}

TEST_CASE("values outside the image")
{
    Image<float> img;
    makeRamp(img);
    img.setOutsideVal(7);
    CHECK(img(int64_t(-1), int64_t(0), int64_t(0)) == 7);
    CHECK(img(int64_t(1),  int64_t(1), int64_t(1)) == Approx(ramp(1,1,1)));
}

TEST_CASE("all values of a voxel can be read together")
{
    Image<float> img;
    makeImage(img, 2, 2, 2, 3);
    int order[7] = {3,0,1,2,4,5,6}; // Values of a voxel have to be next to each other for this
    img.indexData(order);
    for (int64_t t = 0; t < 3; t++) *img.at(1,0,1,t) = 10 + t;

    float out[3] = {-1,-1,-1};
    img(int64_t(1), int64_t(0), int64_t(1), out);
    checkPoint({out[0],out[1],out[2]}, 10, 11, 12);
}

TEST_CASE("copies are independent from the original")
{
    Image<float> img;
    makeRamp(img);

    Image<float> copied(img);
    Image<float> assigned;
    makeImage(assigned, 2, 2, 2);
    assigned = img;
    Image<int> converted;
    converted = img;

    img.data[0] = 1000;

    CHECK(copied.numel      == img.numel);
    CHECK(copied.data[0]    == 1);
    CHECK(copied.data[7]    == img.data[7]);
    CHECK(assigned.numel    == img.numel);
    CHECK(assigned.data[0]  == 1);
    CHECK(converted.data[0] == 1);
    CHECK(converted.data[1] == 3);
}

TEST_CASE("an image can be assigned to itself")
{
    Image<float> img;
    makeRamp(img);
    Image<float>& same = img;
    img = same;
    CHECK(img.data[0] == 1);
    CHECK(img.data[1] == 3);
}

TEST_CASE("createFromBoundingBox covers the box")
{
    Image<float> img;
    img.createFromBoundingBox(3, std::vector<float>{-5,5,0,20,1,4}, 0.5f, true);
    CHECK(img.imgDims[0] >= 20);
    CHECK(img.imgDims[1] >= 40);
    CHECK(img.imgDims[2] >= 6);
    float corner[3] = {-4.9f,19.9f,3.9f};
    int32_t ijk[3];
    img.to_ijk(corner, ijk);
    CHECK(img.isInside(ijk));
}

TEST_CASE("changing the data order keeps the values")
{
    Image<float> img;
    makeImage(img, 3, 4, 5, 2);
    for (int64_t n = 0; n < img.numel; n++) img.data[n] = n;
    Image<float> original(img);

    int order[7] = {3,0,1,2,4,5,6};
    img.indexData(order);

    CHECK(img.sub2ind(0,0,0,1) == 1); // 4th dimension runs first
    int wrong = 0;
    for (int64_t i = 0; i < 3; i++) for (int64_t j = 0; j < 4; j++) for (int64_t k = 0; k < 5; k++) for (int64_t t = 0; t < 2; t++)
        if (*img.at(i,j,k,t) != *original.at(i,j,k,t)) wrong++;
    CHECK(wrong == 0);
}

template<typename T>
static void checkWriteAndRead(const std::string& fname)
{
    Image<T> img;
    const int64_t imgDims[7]    = {3,4,5,2,1,1,1};
    const float   pixDims[7]    = {1.5f,1.5f,1.5f,1,1,1,1};
    const float   ijk2xyz[3][4] = {{-1.5f,0,0,10}, {0,1.5f,0,-20}, {0,0,1.5f,30}};
    img.create(4, imgDims, pixDims, ijk2xyz, true);
    for (int64_t n = 0; n < img.numel; n++) img.data[n] = static_cast<T>(n % 100);
    REQUIRE(img.write(fname));

    Image<T> read(fname);
    REQUIRE(read.read());
    REQUIRE(read.numel == img.numel);
    for (int i = 0; i < 4; i++) CHECK(read.imgDims[i] == imgDims[i]);
    for (int i = 0; i < 3; i++) {
        CHECK(read.pixDims[i] == Approx(1.5));
        for (int j = 0; j < 4; j++) CHECK(read.ijk2xyz[i][j] == Approx(ijk2xyz[i][j]));
    }
    int wrong = 0;
    for (int64_t n = 0; n < img.numel; n++) if (read.data[n] != img.data[n]) wrong++;
    CHECK(wrong == 0);
}

TEST_CASE("images are the same after they are written and read")
{
    TempDir dir;
    for (const std::string ext : {".nii", ".nii.gz", ".mgh", ".mgz"}) {
        INFO("extension: ", ext);
        checkWriteAndRead<float>  (dir / ("float"   + ext));
        checkWriteAndRead<int>    (dir / ("int"     + ext));
        checkWriteAndRead<int16_t>(dir / ("int16"   + ext));
        checkWriteAndRead<uint8_t>(dir / ("uint8"   + ext));
    }
    for (const std::string ext : {".nii", ".nii.gz"}) {
        INFO("extension: ", ext);
        checkWriteAndRead<double> (dir / ("double"  + ext));
        checkWriteAndRead<int8_t> (dir / ("int8"    + ext));
        checkWriteAndRead<uint32_t>(dir / ("uint32" + ext));
    }
}

TEST_CASE("values are converted to the type of the image that reads them")
{
    TempDir dir;
    Image<float> img;
    makeRamp(img);
    REQUIRE(img.write(dir / "ramp.nii.gz"));

    Image<int> read(dir / "ramp.nii.gz");
    REQUIRE(read.read());
    CHECK(read.inputDataType == FLOAT32_DT);
    CHECK(read.data[1] == 3);
}

TEST_CASE("files that can't be read")
{
    TempDir dir;
    Image<float> missing(dir / "missing.nii.gz");
    CHECK_FALSE(missing.read());

    writeText(dir / "text.nii", "This is not an image");
    Image<float> text(dir / "text.nii");
    CHECK_FALSE(text.read());
}

TEST_CASE("image math")
{
    Image<float> a, b, out;
    makeRamp(a);
    makeRamp(b);

    imgAdd (out, a, b);    CHECK(out.data[1] == Approx(6));
    imgMult(out, a, b);    CHECK(out.data[1] == Approx(9));
    imgSub (a, b);         CHECK(a.data[1]   == Approx(0));
    imgAdd (a, 5);         CHECK(a.data[1]   == Approx(5));
    imgDiv (a, 2);         CHECK(a.data[1]   == Approx(2.5));

    auto [min, max] = imgMinMax(&b);
    CHECK(min == Approx(ramp(0,5,0)));
    CHECK(max == Approx(ramp(4,0,6)));

    imgThresh(b, 3, 5);
    auto [binary, low, high] = isBinary(&b);
    CHECK(binary);
    CHECK(low     == 0);
    CHECK(high    == 1);
    CHECK(b.data[1] == 1); // It was 3
    CHECK(b.data[0] == 0); // It was 1
}

TEST_CASE("getNonZeroIndices")
{
    Image<int> img;
    makeImage(img, 3, 3, 3, 2);
    *img.at(1,2,0,0) = 4;
    *img.at(2,2,2,1) = 4;
    CHECK(getNonZeroIndices(&img).size() == 2);
    CHECK(getNonZeroIndices(&img, 1)     == std::vector<int>{int(img.sub2ind(2,2,2))});
    CHECK(getIndices(&img, 4).size()     == 2);

    Image<int> slice;
    getImageSlice(&slice, &img, 1);
    CHECK(slice.numberOfDimensions == 3);
    CHECK(getNonZeroIndices(&slice) == std::vector<int>{int(slice.sub2ind(2,2,2))});
}

TEST_CASE("imgResample with the same grid gives the same image")
{
    Image<float> img, out;
    makeRamp(img);
    out.createFromTemplate(img, true);
    imgResample(&out, &img);
    float maxDiff = 0;
    for (int64_t k = 0; k < img.imgDims[2]-1; k++) // See the bug below for the last voxels
        for (int64_t j = 0; j < img.imgDims[1]-1; j++)
            for (int64_t i = 0; i < img.imgDims[0]-1; i++)
                maxDiff = std::max(maxDiff, std::fabs(*img.at(i,j,k) - *out.at(i,j,k)));
    CHECK(maxDiff < 1e-4f);
}

// Values at the centers of the last voxels are replaced by the value outside the image, while there is a value for
// the points that are up to two voxels away from the centers of the first voxels
TEST_CASE("BUG: linear interpolation is different at the two ends of the image" * doctest::skip())
{
    Image<float> img;
    makeImage(img, 5, 5, 5);
    for (int64_t n = 0; n < img.numel; n++) img.data[n] = 1;

    auto at = [&](float x) { float p[3] = {x,2,2}; return img(p); };
    CHECK(at(0) == Approx(1));
    CHECK(at(4) == Approx(1));
    CHECK(at(-0.4f) == Approx(at(4.4f)));
    CHECK(at(-1.5f) == 0);
    CHECK(at(5.5f)  == 0);
}

TEST_CASE("imgPad")
{
    Image<int> img;
    makeImage(img, 2, 2, 2);
    for (int n = 0; n < 8; n++) img.data[n] = n + 1;
    imgPad(img, 3);
    CHECK(img.imgDims[0] == 8);
    CHECK(*img.at(0,0,0) == 0);
    CHECK(*img.at(3,3,3) == 1);
    CHECK(*img.at(4,4,4) == 8);

    // The first voxel is still at the same position
    float ijk[3] = {3,3,3}, xyz[3];
    img.to_xyz(ijk, xyz);
    checkPoint({xyz[0],xyz[1],xyz[2]}, 0, 0, 0);
}

static int countNonZero(Image<int>& img) { return int(getNonZeroIndices(&img).size()); }

TEST_CASE("morphological operations")
{
    Image<int> img;
    makeImage(img, 9, 9, 9);
    *img.at(4,4,4) = 1;

    Image<int> cross(img), cube(img);
    imgDilate(cross, CONN6);
    CHECK(countNonZero(cross) == 7);
    imgDilate(cube, CONN27);
    CHECK(countNonZero(cube) == 27);

    CHECK(imgBoundaryVoxels(&cube, CONN6).size() == 26);

    imgErode(cross, CONN6);
    CHECK(countNonZero(cross) == 1);
    CHECK(*cross.at(4,4,4) == 1);
    imgErode(cube, CONN27);
    CHECK(countNonZero(cube) == 1);
}

TEST_CASE("imgConnectedComponents")
{
    Image<int> img;
    makeImage(img, 8, 8, 8);
    *img.at(1,1,1) = *img.at(1,1,2) = *img.at(1,1,3) = 1;
    *img.at(2,2,3) = 1; // Connected to the one above only by a corner
    *img.at(6,6,6) = 1;

    CHECK(std::get<1>(imgConnectedComponents(img, CONN6)).size()  == 4); // The first one is the background
    auto [labels, counts] = imgConnectedComponents(img, CONN27);
    REQUIRE(counts.size() == 3);
    CHECK(counts[*labels.at(1,1,1)] == 4);
    CHECK(counts[*labels.at(6,6,6)] == 1);
    CHECK(*labels.at(2,2,3) == *labels.at(1,1,1));
    CHECK(*labels.at(0,0,0) == 0);
}

TEST_CASE("spherical harmonics and spherical functions")
{
    std::vector<Point3D> dirs;
    RandomDoer random;
    for (int n = 0; n < 300; n++) { Point3D d; random.getAUnitRandomVector(d.data()); dirs.push_back(d); }

    Image<float> sh, sf, back;
    makeImage(sh, 2, 2, 2, 15);
    for (int64_t n = 0; n < sh.numel; n++) sh.data[n] = random.uniform_m1_p1();

    sh2sf(&sf, &sh, dirs);
    REQUIRE(sf.imgDims[3] == 300);

    // Compare with the sum of the basis functions
    std::vector<std::vector<float>> B;
    SH_basis(B, dirs, 4, true);
    double expected = 0;
    for (int c = 0; c < 15; c++) expected += B[17][c] * *sh.at(1,0,1,c);
    CHECK(*sf.at(1,0,1,17) == Approx(expected*4*PI/300).epsilon(1e-3)); // sh2sf multiplies the values with the area of each direction
}

TEST_CASE("isosurface and label2surface")
{
    Image<float> dist;
    makeImage(dist, 30, 30, 30);
    for (int64_t k = 0; k < 30; k++) for (int64_t j = 0; j < 30; j++) for (int64_t i = 0; i < 30; i++)
        *dist.at(i,j,k) = 10 - std::sqrt(float((i-15)*(i-15) + (j-15)*(j-15) + (k-15)*(k-15)));

    Surface sphere;
    REQUIRE(isosurface(&dist, 0, &sphere));
    CHECK(sphere.isClosed());
    sphere.calcArea();
    sphere.calcVolume();
    CHECK(sphere.area   == Approx(4*PI*100).epsilon(0.02));
    CHECK(std::fabs(sphere.volume) == Approx(4.0/3.0*PI*1000).epsilon(0.02));
}

TEST_CASE("memory: nifti images that can't be read")
{
    TempDir dir;
    writeText(dir / "text.nii", "This is not an image");
    Image<int> written;
    makeImage(written, 4, 4, 4);
    REQUIRE(written.write(dir / "cut.nii"));
    std::filesystem::resize_file(dir / "cut.nii", 360);
    checkNoLeak([&]() { Image<int> a(dir / "missing.nii"); a.read(); });
    checkNoLeak([&]() { Image<int> a(dir / "text.nii");    a.read(); });
    checkNoLeak([&]() { Image<int> a(dir / "cut.nii");     a.read(); });
}

TEST_CASE("memory: reading an image again")
{
    TempDir dir;
    Image<float> img;
    makeRamp(img);
    REQUIRE(img.write(dir / "img.nii"));
    checkNoLeak([&]() { Image<int> a(dir / "img.nii"); a.read(); a.read(); });
}

TEST_CASE("memory: images")
{
    TempDir dir;
    Image<float> img;
    makeRamp(img);
    for (const std::string ext : {".nii", ".nii.gz", ".mgz"}) REQUIRE(img.write(dir / ("img" + ext)));

    SUBCASE("create")  { checkNoLeak([&]() { Image<float> a; makeRamp(a); makeRamp(a); a.clear(); makeRamp(a); }); }
    SUBCASE("copy")    { checkNoLeak([&]() { Image<float> a(img); Image<int> b; b = a; b = a; a = img; }); }
    SUBCASE("write")   { checkNoLeak([&]() { for (const std::string ext : {".nii", ".nii.gz", ".mgz"}) img.write(dir / ("out" + ext)); }); }
    SUBCASE("read")    { checkNoLeak([&]() { for (const std::string ext : {".nii", ".nii.gz", ".mgz"}) { Image<int> a(dir / ("img" + ext)); a.read(); } }); }
    SUBCASE("reorder") { checkNoLeak([&]() { Image<float> a(img); int order[7] = {2,1,0,3,4,5,6}; a.indexData(order); }); }
    SUBCASE("isosurface") { checkNoLeak([&]() { Surface s; isosurface(&img, 3, &s); }); }
}

TEST_SUITE_END();
