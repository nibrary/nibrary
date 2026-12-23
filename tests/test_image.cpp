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

// All linear interpolators are compared with the sum of the 8 corners, for both orders of the data in the memory
TEST_CASE_TEMPLATE("linear interpolation of random values", T, float, double, uint8_t)
{
    for (bool valuesFirst : {false, true}) {
        INFO("values first: ", valuesFirst);
        Image<T> img;
        makeImage(img, 5, 6, 7, 20);
        if (valuesFirst) {
            int order[7] = {3,0,1,2,4,5,6};
            img.indexData(order);
        }
        std::mt19937 gen(1);
        for (int64_t n = 0; n < img.numel; n++) img.data[n] = T(gen() % 200);

        double worst = 0;
        for (int n = 0; n < 500; n++) {
            // Some points are at voxel centers
            double p[3];
            for (int d = 0; d < 3; d++) p[d] = (n % 5) ? (gen() % 1000) * (img.imgDims[d]-1) / 1000.0 : double(gen() % (img.imgDims[d]-1));
            float pf[3] = {float(p[0]), float(p[1]), float(p[2])}, allf[20];
            double all[20];
            img(p,  all);
            img(pf, allf);
            for (int64_t t = 0; t < 20; t++) {
                double expected = 0;
                for (int c = 0; c < 8; c++) {
                    int64_t ijk[3];
                    double  weight = 1;
                    for (int d = 0; d < 3; d++) {
                        const int64_t low = int64_t(p[d]);
                        ijk[d]  = low + ((c >> d) & 1);
                        weight *= ((c >> d) & 1) ? p[d]-low : 1-(p[d]-low);
                    }
                    expected += weight * double(*img.at(ijk[0],ijk[1],ijk[2],t));
                }
                for (double val : {all[t], double(allf[t]), img(p,t), double(img(pf,t))}) worst = std::max(worst, std::fabs(val-expected));
                if (t == 0) worst = std::max({worst, std::fabs(img(p)-expected), std::fabs(double(img(pf))-expected)});
                if (n % 5 == 0) CHECK(allf[t] == float(expected)); // exact
            }
        }
        CHECK(worst < 1e-3);
    }
}

TEST_CASE("interpolation can ignore NAN values")
{
    Image<float> img;
    makeImage(img, 5, 6, 7);
    for (int64_t n = 0; n < img.numel; n++) img.data[n] = n % 11;

    auto interp = [&](float x, float y, float z)->float { float p[3] = {x,y,z}; return img.interpIgnoringNaN(p); };

    // Same as the normal interpolation when there is no NAN
    float p[3] = {1.3f,2.6f,3.2f};
    CHECK(interp(1.3f,2.6f,3.2f) == Approx(img(p)));

    *img.at(2,2,2) = 4;
    *img.at(3,2,2) = 8;
    *img.at(4,2,2) = NAN;
    CHECK(interp(2.25f,2,2) == 5);
    CHECK(interp(3.4f,2,2)  == 8);          // Only the voxel that is not NAN is used
    CHECK(std::isnan(interp(3.6f,2,2)));    // The closest voxel is NAN

    // Outside of the image starts half a voxel away from the last voxel
    *img.at(0,2,2) = 3;
    CHECK(interp(-0.4f,2,2) == 3);
    CHECK(std::isnan(interp(-0.6f,2,2)));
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

TEST_CASE("NAN values are only kept if this is asked")
{
    Image<float> img;
    makeRamp(img);
    img.data[3] = NAN;
    img.data[4] = INFINITY;
    TempDir dir;
    const std::string fname = dir / "nan.nii.gz";
    REQUIRE(img.write(fname));

    Image<float> ordinary(fname);
    REQUIRE(ordinary.read());
    CHECK(ordinary.data[3] == 0);
    CHECK(ordinary.data[4] == 0);

    Image<float> kept(fname);
    kept.setKeepNaN(true);
    REQUIRE(kept.read());
    CHECK(std::isnan(kept.data[3]));
    CHECK(std::isinf(kept.data[4]));

    int wrong = 0;
    for (int64_t n = 5; n < img.numel; n++)
        if (kept.data[n] != img.data[n]) wrong++;
    CHECK(wrong == 0);

    // Integers can't be NAN
    Image<int> integers(fname);
    integers.setKeepNaN(true);
    REQUIRE(integers.read());
    CHECK(integers.data[3] == 0);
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
    for (int64_t k = 0; k < img.imgDims[2]; k++)
        for (int64_t j = 0; j < img.imgDims[1]; j++)
            for (int64_t i = 0; i < img.imgDims[0]; i++)
                maxDiff = std::max(maxDiff, std::fabs(*img.at(i,j,k) - *out.at(i,j,k)));
    CHECK(maxDiff < 1e-4f);
}

TEST_CASE("linear interpolation is the same at the two ends of the image")
{
    Image<float> img;
    makeImage(img, 5, 5, 5, 2);
    for (int64_t n = 0; n < img.numel; n++) img.data[n] = 1;

    // All the functions should give the same value
    auto at = [&](int axis, float x) {
        float  p[3]  = {2,2,2}, all[2];
        double pd[3] = {2,2,2};
        p[axis] = x; pd[axis] = x;
        const float out = img(p);
        img(p, all);
        CHECK(img(p,1)   == Approx(out));
        CHECK(all[0]     == Approx(out));
        CHECK(all[1]     == Approx(out));
        CHECK(img(pd)    == Approx(out));
        return out;
    };

    for (int axis = 0; axis < 3; axis++) {
        CHECK(at(axis,0) == Approx(1));
        CHECK(at(axis,4) == Approx(1));
        for (float d : {0.25f, 0.5f, 0.75f}) {
            CHECK(at(axis,-d)   == Approx(1-d));
            CHECK(at(axis,4+d)  == Approx(1-d));
        }
        for (float d : {1.0f, 1.001f, 1.5f, 1.999f, 2.5f, 100.0f}) {
            CHECK(at(axis,-d)  == 0);
            CHECK(at(axis,4+d) == 0);
        }
    }

    // Values on the last slices don't depend on the value outside the image
    const float nan = std::numeric_limits<float>::quiet_NaN();
    img.setOutsideVal(nan);
    float corner[3] = {4,4,4}, outside[3] = {2,2,9}, all[2] = {0,0};
    CHECK(img(corner) == 1);
    img(outside, all);
    CHECK(std::isnan(all[0]));
    CHECK(std::isnan(all[1]));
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

TEST_CASE("imgPad with a padding value")
{
    Image<float> img, out;
    makeImage(img, 2, 2, 2);
    for (int n = 0; n < 8; n++) img.data[n] = n + 1;

    imgPad(&out, &img, {1,0,0,0,0,2}, 2.5f);
    CHECK(out.imgDims[0] == 3);
    CHECK(out.imgDims[1] == 2);
    CHECK(out.imgDims[2] == 4);
    CHECK(*out.at(0,0,0) == 2.5f);
    CHECK(*out.at(1,0,0) == 1);
    CHECK(*out.at(2,1,1) == 8);
    CHECK(*out.at(2,1,3) == 2.5f);

    imgPad(&out, &img, {1,1,1}, float(NAN));
    CHECK(std::isnan(*out.at(0,0,0)));
    CHECK(*out.at(1,1,1) == 1);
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

TEST_CASE("smoothing of spherical functions doesn't depend on the lengths of the directions")
{
    TempDir dir;
    Image<float> img;
    makeImage(img, 2, 2, 2, 3);
    for (int64_t n = 0; n < 8; n++) img.data[img.sub2ind(n%2, (n/2)%2, n/4, 0)] = 1;
    REQUIRE(img.write(dir / "sf.nii"));

    // First two directions are 10 degrees apart. The last one is 90 degrees from the first one.
    for (float scale : {1.0f, 3.0f, 0.1f}) {
        std::string text;
        for (auto& d : std::vector<std::vector<float>>{{1,0,0}, {0.9848078f,0.1736482f,0}, {0,0,1}})
            text += std::to_string(d[0]*scale) + " " + std::to_string(d[1]*scale) + " " + std::to_string(d[2]*scale) + "\n";
        writeText(dir / "dirs.txt", text);
        SF_Image sf(dir / "sf.nii", dir / "dirs.txt", true);
        REQUIRE(sf.read());
        sf.smooth(20);
        CHECK(sf.data[sf.sub2ind(1,1,1,0)] == Approx(0.5));
        CHECK(sf.data[sf.sub2ind(1,1,1,1)] == Approx(0.5));
        CHECK(sf.data[sf.sub2ind(1,1,1,2)] == Approx(0));
    }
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

TEST_CASE("images with the same name are not mixed")
{
    TempDir dir;

    auto writeConstant = [&](const std::string& fname, int value) {
        Image<int> img;
        makeImage(img, 4, 5, 6);
        for (int64_t n = 0; n < img.numel; n++) img.data[n] = value;
        REQUIRE(img.write(fname));
    };

    auto check = [&](const std::string& fname, int value) {
        INFO(fname);
        Image<int> img(fname);
        REQUIRE(img.read());
        REQUIRE(img.numel == 120);
        CHECK(img.data[0]   == value);
        CHECK(img.data[119] == value);
    };

    writeConstant(dir / "img.nii.gz", 1);
    check(dir / "img.nii.gz", 1);
    writeConstant(dir / "img.nii", 2);
    check(dir / "img.nii.gz", 1);
    check(dir / "img.nii",    2);
}

TEST_SUITE_END();
