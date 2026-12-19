#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("tracking");

// An FOD image where all the fibers go along x
static void writeFOD(const std::string& fname)
{
    const int order = 8;
    std::vector<Point3D> dirs = {{1,0,0}};
    std::vector<std::vector<float>> B;
    SH_basis(B, dirs, order, true);

    Image<float> fod;
    makeImage(fod, 20, 10, 10, getNumberOfSHCoeffs(order, true));
    int c = 0;
    for (int l = 0; l <= order; l += 2) {
        for (int m = -l; m <= l; m++, c++) {
            const float value = B[0][c] * std::exp(-0.02f*l*(l+1)); // Smoothed, so there are no large negative values
            for (int64_t k = 0; k < 10; k++) for (int64_t j = 0; j < 10; j++) for (int64_t i = 0; i < 20; i++)
                *fod.at(i,j,k,c) = value;
        }
    }
    REQUIRE(fod.write(fname));
}

static Tractogram track(const std::string& fod, int count)
{
    Trekker trekker("ptt");
    trekker.numberOfThreads(2);
    trekker.fod(fod);
    REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
    trekker.seed_count(count);
    trekker.stepSize(0.1);
    trekker.minRadiusOfCurvature(5.0);
    trekker.minDataSupport(0.1);
    REQUIRE(trekker.pathway_minLength(5));
    REQUIRE(trekker.pathway_maxLength(100));
    REQUIRE(trekker.run());
    Tractogram out = TRACKER::getTractogram();
    CHECK(trekker.pathway_remove(TRACKER::getPathway().getSeedRuleInd())); // Rules are global, so they stay after Trekker is deleted
    return out;
}

TEST_CASE("streamlines follow the FOD")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    for (int repeat = 0; repeat < 2; repeat++) { // Nothing should be left from the previous run
        Tractogram t = track(dir / "fod.nii.gz", 20);
        REQUIRE(t.size() > 10);
        CHECK(t.size() <= 20);

        int wrongLength = 0, outside = 0;
        double alongX = 0;
        for (auto& s : t) {
            const float length = getStreamlineLength(s);
            if ((length < 4.9f) || (length > 100.1f)) wrongLength++;
            alongX += std::fabs(s.back()[0] - s.front()[0]) / dist(s.back(), s.front());
            for (auto& p : s)
                if ((p[0] < -2) || (p[0] > 20) || (p[1] < -2) || (p[1] > 10) || (p[2] < -2) || (p[2] > 10)) outside++; // -2 because of the bug in linear interpolation, see test_image.cpp
        }
        CHECK(wrongLength == 0);
        CHECK(outside     == 0);
        CHECK(alongX/t.size() > 0.8); // On average, mostly along x
    }
}

TEST_CASE("memory: seed index field")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    for (int repeat = 0; repeat < 2; repeat++) {
        Trekker trekker("ptt");
        trekker.numberOfThreads(2);
        trekker.fod(dir / "fod.nii.gz");
        REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
        trekker.seed_count(10);
        trekker.saveSeedIndex(true);
        REQUIRE(trekker.run());
        const Tractogram& tractogram = TRACKER::getTractogram();
        int*** field = reinterpret_cast<int***>(TRACKER::getSeedIndexField().data);
        REQUIRE(field != nullptr);
        for (std::size_t s = 0; s < tractogram.size(); s++) {
            int seedCount = 0;
            for (std::size_t p = 0; p < tractogram[s].size(); p++) seedCount += field[s][p][0];
            CHECK(seedCount == 1); // Only the seed point is marked
        }
        trekker.saveSeedIndex(false);
        CHECK(trekker.pathway_remove(TRACKER::getPathway().getSeedRuleInd()));
    }
}

TEST_CASE("the seed can be removed")
{
    Trekker trekker("ptt");
    REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
    CHECK(trekker.pathway_remove(TRACKER::getPathway().getSeedRuleInd()));
}

TEST_CASE("the seed can't be replaced")
{
    Trekker trekker("ptt");
    REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
    CHECK_FALSE(trekker.pathway_addSeed({"missing.vtk"}));
}

TEST_CASE("memory: tracking")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    checkNoLeak([&]() { track(dir / "fod.nii.gz", 5); });
}

TEST_SUITE_END();
