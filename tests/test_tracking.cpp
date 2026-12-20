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
                if ((p[0] < -1) || (p[0] > 20) || (p[1] < -1) || (p[1] > 10) || (p[2] < -1) || (p[2] > 10)) outside++;
        }
        CHECK(wrongLength == 0);
        CHECK(outside     == 0);
        CHECK(alongX/t.size() > 0.8); // On average, mostly along x
    }
}

TEST_CASE("parameters change with the superbias where it is not NAN")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    // Superbias is 1 where x is smaller than 13.5, and then 0 until x is 16.5. It is NAN elsewhere.
    Image<float> bias, peaks;
    makeImage(bias,  20, 10, 10);
    makeImage(peaks, 20, 10, 10, 3);
    for (int64_t k = 0; k < 10; k++) for (int64_t j = 0; j < 10; j++) for (int64_t i = 0; i < 20; i++) {
        *bias.at(i,j,k)    = (i < 14) ? 1 : ((i < 17) ? 0 : NAN);
        *peaks.at(i,j,k,0) = 1;
    }
    REQUIRE(bias.write (dir / "bias.nii.gz"));
    REQUIRE(peaks.write(dir / "peaks.nii.gz"));

    auto maxX = [&](float atDeepWM)->float {
        Trekker trekker("ptt");
        trekker.superpeaks    (dir / "peaks.nii.gz");
        trekker.superbias     (dir / "bias.nii.gz");
        REQUIRE(trekker.superParam("minDataSupport", 0.1f, atDeepWM));
        REQUIRE_FALSE(trekker.superParam("samplingQuality", 1, 2));
        Tractogram t = track(dir / "fod.nii.gz", 20);
        REQUIRE(t.size() > 10);
        float out = 0;
        for (auto& s : t) for (auto& p : s) out = std::max(out, p[0]);
        TRACKER::params_ptt.clear();
        return out;
    };

    // Voxels that are NAN are not used for interpolation
    Params_PTT params;
    params.img_bias = new Image<float>(dir / "bias.nii.gz");
    params.img_bias->setKeepNaN(true);
    REQUIRE(params.img_bias->read());
    auto superbias = [&](float x)->float { float p[3] = {x,5,5}; return params.getSuperbias(p); };
    CHECK(superbias(13)    == 1);
    CHECK(superbias(13.5f) == Approx(0.5));
    CHECK(superbias(16.4f) == 0);
    CHECK(std::isnan(superbias(16.6f)));
    CHECK(superbias(-0.4f) == 1);
    CHECK(std::isnan(superbias(-0.6f)));

    CHECK(maxX(0.1f) > 17);     // Streamlines enter the part where superbias is NAN
    CHECK(maxX(100)  < 14.5f);  // Streamlines stop where the superbias is small
}

TEST_CASE("very short superpeaks are used")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    Image<float> bias, peaks;
    makeImage(bias,  20, 10, 10);
    makeImage(peaks, 20, 10, 10, 3);
    for (int64_t n = 0; n < bias.numel; n++) bias.data[n] = 1;
    REQUIRE(bias.write(dir / "bias.nii.gz"));

    // Peaks are very short within thin gyri
    for (int64_t n = 0; n < peaks.numel; n++) peaks.data[n] = (n < peaks.voxCnt) ? 1e-10f : 0;
    REQUIRE(peaks.write(dir / "peaks.nii.gz"));

    Trekker trekker("ptt");
    trekker.superpeaks(dir / "peaks.nii.gz");
    trekker.superbias (dir / "bias.nii.gz");
    trekker.idleTimeLimit(1);
    Tractogram t = track(dir / "fod.nii.gz", 20);
    CHECK(t.size() > 10);
    TRACKER::params_ptt.clear();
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
