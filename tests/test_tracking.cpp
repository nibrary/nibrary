#include "helpers.h"
#include "dMRI/tractography/algorithms/ptt/algorithm_ptt.h"
#include "dMRI/tractography/algorithms/ptt/ptf.h"
#include "dMRI/tractography/algorithms/ptt/pttCuda.cuh"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("tracking");

// An FOD image where all the fibers go along x
static void writeFOD(const std::string& fname, const std::function<float(int64_t,int64_t,int64_t)>& scale = [](int64_t,int64_t,int64_t) {return 1.0f;})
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
                *fod.at(i,j,k,c) = value * scale(i,j,k);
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

TEST_CASE("highest FOD amplitude around a point")
{
    TempDir dir;
    std::mt19937 gen(1);
    auto random = [&](float from, float to) {return std::uniform_real_distribution<float>(from,to)(gen);};
    writeFOD(dir / "fod.nii.gz", [&](int64_t i, int64_t, int64_t) {return (i < 12) ? random(0,1) : 0;}); // Empty after x = 11

    for (bool isDiscretized : {true, false}) {
        INFO("discretized: ", isDiscretized);
        FOD_Image fod(dir / "fod.nii.gz");
        fod.setdiscretizationFlag(isDiscretized);
        REQUIRE(fod.read());

        int wrong = 0;
        for (int n = 0; n < 20000; n++) {
            float p[3] = {random(-2,21), random(-2,11), random(-2,11)}, q[3], dir1[3] = {random(-1,1), random(-1,1), random(-1,1)}, dir2[3] = {random(-1,1), random(-1,1), random(-1,1)};
            const float radius = random(0,2);
            normalize(dir1);
            normalize(dir2);
            for (int d = 0; d < 3; d++) q[d] = p[d] + radius*dir1[d];
            if (n % 2) {dir2[0] = 1; dir2[1] = dir2[2] = 0;} // The peak is along x
            wrong += fod.getFODamp(q,dir2) > fod.getMaxFODamp(p,radius)*1.0001f;
        }
        CHECK(wrong == 0);

        float empty[3] = {14,5,5}, edge[3] = {12.1f,5,5};
        CHECK(fod.getMaxFODamp(empty,1.5f) == 0);
        CHECK(fod.getMaxFODamp(empty,2.5f) >  0);
        CHECK(fod.getMaxFODamp(edge, 0)    == 0);
        CHECK(fod.getMaxFODamp(edge, 0.2f) >  0);
    }
}

TEST_CASE("seeds are skipped only where tracking can't start")
{
    TempDir dir;
    writeFOD(dir / "half.nii.gz",  [](int64_t i, int64_t, int64_t) {return (i < 11) ? 1.0f : 0.0f;});  // The seed is between x = 9 and x = 11
    writeFOD(dir / "empty.nii.gz", [](int64_t i, int64_t, int64_t) {return (i < 2)  ? 1.0f : 0.0f;});  // The FOD is 0 around the seed

    CHECK(track(dir / "half.nii.gz", 50).size() > 25);

    // Superpeaks are used even if there is no FOD
    Image<float> bias, peaks;
    makeImage(bias,  20, 10, 10);
    makeImage(peaks, 20, 10, 10, 3);
    for (int64_t n = 0; n < bias.numel;  n++) bias.data[n]  = 1;
    for (int64_t n = 0; n < peaks.numel; n++) peaks.data[n] = (n < peaks.voxCnt) ? 1 : 0;
    REQUIRE(bias.write (dir / "bias.nii.gz"));
    REQUIRE(peaks.write(dir / "peaks.nii.gz"));
    {
        Trekker trekker("ptt");
        trekker.superpeaks(dir / "peaks.nii.gz");
        trekker.superbias (dir / "bias.nii.gz");
        trekker.idleTimeLimit(1);
        CHECK(track(dir / "empty.nii.gz", 20).size() > 10);
        TRACKER::params_ptt.clear();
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

// Label of a streamline
static HarpLabel L(int64_t a, int64_t b = 0) {return {{a, b}};}

// Writes a surface that has a box for each HARP region. Streamlines go along x, from the left gray matter to the right.
static void writeHarp(const std::string& fname, HarpRegion middle = HarpRegion::CSF)
{
    const std::vector<std::pair<HarpRegion, std::array<float,6>>> regions = {
        {HarpRegion::LN_GM, {-3, 4,-3,13,-3,13}},
        {HarpRegion::RN_GM, {15,23,-3,13,-3,13}},
        {middle,            {11,12, 5,13,-3,13}}   // About half of the streamlines go through this
    };
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    std::vector<int>                labels;
    for (const auto& r : regions) {
        Surface   box   = surfMakeBox({r.second[0],r.second[1],r.second[2],r.second[3],r.second[4],r.second[5]});
        const int first = int(vertices.size());
        for (int n = 0; n < box.nv; n++) {
            vertices.push_back({box.vertices[n][0], box.vertices[n][1], box.vertices[n][2]});
            labels.push_back(int(r.first));
        }
        for (int n = 0; n < box.nf; n++) faces.push_back({first + box.faces[n][0], first + box.faces[n][1], first + box.faces[n][2]});
    }
    Surface harp(vertices, faces);
    harp.fields.push_back(harp.makeVertField("harp", labels));
    REQUIRE(harp.write(fname));
}

TEST_CASE("HARP is applied during tracking")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    writeHarp(dir / "harp.vtk");

    Harp reference;
    REQUIRE(reference.init(dir / "harp.vtk"));

    Trekker trekker("ptt");
    trekker.numberOfThreads(4);
    trekker.fod(dir / "fod.nii.gz");
    REQUIRE(trekker.pathway_addSeed({"9,5,5,1"}));
    trekker.seed_count(50);
    trekker.stepSize(0.1);
    trekker.minRadiusOfCurvature(5.0);
    trekker.minDataSupport(0.1);
    REQUIRE(trekker.pathway_minLength(1));
    REQUIRE(trekker.pathway_maxLength(100));

    // Labels must be the same as when the streamlines are classified after tracking
    auto countWrongLabels = [&]()->int {
        const Tractogram& t = TRACKER::getTractogram();
        const auto&       l = TRACKER::getHarpLabels();
        if (t.size() != l.size()) return -1;
        int wrong = 0;
        for (std::size_t n = 0; n < t.size(); n++) wrong += (reference.evaluate(t[n]).getLabel() != l[n]);
        return wrong;
    };

    auto countLabel = [&](HarpLabel label)->int { return std::count(TRACKER::getHarpLabels().begin(), TRACKER::getHarpLabels().end(), label); };

    SUBCASE("only the plausible streamlines are kept by default") {
        REQUIRE(trekker.harp(dir / "harp.vtk"));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getTractogram().size() == 50);                   // Only those that are kept are counted
        const auto& kept = TRACKER::getHarpLabels();
        CHECK(std::count_if(kept.begin(), kept.end(), [](HarpLabel label) {return label[0] > 0;}) == 50);
        CHECK(countLabel(L(201, 202)) > 40);      // The others are those that end outside of the regions. They are kept, because this surface doesn't have a background.
        CHECK(countWrongLabels() == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_L1     > 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_L2     == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_UNKEEP == 0);

        // Can be repeated, and turned off
        REQUIRE(trekker.run());
        CHECK(TRACKER::getHarpLabels().size() == 50);
        CHECK(countWrongLabels() == 0);
        REQUIRE(trekker.harp(""));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getTractogram().size() == 50);
        CHECK(TRACKER::getHarpLabels().empty());
        CHECK(TRACKER::getLogger().log_discard_HARP_L1 == 0);
    }

    SUBCASE("selected classes") {
        REQUIRE(trekker.harp(dir / "harp.vtk", "CSF"));
        REQUIRE(trekker.run());
        CHECK(countLabel(L(-2)) == 50);
        CHECK(countWrongLabels() == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_L1     == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_UNKEEP > 0);
    }

    SUBCASE("implausible at level 2") {
        writeHarp(dir / "bs.vtk", HarpRegion::BS);      // Commissural fibers that cross the brain stem
        REQUIRE(trekker.harp(dir / "bs.vtk"));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getLogger().log_discard_HARP_L1     == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_L2     > 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_RULE[10] == TRACKER::getLogger().log_discard_HARP_L2);  // trj7
        CHECK(TRACKER::getLogger().log_discard_HARP_UNKEEP == 0);
    }

    SUBCASE("streamlines are only labelled when all classes are kept") {
        REQUIRE(trekker.harp(dir / "harp.vtk", "all"));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getLogger().log_discard_HARP_L1     == 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_UNKEEP == 0);
        CHECK(countLabel(L(201, 202))         > 0);
        CHECK(countLabel(L(-2)) > 0);
        CHECK(countWrongLabels() == 0);
    }

    SUBCASE("time limit is respected when all streamlines are discarded") {
        trekker.runTimeLimit(1);
        REQUIRE(trekker.harp(dir / "harp.vtk", "BS-BS"));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getTractogram().empty());
        CHECK(TRACKER::getHarpLabels().empty());
        CHECK(TRACKER::getLogger().log_discard_HARP_L1     > 0);
        CHECK(TRACKER::getLogger().log_discard_HARP_UNKEEP > 0);
    }

    SUBCASE("errors") {
        CHECK_FALSE(trekker.harp(dir / "missing.vtk"));
        CHECK_FALSE(TRACKER::getHarp().isReady());
        CHECK_FALSE(trekker.harp(dir / "harp.vtk", "35"));
        CHECK_FALSE(TRACKER::getHarp().isReady());
    }

    CHECK(trekker.pathway_remove(TRACKER::getPathway().getSeedRuleInd()));
}

TEST_CASE("tracking with the files created with prepHarp")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    // Streamlines go along x. White matter is between 4 and 15, and there is gray matter on both sides.
    struct Region {HarpRegion region; float beg; float end;};
    const std::vector<Region> regions = {{HarpRegion::LN_GM, -3, 4}, {HarpRegion::LN_WM, 4, 9}, {HarpRegion::RN_WM, 9, 15}, {HarpRegion::RN_GM, 15, 23}};

    Surface surf;
    std::vector<int> labels;
    for (const auto& r : regions) {
        Surface box = surfMakeBox({r.beg, r.end, -3, 13, -3, 13});
        labels.insert(labels.end(), box.nv, int(r.region));
        surf = surfMerge(surf, box);
    }
    surf.fields.push_back(surf.makeVertField("harp", labels));
    REQUIRE(surf.write(dir / "harp.vtk"));

    // Voxel faces are at the integers
    Image<int> img;
    const int64_t imgDims[7]    = {26, 16, 16, 1, 1, 1, 1};
    const float   pixDims[7]    = {1, 1, 1, 1, 1, 1, 1};
    const float   ijk2xyz[3][4] = {{1,0,0,-2.5f}, {0,1,0,-2.5f}, {0,0,1,-2.5f}};
    img.create(3, imgDims, pixDims, ijk2xyz, true);
    for (int64_t n = 0; n < img.numel; n++) {
        float p[3];
        img.to_xyz(n, p);
        for (const auto& r : regions) if ((p[0] > r.beg) && (p[0] < r.end)) img.data[n] = int(r.region);
    }
    REQUIRE(img.write(dir / "harp.nii.gz"));

    std::vector<bool> useCuda = {false};
#ifdef HAVE_CUDA
    if (PTT_CUDA::isAvailable()) useCuda.push_back(true);
#endif

    for (bool cuda : useCuda) for (const std::string name : {"harp.vtk", "harp.nii.gz"}) {
        for (int options : {0, int(TRACK_INTRACORTICAL)}) {
            INFO(name, ", options ", options, ", CUDA ", cuda);

            Trekker trekker("ptt");
            trekker.numberOfThreads(4);
            REQUIRE(trekker.useCuda(cuda));
            trekker.fod(dir / "fod.nii.gz");
            trekker.stepSize(0.1);
            trekker.minRadiusOfCurvature(5.0);
            trekker.minDataSupport(0.1);
            trekker.seed_count(50);
            REQUIRE(trekker.pathway_maxLength(100));
            trekker.runTimeLimit(cuda ? 10 : 1);     // Starting the GPU can take more than a second
            REQUIRE(trekker.pathway_addSeed({"5,5,5,1"}));   // This is replaced
            REQUIRE(trekker.pathway_harp(dir / name, options));
            REQUIRE(trekker.harp(dir / name));
            REQUIRE(trekker.run());

            const Tractogram& t = TRACKER::getTractogram();
            CHECK(t.size() == 50);
            int outside = 0, atBoundary = 0;
            for (const auto& s : t) {
                for (const auto& p : {s.front(), s.back()}) {
                    outside    += (p[0] > 4.01f) && (p[0] < 14.99f);                                    // Ends must be in the gray matter
                    atBoundary += (std::fabs(p[0] - 4) < 0.02f) || (std::fabs(p[0] - 15) < 0.02f);
                }
            }
            CHECK(outside == 0);
            if (options == 0) CHECK(atBoundary == 100);
            else              CHECK(atBoundary <  50);
            CHECK(TRACKER::getPathway().hasSeed());

            for (int n = int(TRACKER::getPathway().prules.size()); n > 0; n--) REQUIRE(trekker.pathway_remove(n-1)); // Rules are global, so they stay after Trekker is deleted
            trekker.useCuda(false);
        }

        Quiet quiet;
        Trekker trekker("ptt");
        CHECK_FALSE(trekker.pathway_harp(dir / name, TRACK_CRANIAL));
        CHECK_FALSE(trekker.pathway_harp(dir / "missing.vtk"));
    }
}

TEST_CASE("streamlines discarded by the pathway rules of HARP are counted for each HARP rule")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    // On the right, a quarter of the streamlines reach gray matter. Others enter CSF or end in white matter.
    Surface surf;
    std::vector<int> labels;
    for (const auto& [region, box] : std::vector<std::pair<HarpRegion, Surface>>{
        {HarpRegion::LN_GM, surfMakeBox({-3,  4,-3,13,-3,13})},
        {HarpRegion::LN_WM, surfMakeBox({ 4, 30,-3,13,-3,13})},
        {HarpRegion::RN_GM, surfMakeBox({15, 23,-3,13,-3, 5})},
        {HarpRegion::CSF,   surfMakeBox({11, 12, 5,13,-3,13})}}) {
        labels.insert(labels.end(), box.nv, int(region));
        surf = surfMerge(surf, box);
    }
    surf.fields.push_back(surf.makeVertField("harp", labels));
    REQUIRE(surf.write(dir / "harp.vtk"));

    for (const std::string keep : {"plausible", "all"}) {
        INFO(keep);
        Trekker trekker("ptt");
        trekker.numberOfThreads(4);
        trekker.fod(dir / "fod.nii.gz");
        trekker.stepSize(0.1);
        trekker.minRadiusOfCurvature(5.0);
        trekker.minDataSupport(0.1);
        trekker.seed_count(50);
        trekker.runTimeLimit(1);
        REQUIRE(trekker.pathway_harp(dir / "harp.vtk"));
        REQUIRE(trekker.harp(dir / "harp.vtk", keep));
        REQUIRE(trekker.run());
        CHECK(TRACKER::getTractogram().size() == 50);

        const auto& log = TRACKER::getLogger();
        if (keep == "plausible") {
            CHECK(log.log_discard_HARP_RULE[2] > 0);
            CHECK(log.log_discard_HARP_RULE[3] > 0);
            CHECK(log.log_discard_HARP_L1 == log.log_discard_HARP_RULE[2] + log.log_discard_HARP_RULE[3]);
            CHECK(log.log_discard_DISCARD_ROI_REACHED  == 0);
            CHECK(log.log_discard_REQUIRED_ROI_NOT_MET == 0);
        } else {
            CHECK(log.log_discard_HARP_L1      == 0);
            CHECK(log.log_discard_HARP_RULE[2] == 0);
            CHECK(log.log_discard_DISCARD_ROI_REACHED  > 0);
            CHECK(log.log_discard_REQUIRED_ROI_NOT_MET > 0);
        }
        for (int n = int(TRACKER::getPathway().prules.size()); n > 0; n--) REQUIRE(trekker.pathway_remove(n-1)); // Rules are global
    }
}

TEST_CASE("names of HARP rules can be long in the report")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    writeHarp(dir / "harp.vtk");
    const std::string name = "a_rule_with_a_name_that_is_much_longer_than_the_column_of_the_report";
    AddHarpRule add({500, name, {{HarpCheck::ENTERS, {HarpRegion::CSF}}}, "", 1});

    const auto verbose = VERBOSE();
    std::string text;
    {
        CaptureOutput output;
        Trekker trekker("ptt");
        VERBOSE() = VERBOSE_INFO;       // The report is shown only at this level
        trekker.numberOfThreads(4);
        trekker.fod(dir / "fod.nii.gz");
        trekker.stepSize(0.1);
        trekker.minRadiusOfCurvature(5.0);
        trekker.minDataSupport(0.1);
        trekker.seed_count(50);
        const bool isDone = trekker.pathway_addSeed({"9,5,5,1"}) && trekker.harp(dir / "harp.vtk") && trekker.run();
        trekker.pathway_remove(TRACKER::getPathway().getSeedRuleInd());
        VERBOSE() = verbose;
        text = output.text.str();
        REQUIRE(isDone);
    }
    CHECK(text.find("rule 500 (" + name + ")") != std::string::npos);
    CHECK(text.rfind("Success: 50 ") > text.rfind("Discard report"));   // The last report has the final numbers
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

TEST_CASE("both sides are tracked when the best initial curve is used")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    Trekker trekker("ptt");
    trekker.fod(dir / "fod.nii.gz");
    REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
    trekker.seed_count(200);
    trekker.stepSize(0.1);
    trekker.minRadiusOfCurvature(5.0);
    trekker.minDataSupport(0.1);
    trekker.useBestAtInit(true);
    REQUIRE(trekker.run());

    double length = 0;
    const Tractogram t = TRACKER::getTractogram();
    for (auto s : t) length += getStreamlineLength(s);
    trekker.pathway_remove(0);
    TRACKER::params_ptt.clear();

    REQUIRE(t.size() == 200);
    CHECK(length/200 > 18);     // The FOD is 20 mm long
}

TEST_CASE("streamlines that stop at the max length are counted")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    for (bool isOneSided : {false, true})
        for (std::string rule : {"", "require_entry_A", "stop_at_entry_A"}) {
            if (isOneSided && !rule.empty()) continue;
            INFO("one-sided: ", isOneSided, ", rule: ", rule);
            const bool isCut = (rule == "stop_at_entry_A");
            const float maxLength = isOneSided ? 8.05f : (isCut ? 14.05f : 19.05f); // Not a multiple of the step size, so streamlines that end by themselves are shorter
            Trekker trekker("ptt");
            trekker.numberOfThreads(2);
            trekker.fod(dir / "fod.nii.gz");
            REQUIRE(trekker.pathway_addSeed({"10,5,5,4"}));
            if (!rule.empty()) REQUIRE(trekker.pathway_addRule({rule, "16,5,5,2"}));
            trekker.seed_count(200);
            trekker.stepSize(0.1);
            trekker.minRadiusOfCurvature(5.0);
            trekker.minDataSupport(0.1);
            REQUIRE(trekker.pathway_minLength(0));
            REQUIRE(trekker.pathway_oneSided(isOneSided));
            REQUIRE(trekker.pathway_stopAtMax(true));
            REQUIRE(trekker.pathway_maxLength(maxLength));
            REQUIRE(trekker.run());

            std::size_t atMax = 0, tooLong = 0;
            for (auto& s : TRACKER::getTractogram()) {
                const float length = getStreamlineLength(s);
                atMax   += (length > maxLength - 0.001f);
                tooLong += (length > maxLength + 0.001f);
            }
            CHECK(tooLong == 0);
            CHECK(atMax > 0);
            CHECK(atMax < TRACKER::getTractogram().size());
            if (!isCut) CHECK(TRACKER::getLogger().log_success_REACHED_MAXLENGTH_LIMIT.load() == int(atMax)); // Those cut by the rule can have any length

            for (int n = int(TRACKER::getPathway().prules.size()); n > 1; n--) trekker.pathway_remove(n-1);
            trekker.pathway_oneSided(false);
            trekker.pathway_stopAtMax(false);
            CHECK(trekker.pathway_remove(0));
        }
}

TEST_CASE("streamlines don't have repeated points when the first side reaches the max length")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    Trekker trekker("ptt");
    trekker.numberOfThreads(2);
    trekker.fod(dir / "fod.nii.gz");
    REQUIRE(trekker.pathway_addSeed({"10,5,5,2"}));
    trekker.seed_count(200);
    trekker.stepSize(0.1);
    trekker.minRadiusOfCurvature(5.0);
    trekker.minDataSupport(0.1);
    REQUIRE(trekker.pathway_minLength(0));
    REQUIRE(trekker.pathway_stopAtMax(true));
    REQUIRE(trekker.pathway_maxLength(3.05f));
    REQUIRE(trekker.run());

    const Tractogram t = TRACKER::getTractogram();
    REQUIRE(t.size() == 200);
    int repeated = 0, atMax = 0;
    for (auto s : t) {
        for (std::size_t n = 1; n < s.size(); n++) repeated += (s[n] == s[n-1]);
        atMax += std::fabs(getStreamlineLength(s) - 3.05f) < 0.001f;
    }
    CHECK(repeated == 0);
    CHECK(atMax > 150);

    trekker.pathway_stopAtMax(false);
    REQUIRE(trekker.pathway_maxLength(FLT_MAX));
    CHECK(trekker.pathway_remove(0));
}

TEST_CASE("each seed is used once when there are many threads")
{
    std::vector<Point3D> points;
    for (int n = 0; n < 100000; n++) points.push_back({float(n), 0, 0});
    SeedList list;
    REQUIRE(list.setSeed(points));
    list.reset();

    std::vector<std::atomic<int>> used(points.size());
    std::atomic<int> rejected{0};
    MT::MTRUN(points.size() + 1000, [&](const MT::TASK&) {
        float p[3];
        if (list.getSeed(p,0) == SEED_OK) used[int(p[0])]++;
        else                              rejected++;
    });

    CHECK(rejected == 1000);
    CHECK(std::all_of(used.begin(), used.end(), [](const auto& n) {return n == 1;}));
}

// The probe turns around its inner side, which does not move. FODs with odd orders use the direction of that movement.
TEST_CASE("probe radius is the same as the radius of curvature")
{
    TempDir dir;
    Image<float> img;
    makeImage(img, 20, 10, 10, 64);
    for (int64_t n = 0; n < img.numel/64; n++) for (int c = 0; c < 64; c++) *img.at(n,c) = (c == 0) ? 0.5f : 0.01f*(c%5);
    REQUIRE(img.write(dir / "fod.nii.gz"));

    Trekker trekker("ptt");
    trekker.fod(dir / "fod.nii.gz");
    trekker.minRadiusOfCurvature(1);
    trekker.probeCount(3);
    trekker.probeRadius(1);
    REQUIRE(TRACKER::params_ptt.update());

    std::vector<float> p, F, k, cpu;
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> uniform(0, 1);
    RandomDoer random;
    float frame[3][3], *rows[3] = {frame[0], frame[1], frame[2]};
    TrackWith_PTT algorithm;
    PTF curve(&algorithm);
    for (int n = 0; n < 5000; n++) {
        for (float size : {20, 10, 10}) p.push_back(1 + (size-3)*uniform(gen));
        random.getARandomMovingFrame(rows, NULL);
        F.insert(F.end(), &frame[0][0], &frame[0][0]+9);
        k.insert(k.end(), {1, 0});
        algorithm.fetchParams(&p[n*3]);
        curve.setPosition(&p[n*3]);
        curve.refreshParams();
        curve.resetFirstVal();
        for (int i = 0; i < 9; i++) curve.F[i/3][i%3] = F[n*9+i];
        cpu.push_back(curve.calcDataSupport(1, 0));
    }
    auto isGood = [](float x) {return std::isfinite(x) && (x > 0);};
    CHECK(std::all_of(cpu.begin(), cpu.end(), isGood));

#ifdef HAVE_CUDA
    if (PTT_CUDA::isAvailable()) {
        PTT_CUDA cuda;
        REQUIRE(cuda.init(TRACKER::params_ptt, 10));
        const std::vector<float> gpu = cuda.calcDataSupport(p, F, k);
        REQUIRE(gpu.size() == cpu.size());
        CHECK(std::all_of(gpu.begin(), gpu.end(), isGood));
        double meanCpu = 0, meanGpu = 0;
        for (std::size_t n = 0; n < cpu.size(); n++) {meanCpu += cpu[n]/cpu.size(); meanGpu += gpu[n]/gpu.size();}
        CHECK(meanGpu == Approx(meanCpu).epsilon(0.01));
    }
#endif
    TRACKER::params_ptt.clear();
}

#ifdef HAVE_CUDA
TEST_CASE("streamlines are similar when they are tracked with CUDA")
{
    if (!PTT_CUDA::isAvailable()) {
        WARN_MESSAGE(false, "Skipped, because there is no GPU");
        return;
    }

    TempDir dir;
    writeFOD(dir / "fod.nii.gz");

    bool isTimeOver = false;

    // Returns the streamlines
    auto run = [&](bool useCuda, long count, const std::function<void(Trekker&)>& prepare = [](Trekker&) {}, bool isExpectedToRun = true) {
        Trekker trekker("ptt");
        REQUIRE(trekker.useCuda(useCuda));
        trekker.fod(dir / "fod.nii.gz");
        REQUIRE(trekker.pathway_addSeed({"10,5,5,1"}));
        trekker.seed_count(count);
        trekker.stepSize(0.1);
        trekker.minRadiusOfCurvature(5.0);
        trekker.minDataSupport(0.1);
        REQUIRE(trekker.pathway_minLength(5));
        REQUIRE(trekker.pathway_maxLength(100));
        prepare(trekker);
        CHECK(trekker.run() == isExpectedToRun);
        isTimeOver = TRACKER::runtimeLimitReached;
        Tractogram out = TRACKER::getTractogram();
        // Rules are global. The seed is removed last, since the others need it.
        for (int n = int(TRACKER::getPathway().prules.size()); n > 1; n--) REQUIRE(trekker.pathway_remove(n-1));
        REQUIRE(trekker.pathway_oneSided(false));
        REQUIRE(trekker.pathway_remove(0));
        trekker.useCuda(false);
        trekker.seed_trials(1);
        TRACKER::params_ptt.clear();
        return out;
    };

    auto getLengths = [](Tractogram t) {
        double mean = 0, var = 0;
        for (auto& s : t) mean += getStreamlineLength(s)/t.size();
        for (auto& s : t) var  += std::pow(getStreamlineLength(s) - mean, 2)/t.size();
        return std::make_pair(mean, var/t.size());
    };

    auto isSimilar = [&](const Tractogram& a, const Tractogram& b) {
        const auto [meanA, varA] = getLengths(a);
        const auto [meanB, varB] = getLengths(b);
        INFO("mean lengths: ", meanA, ", ", meanB);
        CHECK(std::fabs(meanA - meanB) < 5*std::sqrt(varA + varB));
    };

    SUBCASE("two-sided") {
        const Tractogram gpu = run(true, 3000);
        CHECK(gpu.size() == 3000);
        isSimilar(gpu, run(false, 3000));
    }

    SUBCASE("one-sided, several trials and a rule") {
        auto prepare = [](Trekker& t) {
            t.seed_trials(3);
            REQUIRE(t.pathway_oneSided(true));
            REQUIRE(t.pathway_addRule({"stop_before_entry", "17,5,5,2"}));
        };
        const Tractogram gpu = run(true, 3000, prepare);
        CHECK(gpu.size() == 3000);
        isSimilar(gpu, run(false, 3000, prepare));
        int inside = 0;
        for (auto& s : gpu) for (auto& p : s) inside += dist(p, Point3D{17,5,5}) < 1.99f;
        CHECK(inside == 0);
    }

    SUBCASE("one streamline") {
        CHECK(run(true, 1).size() == 1);
    }

    SUBCASE("no seed can be tracked") {
        const Tractogram t = run(true, 10, [](Trekker& t) {t.minDataSupport(100); t.runTimeLimit(1);});
        CHECK(t.empty());
        CHECK(isTimeOver);
    }
}

// The FOD is along x, and lower towards -x. All the orders have coefficients.
static void writeAsymmetricFOD(const std::string& fname, int order)
{
    std::vector<Point3D> dirs = {{1,0,0},{-1,0,0}};
    std::vector<std::vector<float>> B;
    SH_basis(B, dirs, order, false);

    const int coeffCnt = getNumberOfSHCoeffs(order, false);
    Image<float> fod;
    makeImage(fod, 20, 10, 10, coeffCnt);
    for (int l = 0, c = 0; l <= order; l++) for (int m = -l; m <= l; m++, c++) {
        const float value = (B[0][c] + 0.4f*B[1][c]) * std::exp(-0.02f*l*(l+1));
        for (int64_t n = 0; n < fod.numel/coeffCnt; n++) *fod.at(n,c) = value;
    }
    REQUIRE(fod.write(fname));
}

// Data support doesn't have randomness, so its values can be compared for each option
TEST_CASE("data support is the same with CUDA")
{
    if (!PTT_CUDA::isAvailable()) {
        WARN_MESSAGE(false, "Skipped, because there is no GPU");
        return;
    }

    TempDir dir;
    std::mt19937 gen(1);
    std::uniform_real_distribution<float> uniform(0, 1);

    // Random images, where some of the voxels are NAN
    auto writeRandom = [&](const std::string& name, float low, float high, int valCnt = 1, float pixDim = 1.0f, float nanRatio = 0.0f) {
        Image<float> img;
        makeImage(img, 20/pixDim, 10/pixDim, 10/pixDim, valCnt, pixDim);
        for (int64_t n = 0; n < img.numel; n++) img.data[n] = (uniform(gen) < nanRatio) ? NAN : low + (high-low)*uniform(gen);
        REQUIRE(img.write(dir / name));
        return dir / name;
    };

    auto writeRandomFOD = [&](const std::string& name, int coeffCnt) {
        Image<float> img;
        makeImage(img, 20, 10, 10, coeffCnt);
        for (int64_t n = 0; n < img.numel/coeffCnt; n++) for (int c = 0; c < coeffCnt; c++) *img.at(n,c) = (c == 0) ? 0.5f : 0.3f*(uniform(gen)-0.5f);
        REQUIRE(img.write(dir / name));
        return dir / name;
    };

    const std::string even = writeRandomFOD("even.nii.gz", 45), odd = writeRandomFOD("odd.nii.gz", 64), evenAsym = writeRandomFOD("evenAsym.nii.gz", 81);
    const std::string bias = writeRandom("bias.nii.gz", 0, 1, 1, 0.5f, 0.3f), peaks = writeRandom("peaks.nii.gz", -1, 1, 3, 0.5f), otherPeaks = writeRandom("otherPeaks.nii.gz", -1, 1, 3, 1.0f);

    const int count = 20000;
    std::vector<float> p, F, k;
    RandomDoer random;
    float frame[3][3], *rows[3] = {frame[0], frame[1], frame[2]};
    for (int n = 0; n < count; n++) {
        float k1, k2;
        for (float size : {20, 10, 10}) p.push_back((size+2)*uniform(gen)-1.5f);
        random.getARandomMovingFrame(rows, NULL);
        random.getARandomPointWithinDisk(&k1, &k2, 1);
        F.insert(F.end(), &frame[0][0], &frame[0][0]+9);
        k.insert(k.end(), {k1, k2});
    }

    // Rounding errors can change the nearest voxel or direction, but only rarely
    auto getDifferenceRatio = [&](const std::vector<float>& a, const std::vector<float>& b) {
        int different = 0;
        for (int n = 0; n < count; n++) different += !(std::fabs(a[n] - b[n]) < 1e-4);
        return double(different)/count;
    };

    // Returns the values of the CPU and the GPU
    auto run = [&](const std::string& fod, const std::function<void(Trekker&)>& setup) {

        Trekker trekker("ptt");
        trekker.fod(fod);
        trekker.minRadiusOfCurvature(1);
        setup(trekker);
        REQUIRE(TRACKER::params_ptt.update());

        std::vector<float> cpu;
        TrackWith_PTT algorithm;
        PTF curve(&algorithm);
        for (int n = 0; n < count; n++) {
            algorithm.fetchParams(&p[n*3]);
            curve.setPosition(&p[n*3]);
            curve.refreshParams();
            curve.resetFirstVal();
            for (int i = 0; i < 9; i++) curve.F[i/3][i%3] = F[n*9+i];
            cpu.push_back(curve.calcDataSupport(k[n*2], k[n*2+1]));
        }

        PTT_CUDA cuda;
        REQUIRE(cuda.init(TRACKER::params_ptt, 10));
        const std::vector<float> gpu = cuda.calcDataSupport(p, F, k);
        TRACKER::params_ptt.clear();
        return std::make_pair(cpu, gpu);
    };

    const std::vector<std::pair<std::string,std::function<void(Trekker&)>>> options = {
        {"no options",          [&](Trekker&)   {}},
        {"no discretization",   [&](Trekker& t) {t.fodDiscretization(false);}},
        {"order of directions", [&](Trekker& t) {t.fodDiscretization(false); t.orderOfDirections("yXz");}},
        {"probeCount",          [&](Trekker& t) {t.probeCount(4); t.probeRadius(0.5);}},
        {"weak links",          [&](Trekker& t) {t.probeCount(3); t.probeRadius(0.3); t.ignoreWeakLinks(0.02);}},
        {"superpeaks",          [&](Trekker& t) {t.superpeaks(peaks); t.superbias(bias);}},
        {"other superpeaks",    [&](Trekker& t) {t.superpeaks(otherPeaks); t.superbias(bias);}},
        {"probe images",        [&](Trekker& t) {t.probeLength(writeRandom("length.nii.gz",0.2f,3,1,1,0.2f)); t.probeQuality(writeRandom("quality.nii.gz",1,9,1,1,0.2f));}},
        {"probeCount images",   [&](Trekker& t) {t.probeCount(writeRandom("count.nii.gz",0.5f,6,1,2,0.2f)); t.probeRadius(writeRandom("radius.nii.gz",-0.2f,2,1,1,0.2f)); t.minRadiusOfCurvature(writeRandom("curvature.nii.gz",0.5f,3,1,1,0.2f));}},
        {"minDataSupport",      [&](Trekker& t) {t.superpeaks(peaks); t.superbias(bias); t.minDataSupport(writeRandom("support.nii.gz",0,0.3f,1,1,0.2f));}},
        {"superbias",           [&](Trekker& t) {t.superbias(bias); REQUIRE(t.superParam("probeLength",0.3f,2)); REQUIRE(t.superParam("probeQuality",3,8));}},
        {"all together",        [&](Trekker& t) {t.fodDiscretization(false); t.superpeaks(otherPeaks); t.superbias(bias); REQUIRE(t.superParam("probeRadius",0.1f,0.8f)); t.probeCount(3); t.probeLength(writeRandom("length2.nii.gz",0.2f,3)); t.ignoreWeakLinks(0.01);}}
    };

    for (const auto& fod : {even, odd, evenAsym}) {
        const auto noOptions = run(fod, options[0].second).first;
        for (const auto& option : options) {
            INFO(fod.substr(fod.find_last_of('/')+1), ", ", option.first);
            const auto [cpu, gpu] = run(fod, option.second);
            CHECK(getDifferenceRatio(cpu, gpu) < 0.005);
            if (option.first != "no options") CHECK(getDifferenceRatio(cpu, noOptions) > 0.1);
        }
    }
}

// Rules are checked with the same code for both, but the GPU version gets the points differently.
// Both use the same number of seeds, so the number of streamlines for each outcome can be compared.
TEST_CASE("all pathway rules give similar results with CUDA")
{
    if (!PTT_CUDA::isAvailable()) {
        WARN_MESSAGE(false, "Skipped, because there is no GPU");
        return;
    }

    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    writeHarp(dir / "harp.vtk");

    typedef std::vector<std::string>       Rule;
    typedef std::function<bool(Trekker&)>  Setup;

    // The same region as a sphere, a mask, a label, a partial volume image, a closed surface and an open surface. About half of the streamlines go through it.
    auto makeRegions = [&](int beg, int end) {
        const std::string name = dir / std::to_string(beg);
        REQUIRE(surfMakeBox({beg-0.5f,end+0.5f,4.5f,9.5f,-0.5f,9.5f}).write(name + ".vtk"));
        Image<int>   mask;
        Image<float> pvf;
        makeImage(mask, 24, 10, 10);
        makeImage(pvf,  24, 10, 10);
        for (int64_t k = 0; k < 10; k++) for (int64_t j = 5; j < 10; j++) for (int64_t i = beg; i <= end; i++) {
            *mask.at(i,j,k) = 3;
            *pvf.at(i,j,k)  = 1;
        }
        REQUIRE(mask.write(name + "_mask.nii.gz"));
        REQUIRE(pvf.write(name + "_pvf.nii.gz"));
        return std::vector<Rule>{{std::to_string(0.5f*(beg+end)) + ",6.5,5," + std::to_string(0.5f*(end-beg+1))}, {name + "_mask.nii.gz"}, {name + "_mask.nii.gz", "label", "3"}, {name + "_pvf.nii.gz"}, {name + ".vtk", "3D"}, {name + ".vtk", "2D"}};
    };
    const std::vector<Rule> regions = makeRegions(13,15), atSeed = makeRegions(10,12), atEnd = makeRegions(17,22);
    const std::string       box     = regions[4][0], mask = regions[1][0];

    const int seedCount = 1500;

    constexpr int OUTCOMES = 21, MEASURES = 5;
    struct Result {
        std::vector<double> outcomes;       // Empty if the rules are not valid
        double sum[MEASURES]{}, sumSquared[MEASURES]{};   // Length, ends along x, number of points and straightness
        double kept{0};
    };

    auto run = [&](bool useCuda, const Rule& seed, const Setup& setup) {
        Trekker trekker("ptt");
        REQUIRE(trekker.useCuda(useCuda));
        trekker.fod(dir / "fod.nii.gz");
        if (seed.empty()) {
            REQUIRE(trekker.pathway_addSeed({"11,5,5,2"}));
            TRACKER::getPathway().getSeeder()->maxPossibleSeedCount = seedCount;
            trekker.seed_count(2*seedCount);     // Never reached, so all the seeds are used
        } else {
            REQUIRE(trekker.pathway_addSeed(seed));
            trekker.seed_count(seedCount);
        }
        trekker.stepSize(0.1);
        trekker.minRadiusOfCurvature(5.0);
        trekker.minDataSupport(0.1);
        REQUIRE(trekker.pathway_minLength(2));
        REQUIRE(trekker.pathway_maxLength(100));

        Result out;
        if (setup(trekker) && TRACKER::getPathway().verify()) {
            REQUIRE(trekker.run());
            const auto& l = TRACKER::getLogger();
            for (const auto* count : {&l.log_success_REACHED_MAXLENGTH_LIMIT, &l.log_success_REACHED_MINDATASUPPORT_LIMIT, &l.log_success_SATISFIED_PATHWAY_RULES,
                                      &l.log_discard_TOO_SHORT, &l.log_discard_TOO_LONG, &l.log_discard_DISCARD_ROI_REACHED, &l.log_discard_REQUIRED_ROI_NOT_MET,
                                      &l.log_discard_REQUIRED_ROI_ORDER_NOT_MET, &l.log_discard_ENDED_INSIDE_DISCARD_ROI, &l.log_discard_CANT_MEET_STOP_CONDITION,
                                      &l.log_discard_REACHED_TIME_LIMIT, &l.log_discard_HARP_L1, &l.log_discard_HARP_L2, &l.log_discard_HARP_UNKEEP,
                                      &l.log_failed_UNKNOWN_REASON, &l.log_failed_BY_THE_ALGORITHM_AT_INITIALIZATION, &l.log_failed_BY_THE_ALGORITHM, &l.log_unexpected_TRACKING_STATUS,
                                      &l.log_discard_HARP_RULE[1], &l.log_discard_HARP_RULE[2]}) out.outcomes.push_back(double(count->load()));
            out.outcomes.push_back(std::accumulate(out.outcomes.begin(), out.outcomes.end(), 0.0));     // Improper seeds are not logged
            for (auto s : TRACKER::getTractogram()) {
                const double length = getStreamlineLength(s);
                const double values[MEASURES] = {length, s.front()[0], s.back()[0], double(s.size()), dist(s.front(),s.back())/length};
                for (int n = 0; n < MEASURES; n++) {
                    out.sum[n]        += values[n];
                    out.sumSquared[n] += values[n]*values[n];
                }
                out.kept++;
            }
        }

        // Rules are global. The seed is removed last, since the others need it.
        trekker.pathway_skipSeed(false);
        for (int n = int(TRACKER::getPathway().prules.size()); n > 1; n--) trekker.pathway_remove(n-1);
        trekker.pathway_oneSided(false);
        trekker.pathway_stopAtMax(false);
        trekker.pathway_inOrder(false);
        trekker.pathway_remove(0);
        REQUIRE(TRACKER::getPathway().prules.empty());
        trekker.useCuda(false);
        trekker.seed_trials(1);
        trekker.seed_surface_useNormForDir(false);
        TRACKER::params_ptt.clear();
        return out;
    };

    // Highest difference in units of the standard error
    auto getDifference = [&](const Result& a, const Result& b, bool useOutcomes) {
        double out = 0;
        for (int n = 0; useOutcomes && (n < OUTCOMES); n++)
            out = std::max(out, std::fabs(a.outcomes[n] - b.outcomes[n]) / std::sqrt(a.outcomes[n] + b.outcomes[n] + 1));
        for (int n = 0; (a.kept > 30) && (b.kept > 30) && (n < MEASURES); n++) {
            const double meanA = a.sum[n]/a.kept, meanB = b.sum[n]/b.kept;
            const double var   = (a.sumSquared[n]/a.kept - meanA*meanA)/a.kept + (b.sumSquared[n]/b.kept - meanB*meanB)/b.kept;
            out = std::max(out, std::fabs(meanA - meanB) / std::sqrt(var + 1e-6));
        }
        return out;
    };

    const Result noRules = run(false, {}, [](Trekker&) {return true;}), noRulesOneSided = run(false, {}, [](Trekker& t) {return t.pathway_oneSided(true);});
    REQUIRE(noRules.kept > seedCount/2);

    int tested = 0, noEffect = 0;
    auto compare = [&](const std::string& name, const Rule& seed, const Setup& setup) {
        INFO(name);
        const Result cpu = run(false, seed, setup), gpu = run(true, seed, setup);
        REQUIRE(cpu.outcomes.size() == gpu.outcomes.size());
        if (cpu.outcomes.empty()) return;
        tested++;
        CHECK(getDifference(cpu, gpu, seed.empty()) < 5);
        if (seed.empty()) {
            const bool isOneSided = name.find("one-sided") != std::string::npos;
            if (getDifference(isOneSided ? noRulesOneSided : noRules, gpu, true) < 5) noEffect++;
        } else {
            CHECK(cpu.kept == seedCount);
            CHECK(gpu.kept == seedCount);
        }
    };

    auto rule = [](const std::string& type, Rule region) {
        region.insert(region.begin(), type);
        return region;
    };

    SUBCASE("rules") {
        const std::vector<std::string> types = {"discard_seed", "require_entry", "require_exit", "require_end_inside", "stop_before_entry", "stop_at_entry", "stop_after_entry",
                                                "stop_before_exit", "stop_at_exit", "stop_after_exit", "discard_if_enters", "discard_if_exits", "discard_if_ends_inside"};
        const bool testAll = std::getenv("NIBRARY_TEST_ALL") != NULL;     // Takes a few minutes. Otherwise, each rule is tested with one of the regions.
        for (std::size_t r = 0; r < regions.size(); r++) for (std::size_t n = 0; n < types.size(); n++) {
            if (!testAll && (r != n % (regions.size()-1))) continue;
            const std::string& type   = types[n];
            if ((type == "discard_seed") && (r == 5)) continue;      // Nothing is inside an open surface
            const Rule&        region = (type == "discard_seed") ? atSeed[r] : (type == "discard_if_ends_inside") ? atEnd[r] : regions[r];
            const std::string  name   = type + ", region " + std::to_string(r);
            compare(name + ", one-sided", {}, [&](Trekker& t) {return t.pathway_oneSided(true) && t.pathway_addRule(rule(type,region));});
            compare(name + ", two-sided", {}, [&](Trekker& t) {return t.pathway_addRule(rule(type,region));});
            if (type == "discard_seed") continue;
            compare(name + ", side A",    {}, [&](Trekker& t) {return t.pathway_addRule(rule(type+"_A",region));});
            compare(name + ", side B",    {}, [&](Trekker& t) {return t.pathway_addRule(rule(type+"_B",region));});
        }
        CHECK(tested >= (testAll ? 200 : 35));
        CHECK(noEffect == 0);
    }

    SUBCASE("options") {
        const Rule left = {"require_entry", "6,5,5,2"}, right = {"require_entry", box};
        compare("no rules",      {}, [&](Trekker&)   {return true;});
        CHECK(noEffect == 1);
        compare("several rules", {}, [&](Trekker& t) {return t.pathway_addRule({"stop_at_exit_A", box}) && t.pathway_addRule({"discard_if_enters_B", "4,3,5,1.5"}) && t.pathway_addRule({"require_entry_B", mask});});
        compare("stop at max",   {}, [&](Trekker& t) {return t.pathway_maxLength(8) && t.pathway_stopAtMax(true);});
        compare("too long",      {}, [&](Trekker& t) {return t.pathway_maxLength(12);});
        compare("several trials",{}, [&](Trekker& t) {t.seed_trials(4); return t.pathway_addRule(right);});
        compare("in order, one-sided",     {}, [&](Trekker& t) {return t.pathway_oneSided(true) && t.pathway_addRule({"require_entry", "12,5,5,1"}) && t.pathway_addRule({"require_entry", "15,5,5,2"}) && t.pathway_inOrder(true);});
        compare("wrong order, one-sided",  {}, [&](Trekker& t) {return t.pathway_oneSided(true) && t.pathway_addRule({"require_entry", "15,5,5,2"}) && t.pathway_addRule({"require_entry", "12,5,5,1"}) && t.pathway_inOrder(true);});
        compare("both sides",    {}, [&](Trekker& t) {return t.pathway_addRule(left) && t.pathway_addRule(right);});
        compare("HARP filter",   {}, [&](Trekker& t) {return t.harp(dir / "harp.vtk");});
        compare("HARP classes",  {}, [&](Trekker& t) {return t.harp(dir / "harp.vtk", "CSF");});
        CHECK(tested == 10);
        CHECK(noEffect == 1);
    }

    SUBCASE("tracking options") {

        // Image that has different values in the two halves, and that is NAN at one side of the seeds
        auto makeParam = [&](float low, float high) {
            static int no = 0;
            Image<float> img;
            makeImage(img, 20, 10, 10);
            for (int64_t k = 0; k < 10; k++) for (int64_t j = 0; j < 10; j++) for (int64_t i = 0; i < 20; i++) *img.at(i,j,k) = (j > 6) ? NAN : (i < 8) ? low : high;
            const std::string name = dir / ("param" + std::to_string(no++) + ".nii.gz");
            REQUIRE(img.write(name));
            return name;
        };
        auto makeIntParam = [&](int low, int high) {
            Image<float> img(makeParam(low, high));
            REQUIRE(img.read());
            Image<int> out;
            makeImage(out, 20, 10, 10);
            for (int64_t n = 0; n < img.numel; n++) out.data[n] = std::isfinite(img.data[n]) ? int(img.data[n]) : -1;
            REQUIRE(out.write(img.filePath));
            return img.filePath;
        };

        const std::vector<std::pair<std::string,Setup>> options = {
            {"legacy sampling",       [&](Trekker& t) {t.useLegacySampling(true); return true;}},
            {"legacy, long interval", [&](Trekker& t) {t.useLegacySampling(true); t.maxEstInterval(20); t.propMaxEstTrials(50); return true;}},
            {"legacy, few tries",     [&](Trekker& t) {t.useLegacySampling(true); t.maxSamplingPerStep(5); return true;}},
            {"legacy, images",        [&](Trekker& t) {t.useLegacySampling(true); t.maxEstInterval(makeIntParam(1,10)); t.propMaxEstTrials(makeIntParam(5,40)); t.maxSamplingPerStep(makeIntParam(4,100)); return true;}},
            {"best at init",          [&](Trekker& t) {t.useBestAtInit(true); return true;}},
            {"few tries",             [&](Trekker& t) {t.maxSamplingPerStep(3); t.initMaxEstTrials(4); return true;}},
            {"init trial image",      [&](Trekker& t) {t.maxSamplingPerStep(20); t.initMaxEstTrials(makeIntParam(1,30)); return true;}},
            {"quality 7",             [&](Trekker& t) {t.samplingQuality(7); return true;}},
            {"no discretization",     [&](Trekker& t) {t.fodDiscretization(false); return true;}},
            {"probe",                 [&](Trekker& t) {t.probeCount(3); t.probeRadius(0.5); t.probeLength(1); return true;}},
            {"exponent",              [&](Trekker& t) {t.dataSupportExponent(0.5); return true;}},
            {"exponent image",        [&](Trekker& t) {t.dataSupportExponent(makeParam(0.3f,2)); return true;}},
            {"step size image",       [&](Trekker& t) {t.stepSize(makeParam(0.05f,0.4f)); return true;}},
            {"output step image",     [&](Trekker& t) {t.writeStepSize(makeParam(0.3f,1.5f)); return true;}},
            {"curvature image",       [&](Trekker& t) {t.minRadiusOfCurvature(makeParam(0.5f,20)); return true;}},
            {"data support image",    [&](Trekker& t) {t.minDataSupport(makeParam(0.02f,0.45f)); return true;}}
        };
        for (const auto& option : options) compare(option.first, {}, option.second);

        for (int order : {7, 8}) {
            const std::string name = "asymmetric FOD of order " + std::to_string(order), fod = dir / ("asym" + std::to_string(order) + ".nii.gz");
            writeAsymmetricFOD(fod, order);
            compare(name,                    {}, [&](Trekker& t) {t.fod(fod); return true;});
            compare(name + ", not discrete", {}, [&](Trekker& t) {t.fod(fod); t.fodDiscretization(false); return true;});
            compare(name + ", best at init", {}, [&](Trekker& t) {t.fod(fod); t.useBestAtInit(true); return true;});
            compare(name + ", legacy",       {}, [&](Trekker& t) {t.fod(fod); t.useLegacySampling(true); return true;});
        }

        // Peaks that are not along the FOD, at one side of the seeds
        for (float pixDim : {0.5f, 1.0f}) {
            Image<float> bias, peaks;
            makeImage(bias,  int(20/pixDim), int(10/pixDim), int(10/pixDim), 1, pixDim);
            makeImage(peaks, 20, 10, 10, 3);
            for (int64_t n = 0; n < bias.numel; n++) bias.data[n] = 0.6f;
            for (int64_t k = 0; k < 10; k++) for (int64_t j = 0; j < 10; j++) for (int64_t i = 11; i < 20; i++) {
                *peaks.at(i,j,k,0) = 0.8f;
                *peaks.at(i,j,k,1) = 0.6f;
            }
            const std::string end = std::to_string(pixDim) + ".nii.gz", biasFile = dir / ("bias" + end), peaksFile = dir / ("peaks" + end);
            REQUIRE(bias.write(biasFile));
            REQUIRE(peaks.write(peaksFile));
            compare("superpeaks, " + end, {}, [&](Trekker& t) {t.superpeaks(peaksFile); t.superbias(biasFile); return true;});
            compare("superbias, "  + end, {}, [&](Trekker& t) {t.superpeaks(peaksFile); t.superbias(biasFile); return t.superParam("probeLength",0.5f,2) && t.superParam("stepSize",0.05f,0.3f) && t.superParam("minRadiusOfCurvature",10,1);});
        }

        CHECK(tested == int(options.size()) + 12);
    }

    SUBCASE("seeds") {
        for (const auto& seed : regions) compare("seed " + seed[0] + " " + seed.back(), seed, [&](Trekker&) {return true;});
        compare("skip the seed",         {"10,5,5,2"}, [&](Trekker& t) {return t.pathway_oneSided(true) && t.pathway_skipSeed(true);});
        compare("skip the surface seed", {box, "3D"}, [&](Trekker& t) {return t.pathway_oneSided(true) && t.pathway_skipSeed(true);});

        // Seeds are not placed on faces that are parallel to the axes, so this box is tilted
        Surface tilted = surfMakeBox({-1.5f,1.5f,-2.5f,2.5f,-2.5f,2.5f});
        for (int n = 0; n < tilted.nv; n++) {
            float* v = tilted.vertices[n];
            const float x = 0.9f*v[0] - 0.4f*v[1], y = 0.4f*v[0] + 0.9f*v[1];
            v[0] = 10 + x + 0.2f*v[2];
            v[1] =  5 + y;
            v[2] =  5 + v[2] - 0.2f*x;
        }
        const Rule tiltedSeed = {dir / "tilted.vtk", "2D"};
        REQUIRE(tilted.write(tiltedSeed[0]));
        const Setup useNormals = [&](Trekker& t) {t.seed_surface_useNormForDir(true); return t.pathway_addSeed(tiltedSeed);};
        compare("surface normals",       tiltedSeed, useNormals);
        CHECK(getDifference(run(false, tiltedSeed, [](Trekker&) {return true;}), run(true, tiltedSeed, useNormals), true) > 10);
        CHECK(tested == 9);
    }
}
#endif

TEST_CASE("memory: tracking")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    checkNoLeak([&]() { track(dir / "fod.nii.gz", 5); });
}

TEST_SUITE_END();
