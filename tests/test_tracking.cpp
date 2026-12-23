#include "helpers.h"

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

    for (const std::string name : {"harp.vtk", "harp.nii.gz"}) {
        for (int options : {0, int(TRACK_INTRACORTICAL)}) {
            INFO(name, ", options ", options);

            Trekker trekker("ptt");
            trekker.numberOfThreads(4);
            trekker.fod(dir / "fod.nii.gz");
            trekker.stepSize(0.1);
            trekker.minRadiusOfCurvature(5.0);
            trekker.minDataSupport(0.1);
            trekker.seed_count(50);
            REQUIRE(trekker.pathway_maxLength(100));
            trekker.runTimeLimit(1);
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

TEST_CASE("memory: tracking")
{
    TempDir dir;
    writeFOD(dir / "fod.nii.gz");
    checkNoLeak([&]() { track(dir / "fod.nii.gz", 5); });
}

TEST_SUITE_END();
