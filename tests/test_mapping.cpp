#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("mapping");

// A line along x that goes through the centers of 6 voxels, and a diagonal line
static Tractogram makeCrossingLines()
{
    return { makeLine({1,2,2}, {6,2,2}, 3), makeLine({1,1,2}, {4,4,2}, 2) };
}

static double sumOf(Image<float>& img)
{
    double sum = 0;
    for (int64_t n = 0; n < img.numel; n++) sum += img.data[n];
    return sum;
}

static void mapLength(Image<float>& img, TractogramReader& reader, Image<int>* mask = nullptr, const std::vector<float>& weights = {})
{
    Tractogram2ImageMapper<float> mapper(&reader, &img);
    if (mask != nullptr) REQUIRE(mapper.setMask(mask));
    allocateGrid_4segmentLength(&mapper);
    if (weights.empty()) {
        mapper.run(processor_4segmentLength<float>, outputCompiler_4segmentLength<float>);
    } else {
        mapper.setWeights(weights, STREAMLINE_WEIGHT);
        mapper.run(processor_4segmentLength_weighted<float>, outputCompiler_4segmentLength<float>);
    }
    deallocateGrid_4segmentLength(&mapper);
}

TEST_CASE("length of streamlines in voxels")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeCrossingLines()));
    TractogramReader reader(dir / "t.tck");

    Image<float> img;
    makeImage(img, 8, 8, 8);
    img.deallocData();

    SUBCASE("without mask") {
        mapLength(img, reader);
        CHECK(*img.at(1,2,2) == Approx(0.5)); // Line begins at the center
        CHECK(*img.at(4,2,2) == Approx(1));
        CHECK(*img.at(6,2,2) == Approx(0.5).epsilon(1e-3));
        CHECK(*img.at(7,2,2) == 0);
        CHECK(*img.at(3,3,2) == Approx(SQRT2).epsilon(1e-3));
        CHECK(*img.at(2,2,2) == Approx(1 + SQRT2).epsilon(1e-3));
        CHECK(sumOf(img)     == Approx(5 + 3*SQRT2).epsilon(1e-3));
    }
    SUBCASE("with mask") {
        Image<int> mask;
        makeImage(mask, 8, 8, 8);
        *mask.at(4,2,2) = 1;
        REQUIRE(mask.write(dir / "mask.nii"));
        Image<int> maskFile(dir / "mask.nii"); // setMask reads the image
        mapLength(img, reader, &maskFile);
        CHECK(sumOf(img) == Approx(1));
    }
    SUBCASE("with weights") {
        mapLength(img, reader, nullptr, {2, 0});
        CHECK(sumOf(img) == Approx(10));
    }
}

TEST_CASE("number of streamlines in voxels")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeCrossingLines()));
    TractogramReader reader(dir / "t.tck");

    Image<uint32_t> img;
    makeImage(img, 8, 8, 8);
    img.deallocData();
    Tractogram2ImageMapper<uint32_t> mapper(&reader, &img);
    mapper.setMapOnce(true);
    allocateGrid_4streamlineCount(&mapper);
    mapper.run(processor_4streamlineCount<uint32_t>, outputCompiler_4streamlineCount<uint32_t>);
    deallocateGrid_4streamlineCount(&mapper);

    CHECK(*img.at(2,2,2) == 2);
    CHECK(*img.at(4,2,2) == 1);
    CHECK(*img.at(3,3,2) == 1);
    CHECK(*img.at(0,0,0) == 0);
}

TEST_CASE("connectivity matrix with many threads")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram(20000, makeLine({1,1,1}, {6,1,1}, 11))));
    TractogramReader reader(dir / "t.tck");
    Image<int> labels;
    makeImage(labels, 8, 3, 3);
    *labels.at(1,1,1) = 1;
    *labels.at(6,1,1) = 2;
    SCimageIndexer indexer(&reader, &labels);
    indexer.run();
    REQUIRE(indexer.writeConn(dir / "conn.txt"));
    std::ifstream in(dir / "conn.txt");
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    INFO(content);
    CHECK(content.find("20000") != std::string::npos);
}

TEST_CASE("connectivity matrix from an image")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{
        makeLine({1,1,1}, {6,1,1}, 11), makeLine({6,1,1}, {1,1,1}, 11), makeLine({1,1,1}, {3,1,1}, 5)
    }));
    TractogramReader reader(dir / "t.tck");

    Image<int> labels;
    makeImage(labels, 8, 3, 3);
    *labels.at(1,1,1) = 10;
    *labels.at(6,1,1) = 20;

    SCimageIndexer indexer(&reader, &labels);
    indexer.run();
    REQUIRE(indexer.writeConn(dir / "conn.txt"));

    std::ifstream in(dir / "conn.txt");
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    INFO(content);
    CHECK(content.find('2') != std::string::npos); // Two streamlines connect the labels, regardless of their directions
}

TEST_CASE("tractogram2surfaceMapper finds the crossings")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{
        makeLine({0.8f,0.3f,-2}, {0.8f,0.3f,2}, 4), // Crosses face 0
        makeLine({5,5,-2}, {5,5,2}, 4)                  // Doesn't cross
    }));
    TractogramReader reader(dir / "t.tck", true);
    Surface plane = makePlane(2);

    std::vector<std::vector<streamline2faceMap>> mapping;
    tractogram2surfaceMapper(&reader, &plane, mapping, true);
    REQUIRE(mapping.size() == 2);
    REQUIRE(mapping[0].size() == 1);
    CHECK(mapping[1].empty());
    CHECK(mapping[0][0].index == 0);
    CHECK(mapping[0][0].p[2]  == Approx(0));
    CHECK(mapping[0][0].angle == Approx(90));
}

TEST_CASE("tractogram2surfaceMapper counts each crossing once")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{makeLine({0.8f,0.3f,-2}, {0.8f,0.3f,2}, 4)}));
    TractogramReader reader(dir / "t.tck");
    Surface plane = makePlane(2);
    std::vector<std::vector<streamline2faceMap>> mapping;
    tractogram2surfaceMapper(&reader, &plane, mapping, false);
    CHECK(mapping[0].size() == 1);
}

TEST_CASE("tractogram2surfaceMapper keeps the first crossing of each streamline")
{
    // Each streamline crosses the same face straight, and then 30 more times with an angle
    TempDir dir;
    Tractogram lines;
    for (int s = 0; s < 200; s++) {
        Streamline line = {{0.8f,0.3f,1}, {0.8f,0.3f,-1}};
        for (int n = 0; n < 30; n++) line.push_back({(n % 2) ? 0.9f : 0.6f, 0.3f, (n % 2) ? -0.2f : 0.2f});
        lines.push_back(line);
    }
    REQUIRE(writeTractogram(dir / "t.tck", lines));
    TractogramReader reader(dir / "t.tck");
    Surface plane = makePlane(2);
    std::vector<std::vector<streamline2faceMap>> mapping;
    tractogram2surfaceMapper(&reader, &plane, mapping, true);
    REQUIRE(mapping[0].size() == 200);
    int notFirst = 0;
    for (const auto& crossing : mapping[0]) notFirst += (std::fabs(crossing.angle - 90) > 0.01f);
    CHECK(notFirst == 0);
}

TEST_CASE("surface index files")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", Tractogram{
        makeLine({5.2f,5.2f,-2}, {5.2f,5.2f,2}, 4), makeLine({50,50,-2}, {50,50,2}, 4)
    }));
    TractogramReader reader(dir / "t.tck", true);
    Surface plane = makePlane(11);
    index2surface(reader, plane, 1, dir / "index");
    auto index = readSurfaceIndexing(reader, dir / "index");
    REQUIRE(index.size() == 2);
    CHECK(index[0].size() > 5);
    CHECK(index[1].empty());
}

TEST_CASE("derivative helpers")
{
    Image<float> img;
    makeImage(img, 5, 6, 7);
    auto shifted = shiftImage(img, {0,1,0}, 0.5f);
    float ijk[3] = {1,1,1}, xyz[3], back[3];
    shifted.to_xyz(ijk, xyz);
    CHECK(std::fabs(xyz[1] - 1) == Approx(0.5));
    shifted.to_ijk(xyz, back);
    checkPoint({back[0],back[1],back[2]}, 1, 1, 1);
    CHECK_FALSE(hasSameGrid(img, shifted));
    CHECK(hasSameGrid(img, Image<float>(img)));
}

TEST_CASE("memory: mapping")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.tck", makeCrossingLines()));
    Image<int> mask;
    makeImage(mask, 8, 8, 8);
    for (int64_t n = 0; n < mask.numel; n++) mask.data[n] = 1;
    REQUIRE(mask.write(dir / "mask.nii"));

    SUBCASE("length") {
        checkNoLeak([&]() {
            TractogramReader reader(dir / "t.tck");
            Image<float> img;
            img.createFromTemplate(mask, false);
            Image<int> maskFile(dir / "mask.nii"); // setMask reads the image
            mapLength(img, reader, &maskFile, {1,2});
        });
    }
    SUBCASE("spherical function") {
        checkNoLeak([&]() {
            SF::init(true, 9);
            {
                TractogramReader reader(dir / "t.tck", true);
                Image<float> img;
                makeImage(img, 8, 8, 8, SF::getSFCoords().size());
                img.deallocData();
                Tractogram2ImageMapper<float> mapper(&reader, &img);
                allocateGrid_4segmentLength_sf(&mapper);
                mapper.run(processor_4segmentLength_sf<float>, outputCompiler_4segmentLength_sf<float>);
                deallocateGrid_4segmentLength_sf(&mapper);
            }
            SF::clean();
        });
    }
    SUBCASE("connectivity") {
        checkNoLeak([&]() {
            TractogramReader reader(dir / "t.tck");
            Image<int> labels(mask);
            SCimageIndexer indexer(&reader, &labels);
            indexer.run();
            indexer.writeConn(dir / "conn.txt");
        });
    }
    SUBCASE("surface") {
        checkNoLeak([&]() {
            TractogramReader reader(dir / "t.tck", true);
            Surface box = surfMakeBox({1.5f,5.5f,0,4,0,4});
            std::vector<std::vector<streamline2faceMap>> mapping;
            tractogram2surfaceMapper(&reader, &box, mapping, false);
            index2surface(reader, box, 1, dir / "index");
            readSurfaceIndexing(reader, dir / "index");
        });
    }
    SUBCASE("derivative") {
        checkNoLeak([&]() {
            TractogramReader reader(dir / "t.tck", true);
            Image<float>  temp;
            Image<int8_t> empty;
            makeImage(temp, 8, 8, 8);
            std::vector<Point3D> dirs = {{1,0,0}};
            std::vector<int>     list = {0};
            CHECK(structuralConnectivityCentralDiff_nosurf_weighted_direct(dir / "der", temp, empty, reader, dirs, list, 0));
        });
    }
}

TEST_SUITE_END();
