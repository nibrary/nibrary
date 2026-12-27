#include "helpers.h"

using namespace NIBR;
using doctest::Approx;

TEST_SUITE_BEGIN("tractogram_io");

static const std::vector<std::string> extensions = {".vtk", ".tck", ".trk", ".trx"};

static Tractogram readAll(const std::string& fname, bool preload)
{
    TractogramReader reader(fname, preload);
    REQUIRE(reader.isReady());
    return reader.getTractogram();
}

// trk needs a reference image
static bool write(const std::string& fname, const Tractogram& tractogram)
{
    if (getFileExtension(fname) != "trk") return writeTractogram(fname, tractogram);

    Image<float> ref;
    makeImage(ref, 20, 20, 20);
    TractogramWriter writer(fname);
    writer.setTRKReference(ref);
    return writer.open() && writer.writeBatch(tractogram) && writer.close();
}

TEST_CASE("tractograms are the same after they are written and read")
{
    TempDir dir;
    const Tractogram tractogram = makeTractogram();
    for (const auto& ext : extensions) {
        const std::string fname = dir / ("tracts" + ext);
        REQUIRE(write(fname, tractogram));
        for (bool preload : {false, true}) {
            INFO("extension: ", ext, ", preload: ", preload);
            checkSameStreamlines(readAll(fname, preload), tractogram, 1e-3f);
        }
    }
}

TEST_CASE("ascii vtk")
{
    TempDir dir;
    TractogramWriter writer(dir / "ascii.vtk");
    writer.setVTKIsAscii(true);
    REQUIRE(writer.open());
    for (const auto& s : makeTractogram()) CHECK(writer.writeStreamline(s));
    REQUIRE(writer.close());
    CHECK(writer.getFinalStreamlineCount() == 3);
    CHECK(writer.getFinalPointCount()      == 20);
    checkSameStreamlines(readAll(dir / "ascii.vtk", false), makeTractogram(), 1e-3f);
}

TEST_CASE("streamlines can be read one by one, and the reader can be reset")
{
    TempDir dir;
    const Tractogram tractogram = makeTractogram();
    for (const auto& ext : extensions) {
        const std::string fname = dir / ("tracts" + ext);
        REQUIRE(write(fname, tractogram));
        for (bool preload : {false, true}) {
            INFO("extension: ", ext, ", preload: ", preload);
            TractogramReader reader(fname, preload);
            REQUIRE(reader.getNumberOfStreamlines() == 3);
            CHECK(reader.getNumberOfPoints() == std::vector<uint64_t>{0,10,17,20});

            for (int repeat = 0; repeat < 2; repeat++) {
                Tractogram read;
                for (std::size_t n = 0; n < 3; n++) {
                    auto [success, streamline, index] = reader.getNextStreamline();
                    CHECK(success);
                    CHECK(index == n);
                    read.push_back(streamline);
                }
                checkSameStreamlines(read, tractogram, 1e-3f);
                CHECK_FALSE(std::get<0>(reader.getNextStreamline()));
                reader.reset();
            }

            CHECK(reader.getNextStreamlineBatch(2).size() == 2);
            CHECK(reader.getNextStreamlineBatch(2).size() == 1);
            CHECK(reader.getNextStreamlineBatch(2).empty());
        }
    }
}

TEST_CASE("all streamlines are read when there are many threads")
{
    TempDir dir;
    Tractogram tractogram;
    for (int n = 0; n < 5000; n++) tractogram.push_back(makeLine({float(n),0,0}, {float(n),1,0}, 2 + n%5));
    REQUIRE(writeTractogram(dir / "many.tck", tractogram));

    TractogramReader reader(dir / "many.tck");
    std::vector<std::atomic<int>> count(5000);
    std::atomic<int> wrong{0};
    MT::MTRUN(5000, 8, [&]()->void {
        auto [success, streamline, index] = reader.getNextStreamline();
        if (!success || (streamline[0][0] != float(index)) || (streamline.size() != 2 + index%5)) { wrong++; return; }
        count[index]++;
    });
    for (auto& c : count) if (c != 1) wrong++;
    CHECK(wrong == 0);
}

TEST_CASE("tractograms without streamlines")
{
    TempDir dir;
    for (const auto& ext : extensions) {
        INFO("extension: ", ext);
        const std::string fname = dir / ("empty" + ext);
        REQUIRE(write(fname, {}));
        TractogramReader reader(fname);
        CHECK(reader.isReady());
        CHECK(reader.getNumberOfStreamlines() == 0);
        CHECK(reader.getTractogram().empty());
    }
}

TEST_CASE("files that can't be read")
{
    TempDir dir;
    for (const auto& ext : extensions) {
        INFO("extension: ", ext);
        TractogramReader missing(dir / ("missing" + ext));
        CHECK_FALSE(missing.isReady());

        writeText(dir / ("text" + ext), "This is not a tractogram");
        TractogramReader text(dir / ("text" + ext));
        CHECK_FALSE(text.isReady());
    }
    TractogramWriter unknown(dir / "tracts.unknown");
    CHECK_FALSE(unknown.isValid());
    CHECK_FALSE(unknown.open());
}

TEST_CASE("a subset can be written")
{
    TempDir dir;
    const Tractogram tractogram = makeTractogram();
    REQUIRE(writeTractogram(dir / "all.tck", tractogram));

    REQUIRE(writeTractogram(dir / "some.tck", dir / "all.tck", {0,2}));
    checkSameStreamlines(readAll(dir / "some.tck", false), {tractogram[0], tractogram[2]});

    REQUIRE(writeTractogram(dir / "kept.tck", dir / "removed.tck", dir / "all.tck", {1}));
    checkSameStreamlines(readAll(dir / "kept.tck",    false), {tractogram[1]});
    checkSameStreamlines(readAll(dir / "removed.tck", false), {tractogram[0], tractogram[2]});
}

TEST_CASE("fields are the same after they are written and read")
{
    TempDir dir;
    Tractogram tractogram = makeTractogram();
    REQUIRE(writeTractogram(dir / "tracts.vtk", tractogram));

    std::vector<float> pointValues;
    for (int n = 0; n < 20; n++) pointValues.push_back(0.5f*n);

    TractogramReader reader(dir / "tracts.vtk");
    std::vector<TractogramField> fields = {
        makeTractogramFieldFromVector(reader, "streamlineField", std::vector<float>{7,8,9}),
        makeTractogramFieldFromVector(reader, "pointField",      pointValues)
    };
    CHECK(fields[0].owner == STREAMLINE_OWNER);
    CHECK(fields[1].owner == POINT_OWNER);

    for (const std::string ext : {".vtk", ".trx"}) {
        INFO("extension: ", ext);
        const std::string fname = dir / ("fields" + ext);
        REQUIRE(writeTractogram(fname, tractogram, fields));

        TractogramReader withFields(fname, false, true);
        REQUIRE(withFields.isReady());
        CHECK(findTractogramFields(withFields).size() == 2);

        TractogramField s = readTractogramField(withFields, "streamlineField");
        TractogramField p = readTractogramField(withFields, "pointField");
        REQUIRE(s.data != nullptr);
        REQUIRE(p.data != nullptr);
        CHECK(s.owner == STREAMLINE_OWNER);
        CHECK(p.owner == POINT_OWNER);

        CHECK(reinterpret_cast<float**>(s.data)[2][0] == 9);
        CHECK(reinterpret_cast<float***>(p.data)[2][1][0] == 9); // Point 18
        clearField(s, withFields);
        clearField(p, withFields);

        // Only the last streamline
        auto selected = readTractogramFields(withFields, {2});
        REQUIRE(selected.size() == 2);
        for (auto& f : selected) {
            REQUIRE(f.data != nullptr);
            if (f.name == "pointField") CHECK(reinterpret_cast<float***>(f.data)[0][1][0] == 9);
            clearField(f, withFields, {2});
        }
    }

    for (auto& f : fields) clearField(f, reader);
}

TEST_CASE("fields with integers in vtk files")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.vtk", makeTractogram()));
    TractogramReader reader(dir / "t.vtk");
    std::vector<TractogramField> fields = {makeTractogramFieldFromVector(reader, "id", std::vector<int>{7,8,9})};
    REQUIRE(writeTractogram(dir / "out.vtk", makeTractogram(), fields));

    TractogramReader withFields(dir / "out.vtk");
    TractogramField id = readTractogramField(withFields, "id");
    REQUIRE(id.data != nullptr);
    REQUIRE(id.datatype == INT32_DT);
    CHECK(reinterpret_cast<int**>(id.data)[2][0] == 9);
    clearField(id, withFields);
    for (auto& f : fields) clearField(f, reader);
}

TEST_CASE("precision of trx files")
{
    TempDir dir;
    const Tractogram tractogram = {makeLine({-120.12345f, 70.54321f, 99.98765f}, {-80.4321f, 64.03125f, 127.0123f}, 50)};

    // Points are exact by default, so that streamlines still end in the same regions
    REQUIRE(writeTractogram(dir / "default.trx", tractogram));
    checkSameStreamlines(readAll(dir / "default.trx", true), tractogram, 0);

    TractogramWriter writer(dir / "half.trx");
    writer.setTRXDtype("float16");
    REQUIRE(writer.open());
    REQUIRE(writer.writeBatch(tractogram));
    REQUIRE(writer.close());
    checkSameStreamlines(readAll(dir / "half.trx", true), tractogram, 0.04f);
}

TEST_CASE("fields with integers in trx files")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.vtk", makeTractogram()));
    TractogramReader reader(dir / "t.vtk");
    std::vector<TractogramField> fields = {makeTractogramFieldFromVector(reader, "id", std::vector<int>{7,8,100001}),
                                           makeTractogramFieldFromVector(reader, "pointId", std::vector<int>{0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19})};
    REQUIRE(writeTractogram(dir / "out.trx", makeTractogram(), fields));
    TractogramReader withFields(dir / "out.trx", false, true);
    CHECK(findTractogramFields(withFields).size() == 2);
    TractogramField id      = readTractogramField(withFields, "id");
    TractogramField pointId = readTractogramField(withFields, "pointId", {2});
    REQUIRE(id.data      != nullptr);
    REQUIRE(pointId.data != nullptr);
    CHECK(reinterpret_cast<float**>(id.data)[2][0]          == 100001); // trx fields are read as float
    CHECK(reinterpret_cast<float***>(pointId.data)[0][1][0] == 18);
    clearField(id, withFields);
    clearField(pointId, withFields, {2});
    for (auto& f : fields) clearField(f, reader);
}

static std::string readText(const std::string& fname)
{
    std::ifstream file(fname);
    return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

TEST_CASE("fields in ascii vtk files")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.vtk", makeTractogram()));
    TractogramReader reader(dir / "t.vtk");
    std::vector<int> pointIds;
    for (int n = 0; n < 20; n++) pointIds.push_back(100000001 + n);
    std::vector<TractogramField> fields = {makeTractogramFieldFromVector(reader, "id",      std::vector<int>{7,-8,9}),
                                           makeTractogramFieldFromVector(reader, "weight",  std::vector<float>{0.5f,1.5f,2.5f}),
                                           makeTractogramFieldFromVector(reader, "pointId", pointIds)};

    TractogramWriter writer(dir / "ascii.vtk");
    writer.setVTKIsAscii(true);
    writer.setVTKFields(fields);
    REQUIRE(writer.open());
    REQUIRE(writer.writeBatch(makeTractogram()));
    REQUIRE(writer.close());

    std::string pointText = "POINT_DATA 20\nSCALARS pointId int 1\nLOOKUP_TABLE default\n";
    for (int id : pointIds) pointText += std::to_string(id) + "\n";

    const std::string text = readText(dir / "ascii.vtk");
    CHECK(text.find("CELL_DATA 3\nSCALARS id int 1\nLOOKUP_TABLE default\n7\n-8\n9\nSCALARS weight float 1\nLOOKUP_TABLE default\n0.5\n1.5\n2.5\n") != std::string::npos);
    CHECK(text.find(pointText) != std::string::npos);
    for (auto& f : fields) clearField(f, reader);
}

// Empty streamlines are not written, so their values shouldn't be written either
TEST_CASE("fields and groups when there are empty streamlines")
{
    TempDir dir;
    Tractogram tractogram = makeTractogram();
    tractogram.insert(tractogram.begin() + 1, Streamline());
    tractogram.insert(tractogram.begin(),     Streamline());

    // Values are the index of the streamline in the list above, and 100*index + point
    const std::vector<int> written = {1,3,4};
    float**  streamlineValues = new float*[5];
    int***   pointValues      = new int**[5];
    for (int s = 0; s < 5; s++) {
        streamlineValues[s] = new float[1]{float(s)};
        pointValues[s]      = new int*[tractogram[s].size()];
        for (int p = 0; p < int(tractogram[s].size()); p++) pointValues[s][p] = new int[1]{100*s + p};
    }
    const std::vector<TractogramField> fields = {{STREAMLINE_OWNER, "index", FLOAT32_DT, 1, streamlineValues},
                                                 {POINT_OWNER,      "point", INT32_DT,   1, pointValues}};
    const std::map<std::string, std::vector<uint32_t>> groups = {{"a", {1,2}}, {"b", {0,2}}, {"c", {3,4}}};

    for (const std::string ext : {".vtk", ".trx"}) {
        INFO("extension: ", ext);
        const std::string fname = dir / ("out" + ext);
        REQUIRE(writeTractogram(fname, tractogram, fields, groups));

        TractogramReader reader(fname, false, true);
        REQUIRE(reader.getNumberOfStreamlines() == 3);
        TractogramField index = readTractogramField(reader, "index");
        TractogramField point = readTractogramField(reader, "point");
        REQUIRE(index.data != nullptr);
        REQUIRE(point.data != nullptr);
        for (int n = 0; n < 3; n++) {
            CHECK(reinterpret_cast<float**>(index.data)[n][0] == written[n]);
            const float second = (point.datatype == INT32_DT) ? float(reinterpret_cast<int***>(point.data)[n][1][0]) : reinterpret_cast<float***>(point.data)[n][1][0];
            CHECK(second == 100*written[n] + 1);
        }
        clearField(index, reader);
        clearField(point, reader);

        if (ext == ".trx") CHECK(reader.getGroups() == std::map<std::string, std::vector<uint32_t>>{{"a", {0}}, {"c", {1,2}}});
    }

    SUBCASE("ascii vtk") {
        TractogramWriter writer(dir / "ascii.vtk");
        writer.setVTKIsAscii(true);
        writer.setVTKFields(fields);
        REQUIRE(writer.open());
        REQUIRE(writer.writeBatch(tractogram));
        REQUIRE(writer.close());
        const std::string text = readText(dir / "ascii.vtk");
        CHECK(text.find("LOOKUP_TABLE default\n1\n3\n4\n")  != std::string::npos);
        CHECK(text.find("LOOKUP_TABLE default\n100\n101\n") != std::string::npos);
    }

    SUBCASE("only empty streamlines") {
        REQUIRE(writeTractogram(dir / "empty.trx", Tractogram(2), fields, groups));
        TractogramReader reader(dir / "empty.trx", false, true);
        CHECK(reader.isReady());
        CHECK(reader.getNumberOfStreamlines() == 0);
    }

    for (int s = 0; s < 5; s++) {
        for (int p = 0; p < int(tractogram[s].size()); p++) delete[] pointValues[s][p];
        delete[] pointValues[s];
        delete[] streamlineValues[s];
    }
    delete[] pointValues;
    delete[] streamlineValues;
}

TEST_CASE("reading with preload")
{
    TempDir dir;
    REQUIRE(writeTractogram(dir / "t.vtk", makeTractogram()));
    SUBCASE("getTractogram")     { TractogramReader r(dir / "t.vtk", true); CHECK(r.getTractogram().size()     == 3); }
    SUBCASE("getNumberOfPoints") { TractogramReader r(dir / "t.vtk", true); CHECK(r.getNumberOfPoints().size() == 4); }
    SUBCASE("reading after the end") {
        TractogramReader r(dir / "t.vtk", true);
        CHECK(r.getNextStreamlineBatch(3).size() == 3);
        CHECK_FALSE(std::get<0>(r.getNextStreamline()));
    }
}

TEST_CASE("trx groups")
{
    TempDir dir;
    const std::map<std::string, std::vector<uint32_t>> groups = {{"first", {0}}, {"others", {1,2}}};
    REQUIRE(writeTractogram(dir / "groups.trx", makeTractogram(), {}, groups));
    TractogramReader reader(dir / "groups.trx", false, true);
    CHECK(reader.getGroups() == groups);
}

// Indices change when some of the streamlines are removed
TEST_CASE("subsetGroups")
{
    const std::map<std::string, std::vector<uint32_t>> groups = {{"first", {0}}, {"others", {1,2}}};
    auto subset = subsetGroups(groups, {2,0});
    CHECK(subset.at("first")  == std::vector<uint32_t>{1});
    CHECK(subset.at("others") == std::vector<uint32_t>{0});
}

TEST_CASE("memory: tractogram files")
{
    TempDir dir;
    Tractogram tractogram = makeTractogram();

    for (const auto& ext : extensions) {
        DOCTEST_SUBCASE(ext.c_str()) {
            const std::string fname = dir / ("tracts" + ext);
            REQUIRE(write(fname, tractogram));
            checkNoLeak([&]() { write(fname, tractogram); });
            checkNoLeak([&]() { TractogramReader r(fname, false); r.getTractogram(); r.reset(); r.getNextStreamline(); });
            checkNoLeak([&]() { TractogramReader r(fname, true);  r.getStreamline(1); });
            checkNoLeak([&]() { TractogramReader r(fname); });
        }
    }

    SUBCASE("files that can't be read") {
        for (const auto& ext : extensions) writeText(dir / ("text" + ext), "This is not a tractogram");
        checkNoLeak([&]() {
            for (const auto& ext : extensions) {
                TractogramReader missing(dir / ("missing" + ext));
                TractogramReader text(dir / ("text" + ext));
            }
        });
    }

    SUBCASE("fields") {
        for (const std::string ext : {".vtk", ".trx"}) {
            const std::string fname = dir / ("fields" + ext);
            REQUIRE(writeTractogram(fname, tractogram));
            {
                TractogramReader reader(fname);
                std::vector<TractogramField> fields = {
                    makeTractogramFieldFromVector(reader, "s", std::vector<float>{7,8,9}),
                    makeTractogramFieldFromVector(reader, "p", std::vector<float>(20, 1))
                };
                REQUIRE(writeTractogram(fname, tractogram, fields));
                for (auto& f : fields) clearField(f, reader);
            }
            checkNoLeak([&]() {
                TractogramReader reader(fname, false, true);
                for (auto& f : readTractogramFields(reader))        clearField(f, reader);
                for (auto& f : readTractogramFields(reader, {0,2})) clearField(f, reader, {0,2});
                auto p = readTractogramField(reader, "p");          clearField(p, reader);
                auto s = readTractogramField(reader, "s");          clearField(s, reader);
            });
        }
    }
}

TEST_SUITE_END();
