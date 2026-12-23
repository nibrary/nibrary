#include "helpers.h"

using namespace NIBR;

TEST_SUITE_BEGIN("base");

TEST_CASE("splitString")
{
    CHECK(splitString("a,b,c", ',') == std::vector<std::string>{"a","b","c"});
    CHECK(splitString("a,,c",  ',') == std::vector<std::string>{"a","","c"});
    CHECK(splitString("abc",   ',') == std::vector<std::string>{"abc"});
    CHECK(splitString("",      ',').empty());
}

TEST_CASE("isNumber returns NAN if the text is not a number")
{
    CHECK(isNumber("12")   == doctest::Approx(12));
    CHECK(isNumber("-3.5") == doctest::Approx(-3.5));
    CHECK(isNumber("+.25") == doctest::Approx(0.25));
    for (const char* text : {"", "abc", "1.5mm", "1,5", "-", "1 2"}) {
        INFO("text: '", text, "'");
        CHECK(std::isnan(isNumber(text)));
    }
}

TEST_CASE("getCenterAndRadius")
{
    auto [isValid, center, radius] = getCenterAndRadius("1.5,-2,3,0.5");
    CHECK(isValid);
    checkPoint(center, 1.5f, -2, 3);
    CHECK(radius == doctest::Approx(0.5));

    for (const char* text : {"", "1,2,3", "1,2,3,4,5", "1,2,3,a", "1,2,3,4mm", "1,2,nan,4", "1,2,3,1e60"}) {
        INFO("text: '", text, "'");
        CHECK_FALSE(std::get<0>(getCenterAndRadius(text)));
    }
}

TEST_CASE("file extensions")
{
    CHECK(getFileExtension("folder/image.nii")       == "nii");
    CHECK(getFileExtension("folder/image.nii.gz")    == "nii.gz");
    CHECK(getFileExtension("a.b.c/surface.VTK")      == "vtk");
    CHECK(getFileExtension("a.b.c/noExtension")      == "");

    const std::string sep(1, std::filesystem::path::preferred_separator);
    CHECK(removeFileExtension("image.nii.gz")                == "image");
    CHECK(removeFileExtension("folder" + sep + "image.nii")  == "folder" + sep + "image");
    CHECK(removeFileExtension("folder.x" + sep + "image")    == "folder.x" + sep + "image");
    CHECK(replaceFileExtension("image.nii.gz", ".vtk")       == "image.vtk");
}

TEST_CASE("files and folders")
{
    TempDir dir;

    const std::string a = dir / "a.txt";
    const std::string b = dir / "sub/b.txt";

    CHECK_FALSE(existsFile(a));
    writeText(a, "content");
    CHECK(existsFile(a));
    CHECK_FALSE(existsFolder(a));

    CHECK(copyFile(a, b)); // Makes the folder too
    CHECK(existsFolder(dir / "sub"));
    CHECK(std::filesystem::file_size(b) == 7);

    CHECK(deleteFile(a));
    CHECK_FALSE(existsFile(a));
    CHECK_FALSE(copyFile(a, b));

    CHECK(makeFolder(dir / "x/y/z"));
    CHECK(existsFolder(dir / "x/y/z"));
    CHECK(deleteFolder(dir / "x"));
    CHECK_FALSE(existsFolder(dir / "x"));
}

TEST_CASE("readTripletsFromTextFile")
{
    TempDir dir;

    writeText(dir / "good.txt", "1 2 3\n-4.5 5 6e-1\n");
    auto [success, points] = readTripletsFromTextFile(dir / "good.txt");
    CHECK(success);
    REQUIRE(points.size() == 2);
    checkPoint(points[0], 1, 2, 3);
    checkPoint(points[1], -4.5f, 5, 0.6f);

    writeText(dir / "bad.txt", "1 2 3\n4 5\n");
    CHECK_FALSE(std::get<0>(readTripletsFromTextFile(dir / "bad.txt")));
    CHECK_FALSE(std::get<0>(readTripletsFromTextFile(dir / "missing.txt")));
}

TEST_CASE("readValuesFromFile")
{
    TempDir dir;
    const std::vector<float> values = {1.5f, -2, 3};
    {
        std::ofstream out(dir / "values.bin", std::ios::binary);
        out.write(reinterpret_cast<const char*>(values.data()), values.size()*sizeof(float));
    }
    auto [success, read] = readValuesFromFile<float>(dir / "values.bin");
    CHECK(success);
    CHECK(read == values);
    CHECK_FALSE(std::get<0>(readValuesFromFile<float>(dir / "missing.bin")));
}

TEST_CASE("removeIdx")
{
    auto remove = [](std::vector<int> v, std::vector<int> idx) { removeIdx(v, idx); return v; };
    const std::vector<int> v = {10,11,12,13,14};
    CHECK(remove(v, {})          == v);
    CHECK(remove(v, {0})         == std::vector<int>{11,12,13,14});
    CHECK(remove(v, {4})         == std::vector<int>{10,11,12,13});
    CHECK(remove(v, {3,1})       == std::vector<int>{10,12,14});
    CHECK(remove(v, {1,2,3})     == std::vector<int>{10,14});
    CHECK(remove(v, {0,1,2,3,4}) == std::vector<int>{});
}

TEST_CASE("vector searches")
{
    const std::vector<float> v = {0, 1, 2.5f, 4};
    CHECK(findClosestIndex     (v, 2.0f) == 2);
    CHECK(findFirstGreaterIndex(v, 2.0f) == 2);
    CHECK(findFirstGreaterIndex(v, 9.0f) == std::numeric_limits<std::size_t>::max());
    CHECK(findFirstSmallerIndex(std::vector<float>{4,3,1}, 3.5f) == 1);
    CHECK(findClosestIndex(std::vector<float>{}, 1.0f) == std::numeric_limits<std::size_t>::max());
}

TEST_CASE("linspace and getEvenlySeparatedSamples")
{
    CHECK(linspace(0.0, 1.0, 5) == std::vector<double>{0,0.25,0.5,0.75,1});
    CHECK(linspace(3.0, 1.0, 1) == std::vector<double>{3});
    CHECK(linspace(3.0, 1.0, 0).empty());
    CHECK(getEvenlySeparatedSamples(std::vector<int>{0,1,2,3,4,5,6,7,8}, 3) == std::vector<int>{0,4,8});
}

TEST_CASE("create_histogram")
{
    auto [centers, counts] = create_histogram(std::vector<float>{0,0.1f,0.9f,2}, 2);
    CHECK(centers == std::vector<float>{0.5f,1.5f});
    CHECK(counts  == std::vector<int>{3,1});

    CHECK(create_histogram(std::vector<float>{-5,0.4f,0.6f,9}, std::vector<float>{0,1}) == std::vector<int>{2,2});

    // All values are the same
    CHECK(create_histogram(std::vector<float>{2,2,2}, 4).second == std::vector<int>{3,0,0,0});
}

TEST_CASE("data types")
{
    CHECK(getTypeId(typeid(float))   == FLOAT32_DT);
    CHECK(getTypeId(typeid(int))     == INT32_DT);
    CHECK(getTypeId(typeid(int8_t))  == INT8_DT);
    CHECK(getTypeId(typeid(uint16_t))== UINT16_DT);
    for (const std::type_info* type : {&typeid(bool), &typeid(uint8_t), &typeid(int16_t), &typeid(int64_t), &typeid(double)})
        CHECK(getTypeId(getTypeName(*type)) == getTypeId(*type));
}

TEST_CASE("swapByteOrder")
{
    uint32_t x = 0x01020304;
    swapByteOrder(x);
    CHECK(x == 0x04030201);
}

TEST_CASE("errors are counted even if they are not displayed")
{
    const auto before = ERROR_COUNT().load();
    disp(MSG_ERROR, "Not displayed");
    disp(MSG_WARN,  "Not displayed");
    CHECK(ERROR_COUNT().load() == before + 1);
}

TEST_CASE("areFilesIdentical")
{
    TempDir dir;
    writeText(dir / "a", "content");
    writeText(dir / "b", "content");
    writeText(dir / "c", "c0ntent");
    CHECK(areFilesIdentical(dir / "a", dir / "b"));
    CHECK_FALSE(areFilesIdentical(dir / "a", dir / "c"));
}

TEST_SUITE_END();
