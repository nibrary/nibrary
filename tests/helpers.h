#pragma once

#include "nibrary.h"
#include "surface/surface_make.h"

// doctest has to be included last, since it defines macros with short names
#include "doctest/doctest.h"
#undef MESSAGE // Used by NIBR::disp

#include <iostream>
#include <sstream>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

// Amount of memory in use: bytes for builds with AddressSanitizer, and number of blocks allocated with "new" for others
long long memoryInUse();

// Runs a function several times, and fails if each run leaves more memory behind.
// The first runs are not counted, since they can allocate things that are kept on purpose.
template<typename F>
void checkNoLeak(F&& f)
{
    const int warmUp = 2;
    const int runs   = 4;

    for (int i = 0; i < warmUp; i++) f();

    const long long before = memoryInUse();
    for (int i = 0; i < runs; i++) f();
    const long long leaked = memoryInUse() - before;

    INFO("Memory left behind after ", runs, " runs: ", leaked);
    CHECK(leaked < runs); // Each run of a leaking function leaves at least one block or byte behind
}

// A folder for the outputs of a test, which is deleted at the end
class TempDir {
public:
    TempDir()  : path(NIBR::generateRandomFileNameInTempPath()) { std::filesystem::create_directories(path); }
    ~TempDir() { std::error_code ec; std::filesystem::remove_all(path, ec); }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    std::string operator/(const std::string& name) const { return (std::filesystem::path(path) / name).string(); }

private:
    std::string path;
};

// Keeps what is printed with std::cout
struct CaptureOutput {
    std::ostringstream text;
    std::streambuf*    original{std::cout.rdbuf(text.rdbuf())};
    ~CaptureOutput() {std::cout.rdbuf(original);}
};

// Adds a rule to the HARP dictionary. The original dictionary is restored at the end.
struct AddHarpRule {
    NIBR::HarpDictionary& dictionary{const_cast<NIBR::HarpDictionary&>(NIBR::getHarpDictionary())};
    NIBR::HarpDictionary  original{dictionary};
    AddHarpRule(const NIBR::HarpRule& rule) {dictionary.rules.push_back(rule);}
    ~AddHarpRule() {dictionary = original;}
};

// Errors are expected in some tests, so they are not displayed
class Quiet {
public:
    Quiet()  : previous(NIBR::VERBOSE()) { NIBR::VERBOSE() = NIBR::VERBOSE_QUIET; }
    ~Quiet() { NIBR::VERBOSE() = previous; }
private:
    decltype(NIBR::VERBOSE_QUIET) previous;
};

inline void writeText(const std::string& fname, const std::string& text)
{
    std::ofstream out(fname, std::ios::binary);
    out << text;
}

// Changes the number of threads, and puts it back at the end
class ThreadCount {
public:
    ThreadCount(int n) : previous(NIBR::MT::MAXNUMBEROFTHREADS()) { NIBR::MT::MAXNUMBEROFTHREADS() = n; }
    ~ThreadCount() { NIBR::MT::MAXNUMBEROFTHREADS() = previous; }
private:
    int previous;
};

inline void checkPoint(const NIBR::Point3D& p, float x, float y, float z, float tolerance = 1e-4f)
{
    INFO("[", p[0], ", ", p[1], ", ", p[2], "] should be [", x, ", ", y, ", ", z, "]");
    CHECK(std::fabs(p[0] - x) <= tolerance);
    CHECK(std::fabs(p[1] - y) <= tolerance);
    CHECK(std::fabs(p[2] - z) <= tolerance);
}

// N points with equal distances
inline NIBR::Streamline makeLine(const NIBR::Point3D& beg, const NIBR::Point3D& end, int N)
{
    NIBR::Streamline out;
    for (int n = 0; n < N; n++) {
        const float t = float(n) / float(N - 1);
        out.push_back({beg[0] + t*(end[0]-beg[0]), beg[1] + t*(end[1]-beg[1]), beg[2] + t*(end[2]-beg[2])});
    }
    return out;
}

inline void checkSameStreamlines(const NIBR::Tractogram& a, const NIBR::Tractogram& b, float tolerance = 1e-4f)
{
    REQUIRE(a.size() == b.size());
    for (std::size_t s = 0; s < a.size(); s++) {
        INFO("streamline ", s);
        REQUIRE(a[s].size() == b[s].size());
        for (std::size_t l = 0; l < a[s].size(); l++)
            checkPoint(a[s][l], b[s][l][0], b[s][l][1], b[s][l][2], tolerance);
    }
}

// Three streamlines with different lengths, which also have negative and fractional coordinates
inline NIBR::Tractogram makeTractogram()
{
    return {
        makeLine({0,0,0},            {9,0,0},     10),
        makeLine({-1.5f,2.25f,-3},   {4,-5,6.5f},  7),
        {{1,1,1}, {2,3,1}, {4,4,2}}
    };
}

// 3D or 4D image, where the center of the first voxel is at [0,0,0]
template<typename T>
void makeImage(NIBR::Image<T>& img, int64_t nx, int64_t ny, int64_t nz, int64_t nt = 1, float pixDim = 1.0f)
{
    const int64_t imgDims[7]    = {nx, ny, nz, nt, 1, 1, 1};
    const float   pixDims[7]    = {pixDim, pixDim, pixDim, 1, 1, 1, 1};
    const float   ijk2xyz[3][4] = {{pixDim,0,0,0}, {0,pixDim,0,0}, {0,0,pixDim,0}};
    img.create((nt > 1) ? 4 : 3, imgDims, pixDims, ijk2xyz, true);
}

// Closed box that goes from -half to half
inline NIBR::Surface makeBox(float half = 1.0f)
{
    return NIBR::surfMakeBox({-half, half, -half, half, -half, half});
}

// Box without the two triangles of its top side
inline NIBR::Surface makeOpenBox(float half = 1.0f)
{
    NIBR::Surface box = makeBox(half);
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (int n = 0; n < box.nv; n++) vertices.push_back({box.vertices[n][0], box.vertices[n][1], box.vertices[n][2]});
    for (int n = 0; n < box.nf; n++)
        if ((n != 2) && (n != 3)) faces.push_back({box.faces[n][0], box.faces[n][1], box.faces[n][2]});
    return NIBR::Surface(vertices, faces);
}

// Flat N x N grid of vertices on the z=0 plane, with 1 mm spacing
inline NIBR::Surface makePlane(int N)
{
    std::vector<std::vector<float>> vertices;
    std::vector<std::vector<int>>   faces;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < N; i++)
            vertices.push_back({float(i), float(j), 0.0f});
    for (int j = 0; j < N-1; j++)
        for (int i = 0; i < N-1; i++) {
            const int v = j*N + i;
            faces.push_back({v, v+1,   v+N+1});
            faces.push_back({v, v+N+1, v+N});
        }
    return NIBR::Surface(vertices, faces);
}
