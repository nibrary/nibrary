#include "tractogramDerivatives.h"
#include "math/gaussian.h"
#include "dMRI/tractography/mappers/tractogram2imageMapper.h"
#include "dMRI/tractography/mappers/tractogramMap_imageIndexer.h"
#include "dMRI/tractography/mappers/tractogramMap_surfaceIndexer.h"
#include "dMRI/tractography/mappers/gridder_4streamlineIdAndGaussianWeightedLength_memVector.h"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <set>
#include <unordered_map>
#include <unordered_set>

#define DEFAULTSPLITCOUNT 100

using namespace NIBR;

namespace {

enum OUTPUTTYPE {WEIGHTED_DIRECT, WEIGHTED_MAGNITUDE, BINARY_DIRECT, BINARY_MAGNITUDE};

using SurfaceIndex = std::vector<std::vector<std::pair<int, float>>>;

// Keeps the splits that are already computed for each direction
using DoneSplits = std::unordered_map<int,std::set<int>>;

std::vector<OUTPUTTYPE> getOutputs(DirDerMode mode)
{
    switch (mode) {
        case DIRDER_WEIGHTED_DIRECT:    return {WEIGHTED_DIRECT};
        case DIRDER_WEIGHTED_MAGNITUDE: return {WEIGHTED_MAGNITUDE};
        case DIRDER_BINARY_DIRECT:      return {BINARY_DIRECT};
        case DIRDER_BINARY_MAGNITUDE:   return {BINARY_MAGNITUDE};
        case DIRDER_WEIGHTED:           return {WEIGHTED_DIRECT, WEIGHTED_MAGNITUDE};
        case DIRDER_BINARY:             return {BINARY_DIRECT,   BINARY_MAGNITUDE};
        case DIRDER_ALL:                return {WEIGHTED_DIRECT, WEIGHTED_MAGNITUDE, BINARY_DIRECT, BINARY_MAGNITUDE};
    }
    return {};
}

// Returns the output name without extension
std::string getOutputName(const std::string& prefix, OUTPUTTYPE type, int dirNo)
{
    std::string name;
    switch (type) {
        case WEIGHTED_DIRECT:    name = "_weighted-direct_dir-";    break;
        case WEIGHTED_MAGNITUDE: name = "_weighted-magnitude_dir-"; break;
        case BINARY_DIRECT:      name = "_binary-direct_dir-";      break;
        case BINARY_MAGNITUDE:   name = "_binary-magnitude_dir-";   break;
    }
    return prefix + name + std::to_string(dirNo + 1);
}

// The image is first written to a temporary file. So the existing image is not lost, if the program is stopped while writing.
bool writeOutput(Image<float>& img, const std::string& name)
{
    const std::string tmpName = name + "_tmp.nii.gz";
    img.write(tmpName);

    std::error_code ec;
    std::filesystem::rename(tmpName, name + ".nii.gz", ec);
    if (ec) {
        disp(MSG_ERROR,"Can't write %s.nii.gz", name.c_str());
        return false;
    }
    return true;
}

// Reads the log, which has lines such as "split: 12 / 100, runtime: 3.1415 sec"
bool readLog(const std::string& logFileName, std::set<int>& done, int& splitCount)
{
    std::ifstream logFile(logFileName);
    std::string line;

    while (std::getline(logFile, line)) {
        if (line.empty()) continue;

        int split, total;
        if ((std::sscanf(line.c_str(), "split: %d / %d,", &split, &total) != 2) || (split < 1) || (split > total)) {
            disp(MSG_WARN, "Ignoring the invalid line in %s: %s", logFileName.c_str(), line.c_str());
            continue;
        }

        if ((splitCount != 0) && (splitCount != total)) {
            disp(MSG_ERROR, "Split count is %d, but it was %d in the previous computation (%s).", splitCount, total, logFileName.c_str());
            return false;
        }

        splitCount = total;
        done.insert(split - 1);
    }

    return true;
}

// Checks the previous computations, sets splitCount and splitList, and creates the outputs that don't exist
bool prepOutputs(const std::string &prefix, Image<float> &temp, DirDerMode mode, const std::vector<int> &dirList, int &splitCount, std::vector<int> &splitList, DoneSplits &doneSplits, bool resume)
{

    if (splitCount < 0) {
        disp(MSG_ERROR, "Split count can't be negative.");
        return false;
    }

    const auto outputs = getOutputs(mode);

    for (const auto& n : dirList) {
        
        bool isFirst = true;

        for (const auto& type : outputs) {

            const std::string name = getOutputName(prefix, type, n);
            std::set<int> done;

            if (resume && existsFile(name + ".nii.gz")) {

                Image<float> prev(name + ".nii.gz");
                if (!prev.readHeader() || !hasSameGrid(prev, temp)) {
                    disp(MSG_ERROR, "Can't continue, because %s.nii.gz does not have the same dimensions and coordinate space.", name.c_str());
                    return false;
                }

                if (!readLog(name + "_log", done, splitCount)) return false;

            }

            // A split is done only if it is done for all the outputs
            if (isFirst) {
                doneSplits[n] = done;
            } else {
                std::set<int> common;
                for (const auto& s : doneSplits[n]) {
                    if (done.count(s)) common.insert(s);
                }
                doneSplits[n] = common;
            }
            isFirst = false;

        }
    }

    if (splitCount == 0) {
        if (!splitList.empty()) {
            disp(MSG_ERROR, "Split count must be given to compute only some of the splits.");
            return false;
        }
        splitCount = DEFAULTSPLITCOUNT;
    }

    if (splitList.empty()) {
        for (int n = 0; n < splitCount; n++) splitList.push_back(n);
    }

    for (const auto& s : splitList) {
        if ((s < 0) || (s >= splitCount)) {
            disp(MSG_ERROR, "Split %d does not exist. Split count is %d.", s + 1, splitCount);
            return false;
        }
    }

    disp(MSG_INFO, "Using split count: %d", splitCount);

    // Create empty output images and logs
    Image<float> out;
    out.createFromTemplate(temp, true);

    for (const auto& n : dirList) {
        for (const auto& type : outputs) {
            const std::string name = getOutputName(prefix, type, n);
            if (!resume || !existsFile(name + ".nii.gz")) {
                std::ofstream logFile(name + "_log", std::ios::trunc);
                if (!logFile.is_open()) {
                    disp(MSG_ERROR, "Can't write %s_log", name.c_str());
                    return false;
                }
                if (!writeOutput(out, name)) return false;
            }
        }
    }

    return true;
}

// Aligns contributions with voxels. Both are in ascending order, but contributions don't have the voxels without any streamlines.
void insertMissingContributions(Contributions &contributions, const std::vector<int64_t> &voxels)
{
    Contributions result;
    result.reserve(voxels.size());

    std::size_t i = 0;
    for (const auto& v : voxels) {
        if ((i < contributions.size()) && (contributions[i].first == v)) {
            result.push_back(std::move(contributions[i++]));
        } else {
            result.emplace_back(v, std::vector<SegmentContribution>{});
        }
    }

    contributions.swap(result);
}

bool computeAndWriteDerivative_mem(
    const std::string &prefix,
    int dirNo,
    const std::vector<int64_t> &voxels,
    const SurfaceIndex &surfaceInds,
    const Contributions &posCont,
    const Contributions &negCont,
    float step,
    const std::vector<OUTPUTTYPE> &outputs)
{

    // Previous splits are already in the output images
    std::vector<Image<float>> img(outputs.size());
    for (std::size_t n = 0; n < outputs.size(); n++) {
        img[n].setFilePath(getOutputName(prefix, outputs[n], dirNo) + ".nii.gz");
        if (!img[n].read()) {
            disp(MSG_ERROR, "Can't read %s", img[n].filePath.c_str());
            return false;
        }
    }

    auto procVoxel = [&](const NIBR::MT::TASK &task) -> void
    {

        // Connectivity of vertices with positive and negative shifts
        std::unordered_map<int, std::pair<float,float>> conn;

        for (const auto &[streamlineId, contribution] : posCont[task.no].second) {
            for (const auto &[vertexId, streamlineDist] : surfaceInds[streamlineId]) {
                conn[vertexId].first += streamlineDist * contribution;
            }
        }

        for (const auto &[streamlineId, contribution] : negCont[task.no].second) {
            for (const auto &[vertexId, streamlineDist] : surfaceInds[streamlineId]) {
                conn[vertexId].second += streamlineDist * contribution;
            }
        }

        float val[4] = {0.0f, 0.0f, 0.0f, 0.0f};

        for (const auto &[vertexId, c] : conn) {
            const float weightedDiff = c.first - c.second;
            const float binaryDiff   = float(c.first > 0) - float(c.second > 0);

            val[WEIGHTED_DIRECT]    += weightedDiff;
            val[WEIGHTED_MAGNITUDE] += std::fabs(weightedDiff);
            val[BINARY_DIRECT]      += binaryDiff;
            val[BINARY_MAGNITUDE]   += std::fabs(binaryDiff);
        }

        for (std::size_t n = 0; n < outputs.size(); n++) {
            img[n].data[voxels[task.no]] = val[outputs[n]] / step;
        }

    };
    NIBR::MT::MTRUN(voxels.size(), procVoxel);

    for (std::size_t n = 0; n < outputs.size(); n++) {
        if (!writeOutput(img[n], getOutputName(prefix, outputs[n], dirNo))) return false;
    }

    return true;
}

bool structuralConnectivityDiff_mem(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, const std::string &path2surfIndex, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, const std::vector<int> &splitList, DoneSplits &doneSplits, bool isCentral)
{

    bool isAllDone = true;
    for (const auto& n : dirList) {
        for (const auto& s : splitList) {
            if (doneSplits[n].count(s) == 0) isAllDone = false;
        }
    }
    if (isAllDone) {
        disp(MSG_INFO, "All done. No remaining splits.");
        return true;
    }

    if (!prepDerivative(temp, maskImg, tractogram, dirs, dirList, step)) return false;

    std::vector<int64_t> inds;
    for (int64_t i = 0; i < maskImg.voxCnt; i++) {
        if (maskImg.data[i] > 0) inds.push_back(i);
    }
    if (inds.empty()) disp(MSG_WARN, "There are no voxels to compute.");

    // Surface index is kept in memory
    const SurfaceIndex surfaceInds = NIBR::readSurfaceIndexing(tractogram, path2surfIndex);
    if (surfaceInds.size() != tractogram.numberOfStreamlines) return false;

    const auto outputs = getOutputs(mode);
    const auto ranges  = MT::createTaskRange(inds.size(), splitCount);

    Gaussian3D_evaluator_4squaredDist G(4 * temp.pixDims[0] * temp.pixDims[0], temp.pixDims[0] * 0.5, 1000000);

    bool ***mask = new bool **[temp.imgDims[0]];
    for (int i = 0; i < temp.imgDims[0]; i++) {
        mask[i] = new bool *[temp.imgDims[1]];
        for (int j = 0; j < temp.imgDims[1]; j++) {
            mask[i][j] = new bool[temp.imgDims[2]]();
        }
    }

    auto setMask = [&](const std::vector<int64_t> &voxels, bool val) {
        int64_t i, j, k;
        for (const auto &v : voxels) {
            maskImg.ind2sub(v, i, j, k);
            mask[i][j][k] = val;
        }
    };

    auto indexVoxels = [&](std::vector<int64_t> &voxels, const Point3D& dir, float shift, Contributions &contributions) {
        Image<int> shifted = shiftImage(temp, dir, shift);
        index2image<int>(tractogram, shifted, mask, voxels, processor_4streamlineIdAndGaussionWeightedLength_memVector<int>, indexStreamlineIdAndGaussionWeightedLength_memVector<int>, allocateGrid_4streamlineIdAndGaussionWeightedLength_memVector<int>, deallocateGrid_4streamlineIdAndGaussionWeightedLength_memVector<int>, (void *)(&G), &contributions);
        insertMissingContributions(contributions, voxels);
    };

    auto run = [&]() -> bool {

        for (const auto& s : splitList) {

            // Voxels of only this split are processed
            std::vector<int64_t> voxels(inds.begin() + ranges[s].first, inds.begin() + ranges[s].second + 1);
            setMask(voxels, true);

            Contributions posCont, negCont;
            bool isReferenceReady = false;

            for (const auto& n : dirList) {

                if (doneSplits[n].count(s)) {
                    disp(MSG_INFO, "Split %d / %d, direction %d is already done.", s + 1, splitCount, n + 1);
                    continue;
                }

                disp(MSG_INFO, "Computing split %d / %d, direction %d", s + 1, splitCount, n + 1);
                auto start = std::chrono::steady_clock::now();

                // There can be less voxels than splits
                if (!voxels.empty()) {

                    if (isCentral) {
                        indexVoxels(voxels, dirs[n],  step * 0.5f, posCont);
                        indexVoxels(voxels, dirs[n], -step * 0.5f, negCont);
                    } else {
                        indexVoxels(voxels, dirs[n], step, posCont);
                        if (!isReferenceReady) indexVoxels(voxels, dirs[n], 0.0f, negCont); // This is the same for all directions
                        isReferenceReady = true;
                    }

                    if (!computeAndWriteDerivative_mem(prefix, n, voxels, surfaceInds, posCont, negCont, step, outputs)) return false;

                }

                std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;

                for (const auto& type : outputs) {
                    std::ofstream logFile(getOutputName(prefix, type, n) + "_log", std::ios::app);
                    logFile << "split: " << s + 1 << " / " << splitCount << ", runtime: " << to_string_with_precision(elapsed.count()) << " sec\n";
                }

            }

            setMask(voxels, false);

        }

        return true;

    };

    bool success = run();

    for (int i = 0; i < temp.imgDims[0]; i++) {
        for (int j = 0; j < temp.imgDims[1]; j++) {
            delete[] mask[i][j];
        }
        delete[] mask[i];
    }
    delete[] mask;

    if (success) disp(MSG_INFO, "Derivative computation completed.");

    return success;
}

bool diffWithIndex(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, const std::string &path2surfIndex, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> splitList, bool resume, bool isCentral)
{
    DoneSplits doneSplits;
    if (!prepOutputs(prefix, temp, mode, dirList, splitCount, splitList, doneSplits, resume)) return false;
    return structuralConnectivityDiff_mem(prefix, temp, maskImg, tractogram, path2surfIndex, dirs, dirList, step, mode, splitCount, splitList, doneSplits, isCentral);
}

bool diffWithSurface(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, Surface &surf, float sigma, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> &splitList, bool resume, bool isCentral)
{
    std::string path2surfIndex = generateRandomFileNameInThisPath(prefix);
    index2surface(tractogram, surf, sigma, path2surfIndex);
    bool success = diffWithIndex(prefix, temp, maskImg, tractogram, path2surfIndex, dirs, dirList, step, mode, splitCount, splitList, resume, isCentral);
    deleteFile((path2surfIndex + "_pos.bin"));
    deleteFile((path2surfIndex + "_idx.bin"));
    return success;
}

}

bool NIBR::structuralConnectivityForwardDiff_mem(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, Surface &surf, float sigma, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> &splitList, bool resume)
{
    return diffWithSurface(prefix, temp, maskImg, tractogram, surf, sigma, dirs, dirList, step, mode, splitCount, splitList, resume, false);
}

bool NIBR::structuralConnectivityCentralDiff_mem(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, Surface &surf, float sigma, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> &splitList, bool resume)
{
    return diffWithSurface(prefix, temp, maskImg, tractogram, surf, sigma, dirs, dirList, step, mode, splitCount, splitList, resume, true);
}

bool NIBR::structuralConnectivityForwardDiff_mem(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, std::string path2surfIndex, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> &splitList, bool resume)
{
    return diffWithIndex(prefix, temp, maskImg, tractogram, path2surfIndex, dirs, dirList, step, mode, splitCount, splitList, resume, false);
}

bool NIBR::structuralConnectivityCentralDiff_mem(const std::string &prefix, Image<float> &temp, Image<int8_t> &maskImg, TractogramReader &tractogram, std::string path2surfIndex, std::vector<Point3D> &dirs, std::vector<int> &dirList, float step, DirDerMode mode, int splitCount, std::vector<int> &splitList, bool resume)
{
    return diffWithIndex(prefix, temp, maskImg, tractogram, path2surfIndex, dirs, dirList, step, mode, splitCount, splitList, resume, true);
}
