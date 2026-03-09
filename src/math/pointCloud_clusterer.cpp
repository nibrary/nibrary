#include "base/multithreader.h"
#include "base/vectorOperations.h"
#include "pointCloud.h"
#include "base/verbose.h"
#include "math/randomThings.h"
#include "nanoflann/nanoflann.hpp"
#include <cstddef>
#include <limits>
#include <algorithm>
#include <mutex>
#include <string>
#include <tuple>
#include <random>
#include <numeric>

#define DISCOVERYTHRESHOLDSCALE 1.0f
#define MAXMINIBATCHSIZE        65536

using namespace NIBR;

typedef nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>, PointCloud, -1> KDTree;

struct NIBR::Clusterer::Impl {
    
    // Cluster data
    std::vector<Eigen::VectorXf> centers;
    std::vector<Eigen::VectorXd> sums;
    std::vector<size_t>          counts;
    int                          dim;
    int                          maxLeafSize;
    bool                         shuffle;
    std::mt19937                 rng;
    size_t                       totalProcessed;
    size_t                       maxCenterCount;
    size_t                       minCenterSize;
    
    // KDTrees
    PointCloud cloud, newCloud;
    std::unique_ptr<KDTree> kdtree, newkdtree;

    // Thresholds
    float                        hardDistanceThreshold; // Threshold, T
    float                        sqDiscoveryThreshold;
    
    // Trackers for the tight bounding radius
    std::vector<float>           maxSqDist;
    std::vector<float>           newMaxSqDist;
    std::vector<float>           sqDistBuffer;
    

    // Constructors
    Impl(int d, float finalThresh, size_t maxCount, size_t minSize, bool shuf)
    {

        dim            = d;
        maxCenterCount = maxCount;
        minCenterSize  = minSize;
        shuffle        = shuf;

        hardDistanceThreshold = finalThresh;
        sqDiscoveryThreshold  = (finalThresh * DISCOVERYTHRESHOLDSCALE) * (finalThresh * DISCOVERYTHRESHOLDSCALE);

        // Initialize random number generator
        std::random_device rd;
        rng.seed(rd());
        maxLeafSize = ((256/dim) > 10) ? 10 : (256/dim);

        cloud.points = &centers;
        kdtree = std::make_unique<KDTree>(dim, cloud, nanoflann::KDTreeSingleIndexAdaptorParams(maxLeafSize));
        kdtree->buildIndex();
        
        newCloud.points = &newCenters;
        newkdtree = std::make_unique<KDTree>(dim, newCloud, nanoflann::KDTreeSingleIndexAdaptorParams(maxLeafSize));
        newkdtree->buildIndex();

        totalProcessed = 0;
    }

    // Reusable buffers to avoid reallocations
    std::vector<int>             assignmentsBuffer;
    std::vector<size_t>          unassignedIndicesBuffer;
    std::vector<Eigen::VectorXf> newCenters;
    std::vector<Eigen::VectorXd> newSums;
    std::vector<double>          newCounts;

};

NIBR::Clusterer::Clusterer(int dim, float distanceThreshold, size_t maxCenterCount, size_t minCenterSize, bool shuffle) {
    pImpl = new Impl(dim, distanceThreshold, maxCenterCount, minCenterSize, shuffle);
}

NIBR::Clusterer::~Clusterer() {
    delete pImpl;
}

void NIBR::Clusterer::setCenters(const std::vector<Eigen::VectorXf>& centers) {
    pImpl->centers = centers;
    if (!centers.empty()) {
        pImpl->dim = centers[0].size();
        pImpl->sums.assign(centers.size(), Eigen::VectorXd::Zero(pImpl->dim));
        pImpl->counts.assign(centers.size(), 0);
        pImpl->maxSqDist.assign(centers.size(), 0.0f);
    } else {
        pImpl->sums.clear();
        pImpl->counts.clear();
        pImpl->maxSqDist.clear();
    }
    pImpl->cloud.points = &pImpl->centers;
    pImpl->kdtree->buildIndex();
}

std::vector<Eigen::VectorXf> NIBR::Clusterer::getClusterCenters() const {
    return pImpl->centers;
}

std::vector<size_t> NIBR::Clusterer::getNumberOfElementsInEachCluster() const {
    return pImpl->counts;
}

size_t NIBR::Clusterer::getClusterCenterCount() const {
    return pImpl->centers.size();
}

std::tuple<int, float> findClosestCenter(const KDTree* kdtree, const Eigen::VectorXf& point) {
    if (kdtree->size_ == 0) return {-1, std::numeric_limits<float>::quiet_NaN()};
    
    size_t closestCenterIndex   = 0; 
    float  squaredDist          = std::numeric_limits<float>::max();

    nanoflann::KNNResultSet<float> resultSet(1);
    resultSet.init(&closestCenterIndex, &squaredDist);
    kdtree->findNeighbors(resultSet, point.data(), nanoflann::SearchParameters());
    
    return std::make_tuple((int)closestCenterIndex, squaredDist);
}

std::pair<int, float> NIBR::Clusterer::assign(const Eigen::VectorXf& point) {
    if (!pImpl->kdtree || pImpl->centers.empty()) {
        return {-1, std::numeric_limits<float>::quiet_NaN()};
    }
    
    auto [idx, sqDist] = findClosestCenter(pImpl->kdtree.get(), point);
    
    return {idx, sqDist}; 
}

void NIBR::Clusterer::updateCenters() {
    
    if (pImpl->centers.empty()) return;

    std::vector<int> toRemove;
    std::mutex toRemoveMutex;

    auto shiftAndCalcBounds = [&](const NIBR::MT::TASK& task) {
        size_t i = task.no;
        if (pImpl->counts[i] >= pImpl->minCenterSize) {
            pImpl->centers[i] = (pImpl->sums[i] / double(pImpl->counts[i])).cast<float>();
        } else {
            std::lock_guard<std::mutex> lock(toRemoveMutex);
            toRemove.push_back(i);
        }
    };
    NIBR::MT::MTRUN(static_cast<size_t>(pImpl->centers.size()), "Updating centers", shiftAndCalcBounds);

    // Remove empty clusters
    removeIdx(pImpl->centers, toRemove);
    removeIdx(pImpl->counts,  toRemove);
    removeIdx(pImpl->sums,    toRemove);

    if (pImpl->maxCenterCount < std::numeric_limits<size_t>::max()) {

        // Sort the clusters with respect to their size
        std::vector<size_t> sorted_indices(pImpl->centers.size());
        std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
        std::sort(sorted_indices.begin(), sorted_indices.end(), [&](size_t a, size_t b) {return pImpl->counts[a] > pImpl->counts[b];});

        // Determine max output count
        size_t maxOut = std::min(pImpl->maxCenterCount,sorted_indices.size());

        // Create temporary copies to make the reordering simple
        std::vector<Eigen::VectorXf> sorted_centers(maxOut);
        std::vector<Eigen::VectorXd> sorted_sums(maxOut);
        std::vector<size_t>          sorted_counts(maxOut);

        for (size_t i = 0; i < maxOut; ++i) {
            sorted_centers[i]   = pImpl->centers[sorted_indices[i]];
            sorted_sums[i]      = pImpl->sums[sorted_indices[i]];
            sorted_counts[i]    = pImpl->counts[sorted_indices[i]];
        }

        // Replace originals
        pImpl->centers  = std::move(sorted_centers);
        pImpl->sums     = std::move(sorted_sums);
        pImpl->counts   = std::move(sorted_counts);
        
    }

    // Rebuild the final static KD-Tree for external assignments
    pImpl->cloud.points = &pImpl->centers;
    pImpl->kdtree->buildIndex();
}

void NIBR::Clusterer::process(const std::vector<Eigen::VectorXf>& points) {
    
    if (points.empty()) return;
    pImpl->totalProcessed += points.size();
    disp(MSG_INFO,"Adding %zu points. Total point count: %zu",points.size(),pImpl->totalProcessed);

    // -----------------------------------------------------
    // PHASE 1: Assign existing cluster centers in parallel
    // -----------------------------------------------------

    size_t N = points.size();

    if (pImpl->assignmentsBuffer.size() < N) pImpl->assignmentsBuffer.resize(N);
    if (pImpl->sqDistBuffer.size() < N)      pImpl->sqDistBuffer.resize(N);

    int*    assignments = pImpl->assignmentsBuffer.data();
    float*  sqDistances = pImpl->sqDistBuffer.data();

    float currentSqThreshold = pImpl->sqDiscoveryThreshold;
    
    auto searchTask = [&](NIBR::MT::TASK task) -> void {
        auto [closestIdx, sqDist] = findClosestCenter(pImpl->kdtree.get(), points[task.no]);

        if (sqDist < currentSqThreshold) {
            assignments[task.no] = closestIdx;
            sqDistances[task.no] = sqDist;
        } else {
            assignments[task.no] = -1;
        }
    };
    
    if (!pImpl->centers.empty()) {
        NIBR::MT::MTRUN(N, searchTask);
    } else {
        for (size_t i = 0; i < N; ++i) {
            assignments[i] = -1;
        }
    }
    

    // -------------------------------
    // PHASE 2: Accumulate assignments
    // -------------------------------
    
    pImpl->unassignedIndicesBuffer.clear();
    
    for (size_t i = 0; i < N; ++i) {
        int idx = assignments[i];
        
        if (idx != -1) {
            // Assign to existing cluster: Update stats
            pImpl->sums[idx]   += points[i].cast<double>(); // Update the sum of points in the cluster
            pImpl->counts[idx]++;                           // Update the count of points in the cluster
            if (sqDistances[i] > pImpl->maxSqDist[idx]) {
                pImpl->maxSqDist[idx] = sqDistances[i];     // Update the maximum squared distance for this cluster
            }
        } else {
            // Save for batch processing
            pImpl->unassignedIndicesBuffer.push_back(i); // Store absolute index
        }
    }

    // If there are no unassigned, we are done
    if (pImpl->unassignedIndicesBuffer.empty()) return;

    
    // ----------------------------
    // PHASE 3: Create new clusters
    // ----------------------------

    // We will process unassigned points in batches
    int unaCnt = pImpl->unassignedIndicesBuffer.size();

    if (pImpl->shuffle) {
        std::shuffle(pImpl->unassignedIndicesBuffer.begin(), pImpl->unassignedIndicesBuffer.end(), pImpl->rng);
    }

    // Reuse buffers for new centers
    pImpl->newCenters.clear();
    pImpl->newSums.clear();
    pImpl->newCounts.clear();
    pImpl->newMaxSqDist.clear();

    int miniBatchSize;
    if      (unaCnt <= 100000)  miniBatchSize = 1000;
    else if (unaCnt <= 1000000) miniBatchSize = 10000;
    else                        miniBatchSize = MAXMINIBATCHSIZE;

    for (int start = 0; start < unaCnt; start += miniBatchSize) {

        int end              = std::min(start + miniBatchSize, unaCnt);
        int currentBatchSize = end - start;

        // ------------------------------------------------
        // Step A: Parallel assignment to known NEW centers
        // ------------------------------------------------
        // We use a simple byte array: 0 = Assigned, 1 = Miss
        std::vector<uint8_t> localMisses(currentBatchSize, 0);

        if (!pImpl->newCenters.empty()) {
    
            // 1. Determine how many chunks (threads) to use
            int numChunks = std::min(NIBR::MT::MAXNUMBEROFTHREADS(), currentBatchSize);

            // 2. Allocate lock-free thread-local storage for this batch
            size_t numNewCenters = pImpl->newCenters.size();
            std::vector<std::vector<Eigen::VectorXd>> localSums(numChunks, std::vector<Eigen::VectorXd>(numNewCenters, Eigen::VectorXd::Zero(pImpl->dim)));
            std::vector<std::vector<double>>          localCounts(numChunks, std::vector<double>(numNewCenters, 0.0));
            std::vector<std::vector<float>>           localMaxSqDist(numChunks, std::vector<float>(numNewCenters, 0.0f));

            // 3. Define the chunked task
            auto attemptAssignChunk = [&](NIBR::MT::TASK task) -> void {
                int chunkIdx = task.no;
                
                // Calculate the range of points this specific chunk is responsible for
                int startIdx = (currentBatchSize * chunkIdx) / numChunks;
                int endIdx   = (currentBatchSize * (chunkIdx + 1)) / numChunks;

                for (int i = startIdx; i < endIdx; ++i) {
                    size_t realIdx = pImpl->unassignedIndicesBuffer[start + i];
                    const auto& p  = points[realIdx];

                    auto [closestIdx, sqDist] = findClosestCenter(pImpl->newkdtree.get(), p);

                    if (sqDist < currentSqThreshold) {
                        localSums[chunkIdx][closestIdx]   += p.cast<double>();
                        localCounts[chunkIdx][closestIdx] += 1.0;
                        // Track thread-local max distance
                        if (sqDist > localMaxSqDist[chunkIdx][closestIdx]) {
                            localMaxSqDist[chunkIdx][closestIdx] = sqDist;
                        }
                    } else {
                        localMisses[i] = 1;
                    }
                }
            };

            // 4. Run the chunks in parallel
            NIBR::MT::MTRUN(numChunks, attemptAssignChunk);

            // 5. Merge local arrays into the global pImpl arrays sequentially
            for (int chunkIdx = 0; chunkIdx < numChunks; ++chunkIdx) {
                for (size_t k = 0; k < numNewCenters; ++k) {
                    if (localCounts[chunkIdx][k] > 0) {
                        pImpl->newSums[k]   += localSums[chunkIdx][k];
                        pImpl->newCounts[k] += localCounts[chunkIdx][k];
                        if (localMaxSqDist[chunkIdx][k] > pImpl->newMaxSqDist[k]) {
                            pImpl->newMaxSqDist[k] = localMaxSqDist[chunkIdx][k];
                        }
                    }
                }
            }

        } else {
            std::fill(localMisses.begin(), localMisses.end(), 1);
        }

        // -----------------------
        // Step B: Serial creation
        // -----------------------
        // Now we take the points that failed the tree search and 
        // cluster them against EACH OTHER and add to the global list.
        // This MUST be serial to prevent duplicates.
        
        size_t centersAddedBeforeThisStep = pImpl->newCenters.size();

        for (int i = 0; i < currentBatchSize; ++i) {
            if (localMisses[i] == 1) {
                size_t realIdx = pImpl->unassignedIndicesBuffer[start + i];
                const auto& p  = points[realIdx];

                int bestCenter = -1;
                float bestDist = 0.0f;
                
                // Greedy linear scan of RECENTLY added centers
                for (size_t k = centersAddedBeforeThisStep; k < pImpl->newCenters.size(); ++k) {
                    float dist = (p - pImpl->newCenters[k]).squaredNorm();
                    if (dist < currentSqThreshold) {
                        bestCenter = k;
                        bestDist   = dist;
                        break;
                    }
                }

                if (bestCenter != -1) {
                    // Update recent center
                    pImpl->newSums[bestCenter]    += p.cast<double>();
                    pImpl->newCounts[bestCenter]  += 1.0;
                    if (bestDist > pImpl->newMaxSqDist[bestCenter]) pImpl->newMaxSqDist[bestCenter] = bestDist;
                } else {
                    // Create BRAND NEW center
                    pImpl->newCenters.push_back(p);
                    pImpl->newSums.push_back(p.cast<double>());
                    pImpl->newCounts.push_back(1.0);
                    pImpl->newMaxSqDist.push_back(0.0f);
                }
            }
        }

        // --------------------
        // Step C: Rebuild Tree
        // --------------------
        if (pImpl->newCenters.size() > centersAddedBeforeThisStep) {
            pImpl->newkdtree->buildIndex(); 
        }

    }

    // -------------------------------------
    // PHASE 4: Merge New Clusters to Global
    // -------------------------------------

    if (!pImpl->newCenters.empty()) {

        pImpl->centers.   insert(pImpl->centers.end(),   pImpl->newCenters.begin(),   pImpl->newCenters.end());
        pImpl->sums.      insert(pImpl->sums.end(),      pImpl->newSums.begin(),      pImpl->newSums.end());
        pImpl->counts.    insert(pImpl->counts.end(),    pImpl->newCounts.begin(),    pImpl->newCounts.end());
        pImpl->maxSqDist. insert(pImpl->maxSqDist.end(), pImpl->newMaxSqDist.begin(), pImpl->newMaxSqDist.end());

        pImpl->kdtree->buildIndex();
    }

    disp(MSG_INFO,"%zu far points found. %zu new cluster centers added. Total cluster count: %zu",pImpl->unassignedIndicesBuffer.size(),pImpl->newCenters.size(),pImpl->centers.size());
    
}