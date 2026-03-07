#include "base/multithreader.h"
#include "pointCloud.h"
#include "base/verbose.h"
#include "math/randomThings.h"
#include "nanoflann/nanoflann.hpp"
#include <cstddef>
#include <limits>
#include <algorithm>
#include <string>
#include <tuple>
#include <random>
#include <numeric>

#define DISCOVERYTHRESHOLDSCALE 0.5f
#define MAXMINIBATCHSIZE        65536

using namespace NIBR;

typedef nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>, PointCloud, -1> KDTree;

struct NIBR::Clusterer::Impl {
    
    // Cluster data
    std::vector<Eigen::VectorXf> centers;
    std::vector<Eigen::VectorXd> sums;
    std::vector<double>          counts;
    int                          dim;
    int                          maxLeafSize;
    bool                         shuffle;
    std::mt19937                 rng;
    size_t                       totalProcessed;
    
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
    Impl(int d, float finalThresh, bool shuf) : 
        dim(d),
        shuffle(shuf), 
        kdtree(nullptr),
        hardDistanceThreshold(finalThresh), 
        sqDiscoveryThreshold((finalThresh * DISCOVERYTHRESHOLDSCALE) * (finalThresh * DISCOVERYTHRESHOLDSCALE))
    {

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

NIBR::Clusterer::Clusterer(int dim,float distanceThreshold, bool shuffle) {
    pImpl = new Impl(dim, distanceThreshold, shuffle);
}

NIBR::Clusterer::~Clusterer() {
    delete pImpl;
}

void NIBR::Clusterer::setCenters(const std::vector<Eigen::VectorXf>& centers) {
    pImpl->centers = centers;
    if (!centers.empty()) {
        pImpl->dim = centers[0].size();
        pImpl->sums.assign(centers.size(), Eigen::VectorXd::Zero(pImpl->dim));
        pImpl->counts.assign(centers.size(), 0.0);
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

std::vector<double> NIBR::Clusterer::getClusterCounts() const {
    return pImpl->counts;
}

int NIBR::Clusterer::getClusterCenterCount() const {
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

void NIBR::Clusterer::updateAndSqueezeCenters() {
    
    if (pImpl->centers.empty()) return;

    std::vector<float> boundedRadii(pImpl->centers.size(), 0.0f);

    // ---------------------------------------------------------
    // 1. SHIFT CENTERS & CALCULATE TIGHT BOUNDS
    // ---------------------------------------------------------
    for (size_t i = 0; i < pImpl->centers.size(); ++i) {
        if (pImpl->counts[i] > 0) {
            Eigen::VectorXf target = (pImpl->sums[i] / pImpl->counts[i]).cast<float>();
            float shift_len = (target - pImpl->centers[i]).norm();
            float r_true    = std::sqrt(pImpl->maxSqDist[i]);
            
            pImpl->centers[i] = target;
            boundedRadii[i]   = r_true + shift_len; 
        }
    }

    // ---------------------------------------------------------
    // 2. THE SQUEEZE (O(1) Mutating Bounding Ball Agglomeration)
    // ---------------------------------------------------------
    float T = pImpl->hardDistanceThreshold;
    const float twoT = 2.0f * T;
    float search_radius_sq = twoT * twoT;
    const float T_eps = T + 1e-5f; // Precision guard
    
    bool merged_any = true;
    
    while (merged_any) {

        merged_any = false;

        // Track merge progress for early exit
        size_t starting_center_count  = pImpl->centers.size();
        size_t merges_this_pass       = 0;
        
        // Ensure tree is up to date for neighbor searches
        pImpl->cloud.points = &pImpl->centers;
        pImpl->kdtree->buildIndex();

        std::vector<bool> active(pImpl->centers.size(), true);
        std::vector<bool> locked(pImpl->centers.size(), false); 
        
        // Sort indices by count descending (merge into denser cores first)
        std::vector<size_t> sorted_indices(pImpl->centers.size());
        std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
        std::sort(sorted_indices.begin(), sorted_indices.end(), [&](size_t a, size_t b) {
            return pImpl->counts[a] > pImpl->counts[b];
        });

        std::vector<nanoflann::ResultItem<uint32_t, float>> ret_matches;
        ret_matches.reserve(64);

        for (size_t i_idx = 0; i_idx < sorted_indices.size(); ++i_idx) {
            size_t i = sorted_indices[i_idx];
            
            // Skip if absorbed or if it has already moved in this pass
            if (!active[i] || locked[i]) continue; 

            ret_matches.clear();
            pImpl->kdtree->radiusSearch(
                pImpl->centers[i].data(), 
                search_radius_sq, 
                ret_matches, 
                nanoflann::SearchParameters()
            );

            // The Mutating Bounding Ball for the Group
            Eigen::VectorXd group_sum    = pImpl->sums[i];
            double          group_count  = pImpl->counts[i];
            Eigen::VectorXf group_center = pImpl->centers[i];
            float           group_radius = boundedRadii[i];
            
            std::vector<size_t> absorbed_indices;
            absorbed_indices.reserve(16);

            for (const auto& match : ret_matches) {
                size_t j = match.first;
                
                if (i == j || !active[j] || locked[j]) continue; 

                // Dynamically recalculate distance because group_center mutates!
                float r_j   = boundedRadii[j];
                float limit = twoT - group_radius - r_j;
                if (limit <= 0.0f)      continue;

                // 1. O(1) EARLY REJECT: Impossible to fit inside 2T diameter    
                float d2  = (group_center - pImpl->centers[j]).squaredNorm();            
                if (d2 > limit * limit) continue;

                float d = std::sqrt(d2);

                // 2. O(1) FAST SHIFT CALCULATION (No vector allocation)
                double total_count = group_count + pImpl->counts[j];
                float  weight_j    = static_cast<float>(pImpl->counts[j] / total_count);
                
                float shift_g = d * weight_j;
                float shift_j = d - shift_g; 

                float proposed_R_g = group_radius + shift_g;
                float proposed_r_j = r_j + shift_j;

                // 3. VALIDATE TRIANGLE INEQUALITY
                if (proposed_R_g <= T_eps && proposed_r_j <= T_eps) {
                    
                    // MERGE SUCCESSFUL: Update statistical weights
                    group_sum   += pImpl->sums[j];
                    group_count  = total_count;
                    group_radius = std::max(proposed_R_g, proposed_r_j); 
                    
                    // Physically update the center vector for the next neighbor check
                    group_center = (group_sum / group_count).cast<float>();
                    
                    absorbed_indices.push_back(j);
                    merges_this_pass++;

                    // If the bounding ball is 95% full, further merges are very unlikely.
                    if (group_radius > 0.95f * T) break;
                }
            }

            // 4. FINALIZE THE GROUP
            if (!absorbed_indices.empty()) {
                pImpl->centers[i] = group_center;
                pImpl->sums[i]    = group_sum;
                pImpl->counts[i]  = group_count;
                boundedRadii[i]   = group_radius;

                for (size_t j : absorbed_indices) {
                    active[j] = false;
                }
                
                locked[i] = true; // Protect from cascading phantom reads
                merged_any = true;
            }
        }

        // ---------------------------------------------------------
        // 3. CLEANUP DELETED CENTERS (In-Place Memory Compaction)
        // ---------------------------------------------------------
        if (merged_any) {
            size_t write_idx = 0;
            
            for (size_t read_idx = 0; read_idx < pImpl->centers.size(); ++read_idx) {
                if (active[read_idx]) {
                    
                    if (read_idx != write_idx) {
                        pImpl->centers[write_idx]   = std::move(pImpl->centers[read_idx]);
                        pImpl->sums[write_idx]      = std::move(pImpl->sums[read_idx]);
                        pImpl->counts[write_idx]    = pImpl->counts[read_idx];
                        boundedRadii[write_idx]     = boundedRadii[read_idx];
                    }
                    
                    // CRITICAL: Always sync maxSqDist to match the final bounded radius
                    // regardless of whether the element shifted indices or stayed in place.
                    pImpl->maxSqDist[write_idx] = boundedRadii[write_idx] * boundedRadii[write_idx]; 
                    
                    write_idx++;
                }
            }
            
            // Instantly shrink the vectors without reallocating capacity
            pImpl->centers.resize(write_idx);
            pImpl->sums.resize(write_idx);
            pImpl->counts.resize(write_idx);
            boundedRadii.resize(write_idx);
            pImpl->maxSqDist.resize(write_idx);
            
            disp(MSG_INFO, "Squeeze iteration reduced centers to: %zu", pImpl->centers.size());

            // Early exit if no significant merging occurred
            float merge_ratio = static_cast<float>(merges_this_pass) / starting_center_count;
            if (merge_ratio < 0.005f) {
                disp(MSG_INFO, "Merge ratio (%f) below 0.5%% threshold. Stopping squeeze early.", merge_ratio);
                merged_any = false; // This prevents the while loop from running again
            }
        }
    }

    // Rebuild the final static KD-Tree for external assignments
    pImpl->cloud.points = &pImpl->centers;
    pImpl->kdtree->buildIndex();
}

void NIBR::Clusterer::process(const std::vector<Eigen::VectorXf>& points) {
    
    if (points.empty()) return;
    pImpl->totalProcessed += points.size();
    disp(MSG_INFO,"Current cluster count: %zu. Adding %zu points. Total point count: %zu",pImpl->centers.size(),points.size(),pImpl->totalProcessed);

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
            pImpl->counts[idx] += 1.0;                      // Update the count of points in the cluster
            if (sqDistances[i] > pImpl->maxSqDist[idx]) {
                pImpl->maxSqDist[idx] = sqDistances[i];     // Update the maximum squared distance for this cluster
            }
        } else {
            // Save for batch processing
            pImpl->unassignedIndicesBuffer.push_back(i); // Store absolute index
        }
    }

    disp(MSG_INFO,"%d points are far from any cluster. Computing new clusters...",pImpl->unassignedIndicesBuffer.size());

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
        disp(MSG_INFO,"%d new cluster centers added.",pImpl->newCenters.size());

        pImpl->centers.insert(pImpl->centers.end(), pImpl->newCenters.begin(), pImpl->newCenters.end());
        pImpl->sums.insert(pImpl->sums.end(), pImpl->newSums.begin(), pImpl->newSums.end());
        pImpl->counts.insert(pImpl->counts.end(), pImpl->newCounts.begin(), pImpl->newCounts.end());
        pImpl->maxSqDist.insert(pImpl->maxSqDist.end(), pImpl->newMaxSqDist.begin(), pImpl->newMaxSqDist.end());

        pImpl->kdtree->buildIndex();
    }
    
}