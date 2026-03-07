#include "base/multithreader.h"
#include "pointCloud.h"
#include "base/verbose.h"
#include "math/randomThings.h"
#include "nanoflann/nanoflann.hpp"
#include <chrono>
#include <cstddef>
#include <limits>
#include <algorithm>
#include <mutex>
#include <string>
#include <tuple>
#include <algorithm>
#include <random>
#include <fstream>
#include <memory>
#include <unordered_map>

using namespace NIBR;

#define MAXMINIBATCHSIZE 65536

typedef nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>,PointCloud,-1> KDTree;

typedef nanoflann::KDTreeSingleIndexDynamicAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>, PointCloud, -1> KDTreeDynamic;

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
    std::unique_ptr<KDTreeDynamic> kdtree, newkdtree;

    // Thresholds
    float                        hardDistanceThreshold;       // T
    float                        sqHardDistanceThreshold;     // T^2
    float                        discoveryThreshold;          // 0.5T
    float                        sqDiscoveryThreshold;        // (0.5T)^2
    
    // Trackers for the tight bounding radius
    std::vector<float>           maxSqDist;
    std::vector<float>           newMaxSqDist;
    std::vector<float>           sqDistBuffer; // Buffer to hold distances from Phase 1
    

    // Constructors
    Impl(int d, float finalThresh, bool shuf) : 
        dim(d), 
        hardDistanceThreshold(finalThresh), 
        sqHardDistanceThreshold(finalThresh * finalThresh),
        discoveryThreshold(finalThresh * 0.5f), 
        sqDiscoveryThreshold((finalThresh * 0.5f) * (finalThresh * 0.5f)),
        shuffle(shuf), kdtree(nullptr) 
    {

        // Initialize random number generator
        std::random_device rd;
        rng.seed(rd());
        maxLeafSize = ((256/dim) > 10) ? 10 : (256/dim);

        cloud.points = &centers;
        kdtree = std::make_unique<KDTreeDynamic>(dim, cloud, nanoflann::KDTreeSingleIndexAdaptorParams(maxLeafSize));
        kdtree->buildIndex();
        
        newCloud.points = &newCenters;
        newkdtree = std::make_unique<KDTreeDynamic>(dim, newCloud, nanoflann::KDTreeSingleIndexAdaptorParams(maxLeafSize));
        newkdtree->buildIndex();

        totalProcessed = 0;
    }

    // Reusable buffers to avoid reallocations
    std::vector<int>             assignmentsBuffer;
    std::vector<size_t>          unassignedIndicesBuffer;
    std::vector<Eigen::VectorXf> newCenters;
    std::vector<Eigen::VectorXd> newSums;
    std::vector<double>          newCounts;
    // std::mutex                   newCenterMutex[MAXMINIBATCHSIZE];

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

std::tuple<int, float> findClosestCenter(const KDTreeDynamic* kdtree, const Eigen::VectorXf& point) {
    if (kdtree->size_ == 0) return {-1, std::numeric_limits<float>::quiet_NaN()};
    
    size_t closestCenterIndex   = 0; 
    float  squaredDist          = std::numeric_limits<float>::max();

    nanoflann::KNNResultSet<float> resultSet(1);
    resultSet.init(&closestCenterIndex, &squaredDist);
    kdtree->findNeighbors(resultSet, point.data(), nanoflann::SearchParameters());
    
    return std::make_tuple((int)closestCenterIndex, squaredDist);
}

std::pair<int, float> NIBR::Clusterer::assign(const Eigen::VectorXf& point) {
    if (!pImpl->kdtree || pImpl->centers.empty() || pImpl->kdtree->size_ == 0) {
        return {-1, std::numeric_limits<float>::quiet_NaN()};
    }
    
    auto [idx, sqDist] = findClosestCenter(pImpl->kdtree.get(), point);
    
    return {idx, sqDist}; 
}

void NIBR::Clusterer::updateAndSqueezeCenters() {
    
    std::vector<float> boundedRadii(pImpl->centers.size(), 0.0f);

    // 1. SHIFT CENTERS & CALCULATE TIGHT BOUNDS
    for (size_t i = 0; i < pImpl->centers.size(); ++i) {
        if (pImpl->counts[i] > 0) {
            Eigen::VectorXf target = (pImpl->sums[i] / pImpl->counts[i]).cast<float>();
            float shift_len = (target - pImpl->centers[i]).norm();
            float r_true    = std::sqrt(pImpl->maxSqDist[i]);
            
            pImpl->centers[i] = target;
            boundedRadii[i]   = r_true + shift_len; 
        }
    }

    // 2. THE SQUEEZE (In-Memory Greedy Merge)
    float T = pImpl->hardDistanceThreshold;
    bool merged_any = true;
    
    while (merged_any) {
        merged_any = false;
        
        // Ensure tree is up to date for neighbor searches
        pImpl->cloud.points = &pImpl->centers;
        pImpl->kdtree->buildIndex();

        // Active flag to skip centers that have been absorbed
        std::vector<bool> active(pImpl->centers.size(), true);
        
        // Lock flag to prevent merging with phantom KD-tree coordinates
        std::vector<bool> locked(pImpl->centers.size(), false); 
        
        // Sort indices by count descending (merge into denser cores first)
        std::vector<size_t> sorted_indices(pImpl->centers.size());
        std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
        std::sort(sorted_indices.begin(), sorted_indices.end(), [&](size_t a, size_t b) {
            return pImpl->counts[a] > pImpl->counts[b];
        });

        for (size_t i_idx = 0; i_idx < sorted_indices.size(); ++i_idx) {
            size_t i = sorted_indices[i_idx];
            
            // Skip if absorbed or if it has already moved in this pass
            if (!active[i] || locked[i]) continue; 

            float search_radius_sq = (2.0f * T) * (2.0f * T);
            std::vector<nanoflann::ResultItem<size_t, float>> ret_matches;
            
            pImpl->kdtree->radiusSearch(
                pImpl->centers[i].data(), 
                search_radius_sq, 
                ret_matches, 
                nanoflann::SearchParameters()
            );

            for (const auto& match : ret_matches) {
                size_t j = match.first;
                
                // Do not merge with a locked center
                if (i == j || !active[j] || locked[j]) continue; 

                float dist = std::sqrt(match.second);
                float r_A = boundedRadii[i];
                float r_B = boundedRadii[j];

                // The Merge Math Guarantee
                if ((dist / 2.0f) + std::max(r_A, r_B) <= T) {
                    
                    pImpl->centers[i] = (pImpl->centers[i] + pImpl->centers[j]) / 2.0f;
                    boundedRadii[i]   = (dist / 2.0f) + std::max(r_A, r_B);
                    
                    pImpl->counts[i] += pImpl->counts[j];
                    pImpl->sums[i]   += pImpl->sums[j];
                    
                    active[j] = false;
                    
                    // Lock both centers because their KD-tree coordinates are now invalid!
                    locked[i] = true; 
                    locked[j] = true;
                    
                    merged_any = true;
                    
                    // Break immediately! Center I has moved, we cannot evaluate more matches.
                    break; 
                }
            }
        }

        // 3. CLEANUP DELETED CENTERS
        if (merged_any) {
            std::vector<Eigen::VectorXf> new_centers;
            std::vector<Eigen::VectorXd> new_sums;
            std::vector<double>          new_counts;
            std::vector<float>           new_boundedRadii;
            std::vector<float>           new_maxSqDist; 
            
            for (size_t i = 0; i < pImpl->centers.size(); ++i) {
                if (active[i]) {
                    new_centers.push_back(pImpl->centers[i]);
                    new_sums.push_back(pImpl->sums[i]);
                    new_counts.push_back(pImpl->counts[i]);
                    new_boundedRadii.push_back(boundedRadii[i]);
                    new_maxSqDist.push_back(boundedRadii[i] * boundedRadii[i]); 
                }
            }
            pImpl->centers   = std::move(new_centers);
            pImpl->sums      = std::move(new_sums);
            pImpl->counts    = std::move(new_counts);
            boundedRadii     = std::move(new_boundedRadii);
            pImpl->maxSqDist = std::move(new_maxSqDist); 
            
            disp(MSG_INFO, "Squeeze iteration reduced centers to: %d", pImpl->centers.size());
        }
    }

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
            int numChunks = std::min(MAXNUMBEROFTHREADS(), currentBatchSize);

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
            size_t newPointsCount = pImpl->newCenters.size() - centersAddedBeforeThisStep;
            
            // If the tree is empty, OR we are adding a huge chunk of points, do a full rebuild.
            // Otherwise, incrementally add the new points to keep it fast
            if (centersAddedBeforeThisStep == 0 || newPointsCount > centersAddedBeforeThisStep / 2) {
                pImpl->newkdtree->buildIndex(); 
            } else {
                pImpl->newkdtree->addPoints(centersAddedBeforeThisStep, pImpl->newCenters.size() - 1);
            }
        }
    }

    // -------------------------------------
    // PHASE 4: Merge New Clusters to Global
    // -------------------------------------

    if (!pImpl->newCenters.empty()) {
        disp(MSG_INFO,"%d new cluster centers added.",pImpl->newCenters.size());

        size_t oldGlobalSize  = pImpl->centers.size();
        size_t newPointsCount = pImpl->newCenters.size();

        pImpl->centers.insert(pImpl->centers.end(), pImpl->newCenters.begin(), pImpl->newCenters.end());
        pImpl->sums.insert(pImpl->sums.end(), pImpl->newSums.begin(), pImpl->newSums.end());
        pImpl->counts.insert(pImpl->counts.end(), pImpl->newCounts.begin(), pImpl->newCounts.end());
        pImpl->maxSqDist.insert(pImpl->maxSqDist.end(), pImpl->newMaxSqDist.begin(), pImpl->newMaxSqDist.end());

        // If the tree is empty, OR we are adding a huge chunk of points, do a full rebuild.
        // Otherwise, incrementally add the new points to keep it fast
        if (oldGlobalSize == 0 || newPointsCount > oldGlobalSize / 2) {
            pImpl->kdtree->buildIndex();
        } else {
            pImpl->kdtree->addPoints(oldGlobalSize, pImpl->centers.size() - 1);
        }
    }
    
}


Eigen::MatrixXf NIBR::LatentTransformer::load_bin(const std::string& path, int rows, int realSize, int cols){

    if (realSize > cols)
        throw std::invalid_argument("finDim cannot be larger than fileDim");

    std::ifstream file(path, std::ios::binary);
    if (!file)
        throw std::runtime_error("Failed to open " + path);

    

    std::vector<float> full_buffer(rows * cols);
    file.read(reinterpret_cast<char*>(full_buffer.data()),
            rows * cols * sizeof(float));

    std::vector<float> sliced_buffer;
    sliced_buffer.reserve((rows * realSize));
    for(int i = 0; i < rows * cols; i += cols) {
        for (int j = 0; j < realSize; ++j)
            sliced_buffer.push_back(full_buffer[i + j]);
    }

    Eigen::MatrixXf mat(rows, realSize);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < realSize; ++c)
            mat(r, c) = sliced_buffer[r * realSize + c];

    return mat;
}

NIBR::LatentTransformer::LatentTransformer(std::string l1_fname, std::string l2_fname, size_t _streamlineAmount, size_t _fileDim, size_t _finDim){
    this->l1 = this->load_bin(l1_fname, _streamlineAmount, _finDim, _fileDim);
    this->l2 = this->load_bin(l2_fname, _streamlineAmount, _finDim, _fileDim);
    this->fileDim = _fileDim;
    this->streamlineAmount = _streamlineAmount;
    this->finDim = _finDim;
}

NIBR::LatentTransformer::~LatentTransformer(){

}

Eigen::MatrixXf NIBR::LatentTransformer::solve_affine() {
    Eigen::MatrixXf Z1_aug(this->streamlineAmount, this->finDim + 1);
    Z1_aug.leftCols(this->finDim) = this->l1;
    Z1_aug.col(this->finDim).setOnes();

    Eigen::MatrixXf X =
        Z1_aug.colPivHouseholderQr().solve(this->l2);

    Eigen::MatrixXf A = X.topRows(this->finDim).transpose(); // 16x16
    Eigen::VectorXf b = X.row(this->finDim);                 // 16

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(this->finDim + 1, this->finDim + 1);
    T.topLeftCorner(this->finDim, this->finDim) = A;
    T.topRightCorner(this->finDim, 1) = b;

    std::cout << "Affine latent transform (" << T.rows() << "x" << T.cols() << ") :\n";
    std::cout << T << std::endl;

    Eigen::MatrixXf l2_pred = this->l1 * A.transpose();
    l2_pred.rowwise() += b.transpose();

    float rmse = std::sqrt((l2_pred - this->l2).array().square().mean());
    std::cout << "error: " << rmse << std::endl;

    Eigen::VectorXf z1 = this->l1.row(0);
    Eigen::VectorXf z2 = this->l2.row(0);

    Eigen::VectorXf z2_pred = A * z1 + b;

    std::cout << "\nSample " << 0 << "\n";
    std::cout << "z1 (before transform):\n\t"
              << z1.transpose() << "\n\n";

    std::cout << "A*z1 + b (after transform):\n\t"
              << z2_pred.transpose() << "\n\n";

    std::cout << "z2 (should be):\n\t"
              << z2.transpose() << "\n\n";

    std::cout << "difference (pred - target):\n"
              << (z2_pred - z2).transpose() << "\n";


    return T;
}

Eigen::MatrixXf NIBR::LatentTransformer::solve_rigid(Eigen::MatrixXf l1, Eigen::MatrixXf l2, size_t finDim, Eigen::MatrixXf &save_R, Eigen::VectorXf &save_b) {
    Eigen::VectorXf mu1 = l1.colwise().mean();
    Eigen::VectorXf mu2 = l2.colwise().mean();

    Eigen::MatrixXf X1 = l1.rowwise() - mu1.transpose();
    Eigen::MatrixXf X2 = l2.rowwise() - mu2.transpose();

    Eigen::MatrixXf H = X1.transpose() * X2;

    Eigen::JacobiSVD<Eigen::MatrixXf> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);

    Eigen::MatrixXf U = svd.matrixU();
    Eigen::MatrixXf V = svd.matrixV();

    Eigen::MatrixXf R = V * U.transpose();

    //std::cout << "U.size: " << U.rows() << " | " << U.cols() << std::endl;
    //std::cout << "V.size: " << V.rows() << " | " << V.cols() << std::endl;

    save_R = R;

    if (R.determinant() < 0)
    {
        V.col(finDim - 1) *= -1;
        R = V * U.transpose();
    }

    Eigen::VectorXf b = mu2 - R * mu1;

    save_b = b;

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(finDim + 1, finDim + 1);
    T.topLeftCorner(finDim, finDim) = R;
    T.topRightCorner(finDim, 1) = b;

    //std::cout << "Rigid latent transform (" << T.rows() << "x" << T.cols() << ") :\n";
    //std::cout << T << std::endl;

    return T;
}

Eigen::MatrixXf NIBR::LatentTransformer::solve_rigid() {
    Eigen::VectorXf mu1 = this->l1.colwise().mean();
    Eigen::VectorXf mu2 = this->l2.colwise().mean();

    Eigen::MatrixXf X1 = this->l1.rowwise() - mu1.transpose();
    Eigen::MatrixXf X2 = this->l2.rowwise() - mu2.transpose();

    Eigen::MatrixXf H = X1.transpose() * X2;

    Eigen::JacobiSVD<Eigen::MatrixXf> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);

    Eigen::MatrixXf U = svd.matrixU();
    Eigen::MatrixXf V = svd.matrixV();

    Eigen::MatrixXf R = V * U.transpose();

    if (R.determinant() < 0)
    {
        V.col(this->finDim - 1) *= -1;
        R = V * U.transpose();
    }

    Eigen::VectorXf b = mu2 - R * mu1;

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(this->finDim + 1, this->finDim + 1);
    T.topLeftCorner(this->finDim, this->finDim) = R;
    T.topRightCorner(this->finDim, 1) = b;

    std::cout << "Rigid latent transform (" << T.rows() << "x" << T.cols() << ") :\n";
    std::cout << T << std::endl;

    Eigen::MatrixXf l2_pred = this->l1 * R.transpose();
    l2_pred.rowwise() += b.transpose();

    float rmse = std::sqrt((l2_pred - this->l2).array().square().mean());
    std::cout << "error: " << rmse << std::endl;

    Eigen::VectorXf z1 = this->l1.row(0);
    Eigen::VectorXf z2 = this->l2.row(0);

    Eigen::VectorXf z2_pred = R * z1 + b;

    std::cout << "\nSample " << 0 << "\n";
    std::cout << "z1 (before transform):\n\t"
              << z1.transpose() << "\n\n";

    std::cout << "A*z1 + b (after transform):\n\t"
              << z2_pred.transpose() << "\n\n";

    std::cout << "z2 (should be):\n\t"
              << z2.transpose() << "\n\n";

    std::cout << "difference (pred - target):\n"
              << (z2_pred - z2).transpose() << "\n";

    return T;
}

void NIBR::LatentTransformer::shuffle_l2() {
    std::vector<int> indices(this->l2.rows());
    std::iota(indices.begin(), indices.end(), 0);

    std::mt19937 gen(123);
    std::shuffle(indices.begin(), indices.end(), gen);

    Eigen::MatrixXf shuffled(this->l2.rows(), this->finDim);
    for (int i = 0; i < this->l2.rows(); ++i)
        shuffled.row(i) = this->l2.row(indices[i]);

    this->l2 = std::move(shuffled);
}


std::vector<int> randomIndices(int maxSize, int k) {
    static std::mt19937 rng{std::random_device{}()};
    std::unordered_set<int> chosen;
    std::uniform_int_distribution<int> dist(0, maxSize - 1);

    while ((int)chosen.size() < k)
        chosen.insert(dist(rng));

    return std::vector<int>(chosen.begin(), chosen.end());
}


void LatentTransformer::buildKDtrees()
{
    adaptor_l1 = std::make_unique<EigenMatrixNanoflannAdaptor>(l1);
    adaptor_l2 = std::make_unique<EigenMatrixNanoflannAdaptor>(l2);

    index_l1 = std::make_unique<KDTree>(
        l1.cols(), *adaptor_l1,
        nanoflann::KDTreeSingleIndexAdaptorParams(10));
    index_l1->buildIndex();

    index_l2 = std::make_unique<KDTree>(
        l2.cols(), *adaptor_l2,
        nanoflann::KDTreeSingleIndexAdaptorParams(10));
    index_l2->buildIndex();
}

void LatentTransformer::update_l1_tree() {
    adaptor_l1 = std::make_unique<EigenMatrixNanoflannAdaptor>(l1);
    index_l1 = std::make_unique<KDTree>(
        l1.cols(),
        *adaptor_l1,
        nanoflann::KDTreeSingleIndexAdaptorParams(10)
    );
    index_l1->buildIndex();
}


std::vector<float>
LatentTransformer::getkNN_l1(int k, int i) const
{
    std::vector<size_t> indices(k + 1);
    std::vector<float> dists(k + 1);

    nanoflann::KNNResultSet<float> resultSet(k + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l1.row(i);
    index_l1->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());

    std::vector<float> result;
    result.reserve(k);

    for (int j = 0; j < k + 1; ++j)
    {
        if (indices[j] != static_cast<size_t>(i))
            result.push_back(dists[j]);

        if (result.size() == static_cast<size_t>(k))
            break;
    }

    return result;
}

std::vector<float>
LatentTransformer::getkNN_l2(int k, int i) const
{
    std::vector<size_t> indices(k + 1);
    std::vector<float> dists(k + 1);

    nanoflann::KNNResultSet<float> resultSet(k + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l2.row(i);
    index_l2->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());

    std::vector<float> result;
    result.reserve(k);

    for (int j = 0; j < k + 1; ++j)
    {
        if (indices[j] != static_cast<size_t>(i))
            result.push_back(dists[j]);

        if (result.size() == static_cast<size_t>(k))
            break;
    }

    return result;
}

std::vector<float> NIBR::LatentTransformer::getkNN(int k, int i, const Eigen::MatrixXf &input) {
    std::vector<float> nearestDistances(k, std::numeric_limits<float>::max());
    Eigen::VectorXf thisLine = input.row(i);

    for(int j = 0; j < input.rows(); ++j) {
        if(i == j)
            continue;
        float thisDist = (thisLine - input.row(j).transpose()).squaredNorm();
        auto biggest = std::max_element(nearestDistances.begin(), nearestDistances.end());
        if(thisDist < *biggest) {
            size_t biggestIdx = std::distance(nearestDistances.begin(), biggest);
            nearestDistances[biggestIdx] = thisDist;
        }
    }

    std::sort(nearestDistances.begin(), nearestDistances.end());

    return nearestDistances;
}

size_t LatentTransformer::nearestL2(const Eigen::VectorXf& query, float& dist2) const
{
    size_t ret_index;
    nanoflann::KNNResultSet<float> resultSet(1);
    resultSet.init(&ret_index, &dist2);

    index_l2->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters(10)
    );

    return ret_index;
}

size_t LatentTransformer::amountWithinThresh(const Eigen::VectorXf& query, float thresh) const {
    std::vector<nanoflann::ResultItem<unsigned int, float>> matches;

    const float thresh2 = thresh * thresh;

    return index_l2->radiusSearch(
        query.data(),
        thresh2,
        matches,
        nanoflann::SearchParameters()
    );
}

void NIBR::LatentTransformer::getSample(int sampleAmount, size_t thisFinDim, Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, int k)
{

    l1_sample.resize(sampleAmount, thisFinDim);
    l2_sample.resize(sampleAmount, thisFinDim);

    std::vector<int> idx1 = randomIndices(l1.rows(), sampleAmount);

    for (int i = 0; i < sampleAmount; ++i)
    {
        int i1 = idx1[i];
        int bestIdx = -1;
        float bestDist = std::numeric_limits<float>::max();
        std::vector<float> knn_neighbors_l1;
        if(this->usePrecomputedKNN)
            knn_neighbors_l1 = this->l1_knn[i1];
        else
            knn_neighbors_l1 = getkNN(k, i1, this->l1);
        l1_sample.row(i) = l1.row(i1);

        if(this->usePrecomputedKNN){
            for(size_t i = 0; i < static_cast<size_t>(l2.rows()); ++i) {
                std::vector<float> knn_neighbors_l2 = this->l2_knn[i];
                float sum = 0.0f;
                for (int h = 0; h < k; ++h) {
                    float diff = knn_neighbors_l1[h] - knn_neighbors_l2[h];
                    sum += diff * diff;
                }
                if(sum < bestDist) {
                    bestDist = sum;
                    bestIdx = i;
                }
            }
        } else {
            for(size_t i = 0; i < static_cast<size_t>(l2.rows()); ++i) {
                std::vector<float> knn_neighbors_l2 = getkNN(k, i, this->l2);
                float sum = 0.0f;
                for (int h = 0; h < k; ++h) {
                    float diff = knn_neighbors_l1[h] - knn_neighbors_l2[h];
                    sum += diff * diff;
                }
                if(sum < bestDist) {
                    bestDist = sum;
                    bestIdx = i;
                }
            
            }
        }
        l2_sample.row(i) = l2.row(bestIdx);
    }
}

std::tuple<std::vector<int>, std::vector<float>, bool> NIBR::LatentTransformer::matchStreamlines(std::vector<std::vector<float>> transformVector, std::vector<size_t> indicesToGet) {

    auto matrix = vectorToEigenMatrix(transformVector);

    assert(matrix.rows() == finDim+1 && matrix.cols() == finDim+1);

    Eigen::MatrixXf R_total = matrix.block(0,0,finDim,finDim);
    Eigen::VectorXf b_total = matrix.block(0,finDim, finDim, 1);

    size_t amountToMatch = indicesToGet.size();

    std::vector<int> bestIdxs(amountToMatch, -1);
    std::vector<float> bestDists(amountToMatch, std::numeric_limits<float>::max());

    for(size_t i = 0; i < amountToMatch; ++i) {
            size_t real_i = indicesToGet[i];
            Eigen::VectorXf y = R_total * this->l1.row(real_i).transpose() + b_total;
            float bestDist = std::numeric_limits<float>::max();
            int bestIdx = -1;
            for (int j = 0; j < this->l2.rows(); ++j)
            {
                float thisDist = (y - this->l2.row(j).transpose()).squaredNorm();
                if(thisDist < bestDist) {
                    bestDist = thisDist;
                    bestIdx = j;
                }
            }
            bestIdxs[i] = bestIdx;
            bestDists[i] = bestDist;
        }

    return {bestIdxs, bestDists, true};
}

std::tuple<std::vector<int>, std::vector<float>, bool> NIBR::LatentTransformer::matchStreamlines(std::vector<std::vector<float>> transformVector) {

    auto matrix = vectorToEigenMatrix(transformVector);

    assert(matrix.rows() == finDim+1 && matrix.cols() == finDim+1);

    Eigen::MatrixXf R_total = matrix.block(0,0,finDim,finDim);
    Eigen::VectorXf b_total = matrix.block(0,finDim, finDim, 1);

    std::vector<int> thisIdx(this->streamlineAmount, -1);
    std::vector<float> thisDist(this->streamlineAmount, std::numeric_limits<float>::max());

    for(int i = 0; i < this->l1.rows(); ++i) {
            Eigen::VectorXf y = R_total * this->l1.row(i).transpose() + b_total;
            float bestDist = std::numeric_limits<float>::max();
            int bestIdx = -1;
            for (int j = 0; j < this->l2.rows(); ++j)
            {
                float thisDist = (y - this->l2.row(j).transpose()).squaredNorm();
                if(thisDist < bestDist) {
                    bestDist = thisDist;
                    bestIdx = j;
                }
            }
            thisIdx[i] = bestIdx;
            thisDist[i] = bestDist;
        }

    return {thisIdx, thisDist, true};
}

std::vector<std::vector<float>> NIBR::LatentTransformer::loadTransformFromFile(std::string fileName, size_t size) {
    std::vector<std::vector<float>> matrix(size, std::vector<float>(size));
    std::ifstream file(fileName, std::ios::binary);

    if (!file) {
        throw std::runtime_error("Could not open file");
    }

    for (size_t i = 0; i < size; ++i) {
        file.read(reinterpret_cast<char*>(matrix[i].data()),
                  size * sizeof(float));
    }

    std::cout << "loaded transform from file" << std::endl;
    return matrix;
}

void NIBR::LatentTransformer::guessInitialTranslation(Eigen::VectorXf &b_total) {


    Eigen::VectorXf centroid_l1 = l1.colwise().mean().transpose();
    Eigen::VectorXf centroid_l2 = l2.colwise().mean().transpose();

    Eigen::VectorXf translation = centroid_l2 - centroid_l1;
    b_total = translation;
}


std::tuple<std::vector<int>, std::vector<float>, bool> NIBR::LatentTransformer::matchStreamlines(matchStreamlineOpts opts) {


    float thresh_ = opts.thresh;
    int icpIters = opts.icpIters;
    int maxIters = opts.maxIters;
    int sampleAmount = opts.sampleAmount;
    int stopIterStreak = opts.stopIterStreak;
    int kNN_k = opts.knnk;
    bool skipWorseICP = opts.skipWorseICP;
    bool guessInitialTranslation = opts.guessInitialTranslation;
    bool computeFinalInliers = opts.computeFinalInliers;
    size_t stopAtInliers = opts.stopAtInliers;

    size_t bestICP = 0;


    float avgNorm = 0.0f;
    for (int i = 0; i < this->l2.rows(); ++i)
        avgNorm += this->l2.row(i).squaredNorm();
    avgNorm /= this->l2.rows();

    std::cout << "avgnorm: " << avgNorm << std::endl;

    float thresh = thresh_ * avgNorm;

    size_t thisFinDim = this->finDim;

    std::vector<int> thisIdx(this->streamlineAmount, -1);
    std::vector<float> thisDist(this->streamlineAmount, std::numeric_limits<float>::max());
    Eigen::MatrixXf backUpL1 = this->l1;
    

    Eigen::MatrixXf R_total = Eigen::MatrixXf::Identity(finDim, finDim);
    Eigen::VectorXf b_total = Eigen::VectorXf::Zero(finDim);

    Eigen::MatrixXf R_total_combined = Eigen::MatrixXf::Identity(finDim, finDim);
    Eigen::VectorXf b_total_combined = Eigen::VectorXf::Zero(finDim);

    std::vector<float> bestDistSums;
    std::vector<float> bestDistSumsMatchesOnly;
    std::vector<bool>  bestDistIsBest;
    bool foundAtleastOne = false;
    bool totalFoundAtLeastOne = false;
    bool needToUpdateTree = false;

    std::vector<float>  bestDistSumsMT(maxIters, 0.0);
    std::vector<float>  bestDistSumsMatchesOnlyMT(maxIters, 0.0);
    std::vector<int> bestDistIsBestMT(maxIters, 0);

    if(guessInitialTranslation) {
        std::cout << "b total: " << b_total << std::endl;
        this->guessInitialTranslation(b_total);
        
    }

    int icp_iter = 0;

    do {

        size_t currentBestICP = 0;

        std::cout << "r total: "  << std::setprecision(9) << R_total << std::endl;
        std::cout << "b total: "  << std::setprecision(9) << b_total << std::endl;
        std::cout << "r total before: "  << std::setprecision(9) << R_total_combined << std::endl;

        disp(MSG_INFO, ("Starting ICP iteration " + std::to_string(icp_iter)).c_str());
        if(needToUpdateTree || (icp_iter == 0 && guessInitialTranslation)) {
            disp(MSG_INFO, ("Updating KD-Tree"));

            Eigen::MatrixXf l1_transformed = (l1 * R_total.transpose()).rowwise() + b_total.transpose();
            std::cout << "l1_before: " << l1.row(0) << std::endl;
            l1 = l1_transformed.eval();
            std::cout << "l1_after: " << l1.row(0) << std::endl;
            update_l1_tree();
            std::vector<std::vector<float>> l1_all_knn;
            for(size_t i = 0; i < streamlineAmount; ++i) {
                auto l1_knn = getkNN_l1(kNN_k, i);
                l1_all_knn.push_back(l1_knn);
            }
            l1_knn = l1_all_knn;

            

            R_total_combined = R_total * R_total_combined;
            b_total_combined = R_total * b_total_combined + b_total;

            std::cout << "r total after: "  << std::setprecision(9) << R_total_combined << std::endl;

            R_total = Eigen::MatrixXf::Identity(finDim, finDim);
            b_total = Eigen::VectorXf::Zero(finDim);
            foundAtleastOne = false;
            needToUpdateTree = false;

        }

        int currentStreak = 0;

        std::mutex streakMutex;

        std::vector<size_t> bestInliersMT(MT::MAXNUMBEROFTHREADS(), 0);
        std::vector<Eigen::MatrixXf> best_RMT(MT::MAXNUMBEROFTHREADS());
        std::vector<Eigen::VectorXf> best_bMT(MT::MAXNUMBEROFTHREADS());

        auto ransac_run = [&](const NIBR::MT::TASK& task)->void{ 
            
            auto start_sample = std::chrono::high_resolution_clock::now();
            Eigen::MatrixXf l1_sample;
            Eigen::MatrixXf l2_sample;
            this->getSample(sampleAmount, thisFinDim, l1_sample, l2_sample, kNN_k);
            Eigen::MatrixXf save_R;
            Eigen::VectorXf save_b;
            auto end_sample = std::chrono::high_resolution_clock::now();

            auto start_guess = std::chrono::high_resolution_clock::now();

            auto guessTransform = this->solve_rigid(l1_sample, l2_sample, thisFinDim, save_R, save_b);
            auto end_guess = std::chrono::high_resolution_clock::now();
            size_t inliers = 0;

            float bestDistSum = 0.0f;
            float bestDistSumMatchesOnly = 0.0f;

            auto start_inliers = std::chrono::high_resolution_clock::now();
            for(int i = 0; i < this->l1.rows(); ++i) {
                Eigen::VectorXf y = save_R * (R_total * this->l1.row(i).transpose() + b_total) + save_b;

                //auto this_inliers = this->amountWithinThresh(y, thresh);

                float nearestDist;

                size_t this_idx = this->nearestL2(y, nearestDist);
                if (nearestDist < (thresh)) {
                    inliers++;
                    bestDistSumMatchesOnly += nearestDist;
                }
                
                /*
                float bestDist = std::numeric_limits<float>::max();

                for (int j = 0; j < this->l2.rows(); ++j)
                {
                    float thisDist = (y - this->l2.row(j).transpose()).squaredNorm();
                    bestDist = std::min(bestDist, thisDist);
                }

                if (bestDist < thresh) {
                    inliers++;
                    bestDistSumMatchesOnly += bestDist;
                }
                bestDistSum += bestDist;
                */
                    
            }

            auto end_inliers = std::chrono::high_resolution_clock::now();

            if(task.threadId == 0) {
                auto duration_sample = std::chrono::duration_cast<std::chrono::milliseconds>(end_sample - start_sample);
                auto duration_guess = std::chrono::duration_cast<std::chrono::milliseconds>(end_guess - start_guess);
                auto duration_inliers = std::chrono::duration_cast<std::chrono::milliseconds>(end_inliers - start_inliers);
                std::cout << "sample duration: " << duration_sample.count() << "ms" << std::endl;
                std::cout << "guess duration: " << duration_guess.count() << "ms" << std::endl;
                std::cout << "inliers duration: " << duration_inliers.count() << "ms" << std::endl;
            }

            if (inliers > bestInliersMT[task.threadId]) {
                disp(MSG_INFO, ("Found new best " + std::to_string(inliers)).c_str());
                bestInliersMT[task.threadId] = inliers;
                best_RMT[task.threadId] = save_R.eval();
                best_bMT[task.threadId] = save_b.eval();
                bestDistIsBestMT[task.no] = true;
                const std::lock_guard<std::mutex> lock(streakMutex);
                currentStreak = 0;
                foundAtleastOne = true;
                totalFoundAtLeastOne = true;
                currentBestICP = currentBestICP <= inliers ? inliers : currentBestICP;
            } else {
                const std::lock_guard<std::mutex> lock(streakMutex);
                currentStreak++;
            }
            int inliers1 = inliers == 0 ? 1 : inliers;
            bestDistSumsMT[task.no] = (bestDistSum/this->l1.rows());
            bestDistSumsMatchesOnlyMT[task.no] = (bestDistSumMatchesOnly/inliers1);
        };
        NIBR::MT::MTRUN(static_cast<size_t>(maxIters), "ransac loop", ransac_run);
        if(foundAtleastOne && !skipWorseICP) {
            auto biggestIndex = std::distance(bestInliersMT.begin(), std::max_element(bestInliersMT.begin(), bestInliersMT.end()));
            R_total = best_RMT[biggestIndex] * R_total;
            b_total = best_RMT[biggestIndex] * b_total + best_bMT[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && skipWorseICP && bestICP <= currentBestICP) {
            std::cout << "currentBestICP >= bestICP" << std::endl;
            std::cout << currentBestICP << " >= " << bestICP << std::endl;
            auto biggestIndex = std::distance(bestInliersMT.begin(), std::max_element(bestInliersMT.begin(), bestInliersMT.end()));
            R_total = best_RMT[biggestIndex] * R_total;
            b_total = best_RMT[biggestIndex] * b_total + best_bMT[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && skipWorseICP && bestICP > currentBestICP) {
            std::cout << "Found inliers but worseICP" << std::endl;
            std::cout << "currentBestICP >= bestICP not true" << std::endl;
            std::cout << currentBestICP << " >= " << bestICP << " not true"<< std::endl;
        }

        bestICP = bestICP <= currentBestICP ? currentBestICP : bestICP;
        ++icp_iter;
        if(bestICP >= stopAtInliers) {
            R_total_combined = R_total * R_total_combined;
            b_total_combined = R_total * b_total_combined + b_total;
            break;
        }
        if(icp_iter >= icpIters){
            R_total_combined = R_total * R_total_combined;
            b_total_combined = R_total * b_total_combined + b_total;
        }
    } while ( icp_iter < icpIters);


    std::string errorFileName = "error_" + std::to_string(maxIters) + "_" + std::to_string(kNN_k) + "_" + std::to_string(thresh_) + ".txt";
    std::ofstream out_error(errorFileName);
    if (!out_error) {
        disp(MSG_ERROR, "Error opening txt file for writing");
    } else {
        for (size_t i = 0; i < bestDistSumsMT.size(); ++i) {
            out_error << "loop " << i << '\n' 
            << "match: " << bestDistSumsMatchesOnlyMT[i] << '\n' 
            << "total: " << bestDistSumsMT[i] << '\n'
            << "is best: " << (bestDistIsBestMT[i] ? "true" : "false") << "\n\n";
        }
    }
    

    if(totalFoundAtLeastOne){
        disp(MSG_INFO, "Atleast one transformation found. Assuming it's the best one.");

        if(opts.outputTransform != "") {
            NIBR::disp(MSG_INFO, "Writing transformation matrix to disk");
            Eigen::MatrixXf T = Eigen::MatrixXf::Identity(this->finDim + 1, this->finDim + 1);
            //T.topLeftCorner(this->finDim, this->finDim) = R_total_combined;
            //T.topRightCorner(this->finDim, 1) = b_total_combined;
            T.topLeftCorner(this->finDim, this->finDim) = R_total;
            T.topRightCorner(this->finDim, 1) = b_total;
            auto transformVector = this->eigenMatrixToVector(T);
            std::ofstream ofs(opts.outputTransform, std::ios::binary);
            if (!ofs) {
                disp(MSG_ERROR, "Failed to open output file for writing the transformation matrix.");
                
            } else {
                for (const auto& vec : transformVector) {
                        ofs.write(reinterpret_cast<const char*>(vec.data()), vec.size() * sizeof(float));
                    }
                ofs.close();
                disp(MSG_INFO, "Writing transformation matrix finished succesfully.");
            }

            NIBR::disp(MSG_INFO, "Writing transformation matrix to disk");
            Eigen::MatrixXf T_total = Eigen::MatrixXf::Identity(this->finDim + 1, this->finDim + 1);
            T_total.topLeftCorner(this->finDim, this->finDim) = R_total_combined;
            T_total.topRightCorner(this->finDim, 1) = b_total_combined;
            //T.topLeftCorner(this->finDim, this->finDim) = R_total;
            //T.topRightCorner(this->finDim, 1) = b_total;
            auto transformVector_total = this->eigenMatrixToVector(T_total);
            std::ofstream ofs2(opts.outputTransform+"_total.bin", std::ios::binary);
            if (!ofs2) {
                disp(MSG_ERROR, "Failed to open output file for writing the transformation matrix.");
                
            } else {
                for (const auto& vec : transformVector_total) {
                        ofs2.write(reinterpret_cast<const char*>(vec.data()), vec.size() * sizeof(float));
                    }
                ofs2.close();
                disp(MSG_INFO, "Writing transformation matrix finished succesfully.");
            }
        }
        

        // TODO: use kd-tree here instead of bruteforcing as it is slow on larger sline amounts

        size_t inliers = 0;
        for(int i = 0; i < this->l1.rows(); ++i) {
            Eigen::VectorXf y = R_total * this->l1.row(i).transpose() + b_total;
            float bestDist = std::numeric_limits<float>::max();
            int bestIdx = -1;
            for (int j = 0; j < this->l2.rows(); ++j)
            {
                float thisDist = (y - this->l2.row(j).transpose()).squaredNorm();
                if(thisDist < bestDist) {
                    bestDist = thisDist;
                    bestIdx = j;
                }
            }
            if (bestDist < thresh) {
                inliers++;
            }
            thisIdx[i] = bestIdx;
            thisDist[i] = bestDist;
        }
        disp(MSG_INFO, ("Amount of inliers found with the final transformation: " + std::to_string(inliers)).c_str());

        
        return {thisIdx, thisDist, true};
    }
    return {thisIdx, thisDist, false}; 
}

std::vector<std::vector<float>> NIBR::LatentTransformer::eigenMatrixToVector(const Eigen::MatrixXf &mat) {
    std::vector<std::vector<float>> out(mat.rows(), std::vector<float>(mat.cols()));
    for (int i = 0; i < mat.rows(); ++i)
        for (int j = 0; j < mat.cols(); ++j)
            out[i][j] = mat(i, j);
    return out;
}

Eigen::MatrixXf NIBR::LatentTransformer::vectorToEigenMatrix(const std::vector<std::vector<float>> &vec) {
    size_t rows = vec.size();
    size_t cols = vec[0].size();
    Eigen::MatrixXf mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = vec[i][j];
        }
    }
    return mat;
}

std::vector<std::vector<float>> NIBR::LatentTransformer::combineDims(std::string l1_fname, std::vector<std::vector<float>> transformed) {

    std::vector<std::vector<float>> output = transformed;

    std::ifstream file(l1_fname, std::ios::binary);
    if (!file)
        throw std::runtime_error("Failed to open " + l1_fname);

    std::vector<float> full_buffer(this->streamlineAmount * this->fileDim);
    file.read(reinterpret_cast<char*>(full_buffer.data()), this->fileDim * this->streamlineAmount * sizeof(float));

    std::vector<float> sliced_buffer;
    sliced_buffer.reserve((this->streamlineAmount * (this->fileDim - this->finDim)));
    for(size_t i = 0; i < this->streamlineAmount * this->fileDim; i += this->fileDim) {
        for (size_t j = 0; j < this->fileDim; ++j)
            if(j >= this->finDim) {
                sliced_buffer.push_back(full_buffer[i + j]);
            }
                
    }

    for(size_t i = 0; i < this->streamlineAmount; ++i) {
        for(size_t j = 0; j < (this->fileDim - this->finDim); ++j) {
            output[i].push_back(sliced_buffer[i*(this->fileDim - this->finDim) + j]);
        }
    }
    std::cout << "done output loop" << std::endl;

    return output;
}