#include "base/multithreader.h"
#include "math/pointCloud_transformations.h"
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

using namespace NIBR;

typedef nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>, PointCloud, -1> KDTree;

struct NIBR::PointCloudMatcher::EigenMatrixNanoflannAdaptor {
    const Eigen::MatrixXf &obj;

    EigenMatrixNanoflannAdaptor(const Eigen::MatrixXf &mat) : obj(mat) {}

    inline size_t kdtree_get_point_count() const {
        return obj.rows();
    }

    inline float kdtree_get_pt(const size_t idx, const size_t dim) const {
        return obj(idx, dim);
    }

    template <class BBOX>
    bool kdtree_get_bbox(BBOX&) const { return false; }

};
/*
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
*/

NIBR::PointCloudMatcher::PointCloudMatcher(Eigen::MatrixXf &source, Eigen::MatrixXf &target) {
    this->l1 = source;
    this->l2 = target;
    this->pointSize = source.cols();
    this->pointCloudSize = source.rows();
    this->buildKDtrees();
}

NIBR::PointCloudMatcher::PointCloudMatcher(Eigen::MatrixXf &source, Eigen::MatrixXf &target, MatchStreamlineOpts opts) {
    this->l1 = source;
    this->l2 = target;
    this->pointSize = source.cols();
    this->pointCloudSize = source.rows();
    this->givenOpts = opts;
    this->buildKDtrees();
}

NIBR::PointCloudMatcher::~PointCloudMatcher(){

}
/*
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

    

    if (R.determinant() < 0)
    {
        V.col(finDim - 1) *= -1;
        R = V * U.transpose();
    }

    Eigen::VectorXf b = mu2 - R * mu1;

    save_b = b;
    save_R = R;

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(finDim + 1, finDim + 1);
    T.topLeftCorner(finDim, finDim) = R;
    T.topRightCorner(finDim, 1) = b;

    //std::cout << "Rigid latent transform (" << T.rows() << "x" << T.cols() << ") :\n";
    //std::cout << T << std::endl;

    return T;
}

Eigen::MatrixXf NIBR::LatentTransformer::solve_rigid(Eigen::MatrixXf l1, Eigen::MatrixXf l2, size_t finDim, Eigen::MatrixXf &save_R) {
    Eigen::VectorXf mu1 = l1.colwise().mean();
    Eigen::VectorXf mu2 = l2.colwise().mean();

    Eigen::MatrixXf X1 = l1.rowwise() - mu1.transpose();
    Eigen::MatrixXf X2 = l2.rowwise() - mu2.transpose();

    Eigen::MatrixXf H = X1.transpose() * X2;

    Eigen::JacobiSVD<Eigen::MatrixXf> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);

    Eigen::MatrixXf U = svd.matrixU();
    Eigen::MatrixXf V = svd.matrixV();

    Eigen::MatrixXf R = V * U.transpose();


    if (R.determinant() < 0)
    {
        V.col(finDim - 1) *= -1;
        R = V * U.transpose();
    }

    Eigen::VectorXf t = mu2 - R * mu1;

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(finDim+1, finDim+1);

    T.block(0,0,finDim,finDim) = R;
    T.col(finDim).head(finDim) = t;

    save_R = T;

    return T;
}
*/

std::vector<int> randomIndices(int maxSize, int k, std::mt19937 gen) {
    std::unordered_set<int> chosen;
    std::uniform_int_distribution<int> dist(0, maxSize - 1);

    while ((int)chosen.size() < k)
        chosen.insert(dist(gen));

    return std::vector<int>(chosen.begin(), chosen.end());
}


void PointCloudMatcher::buildKDtrees()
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

void PointCloudMatcher::update_l1_tree() {
    adaptor_l1 = std::make_unique<EigenMatrixNanoflannAdaptor>(l1);
    index_l1 = std::make_unique<KDTree>(
        l1.cols(),
        *adaptor_l1,
        nanoflann::KDTreeSingleIndexAdaptorParams(10)
    );
    index_l1->buildIndex();
}


std::vector<float> PointCloudMatcher::getkNN_dist_l1(int i) const
{
    std::vector<size_t> indices(this->givenOpts.knnk + 1);
    std::vector<float> dists(this->givenOpts.knnk + 1);

    nanoflann::KNNResultSet<float> resultSet(this->givenOpts.knnk + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l1.row(i);
    index_l1->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());

    std::vector<float> result;
    result.reserve(this->givenOpts.knnk);

    for (int j = 0; j < this->givenOpts.knnk + 1; ++j)
    {
        if (indices[j] != static_cast<size_t>(i))
            result.push_back(dists[j]);

        if (result.size() == static_cast<size_t>(this->givenOpts.knnk))
            break;
    }

    return result;
}

std::vector<float> PointCloudMatcher::getkNN_dist_l2(int i) const
{
    std::vector<size_t> indices(this->givenOpts.knnk + 1);
    std::vector<float> dists(this->givenOpts.knnk + 1);

    nanoflann::KNNResultSet<float> resultSet(this->givenOpts.knnk + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l2.row(i);
    index_l2->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());

    std::vector<float> result;
    result.reserve(this->givenOpts.knnk);

    for (int j = 0; j < this->givenOpts.knnk + 1; ++j)
    {
        if (indices[j] != static_cast<size_t>(i))
            result.push_back(dists[j]);

        if (result.size() == static_cast<size_t>(this->givenOpts.knnk))
            break;
    }

    return result;
}

std::vector<size_t> PointCloudMatcher::getkNN_idx_l1(int i) const
{
    std::vector<size_t> indices(this->givenOpts.knnk + 1);
    std::vector<float> dists(this->givenOpts.knnk + 1);

    nanoflann::KNNResultSet<float> resultSet(this->givenOpts.knnk + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l1.row(i);
    index_l1->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());


    return indices;
}

std::vector<size_t> PointCloudMatcher::getkNN_idx_l2(int i) const
{
    std::vector<size_t> indices(this->givenOpts.knnk + 1);
    std::vector<float> dists(this->givenOpts.knnk + 1);

    nanoflann::KNNResultSet<float> resultSet(this->givenOpts.knnk + 1);
    resultSet.init(indices.data(), dists.data());

    Eigen::VectorXf query = l2.row(i);
    index_l2->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters());


    return indices;
}

size_t PointCloudMatcher::nearestL2(const Eigen::VectorXf& query, float& dist2) const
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


void NIBR::PointCloudMatcher::getSample(Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample)
{

    l1_sample.resize(this->givenOpts.sampleAmount, this->pointSize);
    l2_sample.resize(this->givenOpts.sampleAmount, this->pointSize);

    std::vector<int> idx1 = randomIndices(l1.rows(), this->givenOpts.sampleAmount, this->rng.getGen());

    if(this->givenOpts.matchingType == "distance" || this->givenOpts.matchingType == "eigen"){
        for (int i = 0; i < this->givenOpts.sampleAmount; ++i)
        {
            int i1 = idx1[i];
            int bestIdx = -1;
            float bestDist = std::numeric_limits<float>::max();
            std::vector<float> knn_neighbors_l1;

            knn_neighbors_l1 = this->l1_knn[i1];

            l1_sample.row(i) = l1.row(i1);

            for(size_t i = 0; i < static_cast<size_t>(l2.rows()); ++i) {
                std::vector<float> knn_neighbors_l2 = this->l2_knn[i];
                float sum = 0.0f;
                for (size_t h = 0; h < knn_neighbors_l1.size(); ++h) {
                    float diff = knn_neighbors_l1[h] - knn_neighbors_l2[h];
                    sum += diff * diff;
                }
                if(sum < bestDist) {
                    bestDist = sum;
                    bestIdx = i;
                }
            }
            
            l2_sample.row(i) = l2.row(bestIdx);

        }
        
    } else if(this->givenOpts.matchingType == "eigen") {
        
    } else {
        disp(MSG_FATAL, "Unknown matching type");
    }
}
/*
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

*/

/*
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

    disp(MSG_DETAIL, "loaded transform from file");
    return matrix;
}

*/

void NIBR::PointCloudMatcher::updateEigenValues_l1() {
    std::vector<std::vector<float>> l1_all_knn(l1.rows());
    int k = this->givenOpts.knnk;
    for(size_t i = 0; i < static_cast<size_t>(l1.rows()); ++i) {
        Eigen::MatrixXf adjMatrix = Eigen::MatrixXf::Ones(k+1, k+1);
        auto nearestIdx = this->getkNN_idx_l1(i);

        float sigma = (l1.row(i) - l1.row(nearestIdx.back())).norm();

        Eigen::MatrixXf degreeMatrix = Eigen::MatrixXf::Zero(k+1, k+1);

        for(int ii = 0; ii < k+1; ++ii) {
            for(int jj = 0; jj < k+1; ++jj){
                float thisDist = (l1.row(nearestIdx[ii]) - l1.row(nearestIdx[jj])).squaredNorm();
                float w = std::exp(-thisDist / (2*sigma*sigma));
                adjMatrix(ii, jj) = w;
            }
        }


        Eigen::VectorXf deg = adjMatrix.rowwise().sum();
        degreeMatrix = deg.asDiagonal();

        Eigen::MatrixXf thisLap = degreeMatrix - adjMatrix;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(thisLap);

        Eigen::VectorXf eigenvalues = solver.eigenvalues();
        
        std::vector<float> eigenStdVec(eigenvalues.data(), eigenvalues.data() + eigenvalues.size());

        std::vector<float> eigenValuesToCompare;
        eigenValuesToCompare.push_back(eigenStdVec[1]);
        eigenValuesToCompare.push_back(eigenStdVec[6]);
        eigenValuesToCompare.push_back(eigenStdVec[11]);
        eigenValuesToCompare.push_back(eigenStdVec[18]);

        l1_all_knn[i] = eigenValuesToCompare;
    }
    l1_knn = l1_all_knn;
}

void NIBR::PointCloudMatcher::updateEigenValues_l2() {
    std::vector<std::vector<float>> l2_all_knn(l2.rows());
    int k = this->givenOpts.knnk;
    for(size_t i = 0; i < static_cast<size_t>(l2.rows()); ++i) {
        Eigen::MatrixXf adjMatrix = Eigen::MatrixXf::Ones(k+1, k+1);
        
        auto nearestIdx = this->getkNN_idx_l2(i);

        float sigma = (l2.row(i) - l2.row(nearestIdx.back())).norm();

        Eigen::MatrixXf degreeMatrix = Eigen::MatrixXf::Zero(k+1, k+1);

        for(int ii = 0; ii < k+1; ++ii) {
            for(int jj = 0; jj < k+1; ++jj){
                float thisDist = (l2.row(nearestIdx[ii]) - l2.row(nearestIdx[jj])).squaredNorm();
                float w = std::exp(-thisDist / (2*sigma*sigma));
                adjMatrix(ii, jj) = w;
            }
        }

        Eigen::VectorXf deg = adjMatrix.rowwise().sum();
        degreeMatrix = deg.asDiagonal();

        Eigen::MatrixXf thisLap = degreeMatrix - adjMatrix;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(thisLap);

        Eigen::VectorXf eigenvalues = solver.eigenvalues();
        
        std::vector<float> eigenStdVec(eigenvalues.data(), eigenvalues.data() + eigenvalues.size());

        std::vector<float> eigenValuesToCompare;
        eigenValuesToCompare.push_back(eigenStdVec[1]);
        eigenValuesToCompare.push_back(eigenStdVec[6]);
        eigenValuesToCompare.push_back(eigenStdVec[11]);
        eigenValuesToCompare.push_back(eigenStdVec[18]);

        l2_all_knn[i] = eigenValuesToCompare;
    }

    l2_knn = l2_all_knn;
}

void NIBR::PointCloudMatcher::updateDistanceSpectrum_l1() {
    std::vector<std::vector<float>> l1_all_knn;
    for(size_t i = 0; i < this->pointCloudSize; ++i) {
        auto l1_knn_this = getkNN_dist_l1(i);
        l1_all_knn.push_back(l1_knn_this);
    }
    this->l1_knn = l1_all_knn;
}

void NIBR::PointCloudMatcher::updateDistanceSpectrum_l2() {
    std::vector<std::vector<float>> l2_all_knn;
    for(size_t i = 0; i < this->pointCloudSize; ++i) {
        auto l2_knn_this = getkNN_dist_l2(i);
        l2_all_knn.push_back(l2_knn_this);
    }
    this->l2_knn = l2_all_knn;
}

void NIBR::PointCloudMatcher::guessInitialTranslation(Eigen::VectorXf &translationVector) {
    Eigen::VectorXf centroid_l1 = l1.colwise().mean().transpose();
    Eigen::VectorXf centroid_l2 = l2.colwise().mean().transpose();

    Eigen::VectorXf translation = centroid_l2 - centroid_l1;
    translationVector = translation;
}


std::tuple<std::vector<int>, std::vector<float>, bool> NIBR::PointCloudMatcher::runMatcher() {

    

    // Compute threshhold
    float thresh = this->givenOpts.thresh;
    if(!this->givenOpts.useExactThresh) {
        float avgNorm = 0.0f;
        for (int i = 0; i < this->l2.rows(); ++i)
            avgNorm += this->l2.row(i).squaredNorm();
        avgNorm /= this->l2.rows();
        disp(MSG_DETAIL, "Avgnorm: %f", avgNorm );
        thresh = this->givenOpts.thresh * avgNorm;
    }

    Eigen::MatrixXf backUpL1 = this->l1;
    std::vector<NIBR::ND_Transformation> appliedTransforms;

    Eigen::VectorXf guessedTranslation;
    this->guessInitialTranslation(guessedTranslation);
    disp(MSG_DETAIL, "Initial translation guessed");
    

    NIBR::ND_Transformation initialTransform;
    initialTransform.Translation = guessedTranslation;
    initialTransform.Linear = Eigen::MatrixXf::Identity(this->pointCloudSize, this->pointCloudSize);
    Eigen::MatrixXf l1_transformed = initialTransform.apply(this->l1);
    appliedTransforms.push_back(initialTransform);
    l1 = l1_transformed.eval();
    disp(MSG_DETAIL, "Initial translation applied");

    //Initialize eigen values or distance spectrum
    disp(MSG_DETAIL, "Computing spectra");
    if(this->givenOpts.matchingType == "eigen") {
        this->updateEigenValues_l1();
        this->updateEigenValues_l2();
    } else if(this->givenOpts.matchingType == "distance") {
        
        this->updateDistanceSpectrum_l1();
        this->updateDistanceSpectrum_l2();
        
    } else {
        disp(MSG_FATAL, "Unknown matching type.");
    }
     disp(MSG_DETAIL, "Finished computing spectra.");


    std::vector<int> thisIdx(this->pointCloudSize, -1);
    std::vector<float> thisDist(this->pointCloudSize, std::numeric_limits<float>::max());


    bool foundAtleastOne = false;
    bool totalFoundAtLeastOne = false;
    bool needToUpdateTree = false;

    
    int icp_iter = 0;
    size_t bestICP = 0;

    // ICP loop
    do {

        size_t currentBestICP = 0;

        disp(MSG_INFO, ("Starting ICP iteration " + std::to_string(icp_iter)).c_str());

        NIBR::ND_Transformation currentLoopBestTransform;

        int currentStreak = 0;

        std::mutex streakMutex;

        std::vector<size_t> bestInliersByThread(MT::MAXNUMBEROFTHREADS(), 0);
        std::vector<NIBR::ND_Transformation> bestTransformsByThread(MT::MAXNUMBEROFTHREADS());

        auto ransac_run = [&](const NIBR::MT::TASK& task)->void{ 
            
            auto start_sample = std::chrono::high_resolution_clock::now();
            Eigen::MatrixXf l1_sample;
            Eigen::MatrixXf l2_sample;
            this->getSample(l1_sample, l2_sample);
            auto end_sample = std::chrono::high_resolution_clock::now();

            auto start_guess = std::chrono::high_resolution_clock::now();

            auto guessTransform = NIBR::alignSimilarity(l1_sample, l2_sample);
            auto end_guess = std::chrono::high_resolution_clock::now();
            size_t inliers = 0;

            auto start_inliers = std::chrono::high_resolution_clock::now();
            Eigen::MatrixXf guessedMatrix = guessTransform.apply(this->l1);
            for(int i = 0; i < guessedMatrix.rows(); ++i) {
                Eigen::VectorXf y = guessedMatrix.row(i);
                float nearestDist;
                this->nearestL2(y, nearestDist);
                if (nearestDist < thresh) {
                    inliers++;
                }
                    
            }
            auto end_inliers = std::chrono::high_resolution_clock::now();
            if(task.threadId == 0) {
                auto duration_sample = std::chrono::duration_cast<std::chrono::milliseconds>(end_sample - start_sample);
                auto duration_guess = std::chrono::duration_cast<std::chrono::milliseconds>(end_guess - start_guess);
                auto duration_inliers = std::chrono::duration_cast<std::chrono::milliseconds>(end_inliers - start_inliers);
                disp(MSG_DETAIL, "Sample duration: %d ms", duration_sample.count());
                disp(MSG_DETAIL, "Guess duration: %d ms", duration_guess.count());
                disp(MSG_DETAIL, "Inliers duration: %d ms", duration_inliers.count());
            }

            if (inliers > bestInliersByThread[task.threadId]) {
                disp(MSG_DETAIL, ("Found new best " + std::to_string(inliers)).c_str());
                bestInliersByThread[task.threadId] = inliers;
                bestTransformsByThread[task.threadId] = guessTransform;
                const std::lock_guard<std::mutex> lock(streakMutex);
                currentStreak = 0;
                foundAtleastOne = true;
                totalFoundAtLeastOne = true;
                currentBestICP = currentBestICP <= inliers ? inliers : currentBestICP;
            } else {
                const std::lock_guard<std::mutex> lock(streakMutex);
                currentStreak++;
            }
        }; //end ransac

        NIBR::MT::MTRUN(static_cast<size_t>(this->givenOpts.maxIters), "ransac loop", ransac_run);


        if(foundAtleastOne && !this->givenOpts.skipWorseICP) {
            auto biggestIndex = std::distance(bestInliersByThread.begin(), std::max_element(bestInliersByThread.begin(), bestInliersByThread.end()));
            currentLoopBestTransform = bestTransformsByThread[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && this->givenOpts.skipWorseICP && bestICP <= currentBestICP) {
            disp(MSG_DETAIL, "currentBestICP >= bestICP");
            disp(MSG_DETAIL, "%d >= %d", currentBestICP, bestICP);
            auto biggestIndex = std::distance(bestInliersByThread.begin(), std::max_element(bestInliersByThread.begin(), bestInliersByThread.end()));
            currentLoopBestTransform = bestTransformsByThread[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && this->givenOpts.skipWorseICP && bestICP > currentBestICP) {
            disp(MSG_DETAIL, "Found inliers but worseICP");
            disp(MSG_DETAIL, "currentBestICP >= bestICP not true");
            disp(MSG_DETAIL, "%d >= %d not true", currentBestICP, bestICP);
        }

        // Update input and kd-tree if a good transform was found
        if(needToUpdateTree) {
            disp(MSG_DETAIL, ("Updating KD-Tree"));
            Eigen::MatrixXf l1_transformed = currentLoopBestTransform.apply(this->l1);
            l1 = l1_transformed.eval();
            update_l1_tree();
            if(this->givenOpts.matchingType == "distance") {
                this->updateDistanceSpectrum_l1();
            } else if (this->givenOpts.matchingType == "eigen") {
                this->updateEigenValues_l1();
            }
            appliedTransforms.push_back(currentLoopBestTransform);
            foundAtleastOne = false;
            needToUpdateTree = false;
        }

        bestICP = bestICP <= currentBestICP ? currentBestICP : bestICP;
        ++icp_iter;
    } while ( icp_iter < this->givenOpts.icpIters);
    // end icp
    

    if(totalFoundAtLeastOne){
        disp(MSG_INFO, "Atleast one transformation found. Assuming it's the best one.");
        size_t inliers = 0;
        auto start_count = std::chrono::high_resolution_clock::now();

        /*
        NIBR::ND_Transformation totalTransform = appliedTransforms[appliedTransforms.size()-1];

        for(size_t i = 1; i < appliedTransforms.size(); ++i) {
            totalTransform.combine(appliedTransforms[appliedTransforms.size()-1-i]);
        }

        Eigen::MatrixXf totalTransforml1 = totalTransform.apply(backUpL1);
        */

        for(int i = 0; i < this->l1.rows(); ++i) {
            Eigen::VectorXf y = this->l1.row(i);

            float nearestDist;

            size_t this_idx = this->nearestL2(y, nearestDist);
            if (nearestDist < (thresh)) {
                inliers++;
            }
            thisIdx[i] = this_idx;
            thisDist[i] = nearestDist;
        }

        auto end_count = std::chrono::high_resolution_clock::now();
        auto duration_count = std::chrono::duration_cast<std::chrono::milliseconds>(end_count - start_count);
        disp(MSG_DETAIL, "Final count duration: %d ms", duration_count.count());
        disp(MSG_INFO, ("Amount of inliers found with the final transformation: " + std::to_string(inliers)).c_str());

        
        return {thisIdx, thisDist, true};
    }
    return {thisIdx, thisDist, false}; 
}

/*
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
*/

/*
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

    return output;
}
    */