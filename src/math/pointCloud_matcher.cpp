#include "base/multithreader.h"
#include "math/core.h"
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
    this->pointCloudDim = source.cols();
    this->pointCloudSize = source.rows();
    this->buildKDtrees();
}

NIBR::PointCloudMatcher::PointCloudMatcher(Eigen::MatrixXf &source, Eigen::MatrixXf &target, MatchStreamlineOpts opts) {
    this->l1 = source;
    this->l2 = target;
    this->pointCloudDim = source.cols();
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

std::vector<int> randomIndices(int maxSize, int k, std::mt19937 &gen) {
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

size_t PointCloudMatcher::queryL2Tree(const Eigen::VectorXf& query, float& dist2) const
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

size_t PointCloudMatcher::queryL1Tree(const Eigen::VectorXf& query, float& dist2) const
{
    size_t ret_index;
    nanoflann::KNNResultSet<float> resultSet(1);
    resultSet.init(&ret_index, &dist2);

    index_l1->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters(10)
    );

    return ret_index;
}

std::vector<size_t> PointCloudMatcher::queryL2TreeKNN(const Eigen::VectorXf& query, std::vector<float> &out_dists2, int k) const
{
    std::vector<size_t> ret_idx;
    ret_idx.resize(k);
    out_dists2.resize(k);
    nanoflann::KNNResultSet<float> resultSet(k);
    resultSet.init(ret_idx.data(), out_dists2.data());

    index_l2->findNeighbors(
        resultSet,
        query.data(),
        nanoflann::SearchParameters(10)
    );

    return ret_idx;
}


void NIBR::PointCloudMatcher::getSample(Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, std::mt19937 &rng)
{

    l1_sample.resize(this->givenOpts.sampleAmount, this->pointCloudDim);
    l2_sample.resize(this->givenOpts.sampleAmount, this->pointCloudDim);

    std::vector<int> idx1 = randomIndices(l1.rows(), this->givenOpts.sampleAmount, rng);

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

void NIBR::PointCloudMatcher::getSampleSmall(Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample)
{
    l1_sample.resize(this->givenOpts.sampleAmount, this->pointCloudDim);
    l2_sample.resize(this->givenOpts.sampleAmount, this->pointCloudDim);

    for (int i = 0; i < this->givenOpts.sampleAmount; ++i)
    {
        float dist2 = 0.0;
        int bestIdx = queryL2Tree(this->l1.row(i), dist2);
        
        l1_sample.row(i) = this->l1.row(i);
        l2_sample.row(i) = l2.row(bestIdx);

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
        for(size_t i = 0; i < this->givenOpts.eigenValuesToUse.size(); ++i){
            eigenValuesToCompare.push_back(eigenStdVec[this->givenOpts.eigenValuesToUse[i]]);
        }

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
        for(size_t i = 0; i < this->givenOpts.eigenValuesToUse.size(); ++i){
            eigenValuesToCompare.push_back(eigenStdVec[this->givenOpts.eigenValuesToUse[i]]);
        }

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

void NIBR::PointCloudMatcher::updateSpectra(bool includeL2) {
    if(this->givenOpts.matchingType == "eigen") {
        this->updateEigenValues_l1();
        if(includeL2) this->updateEigenValues_l2();
    } 
    else if(this->givenOpts.matchingType == "distance") {
        this->updateDistanceSpectrum_l1();
        if(includeL2) this->updateDistanceSpectrum_l2();
    } 
    else {
        disp(MSG_FATAL, "Unknown matching type.");
    }
}

void NIBR::PointCloudMatcher::getBestIndicesMatchingReference(Eigen::MatrixXf &transformedInput, std::vector<int> &indices, std::vector<float> &distances) {
    for(int i = 0; i < transformedInput.rows(); ++i) {
        Eigen::VectorXf y = transformedInput.row(i);
        float nearestDist;
        size_t this_idx = this->queryL2Tree(y, nearestDist);
        indices[i] = this_idx;
        distances[i] = nearestDist;
    }
}

/*
void NIBR::PointCloudMatcher::guessInitialTranslation(Eigen::VectorXf &translationVector) {
    Eigen::VectorXf centroid_l1 = l1.colwise().mean().transpose();
    Eigen::VectorXf centroid_l2 = l2.colwise().mean().transpose();

    Eigen::VectorXf translation = centroid_l2 - centroid_l1;
    translationVector = translation;
}
*/

std::vector<int> NIBR::PointCloudMatcher::runMatcherSmallTransform() {

    Eigen::MatrixXf backUpL1 = this->l1;

    float total_error_before_align = 0.0f;
    for (size_t i = 0; i < l1.rows(); ++i) {
        Eigen::RowVectorXf x = l1.row(i);
        float dist2 = 0.0f;
        queryL2Tree(x, dist2);
        total_error_before_align += dist2;
    }
    std::cout << "before align "
            << " error " << total_error_before_align
            << std::endl;

    std::vector<NIBR::ND_Transformation> appliedTransforms;
    NIBR::ND_Transformation initialTransform(this->pointCloudDim);

    /*

    // This breaks the whole thing

    initialTransform = NIBR::alignPrincipalAxes(this->l1, this->l2);
    Eigen::MatrixXf l1_transformed = initialTransform.apply(this->l1);
    l1 = l1_transformed.eval();
    update_l1_tree();
    disp(MSG_DETAIL, "Initial translation guessed and applied");
    */

    float total_error_after_align = 0.0f;
    for (size_t i = 0; i < l1.rows(); ++i) {
        Eigen::RowVectorXf x = l1.row(i);
        float dist2 = 0.0f;
        queryL2Tree(x, dist2);
        total_error_after_align += dist2;
    }
    std::cout << "after align "
            << " error " << total_error_after_align
            << std::endl;


    appliedTransforms.push_back(initialTransform);

    for (int iter = 0; iter < this->givenOpts.icpIters ; ++iter) {

        Eigen::MatrixXf l1_sample;
        Eigen::MatrixXf l2_sample;
        float total_error = 0.0f;

        this->getSampleSmall(l1_sample, l2_sample);
        ND_Transformation guessTransform;
        if(givenOpts.matrixType == "rigid") {
            std::cout << "using rigid" << std::endl;
            guessTransform = NIBR::alignSimilarity(l1_sample,l2_sample);
        } else if (givenOpts.matrixType == "affine") {
            std::cout << "using affine" << std::endl;
            guessTransform = NIBR::alignAffine(l1_sample,l2_sample);
        }
        appliedTransforms.push_back(guessTransform);

        Eigen::MatrixXf l1_copy = this->l1.eval();

        this->l1 = guessTransform.apply(static_cast<Eigen::MatrixXf>(l1_copy.eval()));
        update_l1_tree();

        for (size_t i = 0; i < l1.rows(); ++i) {
            Eigen::RowVectorXf x = l1.row(i);
            float dist2 = 0.0f;
            queryL2Tree(x, dist2);
            total_error += dist2;
        }


        std::cout << "iter " << iter
                << " error " << total_error
                << std::endl;
    }


    std::vector<int> bestIdxs;
    float total_error = 0.0;
    for(size_t i = 0; i < this->l1.rows(); ++i) {
        float dist2 = 0.0f;
        int bestIdx = queryL2Tree(this->l1.row(i), dist2);
        total_error += dist2;
        bestIdxs.push_back(bestIdx);
        std::cout << i << " --> " << bestIdx << std::endl;
    }

    for(size_t i = 0; i < this->l1.rows(); ++i){
        std::cout << bestIdxs[i] << " ";
    }
    std::cout << "\n";
    std::cout << "Total error: " << total_error << std::endl;
    std::cout << "Total error avg: " << (total_error / l1.rows()) << std::endl;
    

    return bestIdxs;
}


std::vector<int> NIBR::PointCloudMatcher::runMatcherSmallCombined() {

    Eigen::MatrixXf backUpL1 = this->l1;
    std::vector<NIBR::ND_Transformation> appliedTransforms;

    NIBR::ND_Transformation initialTransform(this->pointCloudDim);

    //initialTransform = NIBR::alignPrincipalAxes(this->l1, this->l2);
    //Eigen::MatrixXf l1_transformed = initialTransform.apply(this->l1);
    //l1 = l1_transformed.eval();
    //update_l1_tree();
    //disp(MSG_DETAIL, "Initial translation guessed and applied");



    Eigen::RowVectorXf t = Eigen::RowVectorXf::Zero(pointCloudDim);

    std::vector<Eigen::RowVectorXf> shift_history;
    shift_history.reserve(50);
    std::vector<float> error_history;

    for (int iter = 0; iter < 50; ++iter) {

        float total_error = 0.0f;

        Eigen::RowVectorXf shift_accum = Eigen::RowVectorXf::Zero(pointCloudDim);

        for (size_t i = 0; i < l1.rows(); ++i) {

            Eigen::RowVectorXf x = l1.row(i) + t;

            float dist2 = 0.0f;
            int bestIdx = queryL2Tree(x, dist2);

            total_error += dist2;

            shift_accum += (l2.row(bestIdx) - x);
        }

        shift_accum /= static_cast<float>(l1.rows());

        t += shift_accum;

        // save state AFTER update
        shift_history.push_back(t);
        error_history.push_back(total_error);

        std::cout << "iter " << iter
                << " error " << total_error
                << " shift_norm " << shift_accum.norm()
                << std::endl;
    }


    int iter_to_use = 20;

    Eigen::RowVectorXf t_replay = shift_history[iter_to_use];

    float total_error = 0.0;
    std::vector<Eigen::RowVectorXf> translatedRows;
    for(size_t i = 0; i < this->l1.rows(); ++i) {
        float dist2 = 0.0;
        Eigen::RowVectorXf translatedRow = this->l1.row(i) + t;
        queryL2Tree(this->l1.row(i) + t, dist2);
        total_error += dist2;
        translatedRows.push_back(translatedRow);
    }


    std::cout << "\n";
    std::cout << "Total error translation: " << total_error << std::endl;
    std::cout << "Total error avg translation: " << (total_error / l1.rows()) << std::endl;

    for(int i = 0; i < this->l1.rows(); ++i) {
        this->l1.row(i) = translatedRows[i];
    }

    update_l1_tree();

    for (int iter = 0; iter < this->givenOpts.icpIters ; ++iter) {

        Eigen::MatrixXf l1_sample;
        Eigen::MatrixXf l2_sample;
        float total_error = 0.0f;

        this->getSampleSmall(l1_sample, l2_sample);
        ND_Transformation guessTransform;
        if(givenOpts.matrixType == "rigid") {
            std::cout << "using rigid" << std::endl;
            guessTransform = NIBR::alignSimilarity(l1_sample,l2_sample);
        } else if (givenOpts.matrixType == "affine") {
            std::cout << "using affine" << std::endl;
            guessTransform = NIBR::alignAffine(l1_sample,l2_sample);
        }
        appliedTransforms.push_back(guessTransform);

        Eigen::MatrixXf l1_copy = this->l1.eval();

        this->l1 = guessTransform.apply(static_cast<Eigen::MatrixXf>(l1_copy.eval()));
        update_l1_tree();

        for (size_t i = 0; i < l1.rows(); ++i) {
            Eigen::RowVectorXf x = l1.row(i);
            float dist2 = 0.0f;
            queryL2Tree(x, dist2);
            total_error += dist2;
        }


        std::cout << "iter " << iter
                << " error " << total_error
                << std::endl;
    }


    std::vector<int> bestIdxs;
    float total_error_transform = 0.0;
    for(size_t i = 0; i < this->l1.rows(); ++i) {
        float dist2 = 0.0f;
        int bestIdx = queryL2Tree(this->l1.row(i), dist2);
        total_error_transform += dist2;
        bestIdxs.push_back(bestIdx);
        std::cout << i << " --> " << bestIdx << std::endl;
    }

    for(size_t i = 0; i < this->l1.rows(); ++i){
        std::cout << bestIdxs[i] << " ";
    }
    std::cout << "\n";
    std::cout << "Total error: " << total_error_transform << std::endl;
    std::cout << "Total error avg: " << (total_error_transform / l1.rows()) << std::endl;
    

    return bestIdxs;
    

}


std::vector<int> NIBR::PointCloudMatcher::runMatcherSmall() {

    Eigen::MatrixXf backUpL1 = this->l1;
    std::vector<NIBR::ND_Transformation> appliedTransforms;

    NIBR::ND_Transformation initialTransform(this->pointCloudDim);

    //initialTransform = NIBR::alignPrincipalAxes(this->l1, this->l2);
    //Eigen::MatrixXf l1_transformed = initialTransform.apply(this->l1);
    //l1 = l1_transformed.eval();
    //update_l1_tree();
    //disp(MSG_DETAIL, "Initial translation guessed and applied");



    Eigen::RowVectorXf t = Eigen::RowVectorXf::Zero(pointCloudDim);

    std::vector<Eigen::RowVectorXf> shift_history;
    shift_history.reserve(50);
    std::vector<float> error_history;

    for (int iter = 0; iter < 50; ++iter) {

        float total_error = 0.0f;

        Eigen::RowVectorXf shift_accum = Eigen::RowVectorXf::Zero(pointCloudDim);

        for (size_t i = 0; i < l1.rows(); ++i) {

            Eigen::RowVectorXf x = l1.row(i) + t;

            float dist2 = 0.0f;
            int bestIdx = queryL2Tree(x, dist2);

            total_error += dist2;

            shift_accum += (l2.row(bestIdx) - x);
        }

        shift_accum /= static_cast<float>(l1.rows());

        t += shift_accum;

        // save state AFTER update
        shift_history.push_back(t);
        error_history.push_back(total_error);

        std::cout << "iter " << iter
                << " error " << total_error
                << " shift_norm " << shift_accum.norm()
                << std::endl;
    }


    int iter_to_use = 20;

    Eigen::RowVectorXf t_replay = shift_history[iter_to_use];

    std::vector<int> bestIdxs;
    float total_error = 0.0;
    for(size_t i = 0; i < this->l1.rows(); ++i) {
        float dist2 = 0.0;
        int bestIdx = queryL2Tree(this->l1.row(i) + t, dist2);
        total_error += dist2;
        bestIdxs.push_back(bestIdx);
    }

    for(size_t i = 0; i < this->l1.rows(); ++i){
        std::cout << bestIdxs[i] << " ";
    }
    std::cout << "\n";
    std::cout << "Total error: " << total_error << std::endl;
    std::cout << "Total error avg: " << (total_error / l1.rows()) << std::endl;
    

    return bestIdxs;
}



/*
Runs the pointcloud matching algorithm. 
Returns a tuple with:
bool telling if a transformation was found at all
vector<int> with indices of the matches
vector<float> with the distances of the matches
matrixXf with the total transformation
*/
std::tuple<bool, std::vector<int>, std::vector<float>, Eigen::MatrixXf> NIBR::PointCloudMatcher::runMatcher() {

    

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

    NIBR::ND_Transformation initialTransform(this->pointCloudDim);

    if(this->givenOpts.guessInitialTranslation) {
        //Eigen::VectorXf guessedTranslation;
        //this->guessInitialTranslation(guessedTranslation);
        //initialTransform.Translation = guessedTranslation;
        initialTransform = NIBR::alignPrincipalAxes(this->l1, this->l2);
        Eigen::MatrixXf l1_transformed = initialTransform.apply(this->l1);
        l1 = l1_transformed.eval();
        update_l1_tree();
        disp(MSG_DETAIL, "Initial translation guessed and applied");
    }
    
    appliedTransforms.push_back(initialTransform);

    //std::cout << "initialTransform rows,cols: "<< appliedTransforms[0].Linear.rows() << ", " << appliedTransforms[0].Linear.cols() << std::endl;

    //Initialize eigen values or distance spectrum
    disp(MSG_DETAIL, "Computing spectra");
    this->updateSpectra();
    disp(MSG_DETAIL, "Finished computing spectra.");


    std::vector<int> thisIdx(this->pointCloudSize, -1);
    std::vector<float> thisDist(this->pointCloudSize, std::numeric_limits<float>::max());
    
    for(int i = 0; i < MT::MAXNUMBEROFTHREADS(); ++i) {
        RandomDoer rng;
        rngVector.push_back(rng.getGen());
    }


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

            // Start skipping if haven't found anything in x iterations
            if(currentStreak > givenOpts.stopIterStreak){
                return;
            }
            
            Eigen::MatrixXf l1_sample;
            Eigen::MatrixXf l2_sample;
            this->getSample(l1_sample, l2_sample, rngVector[task.threadId]);
            ND_Transformation guessTransform;
            if(givenOpts.matrixType == "rigid"){
                guessTransform = NIBR::alignSimilarity(l1_sample, l2_sample);
            } else {
                guessTransform = NIBR::alignAffine(l1_sample,l2_sample);
            }
            
            size_t inliers = 0;

            Eigen::MatrixXf guessedMatrix = guessTransform.apply(this->l1);
            for(int i = 0; i < guessedMatrix.rows(); ++i) {
                Eigen::VectorXf y = guessedMatrix.row(i);
                float nearestDist;
                this->queryL2Tree(y, nearestDist);
                if (nearestDist < thresh) {
                    inliers++;
                }
                    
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
        }

        // Update input and kd-tree if a good transform was found
        if(needToUpdateTree) {
            disp(MSG_DETAIL, ("Updating KD-Tree"));
            Eigen::MatrixXf l1_transformed = currentLoopBestTransform.apply(this->l1);
            l1 = l1_transformed.eval();
            update_l1_tree();
            this->updateSpectra(false);
            appliedTransforms.push_back(currentLoopBestTransform);
            foundAtleastOne = false;
            needToUpdateTree = false;
        }

        bestICP = bestICP <= currentBestICP ? currentBestICP : bestICP;
        ++icp_iter;
    } while ( icp_iter < this->givenOpts.icpIters && bestICP <= this->givenOpts.stopAtInliers);
    // end icp
    

    // Using the final transform found find the best matching points of input and references
    if(totalFoundAtLeastOne){
        disp(MSG_INFO, "Atleast one transformation found. Assuming it's the best one.");
        NIBR::ND_Transformation totalTransform(this->pointCloudDim);

        for(size_t i = 0; i < appliedTransforms.size(); ++i) {
            totalTransform = totalTransform.combineNext(appliedTransforms[i]);
        }

        Eigen::MatrixXf totalTransformedl1 = totalTransform.apply(backUpL1);

        this->getBestIndicesMatchingReference(totalTransformedl1, thisIdx, thisDist);


        return {true, thisIdx, thisDist, totalTransform.toHomogeneous()};
    }
    return {false, thisIdx, thisDist, Eigen::MatrixXf::Identity(this->pointCloudDim+1, this->pointCloudDim+1)}; 
}


std::tuple<bool, std::vector<int>, std::vector<float>, Eigen::MatrixXf> NIBR::PointCloudMatcher::runMatcherTranslationOnly() {

    Eigen::MatrixXf backUpL1 = this->l1;
    disp(MSG_DETAIL, "Computing spectra");
    this->updateSpectra();
    disp(MSG_DETAIL, "Finished computing spectra.");

    Eigen::MatrixXf l1_sample;
    Eigen::MatrixXf l2_sample;
    RandomDoer rng;
    auto rngGen = rng.getGen();
    this->getSample(l1_sample, l2_sample, rngGen);

    Eigen::RowVectorXf t = Eigen::RowVectorXf::Zero(pointCloudDim);
    std::vector<Eigen::RowVectorXf> shift_history;
    shift_history.reserve(50);
    std::vector<float> error_history;
    for (int iter = 0; iter < 50; ++iter) {

        float total_error = 0.0f;

        Eigen::RowVectorXf shift_accum = Eigen::RowVectorXf::Zero(pointCloudDim);

        for (size_t i = 0; i < l1_sample.rows(); ++i) {

            Eigen::RowVectorXf x = l1_sample.row(i) + t;

            float dist2 = 0.0f;
            int bestIdx = queryL2Tree(x, dist2);

            total_error += dist2;

            shift_accum += (l2.row(bestIdx) - x);
        }

        shift_accum /= static_cast<float>(l1_sample.rows());

        t += shift_accum;

        // save state AFTER update
        shift_history.push_back(t);
        error_history.push_back(total_error);

        std::cout << "iter " << iter
                << " error " << total_error
                << " shift_norm " << shift_accum.norm()
                << std::endl;
    }
    int iter_to_use = 49;

    Eigen::RowVectorXf t_replay = shift_history[iter_to_use];

    Eigen::MatrixXf l1_transformed = (backUpL1.rowwise() + t_replay).eval();

    std::vector<int> matchedIdx(l1_transformed.rows(), -1);
    std::vector<float> matchedDist(l1_transformed.rows(), std::numeric_limits<float>::max());

    for(int i = 0; i < l1_transformed.rows(); ++i) {
        Eigen::VectorXf y = l1_transformed.row(i);

        std::vector<float> dists;
        auto idx = this->queryL2TreeKNN(y, dists, 20);

        auto this_l1_sig = this->l1_knn[i];
        auto l1_sig_sum = std::accumulate(this_l1_sig.begin(), this_l1_sig.end(), 0.0f);

        float bestSigScore = std::numeric_limits<float>::max();
        int bestSigScoreIdx = -1;
        int bestSigScoreTrueIdx = -1;

        std::vector<std::vector<float>> l2_sigs(20);
        for(size_t j = 0; j < idx.size(); ++i) {
            auto this_i = idx[j];
            auto this_l2_sig = this->l2_knn[this_i];
            auto l2_sig_sum = std::accumulate(this_l2_sig.begin(), this_l2_sig.end(), 0.0f);
            float sigScore = std::abs(l2_sig_sum - l1_sig_sum);
            if(sigScore < bestSigScore) {
                bestSigScore = sigScore;
                bestSigScoreIdx = j;
                bestSigScoreTrueIdx = idx[j];
            }
        }

        matchedIdx[i] = bestSigScoreTrueIdx;
        matchedDist[i] = dists[dists[bestSigScoreIdx]];

    }

    float total_error = std::accumulate(matchedDist.begin(), matchedDist.end(), 0.0f);

    std::cout << "Total error: " << total_error << std::endl;
    std::cout << "Total error avg: " << (total_error / l1.rows()) << std::endl;

    Eigen::MatrixXf T = Eigen::MatrixXf::Identity(this->pointCloudDim+1, this->pointCloudDim+1);
    T.block<16, 1>(0, 16) = t_replay.transpose();

    return {true, matchedIdx, matchedDist, T};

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