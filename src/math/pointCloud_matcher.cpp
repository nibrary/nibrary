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

using namespace NIBR;

typedef nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<float, PointCloud>, PointCloud, -1> KDTree;

struct NIBR::LatentTransformer::EigenMatrixNanoflannAdaptor {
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

void LatentTransformer::getAllDist_l1(std::vector<std::vector<float>> &dist) 
{
    for(size_t i = 0; i < this->l1.rows(); ++i) {
        for(size_t j = 0; j < this->l1.rows(); ++j) {
            float thisDist = (l1.row(i) - l1.row(j)).squaredNorm();
            dist[i][j] = thisDist;
        }
    }
}

void LatentTransformer::getAllDist_l2(std::vector<std::vector<float>> &dist) 
{
    for(size_t i = 0; i < this->l2.rows(); ++i) {
        for(size_t j = 0; j < this->l2.rows(); ++j) {
            float thisDist = (l2.row(i) - l2.row(j)).squaredNorm();
            dist[i][j] = thisDist;
        }
    }
}

std::vector<size_t>
LatentTransformer::getkNN_l1_idx(int k, int i) const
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


    return indices;
}

std::vector<size_t>
LatentTransformer::getkNN_l2_idx(int k, int i) const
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


    return indices;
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

void NIBR::LatentTransformer::getSample(int sampleAmount, size_t thisFinDim, Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, int k, std::string matchingType)
{

    l1_sample.resize(sampleAmount, thisFinDim);
    l2_sample.resize(sampleAmount, thisFinDim);

    std::vector<int> idx1 = randomIndices(l1.rows(), sampleAmount);

    if(matchingType == "distance" || matchingType == "matrix"){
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
            /*
            std::cout << "l1 size = " << knn_neighbors_l1.size() << " : ";
            for(float &item : knn_neighbors_l1) {
                std::cout << item << "\t";
            }
            std::cout << std::endl;
            */
            

            if(this->usePrecomputedKNN){
                for(size_t i = 0; i < static_cast<size_t>(l2.rows()); ++i) {
                    std::vector<float> knn_neighbors_l2 = this->l2_knn[i];
                    float sum = 0.0f;
                    for (int h = 0; h < knn_neighbors_l1.size(); ++h) {
                        float diff = knn_neighbors_l1[h] - knn_neighbors_l2[h];
                        sum += diff * diff;
                    }
                    if(sum < bestDist) {
                        bestDist = sum;
                        bestIdx = i;
                        /*
                        std::cout << "l2 size = " << knn_neighbors_l2.size() << " : ";
                        for(float &item : knn_neighbors_l2) {
                            std::cout << item << "\t";
                        }
                        std::cout << std::endl;
                        */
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
        
    } else if(matchingType == "matrix") {
        
    } else {
        disp(MSG_FATAL, "Unknown matching type");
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

    disp(MSG_DETAIL, "loaded transform from file");
    return matrix;
}

void NIBR::LatentTransformer::guessInitialTranslation(Eigen::VectorXf &b_total) {


    Eigen::VectorXf centroid_l1 = l1.colwise().mean().transpose();
    Eigen::VectorXf centroid_l2 = l2.colwise().mean().transpose();

    Eigen::VectorXf translation = centroid_l2 - centroid_l1;
    b_total = translation;
}

void NIBR::LatentTransformer::guessInitialTranslation(Eigen::MatrixXf &R_total) {


    Eigen::VectorXf centroid_l1 = l1.colwise().mean().transpose();
    Eigen::VectorXf centroid_l2 = l2.colwise().mean().transpose();

    Eigen::VectorXf translation = centroid_l2 - centroid_l1;
    R_total.block(0, this->finDim, this->finDim, 1) = translation;
}

void NIBR::LatentTransformer::updateEigenValues_l1(int k) {
    std::vector<std::vector<float>> l1_all_knn(l1.rows());
    for(size_t i = 0; i < l1.rows(); ++i) {
        Eigen::MatrixXf adjMatrix = Eigen::MatrixXf::Ones(k+1, k+1);
        auto nearestIdx = this->getkNN_l1_idx(k, i);

        float sigma = (l1.row(i) - l1.row(nearestIdx.back())).norm();

        Eigen::MatrixXf degreeMatrix = Eigen::MatrixXf::Zero(k+1, k+1);

        for(int ii = 0; ii < k+1; ++ii) {
            //float distCum = 0.0;
            for(size_t jj = 0; jj < k+1; ++jj){
                float thisDist = (l1.row(nearestIdx[ii]) - l1.row(nearestIdx[jj])).squaredNorm();
                float w = std::exp(-thisDist / (2*sigma*sigma));
                adjMatrix(ii, jj) = w;
                //distCum += thisDist;
            }
            //degreeWeights[ii] = distCum;
        }

        //std::cout << "weights[0]: " << degreeWeights[0] << std::endl;
        //std::cout << "weights.size: " << degreeWeights.size() << std::endl;

        //degreeMatrix.diagonal() = Eigen::Map<Eigen::VectorXf>(degreeWeights.data(), degreeWeights.size());

        Eigen::VectorXf deg = adjMatrix.rowwise().sum();
        degreeMatrix = deg.asDiagonal();

        //std::cout << "deg matrix:\n" << degreeMatrix << std::endl;

        Eigen::MatrixXf thisLap = degreeMatrix - adjMatrix;

        //std::cout << thisLap.rowwise().sum() << std::endl;

        //std::cout << "lap matrix:\n" << thisLap << std::endl;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(thisLap);

        Eigen::VectorXf eigenvalues = solver.eigenvalues();
        //Eigen::MatrixXf eigenvectors = solver.eigenvectors();

        //std::cout << "Eigenvalues:\n" << eigenvalues << std::endl;
        //std::cout << "Eigenvalues.size: "<< eigenvalues.size() << std::endl;
        
        std::vector<float> eigenStdVec(eigenvalues.data(), eigenvalues.data() + eigenvalues.size());
        //std::cout << i << " | " << eigenStdVec.size() << std::endl;
        for( float &item : eigenStdVec) {
            //std::cout << item << "\n";
        }

        std::vector<float> eigenValuesToCompare;
        eigenValuesToCompare.push_back(eigenStdVec[1]);
        eigenValuesToCompare.push_back(eigenStdVec[6]);
        eigenValuesToCompare.push_back(eigenStdVec[11]);
        eigenValuesToCompare.push_back(eigenStdVec[18]);

        l1_all_knn[i] = eigenValuesToCompare;
    }
    l1_knn = l1_all_knn;
}

void NIBR::LatentTransformer::updateEigenValues_l2(int k) {
    std::vector<std::vector<float>> l2_all_knn(l2.rows());

    for(size_t i = 0; i < l2.rows(); ++i) {
        Eigen::MatrixXf adjMatrix = Eigen::MatrixXf::Ones(k+1, k+1);
        
        auto nearestIdx = this->getkNN_l2_idx(k, i);

        float sigma = (l2.row(i) - l2.row(nearestIdx.back())).norm();

        Eigen::MatrixXf degreeMatrix = Eigen::MatrixXf::Zero(k+1, k+1);

        for(int ii = 0; ii < k+1; ++ii) {
            //float distCum = 0.0;
            for(size_t jj = 0; jj < k+1; ++jj){
                float thisDist = (l2.row(nearestIdx[ii]) - l2.row(nearestIdx[jj])).squaredNorm();
                float w = std::exp(-thisDist / (2*sigma*sigma));
                adjMatrix(ii, jj) = w;
            }
            //degreeWeights[ii] = distCum;
        }

        //std::cout << "weights[0]: " << degreeWeights[0] << std::endl;
        //std::cout << "weights.size: " << degreeWeights.size() << std::endl;

        Eigen::VectorXf deg = adjMatrix.rowwise().sum();
        degreeMatrix = deg.asDiagonal();

        //std::cout << "deg matrix:\n" << degreeMatrix << std::endl;

        Eigen::MatrixXf thisLap = degreeMatrix - adjMatrix;

        //std::cout << thisLap.rowwise().sum() << std::endl;

        //std::cout << "lap matrix:\n" << thisLap << std::endl;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solver(thisLap);

        Eigen::VectorXf eigenvalues = solver.eigenvalues();
        //Eigen::MatrixXf eigenvectors = solver.eigenvectors();

        //std::cout << "Eigenvalues:\n" << eigenvalues << std::endl;
        //std::cout << "Eigenvalues.size: "<< eigenvalues.size() << std::endl;
        
        std::vector<float> eigenStdVec(eigenvalues.data(), eigenvalues.data() + eigenvalues.size());
        //std::cout << i << " | " << eigenStdVec.size() << std::endl;
        for( float &item : eigenStdVec) {
            //std::cout << item << "\n";
        }

        std::vector<float> eigenValuesToCompare;
        eigenValuesToCompare.push_back(eigenStdVec[1]);
        eigenValuesToCompare.push_back(eigenStdVec[6]);
        eigenValuesToCompare.push_back(eigenStdVec[11]);
        eigenValuesToCompare.push_back(eigenStdVec[18]);

        l2_all_knn[i] = eigenValuesToCompare;
    }

    l2_knn = l2_all_knn;
}


std::tuple<std::vector<int>, std::vector<float>, bool> NIBR::LatentTransformer::matchStreamlines(MatchStreamlineOpts opts) {


    float thresh_ = opts.thresh;
    int icpIters = opts.icpIters;
    int maxIters = opts.maxIters;
    int sampleAmount = opts.sampleAmount;
    int stopIterStreak = opts.stopIterStreak;
    int kNN_k = opts.knnk;
    bool skipWorseICP = opts.skipWorseICP;
    bool guessInitialTranslation = opts.guessInitialTranslation;
    bool computeFinalInliers = opts.computeFinalInliers;
    bool useExactThresh = opts.useExactThresh;
    size_t stopAtInliers = opts.stopAtInliers;
    std::string matchingType = opts.matchingType;

    size_t bestICP = 0;

    float thresh = thresh_;
    if(!useExactThresh) {
        float avgNorm = 0.0f;
        for (int i = 0; i < this->l2.rows(); ++i)
            avgNorm += this->l2.row(i).squaredNorm();
        avgNorm /= this->l2.rows();

        disp(MSG_DETAIL, "Avgnorm: %f", avgNorm );

        thresh = thresh_ * avgNorm;
    }

    if(matchingType == "matrix") {
        disp(MSG_DETAIL, "Computing distances");
        
        this->updateEigenValues_l1(kNN_k);
        this->updateEigenValues_l2(kNN_k);
        


        usePrecomputedKNN = true;
        disp(MSG_DETAIL, "Finished computing eigenvalues.");
    } else if(matchingType == "distance") {
        std::vector<std::vector<float>> l1_all_knn;
        std::vector<std::vector<float>> l2_all_knn;

        for(size_t i = 0; i < streamlineAmount; ++i) {
            auto l1_knn_this = getkNN_l1(kNN_k, i);
            l1_all_knn.push_back(l1_knn_this);
        }
        this->l1_knn = l1_all_knn;
        std::vector<std::vector<float>>().swap(l1_all_knn);

        for(size_t i = 0; i < streamlineAmount; ++i) {
            auto l2_knn_this = getkNN_l2(kNN_k, i);
            l2_all_knn.push_back(l2_knn_this);
        }
        this->l2_knn = l2_all_knn;
        std::vector<std::vector<float>>().swap(l2_all_knn);
        this->usePrecomputedKNN = true;
    } else {
        disp(MSG_FATAL, "Unknown matching type.");
    }
    

    size_t thisFinDim = this->finDim;

    std::vector<int> thisIdx(this->streamlineAmount, -1);
    std::vector<float> thisDist(this->streamlineAmount, std::numeric_limits<float>::max());
    Eigen::MatrixXf backUpL1 = this->l1;

    //std::cout << "just before return" << std::endl;
    //return {thisIdx, thisDist, false}; 
    
    Eigen::MatrixXf T_current = Eigen::MatrixXf::Identity(finDim+1, finDim+1);
    Eigen::MatrixXf T_total_combined = Eigen::MatrixXf::Identity(finDim+1, finDim+1);

    //Eigen::MatrixXf R_total = Eigen::MatrixXf::Identity(finDim, finDim);
    //Eigen::VectorXf b_total = Eigen::VectorXf::Zero(finDim);

    //Eigen::MatrixXf R_total_combined = Eigen::MatrixXf::Identity(finDim, finDim);
    //Eigen::VectorXf b_total_combined = Eigen::VectorXf::Zero(finDim);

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
        //std::cout << "b total: " << b_total << std::endl;
        this->guessInitialTranslation(T_current);
        
    }

    int icp_iter = 0;

    do {

        size_t currentBestICP = 0;

        //std::cout << "r total: " << R_total << std::endl;
        //std::cout << "b total: " << b_total << std::endl;
        //std::cout << "r total before: " << R_total_combined << std::endl;

        disp(MSG_INFO, ("Starting ICP iteration " + std::to_string(icp_iter)).c_str());
        if(needToUpdateTree || (icp_iter == 0 && guessInitialTranslation)) {
            disp(MSG_DETAIL, ("Updating KD-Tree"));

            Eigen::MatrixXf R = T_current.block(0,0,finDim,finDim);
            Eigen::VectorXf t = T_current.col(finDim).head(finDim);
            Eigen::MatrixXf l1_transformed = (l1 * R.transpose()).rowwise() + t.transpose();
            //std::cout << "l1_before: " << l1.row(0) << std::endl;
            l1 = l1_transformed.eval();
            //std::cout << "l1_after: " << l1.row(0) << std::endl;
            update_l1_tree();
            if(matchingType == "distance") {
                std::vector<std::vector<float>> l1_all_knn;
                for(size_t i = 0; i < streamlineAmount; ++i) {
                    auto l1_knn = getkNN_l1(kNN_k, i);
                    l1_all_knn.push_back(l1_knn);
                }
                l1_knn = l1_all_knn;
            } else if (matchingType == "matrix") {
                updateEigenValues_l1(kNN_k);
            }
            

            

            T_total_combined = T_current * T_total_combined;
            //b_total_combined = R_total * b_total_combined + b_total;

            //std::cout << "r total after: " << R_total_combined << std::endl;

            T_current = Eigen::MatrixXf::Identity(finDim+1, finDim+1);
            //b_total = Eigen::VectorXf::Zero(finDim);
            foundAtleastOne = false;
            needToUpdateTree = false;

        }

        int currentStreak = 0;

        std::mutex streakMutex;

        std::vector<size_t> bestInliersMT(MT::MAXNUMBEROFTHREADS(), 0);
        //std::vector<Eigen::MatrixXf> best_RMT(MT::MAXNUMBEROFTHREADS());
        //std::vector<Eigen::VectorXf> best_bMT(MT::MAXNUMBEROFTHREADS());
        std::vector<Eigen::MatrixXf> best_TMT(MT::MAXNUMBEROFTHREADS());

        auto ransac_run = [&](const NIBR::MT::TASK& task)->void{ 
            
            auto start_sample = std::chrono::high_resolution_clock::now();
            Eigen::MatrixXf l1_sample;
            Eigen::MatrixXf l2_sample;
            this->getSample(sampleAmount, thisFinDim, l1_sample, l2_sample, kNN_k, matchingType);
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
                Eigen::VectorXf y = save_R * this->l1.row(i).transpose() + save_b;

                float nearestDist;

                size_t this_idx = this->nearestL2(y, nearestDist);
                if (nearestDist < (thresh)) {
                    inliers++;
                    bestDistSumMatchesOnly += nearestDist;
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

            if (inliers > bestInliersMT[task.threadId]) {
                disp(MSG_DETAIL, ("Found new best " + std::to_string(inliers)).c_str());
                bestInliersMT[task.threadId] = inliers;
                best_TMT[task.threadId] = guessTransform.eval();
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
        }; //end ransac



        NIBR::MT::MTRUN(static_cast<size_t>(maxIters), "ransac loop", ransac_run);
        if(foundAtleastOne && !skipWorseICP) {
            auto biggestIndex = std::distance(bestInliersMT.begin(), std::max_element(bestInliersMT.begin(), bestInliersMT.end()));
            T_current = best_TMT[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && skipWorseICP && bestICP <= currentBestICP) {
            disp(MSG_DETAIL, "currentBestICP >= bestICP");
            disp(MSG_DETAIL, "%d >= %d", currentBestICP, bestICP);
            auto biggestIndex = std::distance(bestInliersMT.begin(), std::max_element(bestInliersMT.begin(), bestInliersMT.end()));
            T_current = best_TMT[biggestIndex];
            needToUpdateTree = true;
        } else if (foundAtleastOne && skipWorseICP && bestICP > currentBestICP) {
            disp(MSG_DETAIL, "Found inliers but worseICP");
            disp(MSG_DETAIL, "currentBestICP >= bestICP not true");
            disp(MSG_DETAIL, "%d >= %d not true", currentBestICP, bestICP);
        }

        bestICP = bestICP <= currentBestICP ? currentBestICP : bestICP;
        ++icp_iter;
        if(bestICP >= stopAtInliers) {
            disp(MSG_INFO, ("Updating KD-Tree"));

            Eigen::MatrixXf R = T_current.block(0,0,finDim,finDim);
            Eigen::VectorXf t = T_current.col(finDim).head(finDim);
            Eigen::MatrixXf l1_transformed = (l1 * R.transpose()).rowwise() + t.transpose();
            //std::cout << "l1_before: " << l1.row(0) << std::endl;
            l1 = l1_transformed.eval();
            //std::cout << "l1_after: " << l1.row(0) << std::endl;
            update_l1_tree();
            if(matchingType == "distance") {
                std::vector<std::vector<float>> l1_all_knn;
                for(size_t i = 0; i < streamlineAmount; ++i) {
                    auto l1_knn = getkNN_l1(kNN_k, i);
                    l1_all_knn.push_back(l1_knn);
                }
                l1_knn = l1_all_knn;
                T_total_combined = T_current * T_total_combined;
            
            
            } else if(matchingType == "matrix") {
                updateEigenValues_l1(kNN_k);
            }

            break;
            
        }
        if(icp_iter >= icpIters){
            disp(MSG_INFO, ("Updating KD-Tree"));

            Eigen::MatrixXf R = T_current.block(0,0,finDim,finDim);
            Eigen::VectorXf t = T_current.col(finDim).head(finDim);
            Eigen::MatrixXf l1_transformed = (l1 * R.transpose()).rowwise() + t.transpose();
            //std::cout << "l1_before: " << l1.row(0) << std::endl;
            l1 = l1_transformed.eval();
            //std::cout << "l1_after: " << l1.row(0) << std::endl;
            update_l1_tree();
            if(matchingType == "distance") {
                std::vector<std::vector<float>> l1_all_knn;
                for(size_t i = 0; i < streamlineAmount; ++i) {
                    auto l1_knn = getkNN_l1(kNN_k, i);
                    l1_all_knn.push_back(l1_knn);
                }
                l1_knn = l1_all_knn;
            } else if (matchingType == "matrix") {
                updateEigenValues_l1(kNN_k);
            }
            
            T_total_combined = T_current * T_total_combined;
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
            NIBR::disp(MSG_DETAIL, "Writing transformation matrix to disk");
            auto transformVector = this->eigenMatrixToVector(T_current);
            std::ofstream ofs(opts.outputTransform, std::ios::binary);
            if (!ofs) {
                disp(MSG_ERROR, "Failed to open output file for writing the transformation matrix.");
                
            } else {
                for (const auto& vec : transformVector) {
                        ofs.write(reinterpret_cast<const char*>(vec.data()), vec.size() * sizeof(float));
                    }
                ofs.close();
                disp(MSG_DETAIL, "Writing transformation matrix finished succesfully.");
            }

            NIBR::disp(MSG_DETAIL, "Writing transformation matrix to disk");
            //T.topLeftCorner(this->finDim, this->finDim) = R_total;
            //T.topRightCorner(this->finDim, 1) = b_total;
            auto transformVector_total = this->eigenMatrixToVector(T_total_combined);
            std::ofstream ofs2(opts.outputTransform+"_total_combined.bin", std::ios::binary);
            if (!ofs2) {
                disp(MSG_ERROR, "Failed to open output file for writing the transformation matrix.");
                
            } else {
                for (const auto& vec : transformVector_total) {
                        ofs2.write(reinterpret_cast<const char*>(vec.data()), vec.size() * sizeof(float));
                    }
                ofs2.close();
                disp(MSG_DETAIL, "Writing transformation matrix finished succesfully.");
            }
        }
        

        size_t inliers = 0;

        

        auto start_count = std::chrono::high_resolution_clock::now();

        for(int i = 0; i < this->l1.rows(); ++i) {
            Eigen::VectorXf y = this->l1.row(i).transpose();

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

    return output;
}