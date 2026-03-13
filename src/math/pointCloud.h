#pragma once

#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>
#include "nanoflann/nanoflann.hpp"

namespace NIBR
{
    // Used for KD-tree for clustering and scoring 
    struct PointCloud {
        const std::vector<Eigen::VectorXf>* points;

        // Must return the number of data points
        inline size_t kdtree_get_point_count() const { return points->size(); }

        // Returns the distance between the vector "p1[0:size-1]" and the data point with index "idx_p2" stored in the class
        inline float kdtree_distance(const float* p1, const size_t idx_p2, size_t size) const {
            Eigen::Map<const Eigen::VectorXf> p1_vec(p1, size);
            const Eigen::VectorXf& p2_vec = (*points)[idx_p2];
            return (p1_vec - p2_vec).squaredNorm();
        }

        // Returns the dim'th component of the idx'th point in the class
        inline float kdtree_get_pt(const size_t idx, int dim) const { return (*points)[idx](dim); }

        // Optional bounding-box computation
        template <class BBOX>
        bool kdtree_get_bbox(BBOX&) const { return false; }
    };
    
    // Clusterer class for clustering points in a point cloud
    class Clusterer {
    public:

        Clusterer(int dim, float distanceThreshold, size_t maxCenterCount = std::numeric_limits<size_t>::max(), size_t minCenterSize = 1, bool shuffle = true);
        ~Clusterer();
        
        Clusterer(const Clusterer&) = delete;
        Clusterer& operator=(const Clusterer&) = delete;

        // Process a batch of points
        void process(const std::vector<Eigen::VectorXf>& points);

        // Update centers based on accumulated sums and counts.
        // - centers[i] = sums[i] / counts[i]
        // - Resets sums and counts for the next pass.
        // - Rebuilds KD-Tree.
        // - Squeezes overlapping clusters.
        void updateCenters();

        // Returns {index, squaredDistance} of the nearest cluster center.
        // Returns {-1, NaN} if no centers exist.
        std::pair<int, float> assign(const Eigen::VectorXf& point);

        // Getters
        std::vector<Eigen::VectorXf> getClusterCenters()     const;
        std::vector<size_t>          getNumberOfElementsInEachCluster()      const;
        size_t                       getClusterCenterCount() const;

        // Configuration
        void setCenters(const std::vector<Eigen::VectorXf>& centers); 

    private:
        struct Impl;
        Impl* pImpl;
    };

    // LatentTransformer class for transforming latent space data
    class LatentTransformer {
        
        public:

            struct EigenMatrixNanoflannAdaptor;
            struct MatchStreamlineOpts {
                int         maxIters = 120;
                int         sampleAmount = 30;
                float       thresh = 0.001;
                int         knnk = 10;
                int         stopIterStreak = std::numeric_limits<int>::max();
                int         icpIters = 10;
                std::string outputTransform = "";
                bool        skipWorseICP = false;
                bool        guessInitialTranslation = false;
                size_t      stopAtInliers = std::numeric_limits<size_t>::max();
                bool        computeFinalInliers = false;
                bool        useExactThresh = false;
                std::string matchingType = "distance";
            };

            LatentTransformer(std::string l1_fname, std::string l2_fname, size_t streamlineAmount, size_t fileDim, size_t finDim);
            ~LatentTransformer();

            Eigen::MatrixXf load_bin(const std::string& path, int rows, int realSize, int cols);
            Eigen::MatrixXf solve_affine();
            Eigen::MatrixXf solve_rigid();
            Eigen::MatrixXf solve_rigid(Eigen::MatrixXf l1, Eigen::MatrixXf l2, size_t finDim, Eigen::MatrixXf &save_R, Eigen::VectorXf &save_b);
            Eigen::MatrixXf solve_rigid(Eigen::MatrixXf l1, Eigen::MatrixXf l2, size_t finDim, Eigen::MatrixXf &save_R);
            void getSample(int sampleAmount, size_t thisFinDim, Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, int k, std::string matchingType);
            void shuffle_l2();
            std::vector<float> getkNNKdTree(int k, int i, const Eigen::MatrixXf &input);
            std::vector<float> getkNN(int k, int i, const Eigen::MatrixXf &input);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(MatchStreamlineOpts opts);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(std::vector<std::vector<float>> transformVector);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(std::vector<std::vector<float>> transformVector, std::vector<size_t> indicesToGet);
            std::vector<std::vector<float>> combineDims(std::string l1_fname, std::vector<std::vector<float>> transformed);
            const Eigen::MatrixXf &get_l1() const {return this->l1;}
            const Eigen::MatrixXf &get_l2() const {return this->l2;}
            std::vector<std::vector<float>> l1_knn;
            std::vector<std::vector<float>> l2_knn;
            std::vector<std::vector<size_t>> l1_knn_idx;
            std::vector<std::vector<size_t>> l2_knn_idx;
            bool usePrecomputedKNN = false;
            void buildKDtrees();
            void update_l1_tree();
            std::vector<float> getkNN_l1(int k, int i) const;
            std::vector<float> getkNN_l2(int k, int i) const;
            std::vector<size_t> getkNN_l1_idx(int k, int i) const;
            std::vector<size_t> getkNN_l2_idx(int k, int i) const;
            void getAllDist_l1(std::vector<std::vector<float>> &dist);
            void getAllDist_l2(std::vector<std::vector<float>> &dist);
            size_t nearestL2(const Eigen::VectorXf& query, float& dist2) const;
            size_t amountWithinThresh(const Eigen::VectorXf& query, float thresh) const;
            std::vector<std::vector<float>> eigenMatrixToVector(const Eigen::MatrixXf &mat);
            Eigen::MatrixXf vectorToEigenMatrix(const std::vector<std::vector<float>> &vec);
            std::vector<std::vector<float>> loadTransformFromFile(std::string fileName, size_t size);
            void guessInitialTranslation(Eigen::VectorXf &b_total);
            void guessInitialTranslation(Eigen::MatrixXf &R_total);
            void updateEigenValues_l1(int k);
            void updateEigenValues_l2(int k);

        private:
            using KDTree = nanoflann::KDTreeSingleIndexAdaptor
                    <nanoflann::L2_Simple_Adaptor
                    <float, EigenMatrixNanoflannAdaptor>,
                    EigenMatrixNanoflannAdaptor, -1
                    >;
            Eigen::MatrixXf l1;
            Eigen::MatrixXf l2;
            size_t fileDim;
            size_t finDim;
            size_t streamlineAmount;
            std::unique_ptr<EigenMatrixNanoflannAdaptor> adaptor_l1;
            std::unique_ptr<EigenMatrixNanoflannAdaptor> adaptor_l2;

            std::unique_ptr<KDTree> index_l1;
            std::unique_ptr<KDTree> index_l2;
            
    };

}
