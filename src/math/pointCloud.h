#pragma once

#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include "math/randomThings.h"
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

    class PointCloudMatcher {
        
        public:

            struct EigenMatrixNanoflannAdaptor;
            struct MatchStreamlineOpts {
                int         maxIters = 120;
                int         sampleAmount = 30;
                float       thresh = 0.001;
                int         knnk = 10;
                int         stopIterStreak = std::numeric_limits<int>::max();
                int         icpIters = 10;
                bool        skipWorseICP = false;
                bool        guessInitialTranslation = false;
                size_t      stopAtInliers = std::numeric_limits<size_t>::max();
                bool        useExactThresh = false;
                std::string matchingType = "distance";
                std::vector<size_t> eigenValuesToUse = {0,1,2};
                std::string matrixType = "rigid";
            };

            PointCloudMatcher(Eigen::MatrixXf &source, Eigen::MatrixXf &target);
            PointCloudMatcher(Eigen::MatrixXf &source, Eigen::MatrixXf &target, MatchStreamlineOpts opts);
            ~PointCloudMatcher();

            std::tuple<bool, std::vector<int>, std::vector<float>, Eigen::MatrixXf> runMatcher();
            std::tuple<bool, std::vector<int>, std::vector<float>, Eigen::MatrixXf> runMatcherTranslationOnly();
            std::vector<int>  runMatcherSmall();
            std::vector<int>  runMatcherSmallCombined();
            std::vector<int>  runMatcherSmallTransform();
            void getBestIndicesMatchingReference(Eigen::MatrixXf &transformedInput, std::vector<int> &indices, std::vector<float> &distances);
            
            

        private:

            void getSample(Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, std::mt19937 &rng);
            void getSampleSmall(Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample);
            void updateEigenValues_l1();
            void updateEigenValues_l2();
            void updateDistanceSpectrum_l1();
            void updateDistanceSpectrum_l2();
            void updateSpectra(bool includeL2 = true);
            void update_l1_tree();
            std::vector<size_t> getkNN_idx_l1(int i) const;
            std::vector<size_t> getkNN_idx_l2(int i) const;
            std::vector<float> getkNN_dist_l1(int i) const;
            std::vector<float> getkNN_dist_l2(int i) const;
            size_t queryL2Tree(const Eigen::VectorXf& query, float& dist2) const;
            size_t queryL1Tree(const Eigen::VectorXf& query, float& dist2) const;
            std::vector<size_t> queryL2TreeKNN(const Eigen::VectorXf& query, std::vector<float> &dist2, int k) const;
            void buildKDtrees();
            //void guessInitialTranslation(Eigen::VectorXf &translationVector);

            using KDTree = nanoflann::KDTreeSingleIndexAdaptor
                    <nanoflann::L2_Simple_Adaptor
                    <float, EigenMatrixNanoflannAdaptor>,
                    EigenMatrixNanoflannAdaptor, -1
                    >;
            Eigen::MatrixXf l1;
            Eigen::MatrixXf l2;
            size_t pointCloudDim;
            size_t pointCloudSize;
            MatchStreamlineOpts givenOpts;
            std::unique_ptr<EigenMatrixNanoflannAdaptor> adaptor_l1;
            std::unique_ptr<EigenMatrixNanoflannAdaptor> adaptor_l2;

            std::unique_ptr<KDTree> index_l1;
            std::unique_ptr<KDTree> index_l2;

            std::vector<std::vector<float>> l1_knn;
            std::vector<std::vector<float>> l2_knn;

            std::vector<std::mt19937> rngVector;
            
    };

}
