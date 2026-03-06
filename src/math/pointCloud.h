#pragma once

#include <Eigen/Dense>
#include <limits>
#include <vector>
#include "nanoflann/nanoflann.hpp"

struct matchStreamlineOpts {
    int maxIters = 120;
    int sampleAmount = 30;
    float thresh = 0.001;
    int knnk = 10;
    int stopIterStreak = std::numeric_limits<int>::max();
    int icpIters = 10;
    std::string outputTransform = "";
    bool skipWorseICP = false;
    bool guessInitialTranslation = false;
    size_t stopAtInliers = std::numeric_limits<size_t>::max();
    bool computeFinalInliers = false;
};

struct EigenMatrixNanoflannAdaptor {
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



namespace NIBR
{
    // Used for KD-tree for clustering and scoring 
    struct PointCloud {
        const std::vector<Eigen::VectorXf>* points;

        // Must return the number of data points
        inline size_t kdtree_get_point_count() const { return points->size(); }

        // Returns the distance between the vector "p1[0:size-1]" and the data point with index "idx_p2" stored in the class
        inline float kdtree_distance(const float* p1, const size_t idx_p2, size_t size) const {
            float dist = 0;
            const float* p2 = (*points)[idx_p2].data();
            for (size_t i = 0; i < size; ++i) {
                float d = p1[i] - p2[i];
                dist += d * d;
            }
            return dist;
        }

        // Returns the dim'th component of the idx'th point in the class
        inline float kdtree_get_pt(const size_t idx, int dim) const { return (*points)[idx](dim); }

        // Optional bounding-box computation
        template <class BBOX>
        bool kdtree_get_bbox(BBOX&) const { return false; }
    };
    
    class Clusterer {
    public:
        enum class Mode {
            DISCOVERY,  // Pass 1: Online updates, create new clusters
            REFINEMENT, // Pass 2: Accumulate sums/counts (update at end)
            COVERAGE    // Pass 3: Fixed centers, create new only if needed
        };

        Clusterer(int dim, float distanceThreshold, bool shuffle = true);
        ~Clusterer();
        
        Clusterer(const Clusterer&) = delete;
        Clusterer& operator=(const Clusterer&) = delete;

        // Set the operation mode
        void setMode(Mode mode);

        // Process a batch of points according to the current mode
        void process(const std::vector<Eigen::VectorXf>& points);

        // Update centers based on accumulated sums and counts.
        // - centers[i] = sums[i] / counts[i]
        // - Resets sums and counts for the next pass.
        // - Rebuilds KD-Tree.
        void updateCenters();

        // Returns {index, squaredDistance} of the nearest cluster center.
        // Returns {-1, NaN} if no centers exist.
        std::pair<int, float> assign(const Eigen::VectorXf& point);

        // Getters
        std::vector<Eigen::VectorXf> getClusterCenters()     const;
        std::vector<double>          getClusterCounts()      const;
        int                          getClusterCenterCount() const;

        // Configuration
        void setCenters(const std::vector<Eigen::VectorXf>& centers); 

    private:
        struct Impl;
        Impl* pImpl;
    };

    class LatentTransformer {
        public:
            LatentTransformer(std::string l1_fname, std::string l2_fname, size_t streamlineAmount, size_t fileDim, size_t finDim);
            ~LatentTransformer();

            Eigen::MatrixXf load_bin(const std::string& path, int rows, int realSize, int cols);
            Eigen::MatrixXf solve_affine();
            Eigen::MatrixXf solve_rigid();
            Eigen::MatrixXf solve_rigid(Eigen::MatrixXf l1, Eigen::MatrixXf l2, size_t finDim, Eigen::MatrixXf &save_R, Eigen::VectorXf &save_b);
            void getSample(int sampleAmount, size_t thisFinDim, Eigen::MatrixXf &l1_sample, Eigen::MatrixXf &l2_sample, int k);
            void shuffle_l2();
            std::vector<float> getkNNKdTree(int k, int i, const Eigen::MatrixXf &input);
            std::vector<float> getkNN(int k, int i, const Eigen::MatrixXf &input);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(matchStreamlineOpts opts);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(std::vector<std::vector<float>> transformVector);
            std::tuple<std::vector<int>, std::vector<float>, bool> matchStreamlines(std::vector<std::vector<float>> transformVector, std::vector<size_t> indicesToGet);
            std::vector<std::vector<float>> combineDims(std::string l1_fname, std::vector<std::vector<float>> transformed);
            const Eigen::MatrixXf &get_l1() const {return this->l1;}
            const Eigen::MatrixXf &get_l2() const {return this->l2;}
            std::vector<std::vector<float>> l1_knn;
            std::vector<std::vector<float>> l2_knn;
            bool usePrecomputedKNN = false;
            void buildKDtrees();
            void update_l1_tree();
            std::vector<float> getkNN_l1(int k, int i) const;
            std::vector<float> getkNN_l2(int k, int i) const;
            size_t nearestL2(const Eigen::VectorXf& query, float& dist2) const;
            size_t amountWithinThresh(const Eigen::VectorXf& query, float thresh) const;
            std::vector<std::vector<float>> eigenMatrixToVector(const Eigen::MatrixXf &mat);
            Eigen::MatrixXf vectorToEigenMatrix(const std::vector<std::vector<float>> &vec);
            std::vector<std::vector<float>> loadTransformFromFile(std::string fileName, size_t size);
            void guessInitialTranslation(Eigen::VectorXf &b_total);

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
