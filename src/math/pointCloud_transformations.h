
#pragma once

#include "base/config.h"
#include <Eigen/Dense>

namespace NIBR
{

    // Point cloud transformations
    enum class TransformType {
        Translation,
        Rigid,      // Rotation + Translation only
        Similarity, // Rotation + Uniform Scale + Translation
        Affine      // Rotation + Non-uniform Scale + Shear + Translation
    };

    struct ND_Transformation {
        
        TransformType type;
        
        // The unified components
        Eigen::MatrixXf Linear;         // D x D matrix (Handles Rotation, Scale, and Shear)
        Eigen::RowVectorXf Translation; // 1 x D vector (Handles final Translation)

        ND_Transformation() {
            type = TransformType::Rigid;
            Linear = Eigen::MatrixXf::Identity(3, 3);
            Translation = Eigen::RowVectorXf::Zero(3);
        }

        ND_Transformation(size_t D) {
            type = TransformType::Rigid;
            Linear = Eigen::MatrixXf::Identity(D, D);
            Translation = Eigen::RowVectorXf::Zero(D);
        }

        // ====================================================================
        // 1. CORE OPERATIONS
        // ====================================================================

        // Apply the transformation universally to an N x D point cloud
        Eigen::MatrixXf apply(const Eigen::MatrixXf& X) const {
            return (X * Linear.transpose()).rowwise() + Translation;
        }

        // Combine (Multiply) this transformation with another one.
        // Useful for accumulating transforms inside an ICP loop!
        ND_Transformation combinePrev(const ND_Transformation& previous) const {
            Eigen::MatrixXf H_this = this->toHomogeneous();
            Eigen::MatrixXf H_prev = previous.toHomogeneous();
            return fromHomogeneous(H_this * H_prev);
        }

        ND_Transformation combineNext(const ND_Transformation& next) const {
            Eigen::MatrixXf H_this = this->toHomogeneous();
            Eigen::MatrixXf H_next = next.toHomogeneous();
            return fromHomogeneous(H_next * H_this);
        }

        // ====================================================================
        // 2. CONVERSIONS
        // ====================================================================

        // Convert to a (D+1) x (D+1) Homogeneous Matrix
        Eigen::MatrixXf toHomogeneous() const {
            int D = Linear.rows();
            Eigen::MatrixXf H = Eigen::MatrixXf::Identity(D + 1, D + 1);
            H.topLeftCorner(D, D) = Linear;
            H.topRightCorner(D, 1) = Translation.transpose();
            return H;
        }

        // ====================================================================
        // 3. FACTORY CONSTRUCTORS
        // ====================================================================

        // Factory A: Build from PCA/Kabsch components (Rigid or Similarity)
        static ND_Transformation fromCentroids(
            const Eigen::MatrixXf& R, 
            float scale, 
            const Eigen::RowVectorXf& meanA, 
            const Eigen::RowVectorXf& meanB) 
        {
            ND_Transformation t;
            // Determine type based on scale factor
            t.type = (std::abs(scale - 1.0f) < 1e-5f) ? TransformType::Rigid : TransformType::Similarity;
            
            // Collapse Scale and Rotation into the Linear matrix
            t.Linear = scale * R;
            
            // Collapse the centroids into a single final translation vector
            // t = target_mean - (scaled_and_rotated_source_mean)
            t.Translation = meanB - (meanA * t.Linear.transpose());
            
            return t;
        }

        // Factory B: Build from an Affine Homogeneous Matrix solver
        static ND_Transformation fromHomogeneous(const Eigen::MatrixXf& H) {
            ND_Transformation t;
            t.type = TransformType::Affine;
            
            int D = H.rows() - 1;
            t.Linear = H.topLeftCorner(D, D);
            t.Translation = H.topRightCorner(D, 1).transpose();
            
            return t;
        }
    };


    
    // Computes a robust global similarity transform (Rotation, Scale, Translation) to align 
    // two n-dimensional point clouds using PCA.
    // This function performs shape-matching by aligning the principal axes (eigenvectors of the 
    // covariance matrices) of the source and target clouds. 
    // This method does NOT require point-to-point correspondences. It assumes both point 
    // clouds represent similar geometric distributions. It is designed as a global 
    // initialization step prior to local optimization (e.g., ICP).
    //
    // Input source: Source point cloud, represented as an N x D matrix (N points, D dimensions).
    // Input target: Target point cloud, represented as an N x D matrix.
    // Output: ND_Transformation struct containing R, scale, meanSource, and meanTarget.
    //
    // Example:
    //    ND_Transformation transform = alignPrincipalAxes(source, target);
    //    Eigen::MatrixXf source_transformed = transform.apply(source);

    ND_Transformation alignPrincipalAxes(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target);

    ND_Transformation alignTranslationOnly(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target);



    // Computes the optimal Affine Transformation (Rotation, Translation, Scale, Shear) 
    // between two matched point clouds using Homogeneous Coordinates.
    // This method requires point-to-point correspondences.
    //
    // Input source: The matched source points (N x D matrix).
    // Input target: The matched target points (N x D matrix).
    // Output: ND_Transformation The unified transformation struct.
    //
    // Example:
    //    ND_Transformation transform = alignAffine(source, target);
    //    Eigen::MatrixXf source_transformed = transform.apply(source);

    ND_Transformation alignAffine(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target);

    ND_Transformation alignAffineWOTranslation(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target);
    
    // Applies an initial transformation to the source before estimating the Affine transform, returning the combined total transformation.
    ND_Transformation alignAffine(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, const ND_Transformation& init);



    // Computes the optimal Rigid or Similarity Transformation between two matched point 
    // clouds using the Kabsch-Umeyama algorithm.
    // This method requires point-to-point correspondences and minimizes the Mean Squared Error.
    //
    // Input source: The matched source points (N x D matrix).
    // Input target: The matched target points (N x D matrix).
    // Input computeScale: If true, computes a Similarity transform (allows uniform scaling). 
    //                     If false, forces a strict Rigid transform (scale = 1.0).
    // Output: ND_Transformation The unified transformation struct.
    //
    // Example:
    //    ND_Transformation transform = alignSimilarity(A, B, false); // Rigid only
    
    ND_Transformation alignSimilarity(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, bool computeScale = false);

    // Applies an initial transformation to the source before estimating the Similarity transform, returning the combined total transformation.
    ND_Transformation alignSimilarity(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, const ND_Transformation& init, bool computeScale = false);

}