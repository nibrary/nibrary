#include "pointCloud_transformations.h"
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

using namespace NIBR;

// Computes a robust global similarity transform (Rotation, Scale, Translation) for arbitrary dimensions.
ND_Transformation NIBR::alignPrincipalAxes(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target) {

    const int n_points = source.rows();
    const int dims     = source.cols();

    if (n_points < dims + 1) {
        disp(MSG_ERROR, "Not enough points to align principal axes");
        return ND_Transformation();
    }

    // 1. Calculate Translations (Centroids)
    const Eigen::RowVectorXf meanSource = source.colwise().mean();
    const Eigen::RowVectorXf meanTarget = target.colwise().mean();
    
    const Eigen::MatrixXf centeredSource = source.rowwise() - meanSource;
    const Eigen::MatrixXf centeredTarget = target.rowwise() - meanTarget;

    // 2. Compute Covariance Matrices
    Eigen::MatrixXf covSource = (centeredSource.transpose() * centeredSource) / float(n_points - 1);
    Eigen::MatrixXf covTarget = (centeredTarget.transpose() * centeredTarget) / float(n_points - 1);

    // 3. Calculate Scale
    // The trace is the sum of variances along all axes. 
    // We use std::max to prevent division by zero if cloud A is a single point.
    float traceSource = std::max(covSource.trace(), 1e-8f);
    float traceTarget = covTarget.trace();
    float scale  = std::sqrt(traceTarget / traceSource);

    // 4. Eigendecomposition 
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solverSource(covSource);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> solverTarget(covTarget);

    Eigen::MatrixXf U_source = solverSource.eigenvectors();
    Eigen::MatrixXf U_target = solverTarget.eigenvectors();

    // 5. Resolve Sign Ambiguity via the Third Moment (Skewness)
    const float SKEWNESS_THRESHOLD = -1e-6f; 

    auto enforceThirdMoment = [&](const Eigen::MatrixXf& centered, Eigen::MatrixXf& U) {
        for (int j = 0; j < dims; ++j) {
            Eigen::VectorXf proj = centered * U.col(j);
            
            float variance = proj.squaredNorm() / float(n_points - 1);
            float stddev = std::sqrt(variance);
            
            if (stddev > 1e-8f) {
                float skewness = (proj.array() / stddev).cube().mean();
                if (skewness < SKEWNESS_THRESHOLD) {
                    U.col(j) *= -1.0f;
                }
            }
        }
    };

    enforceThirdMoment(centeredSource, U_source);
    enforceThirdMoment(centeredTarget, U_target);

    // 6. Calculate the rotation
    Eigen::MatrixXf R = U_target * U_source.transpose();

    // 7. Prevent reflections
    if (R.determinant() < 0.0f) {
        U_source.col(0) *= -1.0f; 
        R = U_target * U_source.transpose();
    }

    // Return the packaged results
    return ND_Transformation::fromCentroids(R, scale, meanSource, meanTarget);
}

// Computes the optimal Affine Transformation using least squares.
ND_Transformation NIBR::alignAffine(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target) {

    const int N = source.rows();
    const int D = source.cols();

    if (N < D + 1) {
        disp(MSG_ERROR, "Not enough points for transformation estimation");
        return ND_Transformation();
    }

    if (N != target.rows()) {
        disp(MSG_ERROR, "Source and target point clouds must have the same number of points");
        return ND_Transformation();
    }

    // 1. Create Homogeneous Coordinates by appending a column of 1s
    Eigen::MatrixXf source_hom(N, D + 1);
    source_hom.leftCols(D) = source;
    source_hom.col(D).setOnes();

    Eigen::MatrixXf target_hom(N, D + 1);
    target_hom.leftCols(D) = target;
    target_hom.col(D).setOnes();

    // 2. Solve the linear system source_hom * T = target_hom for T
    // T is a (D+1) x (D+1) matrix in row-major layout
    Eigen::MatrixXf T = source_hom.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(target_hom);

    // 3. Package directly into the unified struct
    ND_Transformation result;
    result.type = TransformType::Affine;
    
    // Because the solver assumes row-vectors (X * T_linear), we must transpose 
    // the top-left block so it matches our struct's standard column-major representation.
    result.Linear = T.topLeftCorner(D, D).transpose();
    
    // The translation is perfectly sitting in the bottom row (1 x D)
    result.Translation = T.bottomLeftCorner(1, D);

    return result;
}
ND_Transformation NIBR::alignTranslationOnly(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target) {
    const int N = source.rows();
    const int D = source.cols();

    if (N < D + 1) {
        disp(MSG_ERROR, "Not enough points for transformation estimation");
        return ND_Transformation();
    }

    if (N != target.rows()) {
        disp(MSG_ERROR, "Source and target point clouds must have the same number of points");
        return ND_Transformation();
    }

    Eigen::VectorXf translation = (target - source).colwise().mean();

    Eigen::MatrixXf ident = Eigen::MatrixXf::Identity(D, D);

    ND_Transformation result;
    result.type = TransformType::Translation;
    result.Linear = ident.transpose();
    result.Translation = translation;

    return result;
}






// Computes the optimal Affine Transformation using least squares.
// Does not include translation in the final matrix
ND_Transformation NIBR::alignAffineWOTranslation(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target) {

    const int N = source.rows();
    const int D = source.cols();

    if (N < D + 1) {
        disp(MSG_ERROR, "Not enough points for transformation estimation");
        return ND_Transformation();
    }

    if (N != target.rows()) {
        disp(MSG_ERROR, "Source and target point clouds must have the same number of points");
        return ND_Transformation();
    }

    // 1. Create Homogeneous Coordinates by appending a column of 1s
    Eigen::MatrixXf source_hom(N, D + 1);
    source_hom.leftCols(D) = source;
    source_hom.col(D).setOnes();

    Eigen::MatrixXf target_hom(N, D + 1);
    target_hom.leftCols(D) = target;
    target_hom.col(D).setOnes();

    // 2. Solve the linear system source_hom * T = target_hom for T
    // T is a (D+1) x (D+1) matrix in row-major layout
    Eigen::MatrixXf T = source_hom.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(target_hom);

    // 3. Package directly into the unified struct
    ND_Transformation result;
    result.type = TransformType::Affine;
    
    // Because the solver assumes row-vectors (X * T_linear), we must transpose 
    // the top-left block so it matches our struct's standard column-major representation.
    result.Linear = T.topLeftCorner(D, D).transpose();

    return result;
}

// Wrapper: Affine with Initial Transform
ND_Transformation NIBR::alignAffine(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, const ND_Transformation& init) {
    Eigen::MatrixXf transformed_source = init.apply(source);
    ND_Transformation step_transform = alignAffine(transformed_source, target);
    return step_transform.combinePrev(init);
}


// Computes the optimal Rigid or Similarity transformation using matched correspondences.
ND_Transformation NIBR::alignSimilarity(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, bool computeScale) {
    
    const int N = source.rows();
    const int D = source.cols();

    if (N < D + 1) {
        disp(MSG_ERROR, "Not enough points for transformation estimation");
        return ND_Transformation();
    }

    if (N != target.rows()) {
        disp(MSG_ERROR, "Source and target point clouds must have the same number of points");
        return ND_Transformation();
    }

    // 1. Calculate Translations (Centroids)
    const Eigen::RowVectorXf meanSource = source.colwise().mean();
    const Eigen::RowVectorXf meanTarget = target.colwise().mean();
    
    // 2. Center the points
    const Eigen::MatrixXf centeredSource = source.rowwise() - meanSource;
    const Eigen::MatrixXf centeredTarget = target.rowwise() - meanTarget;

    // 3. Compute Cross-Covariance Matrix (H)
    Eigen::MatrixXf H = centeredSource.transpose() * centeredTarget;

    // 4. Singular Value Decomposition
    Eigen::JacobiSVD<Eigen::MatrixXf> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::MatrixXf U = svd.matrixU();
    Eigen::MatrixXf V = svd.matrixV();

    // 5. Compute Optimal Rotation
    Eigen::MatrixXf R = V * U.transpose();

    // 6. Prevent Reflections (Force det(R) = +1)
    if (R.determinant() < 0.0f) {
        V.col(D - 1) *= -1.0f; // Flip the sign of the column corresponding to the smallest singular value
        R = V * U.transpose();
    }

    // 7. Compute Optimal Uniform Scale (Umeyama's Method)
    float scale = 1.0f;
    if (computeScale) {
        // Total variance of the centered source cloud: trace(A^T * A)
        // .squaredNorm() is a highly optimized Eigen shortcut for the sum of all squared elements
        float varSource = centeredSource.squaredNorm(); 
        
        // Umeyama scale formula: trace(R * H) / varA
        float traceRH = (R * H).trace();
        
        // Protect against division by zero if all source points are identical
        scale = traceRH / std::max(varSource, 1e-8f); 
    }

    // 8. Output the transformation
    return ND_Transformation::fromCentroids(R, scale, meanSource, meanTarget);
}

// Wrapper: Similarity/Rigid with Initial Transform
ND_Transformation NIBR::alignSimilarity(const Eigen::MatrixXf& source, const Eigen::MatrixXf& target, const ND_Transformation& init, bool computeScale) {
    Eigen::MatrixXf transformed_source = init.apply(source);
    ND_Transformation step_transform = alignSimilarity(transformed_source, target, computeScale);
    return step_transform.combinePrev(init);
}