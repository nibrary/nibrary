#pragma once

#include "base/nibr.h"
#include "math/core.h"
#include "math/gaussian.h"
#include "image/image.h"
#include "surface/surface.h"
#include "dMRI/tractography/io/tractogramReader.h"
#include "dMRI/tractography/utility/segmentOperators.h"

namespace NIBR 
{

    typedef enum {
        DIRDER_WEIGHTED,
        DIRDER_WEIGHTED_DIRECT,
        DIRDER_WEIGHTED_MAGNITUDE,
        DIRDER_BINARY,
        DIRDER_BINARY_DIRECT,
        DIRDER_BINARY_MAGNITUDE,
        DIRDER_ALL
    } DirDerMode;

    // Computes the directional derivatives of structural connectivity.
    //
    // prefix    : Outputs are written as <prefix>_<mode>_dir-<N>.nii.gz, where N starts from 1.
    // temp      : Outputs have the same grid as this image.
    // maskImg   : Derivatives are computed only in this mask, which must have the same grid as temp. If empty, then it is made using the voxels that have streamlines.
    // dirs      : All directions, which must be unit vectors.
    // dirList   : Indices of the directions to compute. Indices start from 0.
    // step      : Voxels are shifted by this much. If it is not a positive number, then 25% of the voxel size is used.
    // splitCount: Mask is processed in this many pieces to save memory. If 0, then the previous value is used when resume is true, and 100 otherwise.
    // splitList : Indices of the splits to compute. Indices start from 0. If empty, then all the splits are computed.
    // resume    : Skips the splits that are listed in the <prefix>_<mode>_dir-<N>_log files.
    //
    // Functions return false if the derivatives can't be computed or written.

    // These don't use a surface. Each streamline is counted once, as if it crossed the surface at a single point.
    bool structuralConnectivityForwardDiff_nosurf_weighted_direct(const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step);
    bool structuralConnectivityCentralDiff_nosurf_weighted_direct(const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step);

    // These index the tractogram on the surface first
    bool structuralConnectivityForwardDiff_mem (const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, Surface& surf, float sigma, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step, DirDerMode mode, int splitCount, std::vector<int>& splitList, bool resume);
    bool structuralConnectivityCentralDiff_mem (const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, Surface& surf, float sigma, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step, DirDerMode mode, int splitCount, std::vector<int>& splitList, bool resume);

    // These use the surface index files that are made by index2surface
    bool structuralConnectivityForwardDiff_mem (const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::string path2surfIndex, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step, DirDerMode mode, int splitCount, std::vector<int>& splitList, bool resume);
    bool structuralConnectivityCentralDiff_mem (const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::string path2surfIndex, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step, DirDerMode mode, int splitCount, std::vector<int>& splitList, bool resume);

    // --- Helpers ---

    // Makes an image without data, which has the same grid as temp but shifted along dir by step mm
    Image<int> shiftImage(const Image<float>& temp, const Point3D& dir, float step);

    // Sets the default step size, checks the directions and the mask, and makes the mask if it is empty
    bool prepDerivative(Image<float>& temp, Image<int8_t>& maskImg, TractogramReader& tractogram, const std::vector<Point3D>& dirs, const std::vector<int>& dirList, float& step);

    // Checks if two images have the same dimensions and the same transform
    template<typename T1, typename T2>
    bool hasSameGrid(const Image<T1>& a, const Image<T2>& b)
    {
        for (int i = 0; i < 3; i++) {
            if (a.imgDims[i] != b.imgDims[i]) return false;
            for (int j = 0; j < 4; j++) {
                if (std::fabs(a.ijk2xyz[i][j] - b.ijk2xyz[i][j]) > 1e-3f) return false;
            }
        }
        return true;
    }

    // The following is used together with traceStreamline
    template<typename T>
    inline void save3DGaussianLineIntegral(std::unordered_map<int64_t,float>* vIdx, Image<T>* img, int* A, NIBR::Segment& seg, void* fData) 
    {

        float voxCenter[3], p[3], step[3];
        float stepSize = img->pixDims[0] * 0.05;

        Gaussian3D_evaluator_4squaredDist* G = (Gaussian3D_evaluator_4squaredDist*)(fData);

        auto ind = img->sub2ind(A[0], A[1], A[2]);
        img->to_xyz(A, &voxCenter[0]);

        int fullSteps = static_cast<int>(seg.length / stepSize);
        float rem     = seg.length - fullSteps * stepSize;

        for (int i = 0; i < 3; i++){
            step[i] = stepSize * seg.dir[i];
            p[i]    = seg.p[i];
        }

        float lineIntegral = 0.0;

        // Handle full steps
        for (int i = 0; i < fullSteps; ++i) {
            lineIntegral += G->eval(squared_dist(voxCenter, p)) * stepSize;
            p[0] += step[0];
            p[1] += step[1];
            p[2] += step[2];
        }

        // Handle the remaining length
        lineIntegral += G->eval(squared_dist(voxCenter, p)) * rem;

        (*vIdx)[ind] += lineIntegral;

    }

}
