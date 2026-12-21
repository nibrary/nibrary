#include "surface.h"

#include <algorithm>
#include <cmath>
#include <cstdint>

// Computes the chessboard distance of each voxel to the closest voxel that is inside the surface or on its boundary.
// All the voxels closer than that are outside. Because these make a cube, a segment with both ends in it can't reach the surface.
void NIBR::Surface::prepDistImage() {

    const int64_t dims[3] = {maskAndBoundary.imgDims[0], maskAndBoundary.imgDims[1], maskAndBoundary.imgDims[2]};

    distImage.assign(dims[0]*dims[1]*dims[2], UINT8_MAX);   // Larger distances are not needed

    auto ind = [&](int64_t i, int64_t j, int64_t k) {return i + dims[0]*(j + dims[1]*k);};

    for (int64_t k = 0; k < dims[2]; k++)
        for (int64_t j = 0; j < dims[1]; j++)
            for (int64_t i = 0; i < dims[0]; i++)
                if (maskAndBoundary(i,j,k) != OUTSIDE) distImage[ind(i,j,k)] = 0;

    // Two passes over the image, first using the neighbors that come before, and then those that come after
    auto update = [&](int64_t i, int64_t j, int64_t k, int dir) {
        uint8_t& d = distImage[ind(i,j,k)];
        if (d == 0) return;
        for (int dk = -1; dk <= 0; dk++)
            for (int dj = -1; dj <= ((dk < 0) ? 1 : 0); dj++)
                for (int di = -1; di <= (((dk < 0) || (dj < 0)) ? 1 : -1); di++) {
                    const int64_t ni = i + dir*di, nj = j + dir*dj, nk = k + dir*dk;
                    if ((ni < 0) || (nj < 0) || (nk < 0) || (ni >= dims[0]) || (nj >= dims[1]) || (nk >= dims[2])) continue;
                    const int nd = int(distImage[ind(ni,nj,nk)]) + 1;
                    if (nd < d) d = uint8_t(nd);
                }
    };

    for (int64_t k = 0; k < dims[2]; k++)
        for (int64_t j = 0; j < dims[1]; j++)
            for (int64_t i = 0; i < dims[0]; i++) update(i, j, k, 1);

    for (int64_t k = dims[2]-1; k >= 0; k--)
        for (int64_t j = dims[1]-1; j >= 0; j--)
            for (int64_t i = dims[0]-1; i >= 0; i--) update(i, j, k, -1);

}

// Voxels that are not in the image are always outside
double NIBR::Surface::getVoxelDist(const double* ijk) const {

    if (distImage.empty()) return 0;

    int64_t ind         = 0;
    int64_t stride      = 1;
    double  distToImage = 0;

    for (int m = 0; m < 3; m++) {
        if (!std::isfinite(ijk[m])) return 0;
        const double inImage = std::clamp(ijk[m], 0.0, double(maskAndBoundary.imgDims[m]-1));
        distToImage = std::max(distToImage, std::abs(ijk[m]-inImage));
        ind        += stride*int64_t(inImage);
        stride     *= maskAndBoundary.imgDims[m];
    }

    return std::max(distToImage, double(distImage[ind]));

}
