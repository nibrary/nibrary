#pragma once

// Small views of images that can be passed to CUDA kernels. They only point to the data on the GPU, and don't own it.
// Values are the same as those of the CPU functions within rounding errors.

#include <cmath>
#include <cstdint>
#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include "image/image.h"

namespace NIBR {

struct GridView {

    float xyz2ijk[3][4];
    int   dims[3];

    template<typename T>
    void set(const Image<T>& img) {
        for (int i=0; i<3; i++) {
            dims[i] = img.imgDims[i];
            for (int j=0; j<4; j++) xyz2ijk[i][j] = img.xyz2ijk[i][j];
        }
    }

    __device__ void to_ijk(const float* p, float* ijk) const {
        for (int i=0; i<3; i++) ijk[i] = xyz2ijk[i][0]*p[0] + xyz2ijk[i][1]*p[1] + xyz2ijk[i][2]*p[2] + xyz2ijk[i][3];
    }

    // Nearest value in a 3D image. Returns NAN outside.
    __device__ float nearest(const float* p, const float* data) const {
        float ijk[3];
        to_ijk(p,ijk);
        for (int d=0; d<3; d++) {
            ijk[d] = roundf(ijk[d]);
            if (!((ijk[d] >= 0) && (ijk[d] < dims[d]))) return NAN;
        }
        return data[int64_t(ijk[0]) + (int64_t(ijk[1]) + int64_t(ijk[2])*dims[1])*dims[0]];
    }

    __device__ bool isInside(int i, int j, int k) const {return (i>=0) && (j>=0) && (k>=0) && (i<dims[0]) && (j<dims[1]) && (k<dims[2]);}

};

// 4D image, where values of a voxel are next to each other in the memory
struct ImageView4D {

    GridView     grid;
    const float* data;
    int          valCnt;
    float        outsideVal;

    // Voxels for linear interpolation. Voxels outside the image are -1.
    struct Corners {
        int64_t voxel[8];
        float   weight[8];
    };

    // Returns false if p is outside the image
    __device__ bool getCorners(const float* p, Corners& c) const {
        float ijk[3];
        grid.to_ijk(p,ijk);
        const float low[3] = {floorf(ijk[0]), floorf(ijk[1]), floorf(ijk[2])};
        for (int d=0; d<3; d++)
            if (!((low[d] >= -1.0f) && (low[d] < grid.dims[d]))) return false; // also when there is a NAN

        const int   i = low[0], j = low[1], k = low[2];
        const float x = ijk[0]-low[0], y = ijk[1]-low[1], z = ijk[2]-low[2];
        for (int n=0; n<8; n++) {
            const int ci = i + (n & 1), cj = j + ((n >> 1) & 1), ck = k + (n >> 2);
            c.weight[n]  = ((n & 1) ? x : 1-x) * ((n & 2) ? y : 1-y) * ((n & 4) ? z : 1-z);
            c.voxel[n]   = grid.isInside(ci,cj,ck) ? ci + (cj + int64_t(ck)*grid.dims[1])*grid.dims[0] : -1;
        }
        return true;
    }

    // Value t for the corners
    __device__ float operator()(const Corners& c, int t) const {
        float out = 0;
        for (int n=0; n<8; n++)
            if (c.weight[n] > 0) out += c.weight[n] * ((c.voxel[n] >= 0) ? data[t + c.voxel[n]*valCnt] : outsideVal);
        return out;
    }

    // Linear interpolation of value t
    __device__ float operator()(const float* p, int t) const {

        float ijk[3];
        grid.to_ijk(p,ijk);

        const float low[3] = {floorf(ijk[0]), floorf(ijk[1]), floorf(ijk[2])};
        for (int d=0; d<3; d++)
            if (!((low[d] >= -1.0f) && (low[d] < grid.dims[d]))) return outsideVal; // also when there is a NAN

        const int   i = low[0], j = low[1], k = low[2];
        const float x = ijk[0]-low[0], y = ijk[1]-low[1], z = ijk[2]-low[2];

        float out = 0;
        for (int n=0; n<8; n++) {
            const int   ci = i + (n & 1), cj = j + ((n >> 1) & 1), ck = k + (n >> 2);
            const float w  = ((n & 1) ? x : 1-x) * ((n & 2) ? y : 1-y) * ((n & 4) ? z : 1-z);
            if (w > 0) out += w * (grid.isInside(ci,cj,ck) ? data[t + (ci + (cj + int64_t(ck)*grid.dims[1])*grid.dims[0])*valCnt] : outsideVal);
        }
        return out;
    }

};

// Same as ImageView4D, but the 8 voxels around a point are stored together for each value, so interpolation needs a single read.
// This is much faster when values are read in a random order. Only the cells that have a value other than 0 are stored, with half precision.
struct CellView4D {

    GridView     grid;
    const int*   cellInd;   // -1 if the cell is not stored. Cells start from voxel -1.
    const uint4* data;      // NULL if cells are not used
    int          valCnt;

    // Linear interpolation of value t. Values are 0 outside the image.
    __device__ float operator()(const float* p, int t) const {

        float ijk[3];
        int   c[3];
        grid.to_ijk(p,ijk);
        for (int d=0; d<3; d++) {
            const float low = floorf(ijk[d]);
            if (!((low >= -1.0f) && (low < grid.dims[d]))) return 0; // also when there is a NAN
            c[d]    = int(low) + 1;
            ijk[d] -= low;
        }

        const int ind = cellInd[c[0] + (c[1] + c[2]*int64_t(grid.dims[1]+1))*(grid.dims[0]+1)];
        if (ind < 0) return 0;

        const uint4  v = data[int64_t(ind)*valCnt + t];
        const float2 a = toFloat(v.x), b = toFloat(v.y), d = toFloat(v.z), e = toFloat(v.w);
        const float  low  = mix(mix(a.x,a.y,ijk[0]), mix(b.x,b.y,ijk[0]), ijk[1]);
        const float  high = mix(mix(d.x,d.y,ijk[0]), mix(e.x,e.y,ijk[0]), ijk[1]);
        return mix(low,high,ijk[2]);
    }

private:

    __device__ static float2 toFloat(unsigned v) {return __half22float2(*reinterpret_cast<__half2*>(&v));}
    __device__ static float  mix(float a, float b, float w) {return a + w*(b-a);}

};

// Superpeaks (x,y,z) and the superbias (w). Only the blocks where the superbias is not NAN are stored.
// Blocks overlap by one voxel, so interpolation needs a single block.
struct SuperpeakView {

    static constexpr int BLOCK = 8, SIZE = BLOCK+1, VOXELS = SIZE*SIZE*SIZE;

    GridView      grid;
    int           blockDims[3];
    const int*    blockInd;     // -1 if the block is not stored
    const float4* data;         // Superbias is NAN outside the image

    // Same as Image::interpIgnoringNaN for the superbias, and linear interpolation for the peak. Returns NAN if superpeaks are not used at p.
    __device__ float operator()(const float* p, float* peak) const {

        float ijk[3];
        grid.to_ijk(p,ijk);

        // Points between the edge and the center of the first voxels are in a block too
        int c[3], b[3];
        for (int d=0; d<3; d++) {
            if (!((ijk[d] > -0.5f) && (ijk[d] < grid.dims[d]-0.5f))) return NAN;
            c[d] = int(floorf(ijk[d])) + 1;     // Blocks start from voxel -1
            b[d] = c[d]/BLOCK;
            c[d] = c[d]%BLOCK;
        }

        const int ind = blockInd[b[0] + (b[1] + b[2]*blockDims[1])*blockDims[0]];
        if (ind < 0) return NAN;

        const float x = ijk[0]-floorf(ijk[0]), y = ijk[1]-floorf(ijk[1]), z = ijk[2]-floorf(ijk[2]);

        const float4* vox     = data + int64_t(ind)*VOXELS + c[0] + (c[1] + c[2]*SIZE)*SIZE;
        const int     nearest = (x >= 0.5f) + ((y >= 0.5f) + (z >= 0.5f)*SIZE)*SIZE;
        if (!isfinite(vox[nearest].w)) return NAN;

        float sum = 0, weightSum = 0;
        peak[0] = peak[1] = peak[2] = 0;

        for (int n=0; n<8; n++) {
            const float  w = ((n & 1) ? x : 1-x) * ((n & 2) ? y : 1-y) * ((n & 4) ? z : 1-z);
            if (w <= 0) continue;
            const float4 v = vox[(n & 1) + (((n >> 1) & 1) + (n >> 2)*SIZE)*SIZE];
            peak[0] += w*v.x;
            peak[1] += w*v.y;
            peak[2] += w*v.z;
            if (isfinite(v.w)) {sum += w*v.w; weightSum += w;}
        }

        return (weightSum > 0) ? fminf(fmaxf(sum/weightSum,0.0f),1.0f) : NAN;
    }

};

}
