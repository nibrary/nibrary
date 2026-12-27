#pragma once

// PTT math that is shared by the CPU and the CUDA versions. CUDA code must be compiled with -expt-relaxed-constexpr to use math/core.h.

#include "base/nibr.h"
#include "math/core.h"
#include <cmath>

#ifdef __CUDACC__
#define NIBR_HOST_DEVICE __host__ __device__
#else
#define NIBR_HOST_DEVICE
#endif

namespace NIBR {

namespace PTT_MATH {

// Single precision is enough for the probe, and it is faster
NIBR_HOST_DEVICE inline void fnormalize(float* v) {
    const float s = 1.0f/std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
    v[0] *= s; v[1] *= s; v[2] *= s;
}

// Direction from beg to end. These can be the same point on the inner side of the probe, if its radius is the same as the radius of curvature.
// The direction of the curve is used then.
NIBR_HOST_DEVICE inline void linkDirection(float* dir, const float* beg, const float* end, const float* curveDir) {
    for (int i=0; i<3; i++) dir[i] = end[i] - beg[i];
    if (!(dir[0]*dir[0]+dir[1]*dir[1]+dir[2]*dir[2] > 0)) for (int i=0; i<3; i++) dir[i] = curveDir[i];
    fnormalize(dir);
}

// Double precision is very slow on the GPU
#ifdef __CUDA_ARCH__
typedef float Precise;
NIBR_HOST_DEVICE inline void preciseNormalize(float* v) {fnormalize(v);}
#else
typedef double Precise;
NIBR_HOST_DEVICE inline void preciseNormalize(float* v) {normalize(v);}
#endif

// Prepares the propagator (PP) that moves a frame by t along a curve with curvatures k1 and k2
NIBR_HOST_DEVICE inline void prepPropagator(float* PP, float& k1, float& k2, float t) {

    if ( (std::fabs(k1)<float(EPS4)) && (std::fabs(k2)<float(EPS4)) ) {

        PP[0] = t;
        PP[1] = 0;
        PP[2] = 0;
        PP[3] = 1;
        PP[4] = 0;
        PP[5] = 0;
        PP[6] = 0;
        PP[7] = 0;
        PP[8] = 1;

    } else {

        if (std::fabs(k1)<float(EPS4)) k1 = float(EPS4);
        if (std::fabs(k2)<float(EPS4)) k2 = float(EPS4);

        float k     = std::sqrt(k1*k1+k2*k2);
        float sinkt = std::sin(k*t);
        float coskt = std::cos(k*t);
        float kk    = 1/(k*k);

        PP[0] = sinkt/k;
        PP[1] = k1*(1-coskt)*kk;
        PP[2] = k2*(1-coskt)*kk;
        PP[3] = coskt;
        PP[4] = k1*sinkt/k;
        PP[5] = k2*sinkt/k;
        PP[6] = -PP[5];
        PP[7] = k1*k2*(coskt-1)*kk;
        PP[8] = (k1*k1+k2*k2*coskt)*kk;
    }

}

// Moves the probe by one step. Frame can be float** or float[3][3].
template<typename Frame>
NIBR_HOST_DEVICE inline void moveProbe(float* p, Frame& F, const float* PP) {

    float T[3], N1[3], N2[3];

    for (int i=0; i<3; i++) {
        p[i] += PP[0]*F[0][i] +  PP[1]*F[1][i]  +  PP[2]*F[2][i];
        T[i]  = PP[3]*F[0][i] +  PP[4]*F[1][i]  +  PP[5]*F[2][i];
        N2[i] = PP[6]*F[0][i] +  PP[7]*F[1][i]  +  PP[8]*F[2][i];
    }

    fnormalize(T);
    cross(N1,N2,T);

    for (int i=0; i<3; i++) {
        F[0][i] =  T[i];
        F[1][i] = N1[i];
        F[2][i] = N2[i];
    }

}

// Moves the streamline by one step. This is more precise than moveProbe, since errors add up along the streamline.
template<typename Frame>
NIBR_HOST_DEVICE inline void moveFrame(float* p, Frame& F, const float* PP) {

    float T[3];

    for (int i=0; i<3; i++) {
        p[i]   += PP[0]*F[0][i] +  PP[1]*F[1][i]  +  PP[2]*F[2][i];
        T[i]    = PP[3]*F[0][i] +  PP[4]*F[1][i]  +  PP[5]*F[2][i];
        F[2][i] = PP[6]*F[0][i] +  PP[7]*F[1][i]  +  PP[8]*F[2][i];
    }

    preciseNormalize(T);
    cross(F[1],F[2],T);
    preciseNormalize(F[1]);
    cross(F[2],T,F[1]);

    F[0][0] = T[0];
    F[0][1] = T[1];
    F[0][2] = T[2];

}

// Combines the data support of the FOD and the superpeak. Peak is normalized here.
NIBR_HOST_DEVICE inline float addSuperpeak(float fodSupport, float bias, float* peak, const float* dir, float minDataSupport) {

    // Only the direction of the peak is used, since its length depends on the thickness of the superficial white matter
    // Peaks within thin gyri can be very short, but their directions are still correct
    float peakSupport = 0.0f;
    if (std::sqrt(Precise(peak[0])*peak[0]+Precise(peak[1])*peak[1]+Precise(peak[2])*peak[2]) >= FLT_MIN) {
        preciseNormalize(peak);
        peakSupport = std::fabs(Precise(peak[0])*dir[0]+Precise(peak[1])*dir[1]+Precise(peak[2])*dir[2]);
    }

    Precise sharpened = peakSupport;
    for (int i=0; i<5; i++) sharpened *= sharpened; // Faster than std::pow(peakSupport,32)

    peakSupport = Precise(10) * minDataSupport * sharpened;

    return bias * peakSupport + (1.0f - bias) * fodSupport;

}

}

}
