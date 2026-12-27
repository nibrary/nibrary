#include "pttCuda.cuh"
#include "ptt_math.h"
#include "algorithm_ptt_params.h"
#include "image/imageViewCuda.cuh"
#include "base/multithreader.h"

#include <curand_kernel.h>
#include <random>

using namespace NIBR;

namespace {

constexpr int LANES      = 16;                      // Threads that work together on a streamline
constexpr int WARP       = 32;                      // Threads in a block, i.e., each block has two streamlines
constexpr int MAXVERTCNT = 362, MAXFACECNT = 661;   // samplingQuality 7
constexpr int MAXSTEPS   = 10000;                   // In a run. Points can be far from each other when writeStepSize is an image.
constexpr int MAXSHORDER = 33;
constexpr int MAXPROBES  = 2000;                    // Highest number of points on the fixed probes, see ProbePoint

typedef curandStatePhilox4_32_10_t Random;

struct Curve {
    float p[3];
    float F[3][3];
    float k1, k2;           // Curvatures of the next step
    float firstVal;         // Data support at p
    float posteriorMax;     // Used with useLegacySampling
    int   stepCnt;          // On this side
    int   totalStepCnt;
};

// Parameters in the images can be different at each position
enum ParamNo {OUTPUTSTEP, STEPSIZE, MINRADIUS, MINDATASUPPORT, EXPONENT, MAXESTINTERVAL, INITMAXESTTRIALS, PROPMAXESTTRIALS, MAXTRIES,
              PROBELENGTH, PROBEQUALITY, PROBECOUNT, PROBERADIUS, PARAMCNT};

struct ParamSource {
    int          no;
    GridView     grid;
    const float* data;                  // NULL if the parameter changes with the superbias
    float        atCortex, atDeepWM;
    float        minVal;
    bool         zeroIsValid, isInteger;
};

// Parameters at a position
struct Params {
    float stepSize, maxCurvature, minDataSupport, dataSupportExponent, modMinDataSupport;
    float probeStepSize, probeNormalizer, probeCount, probeRadius, probeAngle;
    int   probeSteps, stepsPerPoint, maxEstInterval, initMaxEstTrials, propMaxEstTrials, maxTries;
};

// FOD coefficients, used without discretization. See SH::toSF.
struct SHView {
    bool         isUsed;
    int          order, coeffCnt, phiCnt, thetaCnt;
    bool         hasOddCoeffs;
    float        reorient[3][3];
    const float* theta;
};

// Probes of the vertices are always the same in the frame of the streamline, unless parameters change with the position.
// This has a point on such a probe, and its direction.
struct ProbePoint {
    float p[3], dir[3];
};

struct View {

    ImageView4D   fod;                  // Not used if there are cells
    CellView4D    cells;
    const int*    dirTable;
    int           dirDim;
    bool          isAsym;
    bool          hasOddOrder;
    SHView        sh;

    bool          useSuperpeaks, hasSeparatePeaks;
    SuperpeakView superpeaks;           // Has only the superbias if hasSeparatePeaks
    ImageView4D   separatePeaks;        // When voxels are not the same as those of the superbias
    const uint8_t* isNearPeaks;         // 1 if superpeaks can be in the reach of the probes from a voxel of the superbias

    int           vertCnt, faceCnt;
    float         vert[MAXVERTCNT][2];  // k1 and k2 for a curvature of 1
    short         face[MAXFACECNT][3];
    float         curvatureBeg, curvatureStep, curvatureEnd;    // Curvatures that are used for the vertices

    float         weakLinkThresh;
    bool          checkWeakLinks, useBestAtInit, useLegacySampling, seedsHaveDirections;

    float         globals[PARAMCNT];
    ParamSource   sources[PARAMCNT];
    int           sourceCnt;
    bool          useSuperParams, refreshProbeDisc;
    Params        params;               // When they don't change with the position
    const ProbePoint* probes;           // For each vertex
    int           sharedCnt;            // Shared memory for each streamline, as the number of floats

};

__constant__ View V;

// Many options are rarely used, and checking them makes tracking slower. They are used only when ALL is true.
// Functions are the same otherwise.

// ==========================================
// Parameters

__host__ __device__ void setParams(Params& P, const float* val, bool hasOddOrder) {
    P.stepSize            = val[STEPSIZE];
    P.maxCurvature        = fmaxf(1.0f/val[MINRADIUS], 1e-4f);
    P.minDataSupport      = val[MINDATASUPPORT];
    P.dataSupportExponent = val[EXPONENT];
    P.modMinDataSupport   = powf(val[MINDATASUPPORT],val[EXPONENT]);
    P.probeStepSize       = val[PROBELENGTH]/(val[PROBEQUALITY]-1);
    P.probeNormalizer     = 1/((hasOddOrder ? val[PROBEQUALITY]-1 : val[PROBEQUALITY])*val[PROBECOUNT]);
    P.probeCount          = val[PROBECOUNT];
    P.probeRadius         = val[PROBERADIUS];
    P.probeAngle          = 2*float(M_PI)/val[PROBECOUNT];
    P.probeSteps          = int(ceilf(val[PROBEQUALITY]-1));
    P.stepsPerPoint       = max(int(val[OUTPUTSTEP]/val[STEPSIZE]),1);
    P.maxEstInterval      = int(val[MAXESTINTERVAL]);
    P.initMaxEstTrials    = int(val[INITMAXESTTRIALS]);
    P.propMaxEstTrials    = int(val[PROPMAXESTTRIALS]);
    P.maxTries            = int(val[MAXTRIES]);
}

// Same as TrackWith_PTT::fetchParams
__device__ void fetchParams(Params& P, const float* p) {

    if (V.sourceCnt == 0) return;

    float val[PARAMCNT], peak[3];
    for (int n=0; n<PARAMCNT; n++) val[n] = V.globals[n];

    const float bias = V.useSuperParams ? V.superpeaks(p,peak) : NAN;

    for (int n=0; n<V.sourceCnt; n++) {
        const ParamSource& s = V.sources[n];
        float x = NAN;
        if (s.data == NULL) {
            if (!isnan(bias)) x = s.atDeepWM + (s.atCortex-s.atDeepWM)*bias;
            if (s.isInteger)  x = roundf(x);
        } else {
            x = s.grid.nearest(p,s.data);
        }
        if ((x >= s.minVal) && (s.zeroIsValid || (x > 0))) val[s.no] = x;   // Otherwise, or when there is a NAN, global value is used
    }

    if (V.refreshProbeDisc) {
        if (val[PROBECOUNT] == 1.0f)       val[PROBERADIUS] = 0;
        else if (val[PROBERADIUS] == 0.0f) val[PROBECOUNT]  = 1;
        else                               val[PROBERADIUS] = fminf(val[PROBERADIUS],val[MINRADIUS]);
    }

    setParams(P,val,V.hasOddOrder);
}

// Curvature that is used for the vertices. See TrackWith_PTT::setCDF.
__device__ float getVertexCurvature(const Params& P) {
    if (V.curvatureStep == 0) return V.curvatureBeg;
    return fminf(V.curvatureBeg + ceilf((P.maxCurvature-V.curvatureBeg)/V.curvatureStep - 0.001f)*V.curvatureStep, V.curvatureEnd);
}

// ==========================================
// Data support

// See FOD_Image::vertexCoord2volInd
template<bool ALL>
__device__ int getDirectionInd(const float* dir) {
    const float radius = (V.dirDim-1)*0.5f - 0.5f;
    const int   shift  = V.dirDim/2;
    const bool  isAsym = ALL && V.isAsym;
    const float s      = (!isAsym && (dir[2] < 0)) ? -1.0f : 1.0f;
    const int   x      = int(rintf(s*dir[0]*radius)) + shift;
    const int   y      = int(rintf(s*dir[1]*radius)) + shift;
    const int   z      = int(rintf(s*dir[2]*radius)) + (isAsym ? shift : 0);
    return V.dirTable[x + (y + z*V.dirDim)*V.dirDim];
}

// See SH::toSF. Phi components are computed here, since their table is large.
__device__ float getAmpWithSH(const float* p, const float* dir) {

    ImageView4D::Corners corners;
    if (!V.fod.getCorners(p,corners)) return 0;

    const SHView& s = V.sh;
    float u[3];
    for (int i=0; i<3; i++) u[i] = fminf(fmaxf(s.reorient[i][0]*dir[0] + s.reorient[i][1]*dir[1] + s.reorient[i][2]*dir[2],-1.0f),1.0f);

    // Directions are rounded in the same way as the tables of the CPU
    const float  phiStep = 2.0f/(s.phiCnt-1);
    const float  x       = int((u[0]+1)*(0.5f*(s.phiCnt-1)))*phiStep - 1;
    const float  y       = int((u[1]+1)*(0.5f*(s.phiCnt-1)))*phiStep - 1;
    const float  r       = sqrtf(x*x+y*y);
    const float* theta   = s.theta + int64_t(int((u[2]+1)*(0.5f*(s.thetaCnt-1))))*s.coeffCnt;

    float C[MAXSHORDER+1], S[MAXSHORDER+1];     // cos(m*phi) and sin(m*phi)
    C[0] = 1;
    S[0] = 0;
    C[1] = (r > 0) ? x/r : 1;
    S[1] = (r > 0) ? y/r : 0;
    for (int m=2; m<=s.order; m++) {
        C[m] = C[m-1]*C[1] - S[m-1]*S[1];
        S[m] = S[m-1]*C[1] + C[m-1]*S[1];
    }

    float amp = 0;
    int   n   = 0;
    for (int l=0; l<=s.order; l += s.hasOddCoeffs ? 1 : 2)
        for (int m=-l; m<=l; m++, n++)
            amp += V.fod(corners,n) * ((m < 0) ? S[-m] : C[m]) * theta[n];

    return fmaxf(amp,0.0f);
}

template<bool ALL>
__device__ float localDataSupport(const Params& P, const float* p, const float* dir, bool isNearPeaks = true) {
    const float fodSupport = (ALL && V.sh.isUsed)     ? getAmpWithSH(p,dir) :
                             (V.cells.data != NULL)   ? V.cells(p,getDirectionInd<ALL>(dir)) : V.fod(p,getDirectionInd<ALL>(dir));
    if (!V.useSuperpeaks || !isNearPeaks) return fodSupport;
    float peak[3];
    const float bias = V.superpeaks(p,peak);
    if (isnan(bias)) return fodSupport;
    if (ALL && V.hasSeparatePeaks) for (int i=0; i<3; i++) peak[i] = V.separatePeaks(p,i);
    return PTT_MATH::addSuperpeak(fodSupport,bias,peak,dir,P.minDataSupport);
}

// Returns false if none of the probes from p can reach the superpeaks
__device__ bool isNearPeaks(const float* p) {
    if (!V.useSuperpeaks) return false;
    const GridView& g = V.superpeaks.grid;
    float ijk[3];
    g.to_ijk(p,ijk);
    const int i = int(roundf(ijk[0])), j = int(roundf(ijk[1])), k = int(roundf(ijk[2]));
    return !g.isInside(i,j,k) || V.isNearPeaks[i + (j + int64_t(k)*g.dims[1])*g.dims[0]];
}

__device__ bool isWeak(float val) {return V.checkWeakLinks && (val < V.weakLinkThresh);}

// Position of the n-th line of the probe, when the probe has several lines around p
__device__ void getProbeLine(const Params& P, float* out, const float* p, const float (*F)[3], int n) {
    const float c = P.probeRadius*cosf(n*P.probeAngle), s = P.probeRadius*sinf(n*P.probeAngle);
    for (int i=0; i<3; i++) out[i] = p[i] + F[1][i]*c + F[2][i]*s;
}

// Probes of FODs with odd orders use the directions between their points
__device__ float linkSupport(const Params& P, const float* a, const float* b, const float* curveDir) {
    float forward[3], backward[3];
    PTT_MATH::linkDirection(forward,a,b,curveDir);
    for (int i=0; i<3; i++) backward[i] = -forward[i];
    return (localDataSupport<true>(P,a,forward) + localDataSupport<true>(P,b,backward))*0.5f;
}

// Data support of the probe that has the curvatures k1 and k2
template<bool ALL>
__device__ float probeDataSupport(const Params& P, const Curve& c, float firstVal, float& k1, float& k2) {

    float PP[9], p[3], F[3][3];
    PTT_MATH::prepPropagator(PP,k1,k2,P.probeStepSize);

    for (int i=0; i<3; i++) {
        p[i] = c.p[i];
        for (int j=0; j<3; j++) F[i][j] = c.F[i][j];
    }

    const bool hasOddOrder = ALL && V.hasOddOrder;
    const bool hasLines    = ALL && (P.probeCount != 1.0f);

    float likelihood = hasOddOrder ? 0.0f : firstVal;
    for (int q=0; q<P.probeSteps; q++) {

        float before[3], F_before[3][3];
        if (hasOddOrder) for (int i=0; i<3; i++) {
            before[i] = p[i];
            for (int j=0; j<3; j++) F_before[i][j] = F[i][j];
        }

        PTT_MATH::moveProbe(p,F,PP);

        for (int n=0; hasLines ? (n < P.probeCount) : (n < 1); n++) {

            float a[3], b[3];
            if (hasLines) getProbeLine(P,b,p,F,n);

            float val;
            if (hasOddOrder) {
                if (hasLines) getProbeLine(P,a,before,F_before,n);
                val = linkSupport(P, hasLines ? a : before, hasLines ? b : p, F[0]);
            } else {
                val = localDataSupport<ALL>(P, hasLines ? b : p, F[0]);
            }

            if (isWeak(val)) return 0;
            likelihood += val;
        }
    }

    return likelihood * P.probeNormalizer;
}

// Data support at the beginning of a starting curve. Returns false if there is a weak link.
template<bool ALL>
__device__ bool setFirstVal(const Params& P, Curve& c) {
    if constexpr (ALL) {
        c.firstVal = 0;
        if (V.hasOddOrder) return true;     // Not used
        if (P.probeCount != 1.0f) {
            for (int n=0; n<P.probeCount; n++) {
                float p[3];
                getProbeLine(P,p,c.p,c.F,n);
                const float val = localDataSupport<ALL>(P,p,c.F[0]);
                if (isWeak(val)) return false;
                c.firstVal += val;
            }
            return true;
        }
    }
    c.firstVal = localDataSupport<ALL>(P,c.p,c.F[0]);
    return true;
}

__device__ float applyExponent(const Params& P, float support) {return (P.dataSupportExponent == 1.0f) ? support : powf(support,P.dataSupportExponent);}

// ==========================================
// Random numbers. Distributions are the same as in RandomDoer.

__device__ float uniform_01  (Random* r) {return 1.0f - curand_uniform(r);}   // curand_uniform is in (0,1]
__device__ float uniform_m1p1(Random* r) {return 2.0f*curand_uniform(r) - 1.0f;}

__device__ void unitVector(Random* r, float* v) {
    do {for (int i=0; i<3; i++) v[i] = uniform_m1p1(r);} while ((v[0]==0) && (v[1]==0) && (v[2]==0));
    PTT_MATH::fnormalize(v);
}

__device__ void randomCurvature(const Params& P, Random* r, float& k1, float& k2) {
    do {
        k1 = uniform_m1p1(r);
        k2 = uniform_m1p1(r);
    } while (k1*k1 + k2*k2 > 1);
    k1 *= P.maxCurvature;
    k2 *= P.maxCurvature;
}

// Prepares a random starting curve, and returns its data support. dir is NULL if the direction is random too.
template<bool ALL>
__device__ float randomCurve(const Params& P, Random* r, Curve& c, const float* dir) {
    float tmp[3];
    if (ALL && (dir != NULL)) for (int i=0; i<3; i++) c.F[0][i] = dir[i];
    else                      unitVector(r,c.F[0]);
    unitVector(r,tmp);
    cross(c.F[2],c.F[0],tmp);
    PTT_MATH::fnormalize(c.F[2]);
    cross(c.F[1],c.F[2],c.F[0]);
    randomCurvature(P,r,c.k1,c.k2);
    return setFirstVal<ALL>(P,c) ? probeDataSupport<ALL>(P,c,c.firstVal,c.k1,c.k2) : 0.0f;
}

// ==========================================
// Steps that all the lanes take together

enum Decision {MOVE, STOP_HERE, BREAK};     // Same as PROP_CONTINUE, PROP_STOP and PROP_FAIL

// Lanes that work on the same streamline
struct Lanes {

    unsigned mask;
    int      beg, no;   // First lane in the warp, and the number of this lane

    __device__ Lanes(int thread) : mask(((1u << LANES)-1) << (thread/LANES*LANES)), beg(thread/LANES*LANES), no(thread%LANES) {}

    __device__ void     sync() const {__syncwarp(mask);}
    __device__ unsigned ballot(bool x) const {return __ballot_sync(mask,x) >> beg;}
    __device__ float    get(float x, int lane) const {return __shfl_sync(mask,x,beg+lane);}

    __device__ void copyFrom(int lane, Curve& c) const {
        for (int i=0; i<3; i++) for (int j=0; j<3; j++) c.F[i][j] = get(c.F[i][j],lane);
        c.k1       = get(c.k1,lane);
        c.k2       = get(c.k2,lane);
        c.firstVal = get(c.firstVal,lane);
    }

    __device__ float getHighest(float val) const {
        for (int s=LANES/2; s>0; s/=2) val = fmaxf(val,get(val,no^s));
        return val;
    }

    // Replaces val with the sum of the values until this lane, and returns the sum of all
    __device__ float accumulate(float& val) const {
        for (int s=1; s<LANES; s*=2) {
            const float before = get(val,(no-s)&(LANES-1));
            if (no >= s) val += before;
        }
        return get(val,LANES-1);
    }

};

// Rejection sampling, where each lane tries different candidates. getSupport prepares a new candidate and returns its data support.
// The first lane decides, as if the lanes were tried one after the other. Its candidate is accepted when this returns MOVE.
template<typename F>
__device__ Decision rejectionSample(const Params& P, float posteriorMax, Random* r, const Lanes& lanes, int& first, F getSupport) {

    for (int tries=0; tries<P.maxTries; tries+=LANES) {

        const float support  = applyExponent(P,getSupport());
        const bool  inRange  = (tries+lanes.no) < P.maxTries;
        const bool  tooHigh  = inRange && (support > posteriorMax);
        const bool  accepted = inRange && !tooHigh && (P.modMinDataSupport <= support) && (uniform_01(r)*posteriorMax <= support);

        const unsigned high = lanes.ballot(tooHigh), ok = lanes.ballot(accepted);
        if (!(high | ok)) continue;

        first = __ffs(high | ok) - 1;
        return ((high >> first) & 1) ? BREAK : MOVE;
    }

    return STOP_HERE;
}

// Same as TrackWith_PTT::initialize
template<bool ALL>
__device__ bool findStartingCurve(const Params& P, Curve& c, Random* r, const Lanes& lanes, const float* dir) {

    Curve best;
    float highest = 0;
    for (int n=lanes.no; n<P.initMaxEstTrials; n+=LANES) {
        const float support = randomCurve<ALL>(P,r,c,dir);
        if (support > highest) {
            highest = support;
            if (ALL && V.useBestAtInit) best = c;
        }
    }
    const float highestOfAll = lanes.getHighest(highest);

    c.posteriorMax = applyExponent(P,highestOfAll*DEFAULT_PTT_MAXPOSTESTCOMPENS);

    int first;
    if (ALL && V.useBestAtInit) {
        if ((highestOfAll == 0) || (applyExponent(P,highestOfAll) < P.modMinDataSupport)) return false;
        const float posteriorMax = c.posteriorMax;
        if (highest == highestOfAll) c = best;
        c.posteriorMax = posteriorMax;
        first = __ffs(lanes.ballot(highest == highestOfAll)) - 1;
    } else {
        if (c.posteriorMax < P.modMinDataSupport) return false; // No curve can be accepted
        if (rejectionSample(P,c.posteriorMax,r,lanes,first,[&]() {return randomCurve<ALL>(P,r,c,dir);}) != MOVE) return false;
    }

    lanes.copyFrom(first,c);
    return true;
}

// Same as TrackWith_PTT::sampleFromCDF. Lanes share the vertices and the faces, and then try different samples.
template<bool ALL>
__device__ Decision sampleFromCDF(const Params& P, Curve& c, Random* r, const Lanes& lanes, float* sharedMemory) {

    const int   steps     = P.probeSteps;
    const float curvature = ALL ? getVertexCurvature(P) : V.curvatureBeg;
    const bool  isNear    = ALL || isNearPeaks(c.p);

    float* cdf = sharedMemory;
    float* val = sharedMemory + V.faceCnt;      // For each vertex if ALL, otherwise for the current position and for each point of the fixed probes

    if (ALL) {
        for (int n=lanes.no; n<V.vertCnt; n+=LANES) {
            float k1 = V.vert[n][0]*curvature, k2 = V.vert[n][1]*curvature;
            val[n] = applyExponent(P,probeDataSupport<ALL>(P,c,c.firstVal,k1,k2));
        }
    } else {
        for (int n=lanes.no; n<=V.vertCnt*steps; n+=LANES) {
            if (n == 0) {val[0] = localDataSupport<ALL>(P,c.p,c.F[0],isNear); continue;}
            const ProbePoint& probe = V.probes[n-1];
            float p[3], dir[3];
            for (int i=0; i<3; i++) {
                p[i]   = c.p[i] + probe.p[0]*c.F[0][i]   + probe.p[1]*c.F[1][i]   + probe.p[2]*c.F[2][i];
                dir[i] =          probe.dir[0]*c.F[0][i] + probe.dir[1]*c.F[1][i] + probe.dir[2]*c.F[2][i];
            }
            val[n] = localDataSupport<ALL>(P,p,dir,isNear);
        }
    }
    lanes.sync();
    if (!ALL) c.firstVal = val[0];

    auto getVertexVal = [&](int n)->float {
        if (ALL) return val[n];
        float sum = c.firstVal;
        for (int q=0; q<steps; q++) sum += val[1+n*steps+q];
        return applyExponent(P,sum*P.probeNormalizer);
    };

    float total = 0;
    for (int beg=0; beg<V.faceCnt; beg+=LANES) {
        const int n = beg + lanes.no;
        float sum = 0;
        if (n < V.faceCnt) {
            const float a = getVertexVal(V.face[n][0]), b = getVertexVal(V.face[n][1]), d = getVertexVal(V.face[n][2]);
            if ((a >= P.modMinDataSupport) && (b >= P.modMinDataSupport) && (d >= P.modMinDataSupport)) sum = a + b + d;
        }
        const bool  used = sum > 0;
        const float all  = lanes.accumulate(sum);
        if (n < V.faceCnt) cdf[n] = used ? (total+sum) : FLT_MIN;
        total += all;
    }
    lanes.sync();

    if (total == 0.0f) return STOP_HERE;

    // When there are enough lanes, each of them has a point on the probe of a sample. Otherwise, each lane has a sample.
    const bool isShared  = !ALL && (steps <= LANES);
    const int  sampleCnt = isShared ? (LANES/steps) : LANES;
    const int  sample    = isShared ? min(lanes.no/steps,sampleCnt-1) : lanes.no;
    const int  probeStep = lanes.no - sample*steps;     // Used if isShared. Remaining lanes don't have a point.

    for (int tries=0; tries<P.maxTries; tries+=sampleCnt) {

        float u = uniform_01(r), r1 = uniform_01(r), r2 = uniform_01(r);
        if (isShared) {
            u  = lanes.get(u, sample*steps);
            r1 = lanes.get(r1,sample*steps);
            r2 = lanes.get(r2,sample*steps);
        }

        const float target = u*total;
        int n = 0;
        while ((n < V.faceCnt-1) && (cdf[n] < target)) n++;

        if (r1 + r2 > 1) {r1 = 1-r1; r2 = 1-r2;}

        const float *a = V.vert[V.face[n][0]], *b = V.vert[V.face[n][1]], *d = V.vert[V.face[n][2]];
        float k1 = (a[0] + r1*(b[0]-a[0]) + r2*(d[0]-a[0]))*curvature;
        float k2 = (a[1] + r1*(b[1]-a[1]) + r2*(d[1]-a[1]))*curvature;

        float support;
        if (isShared) {
            float x = 0;
            if (probeStep < steps) {
                float PP[9], p[3], dir[3];
                PTT_MATH::prepPropagator(PP,k1,k2,(probeStep+1)*P.probeStepSize);
                for (int i=0; i<3; i++) {
                    p[i]   = c.p[i] + PP[0]*c.F[0][i] + PP[1]*c.F[1][i] + PP[2]*c.F[2][i];
                    dir[i] =          PP[3]*c.F[0][i] + PP[4]*c.F[1][i] + PP[5]*c.F[2][i];
                }
                x = localDataSupport<ALL>(P,p,dir,isNear);
            }
            support = c.firstVal;
            for (int q=0; q<steps; q++) support += lanes.get(x,sample*steps+q);
            support *= P.probeNormalizer;
        } else {
            support = probeDataSupport<ALL>(P,c,c.firstVal,k1,k2);
        }

        const unsigned ok = lanes.ballot(((tries+sample) < P.maxTries) && (P.modMinDataSupport <= applyExponent(P,support)));
        if (!ok) continue;

        const int first = __ffs(ok) - 1;
        c.k1 = lanes.get(k1,first);
        c.k2 = lanes.get(k2,first);
        return MOVE;
    }

    return STOP_HERE;
}

// Finds the curvatures of the next step
template<bool ALL>
__device__ Decision findNextCurve(const Params& P, Curve& c, Random* r, const Lanes& lanes, float* sharedMemory) {

    if (!ALL || !V.useLegacySampling) return sampleFromCDF<ALL>(P,c,r,lanes,sharedMemory);

    auto getSupport = [&]() {
        randomCurvature(P,r,c.k1,c.k2);
        return probeDataSupport<ALL>(P,c,c.firstVal,c.k1,c.k2);
    };

    // The value of the starting curve is used for the first step of each side
    if ((c.stepCnt > 0) && (c.totalStepCnt % P.maxEstInterval == 0)) {
        float highest = 0;
        for (int n=lanes.no; n<P.propMaxEstTrials; n+=LANES) highest = fmaxf(highest,getSupport());
        c.posteriorMax = applyExponent(P,lanes.getHighest(highest)*DEFAULT_PTT_MAXPOSTESTCOMPENS);
    }

    int first;
    const Decision out = rejectionSample(P,c.posteriorMax,r,lanes,first,getSupport);
    if (out == MOVE) {
        c.k1 = lanes.get(c.k1,first);
        c.k2 = lanes.get(c.k2,first);
    }
    return out;
}

extern __shared__ float sharedMemory[];     // See sampleFromCDF

template<bool ALL>
__global__ void runKernel(Curve* curves, Curve* starts, const PTT_CUDA::Command* commands, const PTT_CUDA::Seed* seeds, PTT_CUDA::Result* results, int slotCount, unsigned long long seed, unsigned long long runNo) {

    const Lanes lanes(threadIdx.x);
    const int   group = threadIdx.x/LANES, slot = blockIdx.x*(WARP/LANES) + group;
    float*      mem   = sharedMemory + group*V.sharedCnt;
    if (slot >= slotCount) return;

    auto finish = [&](PTT_CUDA::Status status, int pointCnt) {
        if (lanes.no != 0) return;
        results[slot].status   = status;
        results[slot].pointCnt = pointCnt;
    };

    const PTT_CUDA::Command command = commands[slot];
    if (command == PTT_CUDA::SKIP) {
        finish(PTT_CUDA::NOT_RUN,0);
        return;
    }

    // Each lane has its own sequence, and each run uses a different part of it
    Random r;
    curand_init(seed, slot*LANES+lanes.no, runNo<<24, &r);

    Params   P = V.params;
    Curve    c;
    Decision decision = MOVE;

    if (command == PTT_CUDA::START) {

        for (int i=0; i<3; i++) c.p[i] = seeds[slot].p[i];
        c.stepCnt = c.totalStepCnt = 0;
        if (ALL) fetchParams(P,c.p);

        if (!findStartingCurve<ALL>(P,c,&r,lanes,V.seedsHaveDirections ? seeds[slot].dir : NULL)) {
            finish(PTT_CUDA::FAILED,0);
            return;
        }
        if (lanes.no == 0) starts[slot] = c;

    } else if (command == PTT_CUDA::FLIP) {

        c = starts[slot];
        c.totalStepCnt = curves[slot].totalStepCnt;
        lanes.sync();   // curves are changed at the end
        for (int i=0; i<3; i++) {
            c.F[0][i] *= -1;
            c.F[1][i] *= -1;
        }
        if (ALL) fetchParams(P,c.p);
        decision = findNextCurve<ALL>(P,c,&r,lanes,mem);
        if (decision == BREAK) {
            finish(PTT_CUDA::FAILED,0);
            return;
        }

    } else {
        c = curves[slot];
        lanes.sync();
        if (ALL) fetchParams(P,c.p);
    }

    int pointCnt = 0;
    for (int step=0; (decision == MOVE) && (pointCnt < PTT_CUDA::POINTS) && (step < MAXSTEPS); step++) {

        float PP[9];
        PTT_MATH::prepPropagator(PP,c.k1,c.k2,P.stepSize);
        PTT_MATH::moveFrame(c.p,c.F,PP);
        c.stepCnt++;
        c.totalStepCnt++;

        if (ALL) fetchParams(P,c.p);
        if (ALL) c.firstVal = localDataSupport<ALL>(P,c.p,c.F[0]);  // Otherwise found below, together with the probes
        decision = findNextCurve<ALL>(P,c,&r,lanes,mem);

        if ((c.stepCnt % P.stepsPerPoint == 0) || (decision == STOP_HERE)) {
            if (lanes.no == 0) for (int i=0; i<3; i++) results[slot].p[pointCnt][i] = c.p[i];
            pointCnt++;
        }
    }

    if (lanes.no == 0) curves[slot] = c;
    finish((decision == MOVE) ? PTT_CUDA::RUNNING : (decision == STOP_HERE) ? PTT_CUDA::STOPPED : PTT_CUDA::BROKEN, pointCnt);
}

__global__ void localSupportKernel(const float* p, const float* dir, float* out, int count) {
    const int n = blockIdx.x*blockDim.x + threadIdx.x;
    if (n >= count) return;
    Params P = V.params;
    fetchParams(P,p+n*3);
    out[n] = localDataSupport<true>(P,p+n*3,dir+n*3);
}

template<bool ALL>
__global__ void supportKernel(const float* p, const float* F, const float* k, float* out, int count) {
    const int n = blockIdx.x*blockDim.x + threadIdx.x;
    if (n >= count) return;
    Curve c;
    for (int i=0; i<3; i++) {
        c.p[i] = p[n*3+i];
        for (int j=0; j<3; j++) c.F[i][j] = F[n*9+i*3+j];
    }
    Params P = V.params;
    if (ALL) fetchParams(P,c.p);
    float k1 = k[n*2], k2 = k[n*2+1];
    out[n] = probeDataSupport<ALL>(P,c,localDataSupport<ALL>(P,c.p,c.F[0]),k1,k2);
}

}

// ==========================================

struct PTT_CUDA::Impl {

    View                view;
    std::vector<void*>  memory;                 // On the GPU
    std::vector<void*>  pinned;                 // On the CPU, for faster copies
    int                 slotCount{0};
    unsigned long long  seed{0}, runNo{0};
    bool                useAll{false};          // Uses the kernels that have all the options

    struct Group {
        cudaStream_t    stream{NULL};
        Curve           *curves, *starts;
        Command         *commands, *h_commands;
        Seed            *seeds, *h_seeds;
        Result          *results, *h_results;
    } groups[GROUPS];

    ~Impl() {clear();}

    void clear() {
        for (auto& g : groups) if (g.stream != NULL) {cudaStreamSynchronize(g.stream); cudaStreamDestroy(g.stream); g.stream = NULL;}
        for (void* m : memory) cudaFree(m);
        for (void* m : pinned) cudaFreeHost(m);
        memory.clear();
        pinned.clear();
        slotCount = 0;
    }

    static bool check(cudaError_t e) {
        if (e != cudaSuccess) disp(MSG_ERROR, "CUDA: %s", cudaGetErrorString(e));
        return e == cudaSuccess;
    }

    template<typename T>
    bool allocate(T*& d, int64_t count) {
        void* m = NULL;
        if (!check(cudaMalloc(&m,count*sizeof(T)))) return false;
        memory.push_back(m);
        d = static_cast<T*>(m);
        return true;
    }

    template<typename T>
    bool allocatePinned(T*& d, int64_t count) {
        void* m = NULL;
        if (!check(cudaMallocHost(&m,count*sizeof(T)))) return false;
        pinned.push_back(m);
        d = static_cast<T*>(m);
        return true;
    }

    template<typename T>
    bool copyToGPU(const T*& d, const T* h, int64_t count) {
        T* m = NULL;
        if (!allocate(m,count) || !check(cudaMemcpy(m,h,count*sizeof(T),cudaMemcpyHostToDevice))) return false;
        d = m;
        return true;
    }

    bool prepSuperpeaks(Image<float>* peaks, Image<float>& bias);
    bool prepFOD(FOD_Image& fod);
    bool prepSH(FOD_Image& fod);
    bool prepParams(const Params_PTT& p);
    bool prepProbes();
    bool prepNearPeaks(Image<float>& bias, float reach);

    // Runs a test kernel for count inputs
    template<typename F>
    std::vector<float> test(int64_t count, const std::vector<const std::vector<float>*>& inputs, F kernel) {
        std::vector<const float*> d(inputs.size());
        const size_t before = memory.size();
        std::vector<float> val(count,NAN);
        float* res = NULL;
        bool ok = allocate(res,count);
        for (size_t n=0; ok && (n<inputs.size()); n++) ok = copyToGPU(d[n],inputs[n]->data(),inputs[n]->size());
        if (ok) {
            kernel(d,res);
            check(cudaMemcpy(val.data(),res,count*sizeof(float),cudaMemcpyDeviceToHost));
        }
        while (memory.size() > before) {cudaFree(memory.back()); memory.pop_back();}
        return val;
    }

};

// Peaks can be NULL if only the superbias is needed
bool PTT_CUDA::Impl::prepSuperpeaks(Image<float>* peaks, Image<float>& bias) {

    bool isSame = true;
    for (int i=0; (peaks != NULL) && (i<3); i++) {
        isSame = isSame && (peaks->imgDims[i] == bias.imgDims[i]);
        for (int j=0; j<4; j++) isSame = isSame && (std::fabs(peaks->xyz2ijk[i][j]-bias.xyz2ijk[i][j]) < 1e-4f);
    }

    view.hasSeparatePeaks = !isSame;
    if (!isSame) {
        view.separatePeaks.grid.set(*peaks);
        view.separatePeaks.valCnt     = 3;
        view.separatePeaks.outsideVal = peaks->outsideVal;
        if (!copyToGPU(view.separatePeaks.data,peaks->data,peaks->numel)) return false;
        peaks = NULL;
    }

    auto& s = view.superpeaks;
    s.grid.set(bias);
    constexpr int B = SuperpeakView::BLOCK, S = SuperpeakView::SIZE;
    for (int d=0; d<3; d++) s.blockDims[d] = s.grid.dims[d]/B + 1;

    // Blocks start from voxel -1, so (0,0,0) of the first block is outside the image
    const int64_t blockCnt = int64_t(s.blockDims[0])*s.blockDims[1]*s.blockDims[2];
    std::vector<int> ind(blockCnt,-1);

    auto forVoxels = [&](int64_t b, auto f) {
        const int64_t beg[3] = {(b%s.blockDims[0])*B-1, (b/s.blockDims[0]%s.blockDims[1])*B-1, (b/s.blockDims[0]/s.blockDims[1])*B-1};
        for (int n=0; n<SuperpeakView::VOXELS; n++) f(n, beg[0]+n%S, beg[1]+n/S%S, beg[2]+n/S/S);
    };

    MT::MTRUN(blockCnt, [&](const MT::TASK& task) {
        forVoxels(task.no, [&](int, int64_t i, int64_t j, int64_t k) {
            if (bias.isInside(i,j,k) && std::isfinite(bias(i,j,k))) ind[task.no] = 0;
        });
    });

    std::vector<int64_t> used;
    for (int64_t b=0; b<blockCnt; b++) if (ind[b] == 0) {ind[b] = used.size(); used.push_back(b);}
    if (used.empty()) used.push_back(0);

    std::vector<float4> data(used.size()*SuperpeakView::VOXELS);
    MT::MTRUN(used.size(), [&](const MT::TASK& task) {
        float4* block = data.data() + task.no*SuperpeakView::VOXELS;
        forVoxels(used[task.no], [&](int n, int64_t i, int64_t j, int64_t k) {
            float v[3] = {0,0,0};
            if (peaks != NULL) (*peaks)(i,j,k,v);
            block[n] = make_float4(v[0],v[1],v[2],bias.isInside(i,j,k) ? bias(i,j,k) : NAN);
        });
    });

    disp(MSG_DETAIL, "Superpeaks use %.2f GB on the GPU", data.size()*sizeof(float4)/1e9);
    return copyToGPU(s.blockInd,ind.data(),blockCnt) && copyToGPU(s.data,data.data(),data.size());
}

// Uses cells if possible
bool PTT_CUDA::Impl::prepFOD(FOD_Image& fod) {

    view.cells = CellView4D();

    const int64_t D = fod.valCnt, dims[3] = {fod.imgDims[0],fod.imgDims[1],fod.imgDims[2]}, voxCnt = dims[0]*dims[1]*dims[2];

    std::vector<float> highest(voxCnt,0);
    auto findHighest = [&](const MT::TASK& task) {
        for (int64_t t=0; t<D; t++) highest[task.no] = std::max(highest[task.no],std::fabs(fod.data[int64_t(task.no)*D+t]));
    };

    auto useCells = [&]()->bool {

        if (!fod.getdiscretizationFlag() || (fod.outsideVal != 0)) return false;

        MT::MTRUN(voxCnt, findHighest);
        const float highestOfAll = *std::max_element(highest.begin(),highest.end());
        if (!(highestOfAll > 0.01f) || !(highestOfAll < 60000.0f)) return false;    // Not precise enough with half precision

        // Voxel n of a cell, or -1 if it is outside the image
        const int64_t cellDims[3] = {dims[0]+1,dims[1]+1,dims[2]+1};
        auto getVoxel = [&](int64_t cell, int n)->int64_t {
            const int64_t i = cell%cellDims[0]-1+(n&1), j = cell/cellDims[0]%cellDims[1]-1+((n>>1)&1), k = cell/cellDims[0]/cellDims[1]-1+(n>>2);
            return fod.isInside(i,j,k) ? i+(j+k*dims[1])*dims[0] : -1;
        };

        std::vector<int>     ind(cellDims[0]*cellDims[1]*cellDims[2],-1);
        std::vector<int64_t> used;
        for (int64_t cell=0; cell<int64_t(ind.size()); cell++)
            for (int n=0; n<8; n++) {
                const int64_t voxel = getVoxel(cell,n);
                if ((voxel < 0) || (highest[voxel] == 0)) continue;
                ind[cell] = used.size();
                used.push_back(cell);
                break;
            }

        // Leave some space for the others
        size_t free, all;
        const size_t size = used.size()*D*sizeof(uint4);
        if (!check(cudaMemGetInfo(&free,&all)) || (size + (size_t(3)<<30) > free)) return false;

        uint4* data;
        if (!allocate(data,used.size()*D)) return false;

        constexpr int64_t PART = 20000;     // Cells that are copied at once
        std::vector<__half> part(PART*D*8);
        for (int64_t beg=0; beg<int64_t(used.size()); beg+=PART) {
            const int64_t count = std::min(PART,int64_t(used.size())-beg);
            MT::MTRUN(count, [&](const MT::TASK& task) {
                for (int n=0; n<8; n++) {
                    const int64_t voxel = getVoxel(used[beg+task.no],n);
                    for (int64_t t=0; t<D; t++) part[(task.no*D+t)*8+n] = __float2half((voxel < 0) ? 0.0f : fod.data[voxel*D+t]);
                }
            });
            if (!check(cudaMemcpy(data+beg*D,part.data(),count*D*sizeof(uint4),cudaMemcpyHostToDevice))) return false;
        }

        view.cells.grid.set(fod);
        view.cells.valCnt = D;
        if (!copyToGPU(view.cells.cellInd,ind.data(),ind.size())) return false;
        view.cells.data = data;
        disp(MSG_DETAIL, "FOD uses %.2f GB on the GPU", size/1e9);
        return true;
    };

    if (useCells()) return true;
    return copyToGPU(view.fod.data,fod.data,fod.numel);
}

// Points of the probes in the frame of the streamline
bool PTT_CUDA::Impl::prepProbes() {
    const Params& P = view.params;
    std::vector<ProbePoint> probes;
    for (int n=0; n<view.vertCnt; n++) {
        float k1 = view.vert[n][0]*view.curvatureBeg, k2 = view.vert[n][1]*view.curvatureBeg;
        float PP[9], p[3] = {0,0,0}, F[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
        PTT_MATH::prepPropagator(PP,k1,k2,P.probeStepSize);
        for (int q=0; q<P.probeSteps; q++) {
            PTT_MATH::moveProbe(p,F,PP);
            probes.push_back({{p[0],p[1],p[2]},{F[0][0],F[0][1],F[0][2]}});
        }
    }
    return copyToGPU(view.probes,probes.data(),probes.size());
}

// Marks the voxels that are closer than reach to a voxel with a superbias
bool PTT_CUDA::Impl::prepNearPeaks(Image<float>& bias, float reach) {

    const int64_t dims[3] = {bias.imgDims[0],bias.imgDims[1],bias.imgDims[2]}, steps[3] = {1,dims[0],dims[0]*dims[1]};
    const int64_t R       = int64_t(std::ceil(reach/bias.smallestPixDim)) + 2;  // One voxel for interpolation, and one for rounding

    std::vector<uint8_t> isNear(bias.voxCnt), tmp(bias.voxCnt);
    MT::MTRUN(dims[2], [&](const MT::TASK& task) {
        for (int64_t n=task.no*steps[2]; n<int64_t(task.no+1)*steps[2]; n++) isNear[n] = std::isfinite(bias.data[n]);
    });
    for (int d=0; d<3; d++) {
        MT::MTRUN(dims[2], [&](const MT::TASK& task) {
            for (int64_t n=task.no*steps[2]; n<int64_t(task.no+1)*steps[2]; n++) {
                const int64_t c = n/steps[d]%dims[d];
                tmp[n] = 0;
                for (int64_t m=std::max(-R,-c); !tmp[n] && (m<=std::min(R,dims[d]-1-c)); m++) tmp[n] = isNear[n+m*steps[d]];
            }
        });
        std::swap(isNear,tmp);
    }

    return copyToGPU(view.isNearPeaks,isNear.data(),isNear.size());
}

bool PTT_CUDA::Impl::prepSH(FOD_Image& fod) {

    auto& s  = view.sh;
    s.isUsed = !fod.getdiscretizationFlag();
    if (!s.isUsed) return copyToGPU(view.dirTable,fod.getDirectionTable(),view.dirDim*view.dirDim*(view.isAsym ? view.dirDim : (view.dirDim/2+1)));

    const SH* sh   = fod.getSH();
    s.order        = sh->getOrder();
    s.coeffCnt     = fod.valCnt;
    s.phiCnt       = sh->getNumberOfPhiSamples();
    s.thetaCnt     = sh->getNumberOfThetaSamples();
    s.hasOddCoeffs = sh->hasOddCoeffs();

    auto reorient = reorientFun(fod.getOrderOfDirections());
    for (int j=0; j<3; j++) {
        float axis[3] = {float(j==0), float(j==1), float(j==2)};
        reorient(axis);
        for (int i=0; i<3; i++) s.reorient[i][j] = axis[i];
    }

    return copyToGPU(s.theta,sh->getThetaComponents(),int64_t(s.coeffCnt)*s.thetaCnt);
}

bool PTT_CUDA::Impl::prepParams(const Params_PTT& p) {

    auto& v = view;
    v.sourceCnt = 0;

    auto add = [&](ParamNo no, const char* name, auto* img, float global, bool zeroIsValid, float minVal, bool isInteger) {

        v.globals[no] = global;
        if (p.toRefresh.count(name) == 0) return true;

        auto& s       = v.sources[v.sourceCnt++];
        s.no          = no;
        s.data        = NULL;
        s.minVal      = minVal;
        s.zeroIsValid = zeroIsValid;
        s.isInteger   = isInteger;

        auto super = p.superParams.find(name);
        if (super != p.superParams.end()) {
            s.atCortex = super->second.first;
            s.atDeepWM = super->second.second;
            return true;
        }

        s.grid.set(*img);
        return copyToGPU(s.data,std::vector<float>(img->data,img->data+img->numel).data(),img->numel);
    };

    // Same as TrackWith_PTT::fetchParams
    const bool success = add(OUTPUTSTEP,       "outputStep",                p.outputStep_img,                p.outputStep_global,                false, 0, false) &&
                         add(STEPSIZE,         "stepSize",                  p.stepSize_img,                  p.stepSize_global,                  false, 0, false) &&
                         add(MINRADIUS,        "minRadiusOfCurvature",      p.minRadiusOfCurvature_img,      p.minRadiusOfCurvature_global,      false, 0, false) &&
                         add(MINDATASUPPORT,   "minDataSupport",            p.minDataSupport_img,            p.minDataSupport_global,            true,  0, false) &&
                         add(EXPONENT,         "dataSupportExponent",       p.dataSupportExponent_img,       p.dataSupportExponent_global,       true,  0, false) &&
                         add(MAXESTINTERVAL,   "maxEstInterval",            p.maxEstInterval_img,            p.maxEstInterval_global,            false, 1, true)  &&
                         add(INITMAXESTTRIALS, "initMaxEstTrials",          p.initMaxEstTrials_img,          p.initMaxEstTrials_global,          false, 1, true)  &&
                         add(PROPMAXESTTRIALS, "propMaxEstTrials",          p.propMaxEstTrials_img,          p.propMaxEstTrials_global,          false, 1, true)  &&
                         add(MAXTRIES,         "triesPerRejectionSampling", p.triesPerRejectionSampling_img, p.triesPerRejectionSampling_global, false, 1, true)  &&
                         add(PROBELENGTH,      "probeLength",               p.probeLength_img,               p.probeLength_global,               false, 0, false) &&
                         add(PROBEQUALITY,     "probeQuality",              p.probeQuality_img,              p.probeQuality_global,              false, 2, true)  &&
                         add(PROBECOUNT,       "probeCount",                p.probeCount_img,                p.probeCount_global,                false, 1, true)  &&
                         add(PROBERADIUS,      "probeRadius",               p.probeRadius_img,               p.probeRadius_global,               true,  0, false);

    v.useSuperParams   = !p.superParams.empty();
    v.refreshProbeDisc = (p.toRefresh.count("probeCount") + p.toRefresh.count("probeRadius")) > 0;
    setParams(v.params,v.globals,v.hasOddOrder);

    // Vertices of the last curvature are the most precise
    const auto& curvatures = p.cdfCurvatures;
    v.curvatureBeg  = curvatures.front();
    v.curvatureEnd  = curvatures.back();
    v.curvatureStep = (curvatures.size() > 1) ? (v.curvatureEnd-v.curvatureBeg)/(curvatures.size()-1) : 0;
    v.vertCnt       = p.cdfVertCnt;
    v.faceCnt       = p.cdfFaceCnt;
    for (int n=0; n<v.vertCnt; n++) {v.vert[n][0] = p.cdfk1k2_global.back()[n].first/v.curvatureEnd; v.vert[n][1] = p.cdfk1k2_global.back()[n].second/v.curvatureEnd;}
    for (int n=0; n<v.faceCnt; n++) for (int i=0; i<3; i++) v.face[n][i] = p.cdfFace_global[n][i];

    return success;
}

PTT_CUDA::PTT_CUDA() : impl(new Impl()) {}
PTT_CUDA::~PTT_CUDA() {}

int PTT_CUDA::getSlotCount() const {return impl->slotCount;}

bool PTT_CUDA::isAvailable() {
    int count = 0;
    return (cudaGetDeviceCount(&count) == cudaSuccess) && (count > 0);
}

bool PTT_CUDA::init(const Params_PTT& p, int slotCount, bool seedsHaveDirections) {

    impl->clear();
    View& v = impl->view;

    if (!isAvailable()) {
        disp(MSG_ERROR, "There is no GPU that can be used with CUDA");
        return false;
    }

    if ((p.cdfVertCnt > MAXVERTCNT) || (p.cdfFaceCnt > MAXFACECNT)) {
        disp(MSG_ERROR, "Sampling quality is not supported with CUDA");
        return false;
    }

    v.fod.grid.set(*p.img_FOD);
    v.fod.valCnt     = p.img_FOD->valCnt;
    v.fod.outsideVal = p.img_FOD->outsideVal;
    v.dirDim         = p.img_FOD->getDirectionTableDim();
    v.isAsym         = p.img_FOD->isFodAsym();
    v.hasOddOrder    = (p.img_FOD->getSHorder()%2) != 0;
    if (!impl->prepFOD(*p.img_FOD) || !impl->prepSH(*p.img_FOD)) return false;

    v.useSuperpeaks    = (p.img_peaks != NULL);
    v.hasSeparatePeaks = false;
    if ((v.useSuperpeaks || !p.superParams.empty()) && !impl->prepSuperpeaks(p.img_peaks,*p.img_bias)) return false;

    if (!impl->prepParams(p)) return false;

    v.checkWeakLinks      = p.checkWeakLinks;
    v.weakLinkThresh      = p.weakLinkThresh;
    v.useBestAtInit       = p.useBestAtInit;
    v.useLegacySampling   = p.useLegacySampling;
    v.seedsHaveDirections = seedsHaveDirections;

    impl->useAll = v.sh.isUsed || v.isAsym || v.hasOddOrder || v.hasSeparatePeaks || (v.sourceCnt > 0) || (v.params.probeCount != 1.0f) ||
                   v.useBestAtInit || v.useLegacySampling || v.seedsHaveDirections || (int64_t(v.vertCnt)*v.params.probeSteps > MAXPROBES);

    v.sharedCnt = v.faceCnt + v.vertCnt;
    if (!impl->useAll) {
        v.sharedCnt = v.faceCnt + 1 + v.vertCnt*v.params.probeSteps;
        const float reach = v.params.probeStepSize*v.params.probeSteps;
        if (!impl->prepProbes() || (v.useSuperpeaks && !impl->prepNearPeaks(*p.img_bias,reach))) return false;
    }

    if (!Impl::check(cudaMemcpyToSymbol(V,&v,sizeof(View)))) return false;

    for (auto& g : impl->groups)
        if (!impl->allocate(g.curves,slotCount)     || !impl->allocate(g.starts,slotCount) ||
            !impl->allocate(g.commands,slotCount)   || !impl->allocatePinned(g.h_commands,slotCount) ||
            !impl->allocate(g.seeds,slotCount)      || !impl->allocatePinned(g.h_seeds,slotCount)    ||
            !impl->allocate(g.results,slotCount)    || !impl->allocatePinned(g.h_results,slotCount)  ||
            !Impl::check(cudaStreamCreate(&g.stream))) return false;

    std::random_device rd;
    impl->seed      = (static_cast<unsigned long long>(rd()) << 32) | rd();
    impl->runNo     = 0;
    impl->slotCount = slotCount;
    return true;
}

bool PTT_CUDA::run(int group, const std::vector<Command>& commands, const std::vector<Seed>& seeds) {

    const int n = impl->slotCount;
    if ((n == 0) || (int(commands.size()) != n) || (int(seeds.size()) != n)) {
        disp(MSG_ERROR, "CUDA: unexpected number of commands or seeds");
        return false;
    }

    auto& g = impl->groups[group];

    if (!Impl::check(cudaStreamSynchronize(g.stream))) return false;
    std::copy(commands.begin(),commands.end(),g.h_commands);
    std::copy(seeds.begin(),seeds.end(),g.h_seeds);

    if (!Impl::check(cudaMemcpyAsync(g.commands,g.h_commands,n*sizeof(Command),cudaMemcpyHostToDevice,g.stream)) ||
        !Impl::check(cudaMemcpyAsync(g.seeds,g.h_seeds,n*sizeof(Seed),cudaMemcpyHostToDevice,g.stream))) return false;

    const int    blocks     = (n+WARP/LANES-1)/(WARP/LANES);
    const size_t sharedSize = impl->view.sharedCnt*(WARP/LANES)*sizeof(float);
    if (impl->useAll) runKernel<true> <<<blocks,WARP,sharedSize,g.stream>>>(g.curves,g.starts,g.commands,g.seeds,g.results,n,impl->seed,impl->runNo++);
    else              runKernel<false><<<blocks,WARP,sharedSize,g.stream>>>(g.curves,g.starts,g.commands,g.seeds,g.results,n,impl->seed,impl->runNo++);

    return Impl::check(cudaGetLastError()) && Impl::check(cudaMemcpyAsync(g.h_results,g.results,n*sizeof(Result),cudaMemcpyDeviceToHost,g.stream));
}

const PTT_CUDA::Result* PTT_CUDA::wait(int group) {
    auto& g = impl->groups[group];
    return Impl::check(cudaStreamSynchronize(g.stream)) ? g.h_results : NULL;
}

std::vector<float> PTT_CUDA::calcLocalDataSupport(const std::vector<float>& p, const std::vector<float>& dir) {
    const int count = p.size()/3;
    return impl->test(count,{&p,&dir},[&](auto& d, float* out) {localSupportKernel<<<(count+127)/128,128>>>(d[0],d[1],out,count);});
}

std::vector<float> PTT_CUDA::calcDataSupport(const std::vector<float>& p, const std::vector<float>& F, const std::vector<float>& k) {
    const int count = p.size()/3;
    return impl->test(count,{&p,&F,&k},[&](auto& d, float* out) {
        if (impl->useAll) supportKernel<true> <<<(count+127)/128,128>>>(d[0],d[1],d[2],out,count);
        else              supportKernel<false><<<(count+127)/128,128>>>(d[0],d[1],d[2],out,count);
    });
}
