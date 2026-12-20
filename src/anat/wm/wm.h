#pragma once

#include "base/nibr.h"
#include "image/image.h"
#include "surface/surface.h"

// The following are the voxel values when white matter is mapped to image
#define WM_DEEP          1  // deep white matter
#define WM_SUPERFICIAL   2  // superficial white matter
#define WM_SULCAL_FUNDUS 3
#define WM_SULCAL_WALL   4
#define WM_GYRAL_CROWN   5
#define WM_BOUNDARY      6
#define WM_CORTICAL_GM   7  // cortical gray matter, which is only labelled by extendSuperpeaksToGM

namespace NIBR {

bool wmSurf2wmLabel(
    Image<int8_t>& wmLabel,
    Image<float>&  wmDist,
    Image<float>&  wmDepth,
    bool           computeOpenSurfaces,
    Surface&       openWmSurf,
    Surface&       openDeepWmSurf,
    Surface&       closedWmSurf, 
    SurfaceField&  closedWmSurfLabels,
    Image<int8_t>& templateImg,
    float voxDim,
    float sulcalDepth,                  // determines WM_SULCAL_FUNDUS, e.g., 5 mm
    float wallDepth,                    // determines WM_SULCAL_WALL and WM_GYRAL_CROWN, e.g., 1 mm
    float minThicknessOfSuperficialWM,  // superficialWM will be at least this thick, e.g., 1 mm
    float maxThicknessOfSuperficialWM); // WM is superficial where it is thinner than a round bundle with this radius, e.g., 5 mm

// Solution is 1 at the cortex and 0 at deep white matter. Peaks point towards the cortex.
// When the optional cortexSurf is provided, which is the white matter surface without the parts that have no cortex, the solution is 1 on this surface.
// It is slightly above 1 outside the surface. Otherwise, the solution is 1 at the centers of the voxels that are next to white matter.
bool superpeaks(
    Image<int8_t>& wmLabel,
    Image<double>& solution,
    Image<float>&  peaks,
    Surface*       cortexSurf = NULL);

// Continues the superpeaks through cortical gray matter, along the straight lines between the matching vertices of the white matter and pial surfaces.
// Voxels that are OUTSIDE in wmLabel and that are between the two surfaces become WM_CORTICAL_GM. Other voxels don't change.
// Parts of the surfaces that have no cortex, i.e., where cortexLabels is 0, are not used.
// Peaks have the length that they have on the white matter surface. When peaks is NULL, only wmLabel is changed.
bool extendSuperpeaksToGM(
    Image<int8_t>& wmLabel,
    Image<float>*  peaks,
    Surface&       wmSurf,
    Surface&       pialSurf,        // must have the same vertices and faces as wmSurf, i.e., only the coordinates can be different
    SurfaceField&  cortexLabels);   // vertex field of wmSurf

}
