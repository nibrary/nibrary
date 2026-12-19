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

bool superpeaks(
    Image<int8_t>& wmLabel,
    Image<double>& solution,
    Image<float>&  peaks);

}
