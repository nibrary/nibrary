#pragma once

#include "base/nibr.h"
#include "dMRI/tractography/io/tractogramReader.h"
#include "surface/surface2imageMapper.h"
#include "surface/findSegmentTriangleIntersection.h"
#include "dMRI/tractography/mappers/tractogram2imageMapper.h"

namespace NIBR
{

    struct streamline2faceMap {
        int   index;
        float p[3];
        float dir[3];
        float angle;
    };

    void tractogram2surfaceMapper(NIBR::TractogramReader* tractogram, NIBR::Surface* surf, std::vector<std::vector<streamline2faceMap>>& mapping, bool mapOnce);

    // Values of the faces as [dimension][face], using the output of tractogram2surfaceMapper with mapOnce = true. Empty if the feature is unknown.
    //   streamlineCount
    //   streamlineDensity     streamlines per mm2
    //   contactAngle          mean angle in degrees: 90 is straight through the face, and 0 is for faces without streamlines
    //   contactDirection      x, y and z components, scaled so that the largest value on the surface is 1
    std::vector<std::vector<float>> getFaceFeature(NIBR::Surface* surf, const std::vector<std::vector<streamline2faceMap>>& mapping, const std::string& feature);

}

