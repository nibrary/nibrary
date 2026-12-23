#pragma once

#include "base/nibr.h"
#include "image/image.h"
#include "surface/surface.h"

#include <string>

// These prepare the segmentation for HARP from a FreeSurfer folder. Values are the region numbers in harpDefinitions.h.

namespace NIBR {

// Uses mri/aparc+aseg.mgz. Everything outside of the segmentation is BG.
// ABN replaces all regions except GM, SUB and BS. Voxels with unknown FreeSurfer labels are 0.
bool prepHarpL1img(Image<int>& out, const std::string& fsPath, const Surface* abnormality = nullptr);
bool prepHarpL2img(Image<int>& out, const std::string& fsPath, const Surface* abnormality = nullptr);

struct HarpSurfOptions {
    std::string    fslFirstFolder{""};          // If given, SUB and BS are from FSL FIRST
    const Surface* abnormality{nullptr};
    float          cereDistThresh{0.5f};        // Distance from the brain stem to separate the cerebellar white matter [mm]
    float          enlargeBrainStem{5.0f};      // Shrinks if negative [mm]
    float          meanFaceArea{0.25f};         // [mm^2]
};

// All regions are closed. They are in one surface with the integer vertex field "harp".
bool prepHarpL1surf(Surface& out, const std::string& fsPath, const HarpSurfOptions& options = HarpSurfOptions());
bool prepHarpL2surf(Surface& out, const std::string& fsPath, const HarpSurfOptions& options = HarpSurfOptions());

}
