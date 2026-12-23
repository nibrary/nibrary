#include "prepHarp.h"
#include "dMRI/tractography/pathway/harpDictionary.h"
#include "surface/surface2imageMapper.h"
#include "surface/surface_make.h"
#include "surface/surface_operators.h"

#include <array>
#include <map>
#include <vector>

using namespace NIBR;

static bool isWmWithoutSide(int fsLabel)
{
    return (fsLabel == 77) || ((fsLabel >= 251) && (fsLabel <= 255));   // WM hypointensities, corpus callosum
}

static HarpRegion getRegion(int fsLabel)
{
    switch (fsLabel) {

        case  0:                                // Unknown
        case 85:                                // Optic chiasm
            return HarpRegion::BG;

        case  2: case 78:                       // White matter, WM hypointensities
            return HarpRegion::LN_WM;
        case 41: case 79:
            return HarpRegion::RN_WM;

        case  3: return HarpRegion::LN_GM;      // Cortex without a parcel
        case 42: return HarpRegion::RN_GM;

        case 7: case 46: return HarpRegion::CER_WM;
        case 8: case 47: return HarpRegion::CER_GM;

        // Thalamus, caudate, putamen, pallidum, hippocampus, amygdala, accumbens, ventral diencephalon
        case 10: case 11: case 12: case 13: case 17: case 18: case 26: case 28:
            return HarpRegion::L_SUB;
        case 49: case 50: case 51: case 52: case 53: case 54: case 58: case 60:
            return HarpRegion::R_SUB;

        case 16: return HarpRegion::BS;

        // Lateral ventricles, their inferior parts, choroid plexus, 3rd, 4th and 5th ventricles, CSF
        case 4: case 5: case 31: case 43: case 44: case 63: case 14: case 15: case 72: case 24:
            return HarpRegion::CSF;

        case 30: case 62: case 80:              // Vessels, non-WM hypointensities
            return HarpRegion::OTH;
    }

    if ((fsLabel >= 1000) && (fsLabel < 1036)) return HarpRegion::LN_GM;    // Cortical parcels
    if ((fsLabel >= 2000) && (fsLabel < 2036)) return HarpRegion::RN_GM;

    return HarpRegion::NONE;
}

// Uses the side of the nearest white matter, by growing both sides at the same speed
static bool addSides(Image<int>& img, const std::vector<int64_t>& noSide)
{
    if (noSide.empty()) return true;

    const int WAITING = -1;
    std::vector<int>     side(img.numel, 0);
    std::vector<int64_t> queue;

    for (int64_t n = 0; n < img.numel; n++) {
        if ((img.data[n] != int(HarpRegion::LN_WM)) && (img.data[n] != int(HarpRegion::RN_WM))) continue;
        side[n] = img.data[n];
        queue.push_back(n);
    }

    if (queue.empty()) {
        disp(MSG_ERROR,"There is no left or right white matter in the FreeSurfer segmentation");
        return false;
    }

    for (int64_t n : noSide) side[n] = WAITING;
    std::size_t waiting = noSide.size();

    for (std::size_t q = 0; (q < queue.size()) && (waiting > 0); q++) {
        int64_t i, j, k;
        img.ind2sub(queue[q], i, j, k);
        for (const auto& d : {std::array<int,3>{-1,0,0}, {1,0,0}, {0,-1,0}, {0,1,0}, {0,0,-1}, {0,0,1}}) {
            if (!img.isInside(i+d[0], j+d[1], k+d[2])) continue;
            const int64_t m = img.sub2ind(i+d[0], j+d[1], k+d[2]);
            if (side[m] > 0) continue;
            if (side[m] == WAITING) waiting--;
            side[m] = side[queue[q]];
            queue.push_back(m);
        }
    }

    for (int64_t n : noSide) img.data[n] = side[n];
    return true;
}

static bool addAbnormality(Image<int>& img, const Surface& abnormality)
{
    Surface surf = surfMakeItSingleClosed(abnormality);
    surf         = surfMakeItWatertight(surf);
    if (surf.nv == 0) {
        disp(MSG_ERROR,"Failed at generating a closed abnormality surface");
        return false;
    }

    Image<bool> mask;
    mask.createFromTemplate(img, true);
    if (!mapSurface2Image(&surf, &mask, 0, NULL, NULL, MASK)) return false;

    bool isAdded = false;
    for (int64_t n = 0; n < img.numel; n++) {
        const HarpRegion tissue = getHarpTissue(HarpRegion(img.data[n]));
        if (!mask.data[n] || (tissue == HarpRegion::GM) || (tissue == HarpRegion::SUB) || (tissue == HarpRegion::BS)) continue;
        img.data[n] = int(HarpRegion::ABN);
        isAdded     = true;
    }

    if (!isAdded) disp(MSG_WARN,"The abnormality doesn't have any voxels outside of gray matter, subcortex and brain stem");
    return true;
}

bool NIBR::prepHarpL2img(Image<int>& out, const std::string& fsPath, const Surface* abnormality)
{
    const std::string fname = fsPath + "/mri/aparc+aseg.mgz";
    if (!existsFile(fname)) {
        disp(MSG_ERROR,"%s was not found", fname.c_str());
        return false;
    }

    Image<int> aseg(fname);
    if (!aseg.read() || (aseg.getDimension() != 3)) {
        disp(MSG_ERROR,"Failed to read %s", fname.c_str());
        return false;
    }

    out.createFromTemplate(aseg, true);

    std::vector<int64_t> noSide;
    std::map<int, int>   unknown;       // {FreeSurfer label, number of voxels}
    bool                 hasBrain = false;

    for (int64_t n = 0; n < aseg.numel; n++) {
        const HarpRegion region = getRegion(aseg.data[n]);
        out.data[n] = int(region);
        if (isWmWithoutSide(aseg.data[n]))    noSide.push_back(n);
        else if (region == HarpRegion::NONE)  unknown[aseg.data[n]]++;
        else if (region != HarpRegion::BG)    hasBrain = true;
    }

    if (!hasBrain) {
        disp(MSG_ERROR,"The FreeSurfer segmentation doesn't have any of the regions needed for HARP");
        return false;
    }

    for (const auto& [fsLabel, count] : unknown) disp(MSG_WARN,"FreeSurfer label %d is not in any HARP region (%d voxels)", fsLabel, count);

    return addSides(out, noSide) && ((abnormality == nullptr) || (abnormality->nv == 0) || addAbnormality(out, *abnormality));
}

bool NIBR::prepHarpL1img(Image<int>& out, const std::string& fsPath, const Surface* abnormality)
{
    if (!prepHarpL2img(out, fsPath, abnormality)) return false;
    for (int64_t n = 0; n < out.numel; n++) out.data[n] = int(getHarpTissue(HarpRegion(out.data[n])));
    return true;
}
