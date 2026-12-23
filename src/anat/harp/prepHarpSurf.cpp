#include "prepHarp.h"
#include "anat/anatSurf.h"
#include "dMRI/tractography/pathway/harpDictionary.h"
#include "surface/surface_make.h"
#include "surface/surface_operators.h"

#include <map>
#include <vector>

using namespace NIBR;

static bool fail(const std::string& msg)
{
    disp(MSG_ERROR,"%s", msg.c_str());
    return false;
}

static bool hasAllFiles(const std::string& fsPath)
{
    bool foundAll = true;
    for (const char* f : {"/mri/aparc+aseg.mgz", "/mri/orig.mgz", "/surf/lh.white", "/surf/rh.white", "/surf/lh.pial", "/surf/rh.pial", "/label/lh.aparc.annot", "/label/rh.aparc.annot"})
        if (!existsFile(fsPath + f)) foundAll = fail(fsPath + f + " was not found");
    return foundAll;
}

static void clearFields(Surface& surf)
{
    for (auto& field : surf.fields) surf.clearField(field);
    surf.fields.clear();
}

static Surface selectLabel(Surface& surf, int fieldNo, int label)
{
    Surface out;
    selectVertices(&out, &surf, &surf.fields[fieldNo], label);
    return out;
}

// Gray matter is between the pial and white matter surfaces
static Surface makeNeocortex(Surface& white, Surface& pial, int side)
{
    Surface openWhite, openPial;
    selectVertices(&openWhite, &white, &white.fields[1]);       // Only the vertices with a FreeSurfer label
    selectVertices(&openPial,  &pial,  &pial.fields[1]);
    openWhite = selectLabel(openWhite, 0, side);
    openPial  = selectLabel(openPial,  0, side);
    openWhite.flipNormalsOfFaces();
    return surfGlueBoundaries(openPial, openWhite);
}

static bool prepRegions(std::map<HarpRegion, Surface>& out, const std::string& fsPath, const HarpSurfOptions& options)
{
    using R = HarpRegion;

    if (!hasAllFiles(fsPath)) return false;

    Image<int> aseg(fsPath + "/mri/aparc+aseg.mgz");
    if (!aseg.read()) return fail("Failed to read " + aseg.filePath);

    const float area   = options.meanFaceArea;
    const bool  useFsl = !options.fslFirstFolder.empty();

    auto add = [&](R region, Surface surf, bool remesh, bool keepOnlyOneComponent) {
        const std::string name = getHarpDictionary().getName(region);
        disp(MSG_INFO,"Finalizing and verifying %s", name.c_str());

        clearFields(surf);
        if (remesh && (area != 0)) {
            surf.calcArea();
            surf = surfRemesh(surf, surf.area/area*0.5f, 1, 0);
        }
        if (keepOnlyOneComponent) surf = surfMakeItSingleClosed(surf);
        surf = surfMakeItWatertight(surf);
        clearFields(surf);
        out[region] = surf;
        return (surf.nv > 0) || fail("Failed at generating a closed surface for " + name);
    };

    // {closed white matter, closed pial}, fields are {side, FreeSurfer label}, and sides are 1: left, 2: right
    std::vector<Surface> cortex = fsReconall2CorticalSurf(fsPath);
    if ((cortex.size() < 2) || (cortex[0].nv == 0) || (cortex[1].nv == 0)) return fail("Failed to prepare the cortical surfaces");
    for (const auto& [side, region] : {std::make_pair(1, R::LN_WM), std::make_pair(2, R::RN_WM)})
        if (!add(region, selectLabel(cortex[0], 0, side), true, true)) return false;
    for (const auto& [side, region] : {std::make_pair(1, R::LN_GM), std::make_pair(2, R::RN_GM)})
        if (!add(region, makeNeocortex(cortex[0], cortex[1], side), true, true)) return false;

    Surface sub = useFsl ? fslFirst2SubcortexSurf(options.fslFirstFolder, area, true) : fsAseg2SubcortexSurf(aseg, area, true);
    if ((sub.nv == 0) || sub.fields.empty()) return fail("Failed to prepare the subcortical surfaces");
    if (!add(R::L_SUB, selectLabel(sub, 0, 1), useFsl, false) || !add(R::R_SUB, selectLabel(sub, 0, 2), useFsl, false)) return false;

    if (!add(R::CSF, fsAseg2CSFSurf(aseg, area), false, false)) return false;

    // {closed mask, open mask, closed white matter, open white matter}
    std::vector<Surface> cerebellum = fsAseg2CerebellumSurf(aseg, options.cereDistThresh, area);
    if (cerebellum.size() < 4) return fail("Failed to prepare the cerebellar surfaces");
    cerebellum[3].flipNormalsOfFaces();
    if (!add(R::CER_WM, cerebellum[2], false, true) || !add(R::CER_GM, surfGlueBoundaries(cerebellum[1], cerebellum[3]), false, true)) return false;

    const int FS_BRAINSTEM = 16;
    Surface brainStem = useFsl ? fslFirst2BrainstemSurf(options.fslFirstFolder, 0) : fsAseg2Surf(aseg, FS_BRAINSTEM, 0);
    if (brainStem.nv == 0) return fail("Failed to prepare the brain stem surface");
    if (!add(R::BS, surfGrow(brainStem, 1, options.enlargeBrainStem), true, false)) return false;

    if ((options.abnormality != nullptr) && (options.abnormality->nv > 0) && !add(R::ABN, *options.abnormality, false, true)) return false;

    return add(R::BG, fsAseg2BgSurf(aseg, out[R::BS], area), false, false);
}

static bool prepHarpSurf(Surface& out, const std::string& fsPath, const HarpSurfOptions& options, int level)
{
    std::map<HarpRegion, Surface> parts;
    if (!prepRegions(parts, fsPath, options)) return false;

    Surface          combined;
    std::vector<int> numbers;
    for (const auto& [region, surf] : parts) {
        combined = surfMerge(combined, surf);
        numbers.insert(numbers.end(), surf.nv, int((level == 1) ? getHarpTissue(region) : region));
    }

    out = combined;
    out.fields.push_back(out.makeVertField("harp", numbers));
    return true;
}

bool NIBR::prepHarpL1surf(Surface& out, const std::string& fsPath, const HarpSurfOptions& options) {return prepHarpSurf(out, fsPath, options, 1);}
bool NIBR::prepHarpL2surf(Surface& out, const std::string& fsPath, const HarpSurfOptions& options) {return prepHarpSurf(out, fsPath, options, 2);}
