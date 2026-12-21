#include "harp.h"
#include "anat/xact/prepXact.h"
#include "surface/surface_operators.h"

using namespace NIBR;

HarpCoarseClass NIBR::getHarpCoarseClass(HarpClass harpClass)
{
    if (harpClass == HARP_UNCLASSIFIED)                                 return HARP_COARSE_UNCLASSIFIED;
    if (harpClass <= HARP_L2_BS___BS)                                   return HARP_L2_PLAUSIBLE;
    if (harpClass <= HARP_L2_IMPLAUSIBLE_TRJ10)                         return HARP_L2_IMPLAUSIBLE;
    if (harpClass <= HARP_L1_IMPLAUSIBLE_WM_TERMINATION)                return HARP_L1_IMPLAUSIBLE;
    return HARP_COARSE_UNCLASSIFIED;
}

std::string NIBR::getHarpClassName(HarpClass harpClass)
{
    static const char* names[] = {
        "unclassified",
        "L2_LN_GM___LN_GM",
        "L2_LN_GM___RN_GM",
        "L2_LN_GM___L_SUB",
        "L2_LN_GM___R_SUB",
        "L2_LN_GM___CER_GM",
        "L2_LN_GM___BS",
        "L2_RN_GM___RN_GM",
        "L2_RN_GM___L_SUB",
        "L2_RN_GM___R_SUB",
        "L2_RN_GM___CER_GM",
        "L2_RN_GM___BS",
        "L2_L_SUB___L_SUB",
        "L2_L_SUB___R_SUB",
        "L2_L_SUB___CER_GM",
        "L2_L_SUB___BS",
        "L2_R_SUB___R_SUB",
        "L2_R_SUB___CER_GM",
        "L2_R_SUB___BS",
        "L2_CER_GM___CER_GM",
        "L2_CER_GM___BS",
        "L2_BS___BS",
        "L2_implausible_trj1",
        "L2_implausible_trj2",
        "L2_implausible_trj3",
        "L2_implausible_trj4",
        "L2_implausible_trj5",
        "L2_implausible_trj6",
        "L2_implausible_trj7",
        "L2_implausible_trj8",
        "L2_implausible_trj9",
        "L2_implausible_trj10",
        "L1_implausible_CSF_entry_and_WM_termination",
        "L1_implausible_CSF_entry",
        "L1_implausible_WM_termination"
    };

    return (harpClass <= HARP_L1_IMPLAUSIBLE_WM_TERMINATION) ? names[harpClass] : names[0];
}

bool Harp::init(std::string xactFname)
{
    ready = false;

    Surface xact(xactFname);

    if (xact.extension != "vtk") {
        disp(MSG_ERROR,"The xact surface must be a .vtk file: %s", xactFname.c_str());
        return false;
    }

    if (!xact.readMesh() || (xact.nv < 1)) {
        disp(MSG_ERROR,"Can't read the xact surface: %s", xactFname.c_str());
        return false;
    }

    SurfaceField labels = xact.readField("xact");

    const bool success = init(xact, labels);

    xact.clearField(labels);

    return success;
}

bool Harp::init(Surface& xact, SurfaceField& xactLabels)
{
    ready = false;

    if ((xactLabels.owner != VERTEX) || (xactLabels.idata == NULL)) {
        disp(MSG_ERROR,"The xact surface must have an integer field named \"xact\", which has the labels of vertices");
        return false;
    }

    regions = std::make_unique<Pathway>();
    regions->enableTracking(false);
    ruleNo.fill(-1);

    struct XactRegion {Region region; XactLabel label; const char* name;};

    const XactRegion xactRegions[] = {
        {LN_GM,  XactLabel::L_GM,   "left gray matter"},
        {RN_GM,  XactLabel::R_GM,   "right gray matter"},
        {L_SUB,  XactLabel::L_SUB,  "left subcortical"},
        {R_SUB,  XactLabel::R_SUB,  "right subcortical"},
        {CER_GM, XactLabel::CER_GM, "cerebellar gray matter"},
        {BS,     XactLabel::BS,     "brain stem"},
        {CSF,    XactLabel::CSF,    "cerebrospinal fluid"},
        {LN_WM,  XactLabel::L_WM,   "left white matter"},
        {RN_WM,  XactLabel::R_WM,   "right white matter"},
        {CER_WM, XactLabel::CER_WM, "cerebellar white matter"}
    };

    for (const auto& r : xactRegions) {

        auto surf = std::make_unique<Surface>();
        selectVertices(surf.get(), &xact, &xactLabels, r.label);

        if (surf->nf < 1) {
            disp(MSG_WARN,"The xact surface does not have the region: %s", r.name);
            continue;
        }

        PathwayRule rule;
        rule.src                      = surf_src;
        rule.surfaceSource            = std::string("xact - ") + r.name;
        rule.surfaceUseDim            = surf_useDim_3D;
        rule.surfaceDiscretizationRes = 1;
        rule.surfSrc                  = surf.release(); // The pathway deletes it

        if (!addRegion(r.region, rule)) {
            disp(MSG_ERROR,"Can't prepare the region: %s", r.name);
            return false;
        }
    }

    if (regions->prules.empty()) {
        disp(MSG_ERROR,"The xact surface does not have any of the regions needed for HARP");
        return false;
    }

    ready = true;
    return true;
}

bool Harp::addRegion(Region region, PathwayRule rule)
{
    rule.type = req_entry;
    rule.side = either;
    if (!regions->add(rule)) return false;
    ruleNo[region] = int(regions->prules.size()) - 1;
    return true;
}

bool Harp::isInside(Region region, const Point3D& p) const
{
    if (ruleNo[region] < 0) return false;
    Point3D point = p;
    return regions->isPointInsideRule(point.data(), ruleNo[region]);
}

bool Harp::isEntering(Region region, const Streamline& streamline) const
{
    return (ruleNo[region] >= 0) && regions->isStreamlineEntering(streamline, ruleNo[region]);
}

HarpClass Harp::classify(const Streamline& streamline) const
{
    if (!ready || streamline.empty()) return HARP_UNCLASSIFIED;

    // Find the regions at the ends. A streamline can match several pairs of regions because of segmentation errors. The first one is used.
    // Regions are checked only when they are needed.
    const Region endRegions[] = {LN_GM, RN_GM, L_SUB, R_SUB, CER_GM, BS};    // Same order as in HarpClass
    const int    regionCount  = 6;
    int8_t begInside[regionCount] = {-1,-1,-1,-1,-1,-1};
    int8_t endInside[regionCount] = {-1,-1,-1,-1,-1,-1};

    auto begIsIn = [&](int r)->bool {if (begInside[r] < 0) begInside[r] = isInside(endRegions[r], streamline.front()); return begInside[r];};
    auto endIsIn = [&](int r)->bool {if (endInside[r] < 0) endInside[r] = isInside(endRegions[r], streamline.back());  return endInside[r];};

    int connection = HARP_UNCLASSIFIED;
    int pair       = HARP_L2_LN_GM___LN_GM;

    for (int i = 0; (i < regionCount) && (connection == HARP_UNCLASSIFIED); i++)
        for (int j = i; j < regionCount; j++, pair++)
            if ((begIsIn(i) && endIsIn(j)) || (endIsIn(i) && begIsIn(j))) {
                connection = pair;
                break;
            }

    // L1 classes
    const bool entersCSF = isEntering(CSF, streamline);

    if (connection == HARP_UNCLASSIFIED) return entersCSF ? HARP_L1_IMPLAUSIBLE_CSF_ENTRY_AND_WM_TERMINATION : HARP_L1_IMPLAUSIBLE_WM_TERMINATION;
    if (entersCSF)                       return HARP_L1_IMPLAUSIBLE_CSF_ENTRY;

    // L2 classes
    switch (connection) {

        case HARP_L2_RN_GM___RN_GM:
            if (isEntering(LN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ1;
            if (isEntering(BS, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ5;
            break;

        case HARP_L2_LN_GM___LN_GM:
            if (isEntering(RN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ2;
            if (isEntering(BS, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ6;
            break;

        case HARP_L2_LN_GM___BS:
            if (isEntering(RN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ3;
            break;

        case HARP_L2_RN_GM___BS:
            if (isEntering(LN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ4;
            break;

        case HARP_L2_LN_GM___RN_GM:
            if (isEntering(BS, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ7;
            break;

        case HARP_L2_BS___BS:
            if (isEntering(LN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ8;
            if (isEntering(RN_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ9;
            if (isEntering(CER_WM, streamline)) return HARP_L2_IMPLAUSIBLE_TRJ10;
            break;

        default:
            break;
    }

    return HarpClass(connection);
}
