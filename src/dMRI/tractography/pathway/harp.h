#pragma once

#include "base/nibr.h"
#include "pathway.h"

#include <array>
#include <cstdint>
#include <memory>
#include <string>

// HARP (Hierarchical Anatomical Refinement of Pathways) labels streamlines based on the regions they connect and their trajectories.
//
// The xact surface is prepared once. After that, streamlines are classified one at a time:
//
//   NIBR::Harp harp;
//   if (!harp.init("xact.vtk")) return;
//   NIBR::HarpClass label = harp.classify(streamline);
//
// classify() is meant for real-time use. It doesn't change the object, so many threads can call it at the same time for the same object.

namespace NIBR
{

    // The values are the same as those in the label files
    enum HarpClass : uint16_t {

        HARP_UNCLASSIFIED = 0,      // init() was not successful or the streamline has no points

        // L2 plausible: the two regions that the streamline connects
        HARP_L2_LN_GM___LN_GM = 1,
        HARP_L2_LN_GM___RN_GM,
        HARP_L2_LN_GM___L_SUB,
        HARP_L2_LN_GM___R_SUB,
        HARP_L2_LN_GM___CER_GM,
        HARP_L2_LN_GM___BS,
        HARP_L2_RN_GM___RN_GM,
        HARP_L2_RN_GM___L_SUB,
        HARP_L2_RN_GM___R_SUB,
        HARP_L2_RN_GM___CER_GM,
        HARP_L2_RN_GM___BS,
        HARP_L2_L_SUB___L_SUB,
        HARP_L2_L_SUB___R_SUB,
        HARP_L2_L_SUB___CER_GM,
        HARP_L2_L_SUB___BS,
        HARP_L2_R_SUB___R_SUB,
        HARP_L2_R_SUB___CER_GM,
        HARP_L2_R_SUB___BS,
        HARP_L2_CER_GM___CER_GM,
        HARP_L2_CER_GM___BS,
        HARP_L2_BS___BS,

        // L2 implausible: the trajectory doesn't fit the regions that the streamline connects
        HARP_L2_IMPLAUSIBLE_TRJ1,   // RN_GM - RN_GM, enters left  white matter
        HARP_L2_IMPLAUSIBLE_TRJ2,   // LN_GM - LN_GM, enters right white matter
        HARP_L2_IMPLAUSIBLE_TRJ3,   // LN_GM - BS,    enters right white matter
        HARP_L2_IMPLAUSIBLE_TRJ4,   // RN_GM - BS,    enters left  white matter
        HARP_L2_IMPLAUSIBLE_TRJ5,   // RN_GM - RN_GM, enters brain stem
        HARP_L2_IMPLAUSIBLE_TRJ6,   // LN_GM - LN_GM, enters brain stem
        HARP_L2_IMPLAUSIBLE_TRJ7,   // LN_GM - RN_GM, enters brain stem
        HARP_L2_IMPLAUSIBLE_TRJ8,   // BS - BS,       enters left  white matter
        HARP_L2_IMPLAUSIBLE_TRJ9,   // BS - BS,       enters right white matter
        HARP_L2_IMPLAUSIBLE_TRJ10,  // BS - BS,       enters cerebellar white matter

        // L1 implausible
        HARP_L1_IMPLAUSIBLE_CSF_ENTRY_AND_WM_TERMINATION,
        HARP_L1_IMPLAUSIBLE_CSF_ENTRY,
        HARP_L1_IMPLAUSIBLE_WM_TERMINATION
    };

    // The values are the same as those in the coarse label files.
    // Streamlines that are L1 plausible always get an L2 class, so HARP_L1_PLAUSIBLE is never returned.
    enum HarpCoarseClass : uint16_t {
        HARP_COARSE_UNCLASSIFIED = 0,
        HARP_L1_IMPLAUSIBLE      = 1,
        HARP_L1_PLAUSIBLE        = 2,
        HARP_L2_IMPLAUSIBLE      = 3,
        HARP_L2_PLAUSIBLE        = 4
    };

    HarpCoarseClass getHarpCoarseClass(HarpClass harpClass);
    std::string     getHarpClassName  (HarpClass harpClass);

    class Harp {

    public:

        Harp() = default;

        Harp(const Harp&)            = delete;
        Harp& operator=(const Harp&) = delete;

        // Prepares the regions using the combined surface created with prepXact. Returns false if there is an error.
        // This takes seconds and it is needed only once.
        bool init(std::string xactFname);                       // .vtk file that has the "xact" field
        bool init(Surface& xact, SurfaceField& xactLabels);     // xactLabels has the XactLabel values of vertices
        bool isReady() const {return ready;}

        // Classifies one streamline, which must be in the same space as the xact surface
        HarpClass classify(const Streamline& streamline) const;

    private:

        enum Region {LN_GM, RN_GM, L_SUB, R_SUB, CER_GM, BS, CSF, LN_WM, RN_WM, CER_WM, REGION_COUNT};

        // Regions are kept as rules of a pathway, so HARP does the same checks as tracking and filtering.
        // The type of the rule is not important here, because the pathway is not applied. Only its regions are used.
        bool addRegion(Region region, PathwayRule rule);
        bool isInside (Region region, const Point3D& p) const;
        bool isEntering(Region region, const Streamline& streamline) const;

        std::unique_ptr<Pathway>      regions;
        std::array<int, REGION_COUNT> ruleNo;       // -1 if the region is missing. These are never entered.

        bool ready{false};

    };

}
