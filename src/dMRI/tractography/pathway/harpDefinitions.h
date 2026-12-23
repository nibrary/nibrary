// HARP (Hierarchical Anatomical Refinement of Pathways): anatomical regions, and the rules that find implausible streamlines.
// Leserri S, Rockland KS, Aydogan DB, "HARP: Hierarchical Anatomical Refinement of Pathways for Whole-Brain Tractography", 2026.
//
// To add a region or a rule, add a row below. Nothing else needs to change.
//
//
// HARP_REGION(name, number, can end, description)
//
//   Regions can have up to 8 levels, but only 5 in surfaces, which have 32-bit integers. The name and the number both include the parent, i.e. the region that this region is in:
//
//      SUB           3        level 1, 1-9
//      L_SUB         301      in SUB,   100 x 3   + (1-99)
//      THAL_L_SUB    30101    in L_SUB, 100 x 301 + (1-99)
//
//   Labels of streamlines are made from the numbers, so never change or reuse a number. 99999 is reserved.
//   "can end" is not inherited, e.g. streamlines can end in DCN_CER_WM but not in CER_WM.
//
//
// HARP_RULE(number, name, conditions, description)
//
//   A streamline is implausible if all the conditions are true. The number must be below 1000, and never changed or reused.
//
//      CONNECTS(A, B)             One end is in A and the other is in B
//      ENDS_IN(A, B, ...)         At least one end is in any of these
//      ENTERS(A, B, ...)          Enters any of these, or starts or ends there
//      DOES_NOT_ENTER(A, B, ...)  Enters none of these
//      STAYS_IN(A, B, ...)        All of the streamline is inside one of these
//      CANT_END                   Has an end in a region with "can end" = NO. Ends that are not in any region are kept.
//
//   Regions include their parts. Rules are skipped if the segmentation doesn't have their regions.
//   Rules are checked level by level, where the level of a rule is the level of its finest region.
//   Streamlines that are implausible at a level are not checked at the next levels.
//
//
// LABELS OF STREAMLINES
//
//   Each label has two numbers:
//
//   Plausible:    numbers of the regions at the two ends, smaller number first, and 99999 for an unknown end. e.g. LN_GM - BS is 4, 201
//   Implausible:  minus the numbers of the broken rules, smaller number first, and 0 if there is only one. e.g. trj1 is -4, 0 and trj1+trj5 is -4, -8
//                 Only the first two are used if there are more.
//   Not checked:  0, 0


// This file is included several times, so it must not have "#pragma once"
#ifndef HARP_REGION
#define HARP_REGION(...)
#endif
#ifndef HARP_RULE
#define HARP_RULE(...)
#endif
#ifndef HARP_END_PRIORITY
#define HARP_END_PRIORITY(...)
#endif


// ---------------------------------------- REGIONS (Figure 1 in the paper) ----------------------------------------

// Level 1: tissue types
//             name    number  can end  description
HARP_REGION(      BG,       1,     YES, "background, i.e. outside of the brain")      // e.g. optic and cranial nerves end here
HARP_REGION(      GM,       2,     YES, "gray matter")
HARP_REGION(     SUB,       3,     YES, "subcortical gray matter")
HARP_REGION(      BS,       4,     YES, "brain stem")
HARP_REGION(      WM,       5,      NO, "white matter")
HARP_REGION(     CSF,       6,      NO, "cerebrospinal fluid")
HARP_REGION(     ABN,       7,     YES, "abnormality")                                // e.g. a tumor
HARP_REGION(     OTH,       8,     YES, "other")                                      // e.g. vascular space, DBS electrodes etc. can be added here

// Level 2: parts of the tissues. BG, BS, CSF, ABN and OTH don't have parts yet, so they stay the same at this level.
//             name    number  can end  description
HARP_REGION(   LN_GM,     201,     YES, "left neocortical gray matter")
HARP_REGION(   RN_GM,     202,     YES, "right neocortical gray matter")
HARP_REGION(  CER_GM,     203,     YES, "cerebellar gray matter")
HARP_REGION(   L_SUB,     301,     YES, "left subcortex")
HARP_REGION(   R_SUB,     302,     YES, "right subcortex")
HARP_REGION(   LN_WM,     501,      NO, "left neocortical white matter")
HARP_REGION(   RN_WM,     502,      NO, "right neocortical white matter")
HARP_REGION(  CER_WM,     503,      NO, "cerebellar white matter")

// Level 3: finer parts
//               name    number  can end  description
HARP_REGION(DCN_CER_WM,   50301,     YES, "deep cerebellar nuclei")


// ---------------------------------------- RULES (Section 2.2 in the paper) ----------------------------------------

//        number   name   conditions                                                                  description

// Level 0: this is checked together with level 1
HARP_RULE(     1,  MASK,  CONNECTS(BG, BG), STAYS_IN(BG),                                             "has both ends outside of the brain mask and never enters the brain")

// Level 1: rules that exist in ACT (anatomically constrained tractography)
HARP_RULE(     2,   CSF,  ENTERS(CSF),                                                                "enters cerebrospinal fluid")
HARP_RULE(     3,   END,  CANT_END,                                                                   "has an end where streamlines can't end, e.g. in white matter")

// Level 2: associations, projections and commissural fibers that take an unexpected path
HARP_RULE(     4,  trj1,  CONNECTS(RN_GM, RN_GM), ENTERS(LN_WM),                                      "right association that crosses the left hemisphere")
HARP_RULE(     5,  trj2,  CONNECTS(LN_GM, LN_GM), ENTERS(RN_WM),                                      "left association that crosses the right hemisphere")
HARP_RULE(     6,  trj3,  CONNECTS(LN_GM, BS), ENTERS(RN_WM),                                         "left projection that crosses the right hemisphere")
HARP_RULE(     7,  trj4,  CONNECTS(RN_GM, BS), ENTERS(LN_WM),                                         "right projection that crosses the left hemisphere")
HARP_RULE(     8,  trj5,  CONNECTS(RN_GM, RN_GM), ENTERS(BS),                                         "right association that crosses the brain stem")
HARP_RULE(     9,  trj6,  CONNECTS(LN_GM, LN_GM), ENTERS(BS),                                         "left association that crosses the brain stem")
HARP_RULE(    10,  trj7,  CONNECTS(LN_GM, RN_GM), ENTERS(BS),                                         "commissural fiber that crosses the brain stem")

// Level 2: brain stem connections that take long courses through other areas
HARP_RULE(    11,  trj8,  CONNECTS(BS, BS), ENTERS(LN_WM),                                            "brain stem connection that crosses the left cortical white matter")
HARP_RULE(    12,  trj9,  CONNECTS(BS, BS), ENTERS(RN_WM),                                            "brain stem connection that crosses the right cortical white matter")
HARP_RULE(    13, trj10,  CONNECTS(BS, BS), ENTERS(CER_WM),                                           "brain stem connection that crosses the cerebellar white matter")

// Level 3: these are not in the paper
HARP_RULE(    14, trj11,  ENDS_IN(LN_GM, RN_GM), ENTERS(DCN_CER_WM), DOES_NOT_ENTER(SUB),             "neocortical connection that crosses the deep cerebellar nuclei but not the subcortex")


// ---------------------------------------- PRIORITY OF ENDS (Appendix in the paper) ----------------------------------------

// If an end is in several regions, the first one here is used. Parts have the priority of their parent, unless they are also listed.
// Regions that are not here have the lowest priority.
HARP_END_PRIORITY(LN_GM)
HARP_END_PRIORITY(RN_GM)
HARP_END_PRIORITY(L_SUB)
HARP_END_PRIORITY(R_SUB)
HARP_END_PRIORITY(CER_GM)
HARP_END_PRIORITY(DCN_CER_WM)
HARP_END_PRIORITY(GM)
HARP_END_PRIORITY(SUB)
HARP_END_PRIORITY(BS)
HARP_END_PRIORITY(ABN)
HARP_END_PRIORITY(OTH)
HARP_END_PRIORITY(BG)


#undef HARP_REGION
#undef HARP_RULE
#undef HARP_END_PRIORITY
