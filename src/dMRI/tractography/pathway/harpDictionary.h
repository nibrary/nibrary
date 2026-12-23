#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

// Regions and rules are defined in harpDefinitions.h

namespace NIBR
{

    enum class HarpRegion : int64_t {

        NONE    = 0,
        ANY     = 0,
        UNKNOWN = 99999,    // Not in any region

        #define HARP_REGION(name, number, canEnd, description) name = number,
        #include "harpDefinitions.h"

    };

    constexpr int HARP_MAX_LEVEL = 8;

    // The hierarchy is in the numbers, e.g. 30101 is in 301, which is in 3
    constexpr int        getHarpLevel (HarpRegion r) {return (int64_t(r) < 100) ? 1 : 1 + getHarpLevel(HarpRegion(int64_t(r)/100));}
    constexpr HarpRegion getHarpTissue(HarpRegion r) {return (int64_t(r) < 100) ? r : getHarpTissue(HarpRegion(int64_t(r)/100));}      // Level 1 region

    // Regions are also a part of themselves and ANY
    constexpr bool isHarpPartOf(HarpRegion region, HarpRegion whole)
    {
        if ((region == whole) || (whole == HarpRegion::ANY)) return true;
        return (region != HarpRegion::UNKNOWN) && (region > whole) && isHarpPartOf(HarpRegion(int64_t(region)/100), whole);
    }

    struct HarpRegionInfo {
        HarpRegion  region;
        std::string name;
        bool        canEnd;
        std::string description;
    };

    enum class HarpCheck {CONNECTS, ENDS_IN, ENTERS, DOES_NOT_ENTER, STAYS_IN, CANT_END};

    struct HarpCondition {
        HarpCheck               check;
        std::vector<HarpRegion> regions;
    };

    struct HarpRule {
        int                        no;
        std::string                name;
        std::vector<HarpCondition> conditions;
        std::string                description;
        int                        level;
    };

    // Two ends, or two broken rules with negative numbers. See harpDefinitions.h.
    using HarpLabel = std::array<int64_t, 2>;

    constexpr HarpLabel HARP_NOT_CHECKED = {{0, 0}};
    constexpr int       HARP_RULE_LIMIT  = 1000;        // Rule numbers must be smaller

    HarpLabel getHarpLabel(HarpRegion end1, HarpRegion end2);
    HarpLabel getHarpLabel(std::vector<int> brokenRules);

    struct HarpDictionary {

        std::vector<HarpRegionInfo> regions;
        std::vector<HarpRule>       rules;
        std::vector<HarpRegion>     endPriority;

        const HarpRegionInfo* find(HarpRegion region) const;        // nullptr if there is no such region

        bool        canEnd      (HarpRegion region) const {const auto* r = find(region); return r && r->canEnd;}
        std::string getName     (HarpRegion region) const {const auto* r = find(region); return r ? r->name : "UNKNOWN";}
        std::string getLabelName(HarpLabel label)   const;          // e.g. LN_GM___BS or trj1+trj5

        bool isValid() const;                                       // Finds the mistakes in harpDefinitions.h

    };

    const HarpDictionary& getHarpDictionary();

}
