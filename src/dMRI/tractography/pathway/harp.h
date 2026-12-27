#pragma once

#include "base/nibr.h"
#include "harpDictionary.h"
#include "harpSegmentation.h"

#include <array>
#include <string>
#include <vector>

// Finds anatomically implausible streamlines, using the regions and rules in harpDefinitions.h
//
//   Harp harp;
//   if (!harp.init("harp_L2.vtk")) return;              // Surface or image created with prepHarp
//   HarpResult result = harp.evaluate(streamline);      // Can be called by many threads at the same time

namespace NIBR
{

    struct HarpResult {

        int                       level{0};         // Last level that was checked. 0 if the streamline is empty.
        std::array<HarpRegion, 2> ends{{HarpRegion::UNKNOWN, HarpRegion::UNKNOWN}};
        std::vector<int>          brokenRules;      // Rule numbers

        bool      isPlausible()    const {return (level > 0) && brokenRules.empty();}
        HarpLabel getLabel()       const {return isPlausible() ? getHarpLabel(ends[0], ends[1]) : getHarpLabel(brokenRules);}
        int       getCoarseLabel() const {return brokenRules.empty() ? level : -level;}

    };

    class Harp {

    public:

        bool init(const std::string& fname, bool fastInsideTest = false);   // Keeps the selected classes. See Surface::useFastInsideTest.
        bool isReady() const {return !usedRules.empty();}
        void clear()         {*this = Harp();}

        HarpResult evaluate(const Streamline& streamline) const;

        // Checks only the rules that don't need the other end. The last point is an end if hasEnded is true.
        HarpResult evaluateUnfinished(const Streamline& streamline, bool hasEnded) const;

        int                          getLevel()     const {return isReady() ? usedRules.back().level : 0;}
        const std::vector<HarpRule>& getUsedRules() const {return usedRules;}       // Rules that can be checked with this segmentation
        std::vector<HarpLabel>       getPossibleLabels() const;                     // Labels with several broken rules are not included

        // Comma separated list of the streamlines to keep, e.g. "LN_GM-BS,trj1":
        //   plausible (default), implausible, all
        //   region-region    Plausible connections, e.g. GM-BS includes LN_GM-BS. Regions can also be ANY and UNKNOWN.
        //   name of a rule   Implausible streamlines that break this rule
        bool        setClassesToKeep(const std::string& list);
        std::string getClassesToKeep() const {return classesToKeep;}
        bool        isKept(const HarpResult& result) const;

    private:

        using Ends = std::array<HarpRegion, 2>;

        bool       canCheck(const HarpCondition& condition) const;
        bool       isTrue  (const HarpCondition& condition, const Streamline& streamline, const Ends& ends) const;
        HarpRegion findEnd (const Point3D& p) const;
        bool       isWrongEnd(HarpRegion end, const Point3D& p) const;

        HarpSegmentation        segmentation;
        std::vector<HarpRule>   usedRules;          // Ordered by level
        std::vector<HarpRegion> endRegions;         // Ordered by priority
        std::vector<HarpRegion> notEndRegions;

        std::string             classesToKeep{"plausible"};
        std::vector<Ends>       connectionsToKeep{{{HarpRegion::ANY, HarpRegion::ANY}}};
        std::vector<int>        rulesToKeep;

    };

}
