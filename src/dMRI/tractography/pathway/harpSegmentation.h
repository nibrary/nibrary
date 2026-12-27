#pragma once

#include "base/nibr.h"
#include "harpDictionary.h"
#include "pathway.h"

#include <algorithm>
#include <functional>
#include <map>
#include <memory>
#include <string>

namespace NIBR
{

    // Readers for the files created with prepHarp. They return false if there are other labels, or open surfaces.
    bool isHarpSurface  (const std::string& fname);
    bool readHarpSurface(const std::string& fname, std::map<HarpRegion, Surface>& surfaces);
    bool readHarpImage  (const std::string& fname, Image<int>& img, std::map<HarpRegion, int>& regions);     // The values of the regions in img are not their numbers

    // Regions include their parts in all functions, except isLabelled
    class HarpSegmentation {

    public:

        using RuleNos = std::map<HarpRegion, int, std::greater<HarpRegion>>;     // Finer regions have larger numbers, so they are first

        bool read(const std::string& fname, bool fastInsideTest = false);

        const RuleNos& getRegions() const {return ruleNos;}

        bool isLabelled (HarpRegion region) const {return ruleNos.count(region) > 0;}
        bool isAvailable(HarpRegion region) const {return isAny(region, [](int) {return true;});}
        bool isComplete (HarpRegion region) const;      // Labelled, or all of its parts are

        bool isInside   (HarpRegion region, Point3D p) const;
        bool isEntering (HarpRegion region, const Streamline& streamline) const;
        bool isStayingIn(HarpRegion region, const Streamline& streamline) const;    // Must stay in the same part

        HarpRegion findFinestPart(HarpRegion region, Point3D p) const;              // NONE if the point is not inside

    private:

        template<typename Check>
        bool isAny(HarpRegion region, Check check) const
        {
            return std::any_of(ruleNos.begin(), ruleNos.end(), [&](const auto& r) {return isHarpPartOf(r.first, region) && check(r.second);});
        }

        std::unique_ptr<Pathway> pathway;       // Only used for its geometric checks. Each region is a rule.
        RuleNos                  ruleNos;

    };

}
