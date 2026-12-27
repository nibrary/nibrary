#include "harp.h"

#include <algorithm>
#include <map>
#include <sstream>

using namespace NIBR;

static bool connects(const std::array<HarpRegion, 2>& ends, HarpRegion a, HarpRegion b)
{
    return (isHarpPartOf(ends[0], a) && isHarpPartOf(ends[1], b)) || (isHarpPartOf(ends[0], b) && isHarpPartOf(ends[1], a));
}

template<typename T>
static bool contains(const std::vector<T>& list, const T& item) {return std::find(list.begin(), list.end(), item) != list.end();}

bool Harp::init(const std::string& fname, bool fastInsideTest)
{
    const std::string classes = classesToKeep;
    clear();
    setClassesToKeep(classes);

    const HarpDictionary& dictionary = getHarpDictionary();
    if (!dictionary.isValid() || !segmentation.read(fname, fastInsideTest)) return false;

    std::vector<HarpRegion> candidates = dictionary.endPriority;
    for (const auto& r : dictionary.regions) {
        if (r.canEnd) candidates.push_back(r.region);
        else if (segmentation.isLabelled(r.region)) notEndRegions.push_back(r.region);
    }

    // Regions are not needed if all of their parts are already in the list
    for (HarpRegion candidate : candidates) {
        const auto& labelled = segmentation.getRegions();
        const bool isNeeded  = std::any_of(labelled.begin(), labelled.end(), [&](const auto& r) {
            return isHarpPartOf(r.first, candidate) && std::none_of(endRegions.begin(), endRegions.end(), [&](HarpRegion end) {return isHarpPartOf(r.first, end);});
        });
        if (isNeeded) endRegions.push_back(candidate);
    }

    struct Summary {int used{0}; int total{0}; std::string missing;};
    std::map<int, Summary> levels;

    for (const auto& rule : dictionary.rules) {
        Summary& s = levels[rule.level];
        s.total++;
        if (std::all_of(rule.conditions.begin(), rule.conditions.end(), [&](const HarpCondition& c) {return canCheck(c);})) {
            usedRules.push_back(rule);
            s.used++;
            continue;
        }
        for (const auto& c : rule.conditions)
            for (HarpRegion r : c.regions)
                if (!segmentation.isComplete(r) && (s.missing.find(" " + dictionary.getName(r) + ",") == std::string::npos)) s.missing += " " + dictionary.getName(r) + ",";
    }
    std::stable_sort(usedRules.begin(), usedRules.end(), [](const HarpRule& a, const HarpRule& b) {return a.level < b.level;});

    for (auto& [level, s] : levels) {
        if (!s.missing.empty()) s.missing = ". Missing regions:" + s.missing.substr(0, s.missing.size() - 1);
        disp(((s.used > 0) && (s.used < s.total)) ? MSG_WARN : MSG_INFO, "HARP level %d: %d of %d rules are used%s", level, s.used, s.total, s.missing.c_str());
    }

    if (!isReady()) {
        disp(MSG_ERROR,"HARP can't be used, because the segmentation does not have the regions needed for any of the rules");
        return false;
    }

    for (const auto& ends : connectionsToKeep)
        for (HarpRegion r : ends)
            if (dictionary.find(r) && !segmentation.isAvailable(r))
                disp(MSG_WARN,"There will be no streamlines that end in %s, because the segmentation does not have it", dictionary.getName(r).c_str());

    return true;
}

// Streamlines must not be implausible because of a missing region
bool Harp::canCheck(const HarpCondition& condition) const
{
    const auto& regions = condition.regions;
    auto isAvailable = [&](HarpRegion r) {return segmentation.isAvailable(r);};
    auto isComplete  = [&](HarpRegion r) {return segmentation.isComplete(r);};

    switch (condition.check) {
        case HarpCheck::CONNECTS:       return std::all_of(regions.begin(), regions.end(), isAvailable);
        case HarpCheck::DOES_NOT_ENTER: return std::all_of(regions.begin(), regions.end(), isComplete);
        case HarpCheck::CANT_END:       return !notEndRegions.empty();
        default:                        return std::any_of(regions.begin(), regions.end(), isAvailable);
    }
}

bool Harp::isTrue(const HarpCondition& condition, const Streamline& streamline, const Ends& ends) const
{
    auto isAny = [](const std::vector<HarpRegion>& regions, auto check) {return std::any_of(regions.begin(), regions.end(), check);};

    const auto& regions = condition.regions;
    switch (condition.check) {
        case HarpCheck::CONNECTS:       return connects(ends, regions[0], regions[1]);
        case HarpCheck::ENDS_IN:        return  isAny(regions, [&](HarpRegion r) {return isHarpPartOf(ends[0], r) || isHarpPartOf(ends[1], r);});
        case HarpCheck::ENTERS:         return  isAny(regions, [&](HarpRegion r) {return segmentation.isEntering(r, streamline);});
        case HarpCheck::DOES_NOT_ENTER: return !isAny(regions, [&](HarpRegion r) {return segmentation.isEntering(r, streamline);});
        case HarpCheck::STAYS_IN:       return  isAny(regions, [&](HarpRegion r) {return segmentation.isStayingIn(r, streamline);});
        case HarpCheck::CANT_END:       return isWrongEnd(ends[0], streamline.front()) || isWrongEnd(ends[1], streamline.back());
    }
    return false;
}

bool Harp::isWrongEnd(HarpRegion end, const Point3D& p) const
{
    return (end == HarpRegion::UNKNOWN) && std::any_of(notEndRegions.begin(), notEndRegions.end(), [&](HarpRegion r) {return segmentation.isInside(r, p);});
}

HarpRegion Harp::findEnd(const Point3D& p) const
{
    for (HarpRegion region : endRegions) {
        const HarpRegion part = segmentation.findFinestPart(region, p);
        if (getHarpDictionary().canEnd(part)) return part;
    }
    return HarpRegion::UNKNOWN;
}

HarpResult Harp::evaluate(const Streamline& streamline) const
{
    HarpResult result;
    if (!isReady() || streamline.empty()) return result;

    result.ends = {{findEnd(streamline.front()), findEnd(streamline.back())}};

    for (const auto& rule : usedRules) {
        if ((rule.level > result.level) && !result.brokenRules.empty()) break;
        result.level = rule.level;
        if (std::all_of(rule.conditions.begin(), rule.conditions.end(), [&](const HarpCondition& c) {return isTrue(c, streamline, result.ends);}))
            result.brokenRules.push_back(rule.no);
    }
    return result;
}

HarpResult Harp::evaluateUnfinished(const Streamline& streamline, bool hasEnded) const
{
    HarpResult result;
    if (!isReady() || streamline.empty()) return result;

    auto isBroken = [&](const HarpCondition& c) {
        if (c.check == HarpCheck::ENTERS)   return isTrue(c, streamline, result.ends);
        if (c.check == HarpCheck::CANT_END) return hasEnded && isWrongEnd(findEnd(streamline.back()), streamline.back());
        return false;
    };

    for (const auto& rule : usedRules) {
        if ((rule.level > result.level) && !result.brokenRules.empty()) break;
        result.level = rule.level;
        if (std::all_of(rule.conditions.begin(), rule.conditions.end(), isBroken)) result.brokenRules.push_back(rule.no);
    }
    return result;
}

std::vector<HarpLabel> Harp::getPossibleLabels() const
{
    std::vector<HarpRegion> ends;
    for (HarpRegion region : endRegions)
        for (const auto& r : segmentation.getRegions())
            if (isHarpPartOf(r.first, region) && getHarpDictionary().canEnd(r.first) && !contains(ends, r.first)) ends.push_back(r.first);

    std::vector<HarpLabel> labels;
    for (std::size_t i = 0; i < ends.size(); i++)
        for (std::size_t j = i; j < ends.size(); j++) labels.push_back(getHarpLabel(ends[i], ends[j]));
    for (const auto& rule : usedRules) labels.push_back(getHarpLabel({rule.no}));
    return labels;
}

bool Harp::setClassesToKeep(const std::string& list)
{
    const HarpDictionary& dictionary = getHarpDictionary();

    std::map<std::string, HarpRegion> regions = {{"ANY", HarpRegion::ANY}, {"UNKNOWN", HarpRegion::UNKNOWN}};
    for (const auto& r : dictionary.regions) regions[r.name] = r.region;

    std::vector<Ends> connections;
    std::vector<int>  rules;

    std::stringstream stream((list.empty() ? "plausible" : list) + ",");    // The comma is for finding an empty name at the end
    std::string name;

    while (std::getline(stream, name, ',')) {

        const bool isAll = (name == "all");
        bool       found = isAll || (name == "plausible") || (name == "implausible");
        if (isAll || (name == "plausible")) connections.push_back({{HarpRegion::ANY, HarpRegion::ANY}});

        for (const auto& rule : dictionary.rules)
            if (isAll || (name == "implausible") || (name == rule.name)) {rules.push_back(rule.no); found = true;}

        const std::size_t separator = name.find('-');
        if (separator != std::string::npos) {
            const auto end1 = regions.find(name.substr(0, separator)), end2 = regions.find(name.substr(separator + 1));
            found = (end1 != regions.end()) && (end2 != regions.end());
            if (found) connections.push_back({{end1->second, end2->second}});
        }

        if (!found) {
            disp(MSG_ERROR,"Unknown HARP class: \"%s\". Use a comma separated list of connections, e.g. LN_GM-RN_GM, and rules, e.g. trj1.", name.c_str());
            return false;
        }
    }

    classesToKeep     = list.empty() ? "plausible" : list;
    connectionsToKeep = connections;
    rulesToKeep       = rules;
    return true;
}

bool Harp::isKept(const HarpResult& result) const
{
    if (result.isPlausible())
        return std::any_of(connectionsToKeep.begin(), connectionsToKeep.end(), [&](const Ends& c) {return connects(result.ends, c[0], c[1]);});
    return std::any_of(result.brokenRules.begin(), result.brokenRules.end(), [&](int no) {return contains(rulesToKeep, no);});
}
