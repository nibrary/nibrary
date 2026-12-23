#include "harpDictionary.h"
#include "base/nibr.h"
#include "base/verbose.h"

#include <algorithm>
#include <cstdlib>
#include <type_traits>

using namespace NIBR;

// Columns are the conditions, followed by the description
template<typename... Columns>
static HarpRule makeRule(int no, const char* name, const Columns&... columns)
{
    HarpRule rule{no, name, {}, "", 1};
    auto add = [&](const auto& column) {
        if constexpr (std::is_same_v<std::decay_t<decltype(column)>, HarpCondition>) {
            rule.conditions.push_back(column);
            for (HarpRegion r : column.regions) rule.level = std::max(rule.level, getHarpLevel(r));
        } else {
            rule.description = column;
        }
    };
    (add(columns), ...);
    return rule;
}

template<HarpCheck check, typename... Regions>
static HarpCondition makeCondition(Regions... regions)
{
    static_assert((check == HarpCheck::CONNECTS) ? (sizeof...(regions) == 2) : (sizeof...(regions) > 0), "Wrong number of regions");
    return {check, {regions...}};
}

static HarpDictionary makeHarpDictionary()
{
    constexpr bool YES = true;
    constexpr bool NO  = false;

    #define HARP_REGION(name, number, canEnd, description) [[maybe_unused]] constexpr HarpRegion name = HarpRegion::name;
    #include "harpDefinitions.h"

    #define CONNECTS       makeCondition<HarpCheck::CONNECTS>
    #define ENDS_IN        makeCondition<HarpCheck::ENDS_IN>
    #define ENTERS         makeCondition<HarpCheck::ENTERS>
    #define DOES_NOT_ENTER makeCondition<HarpCheck::DOES_NOT_ENTER>
    #define STAYS_IN       makeCondition<HarpCheck::STAYS_IN>
    #define CANT_END       HarpCondition{HarpCheck::CANT_END, {}}

    return {
        {
            #define HARP_REGION(name, number, canEnd, description) {HarpRegion::name, #name, canEnd, description},
            #include "harpDefinitions.h"
        },
        {
            #define HARP_RULE(number, name, ...) makeRule(number, #name, __VA_ARGS__),
            #include "harpDefinitions.h"
        },
        {
            #define HARP_END_PRIORITY(name) HarpRegion::name,
            #include "harpDefinitions.h"
        }
    };
}

const HarpDictionary& NIBR::getHarpDictionary()
{
    static HarpDictionary dictionary = makeHarpDictionary();
    return dictionary;
}

HarpLabel NIBR::getHarpLabel(HarpRegion end1, HarpRegion end2)
{
    return {{int64_t(std::min(end1, end2)), int64_t(std::max(end1, end2))}};
}

HarpLabel NIBR::getHarpLabel(std::vector<int> brokenRules)
{
    if (brokenRules.empty()) return HARP_NOT_CHECKED;
    std::sort(brokenRules.begin(), brokenRules.end());
    return {{-brokenRules[0], (brokenRules.size() == 1) ? 0 : -brokenRules[1]}};
}

const HarpRegionInfo* HarpDictionary::find(HarpRegion region) const
{
    for (const auto& r : regions)
        if (r.region == region) return &r;
    return nullptr;
}

std::string HarpDictionary::getLabelName(HarpLabel label) const
{
    if (label == HARP_NOT_CHECKED) return "not checked";

    if (label[0] < 0) {
        std::string name;
        for (int64_t no : label)
            for (const auto& rule : rules)
                if (rule.no == -no) name += (name.empty() ? "" : "+") + rule.name;
        return name.empty() ? "unknown label" : name;
    }

    // Ends are in priority order as in the paper, e.g. LN_GM___BS, although the number of BS is smaller
    auto getPriority = [&](HarpRegion end) {
        return std::find_if(endPriority.begin(), endPriority.end(), [&](HarpRegion r) {return isHarpPartOf(end, r);});
    };

    HarpRegion end1 = HarpRegion(label[0]), end2 = HarpRegion(label[1]);
    if (getPriority(end2) < getPriority(end1)) std::swap(end1, end2);
    return getName(end1) + "___" + getName(end2);
}

bool HarpDictionary::isValid() const
{
    bool valid = true;
    auto check = [&](bool isOk, const std::string& name, const char* problem) {
        if (!isOk) disp(MSG_ERROR,"HARP definition of %s is wrong: %s", name.c_str(), problem);
        valid = valid && isOk;
    };

    for (const auto& r : regions) {
        const int64_t         number     = int64_t(r.region);
        const std::size_t     underscore = r.name.find('_');
        const HarpRegionInfo* parent   = find(HarpRegion(number / 100));

        check(find(r.region) == &r, r.name, "the number is already used");
        if (underscore == std::string::npos) check((number > 0) && (number < 10), r.name, "the number must be between 1 and 9");
        else check(parent && (underscore > 0) && (number % 100 > 0) && (r.name.substr(underscore + 1) == parent->name),
                   r.name, "the name and the number don't have the same parent");
        check(getHarpLevel(r.region) <= HARP_MAX_LEVEL, r.name, "it has too many levels");
        check(r.region != HarpRegion::UNKNOWN,          r.name, "the number is reserved for unknown ends");
    }

    for (const auto& r : rules) {
        check((r.no > 0) && (r.no < HARP_RULE_LIMIT), r.name, "the number must be between 1 and 999");
        check(std::count_if(rules.begin(), rules.end(), [&](const HarpRule& other) {return (other.no == r.no) || (other.name == r.name);}) == 1, r.name, "the number or the name is already used");
    }

    for (auto r = endPriority.begin(); r != endPriority.end(); r++) {
        check(canEnd(*r), getName(*r), "streamlines can't end there, but it has an end priority");
        check(std::none_of(endPriority.begin(), r, [&](HarpRegion previous) {return isHarpPartOf(*r, previous);}), getName(*r), "it must be before its parent in the end priorities");
    }

    return valid;
}
