#include "pathway.h"

using namespace NIBR;

// Returns true if the streamline enters the region of the rule, i.e. if it starts inside or if one of its segments enters.
// This is the same check that seedlessProcess does for the req_entry rule.
bool NIBR::Pathway::isStreamlineEntering(const Streamline& streamline, int ruleNo) {

    if (streamline.empty()) return false;

    // Points are copied, because LineSegment needs pointers that are not const
    Point3D beg = streamline[0];
    Point3D end;

    if (isPointInsideRule(beg.data(), ruleNo)) return true;

    LineSegment segment;

    for (std::size_t n = 1; n < streamline.size(); n++) {

        end         = streamline[n];
        segment.beg = beg.data();
        segment.end = end.data();

        vec3sub(segment.dir, segment.end, segment.beg);
        segment.len = norm(segment.dir);
        normalize(segment.dir);

        if (std::get<0>(isSegmentEntering(segment, ruleNo))) return true;

        beg = end;
    }

    return false;

}
