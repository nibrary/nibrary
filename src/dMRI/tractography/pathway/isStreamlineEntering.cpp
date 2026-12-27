#include "pathway.h"

using namespace NIBR;

template<typename Check>
static bool isAnySegment(const Streamline& streamline, Check check) {

    // Points are copied, because LineSegment needs pointers that are not const
    Point3D beg, end;
    LineSegment segment;
    segment.beg = beg.data();
    segment.end = end.data();

    for (std::size_t n = 1; n < streamline.size(); n++) {

        beg = streamline[n-1];
        end = streamline[n];

        vec3sub(segment.dir, segment.end, segment.beg);
        segment.len = norm(segment.dir);
        if (segment.len > 0) normalize(segment.dir);   // Repeated points have no direction, so it stays 0

        if (check(segment)) return true;
    }

    return false;

}

// Same check as in seedlessProcess for the req_entry rule
bool NIBR::Pathway::isStreamlineEntering(const Streamline& streamline, int ruleNo) {
    if (streamline.empty()) return false;
    Point3D first = streamline.front();
    return isPointInsideRule(first.data(), ruleNo) ||
           isAnySegment(streamline, [&](const LineSegment& segment) {return std::get<0>(isSegmentEntering(segment, ruleNo));});
}

bool NIBR::Pathway::isStreamlineExiting(const Streamline& streamline, int ruleNo) {
    if (streamline.empty()) return false;
    Point3D first = streamline.front();
    return !isPointInsideRule(first.data(), ruleNo) ||
           isAnySegment(streamline, [&](const LineSegment& segment) {return std::get<0>(isSegmentExiting(segment, ruleNo));});
}
