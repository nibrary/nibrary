#include "pathway.h"

using namespace NIBR;

// When the second end is tied, the action is set to either DISCARD or KEEP
NIBR::Walker *NIBR::Pathway::tieSecondEnd(NIBR::Walker *w)
{

    // printWalker(w);

    // Check if too short
	if (w->trackedLength < minLength) {
		w->action = DISCARD;
		w->discardingReason = TOO_SHORT;
		return w;
	}

    // End that was reached first. In tracking, this is the beginning, because the streamline is reversed after its first end is reached.
    // In filtering, it can be any of the two ends. It is copied here, because tieFirstEnd below sets it to the second end.
    const float* first = isTracking ? w->streamline->at(0).data() : w->firstEnd;
    float firstPoint[3] = {first[0], first[1], first[2]};

    if (tieFirstEnd(w)->action == DISCARD) return w;

    auto sideKeeper    = w->side;
    auto actionKeeper  = w->action;

    // If the current side is A, and there is no termination reason set for side B
    // this means, side B was terminated due to reaching low data support
    // then set the side to side_B, and tie the rules
    // note that in this case the end that was reached first is the end of side_B
    if ((sideKeeper == side_A) && (w->terminationReasonSideB == TERMINATIONREASON_NOTSET) ) {

        w->side = side_B;        
        w->terminationReasonSideB = MIN_DATASUPPORT_REACHED;

        // Check if side_B ends inside a discard region
        if (tieDiscardRules(firstPoint,w)->action == DISCARD) return w;

        // Check if side_B satisfies required rules
        if (tieRequireRules(firstPoint,w)->action == DISCARD) return w;

    }

    // If the current side is B, and there is no termination reason set for side A
    // this means, side A was terminated due to reaching low data support
    // then set the side to side_A, and tie the rules
    // note that in this case the end that was reached first is the end of side_A
    if ((sideKeeper == side_B) && (w->terminationReasonSideA == TERMINATIONREASON_NOTSET) ) {

        w->side = side_A;        
        w->terminationReasonSideA = MIN_DATASUPPORT_REACHED;

        // Check if side_A ends inside a discard region
        if (tieDiscardRules(firstPoint,w)->action == DISCARD) return w;

        // Check if side_A satisfies required rules
        if (tieRequireRules(firstPoint,w)->action == DISCARD) return w;

    }

    w->action = actionKeeper;
    
    float lastPoint[3];

	if (isTracking) {
		lastPoint[0]  = w->segment.end[0];
		lastPoint[1]  = w->segment.end[1];
		lastPoint[2]  = w->segment.end[2];
	} else {
		lastPoint[0]  = w->segment.beg[0] + w->segment.dir[0] * w->segStopLength;
		lastPoint[1]  = w->segment.beg[1] + w->segment.dir[1] * w->segStopLength;
		lastPoint[2]  = w->segment.beg[2] + w->segment.dir[2] * w->segStopLength;
	}

    // If the current side is "either", 
    // then we first set the side to side_A and check whether that satisfies everything
    // if not then we set the side to side_B and check whether that satisfies everything
    // if these options don't work then we discard

    if (sideKeeper == either) {

        bool satisfiesAll = true;

        // An end can already have a reason, e.g. it reached the max length
        auto setReason = [](TerminationReason& reason) {if (reason == TERMINATIONREASON_NOTSET) reason = MIN_DATASUPPORT_REACHED;};

        w->side                   = side_A;
        setReason(w->terminationReasonSideA);
        if (satisfiesAll && (tieDiscardRules(firstPoint,w)->action == DISCARD) ) satisfiesAll = false;
        if (satisfiesAll && (tieRequireRules(firstPoint,w)->action == DISCARD) ) satisfiesAll = false;

        if (satisfiesAll) {
            w->side                   = side_B;
            setReason(w->terminationReasonSideB);
            if (satisfiesAll && (tieDiscardRules(lastPoint,w)->action == DISCARD) ) satisfiesAll = false;
            if (satisfiesAll && (tieRequireRules(lastPoint,w)->action == DISCARD) ) satisfiesAll = false;
        }

        // Try the other way around
        if (!satisfiesAll) {

            satisfiesAll = true;

            w->side                   = side_A;
            setReason(w->terminationReasonSideA);
            if (satisfiesAll && (tieDiscardRules(lastPoint,w)->action == DISCARD) ) satisfiesAll = false;
            if (satisfiesAll && (tieRequireRules(lastPoint,w)->action == DISCARD) ) satisfiesAll = false;

            if (satisfiesAll) {
                w->side                   = side_B;
                setReason(w->terminationReasonSideB);
                if (satisfiesAll && (tieDiscardRules(firstPoint,w)->action == DISCARD) ) satisfiesAll = false;
                if (satisfiesAll && (tieRequireRules(firstPoint,w)->action == DISCARD) ) satisfiesAll = false;
            }

        }

        // This means w->action was set to DISCARD
        if (!satisfiesAll) return w;

    }
    

	// Final verification of pathway rules
	std::vector<bool>::iterator lbit = w->isDone.begin();
	for (std::vector<PathwayRule>::iterator it = prules.begin(); it != prules.end(); ++it)
	{
		if ( ((it->type == req_entry) || (it->type == req_exit) || (it->type == req_end_inside)) && ((*lbit) == false))
		{
			w->action = DISCARD;
			w->discardingReason = REQUIRED_ROI_NOT_MET;
			return w;
		}
		lbit++;
	}

	w->action      = KEEP;
	
	return w;
}