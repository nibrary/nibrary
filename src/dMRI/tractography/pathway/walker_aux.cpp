#include "pathway.h"
#include "pathwayRule.h"
#include <algorithm>
#include <cmath>
#include <ostream>
#include <tuple>

using namespace NIBR;

// Computes the segment.len and segment.dir for the current walker segment
void NIBR::Pathway::prepSegment(NIBR::Walker* walker) 
{
    vec3sub(walker->segment.dir,walker->segment.end,walker->segment.beg);
    walker->segment.len = norm(walker->segment.dir);
    if (walker->segment.len > 0) normalize(walker->segment.dir);   // Repeated points have no direction, so it stays 0
}

void NIBR::Pathway::flipSide(NIBR::Walker* walker) 
{

    for (int n=0; n<ruleCnt; n++) {
        walker->entry_status[n] = notEnteredYet;
    }

	if (walker->side == side_A)
		walker->side = side_B;
	else if (walker->side == side_B)
		walker->side = side_A;

    checkSeed(walker,walker->side);

}

// If the side is not known yet, then an end that breaks a discard rule for one side has to be on the other side.
// This is only used if there are other rules which can tell the sides. Otherwise, discard rules are used for both ends.
bool NIBR::Pathway::setOtherSide(NIBR::Walker* walker, int discardRuleNo)
{
    if ((walker->side != either) || (prules[discardRuleNo].side == either) || B_pulled) return false;   // B_pulled: sides were not given by the user

    const bool canTellSides = std::any_of(prules.begin(), prules.end(), [](const PathwayRule& r) {
        return (r.side != either) && (r.type != discard_if_enters) && (r.type != discard_if_exits) && (r.type != discard_if_ends_inside);});
    if (!canTellSides) return false;

    walker->side = (prules[discardRuleNo].side == side_A) ? side_B : side_A;
    disp(MSG_DEBUG,"Rule %d is for the other side, side is set to %s", discardRuleNo, walker->side == side_A ? "A" : "B");
    return true;
}

// To speed things up, quickly discard for discard_if_ends_inside, discard_if_enters and !req_end_inside
bool NIBR::Pathway::checkEndsInside(float* p, NIBR::Walker* walker) {

    for (int n=0; n<ruleCnt; n++) {
        
        if ( (prules[n].side == either) || (walker->side == either) || (walker->side == prules[n].side) ) {

            if ( (prules[n].type == discard_if_ends_inside) && (isPointInsideRule(p,n)) ) {
                walker->action           = DISCARD;
                walker->discardingReason = ENDED_INSIDE_DISCARD_ROI;
                return true;
            }

            if ( (prules[n].type == discard_if_enters)     && (isPointInsideRule(p,n)) ) {
                walker->action           = DISCARD;
                walker->discardingReason = DISCARD_REGION_REACHED;
                return true;
            }

            if ( (prules[n].type == req_end_inside) && (!isPointInsideRule(p,n)) ) {
                walker->action           = DISCARD;
                walker->discardingReason = REQUIRED_ROI_NOT_MET;
                return true;
            }
            
        }

    }
    return false;
}
