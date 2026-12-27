#include "../algorithms/ptt/algorithm_ptt.h"
#include "../utility/resampleStreamline.h"

#include "trackerThread.h"
#include "tracker.h"

using namespace NIBR;

TrackingThread::TrackingThread(int _id, int _threadId) 
{
	id 		 = _id;
	threadId = _threadId;
	init();
}

TrackingThread::~TrackingThread() 
{
	clear();
}

void TrackingThread::reset() 
{
	clear();
	init();
}

void TrackingThread::init()
{
	method    = NULL;
	walker    = NULL;
	trialNo   = 0;
	appended  = false;
	harpLabel = HARP_NOT_CHECKED;

	seed_coordinates = new float[3];

	if ( (TRACKER::seed.getMode()==SEED_LIST_WITH_DIRECTIONS) 			||
		 (TRACKER::seed.getMode()==SEED_SURFACE_MASK_WITH_DIRECTIONS) 	||
		 (TRACKER::seed.getMode()==SEED_SURFACE_RS_WITH_DIRECTIONS) ) {
		seed_init_direction = new float[3];
	} else {
		seed_init_direction = NULL;
	}
}

void TrackingThread::clear() 
{
	if (method				!= NULL)	{delete   method; 			   method = NULL;}
	if (walker				!= NULL)	{delete   walker;			   walker = NULL;}
	if (seed_coordinates    != NULL)	{delete[] seed_coordinates;	   seed_coordinates 	= NULL;}
	if (seed_init_direction != NULL)	{delete[] seed_init_direction; seed_init_direction 	= NULL;}
	streamline.clear();
}


bool hitTimeLimit(Walker* walker) 
{
	if (!TRACKER::isWithinTimeLimits()) {
		walker->action 						= DISCARD;
		walker->discardingReason 			= REACHED_TIME_LIMIT;
		disp(MSG_DEBUG,"Reached run time limit");
		return true;
	}

	return false;
}


bool TrackingThread::begin()
{

	// Everything is cleared
	disp(MSG_DETAIL, "Starting tracker: %d", id);
	reset();

	walker = TRACKER::pw.createWalker(&streamline,trialNo); // walker = NULL after reset(), so this is OK.

	disp(MSG_DETAIL, "Getting seed");

	switch(TRACKER::seed.getSeed(seed_coordinates,seed_init_direction,threadId))	{
		case SEED_OK:
			disp(MSG_DEBUG, "SEED_OK");
			disp(MSG_DEBUG, "Tracker no: %d", id);
			disp(MSG_DETAIL, "Seed coordinate : [%.2f,%.2f,%.2f]", seed_coordinates[0], 	seed_coordinates[1], 	seed_coordinates[2]   );
			if (seed_init_direction!=NULL) {
				disp(MSG_DEBUG, "seed direction   : [%.2f,%.2f,%.2f]", seed_init_direction[0], 	seed_init_direction[1], seed_init_direction[2]);
			}
			break;

		case SEED_REACHED_MAX_COUNT:
			disp(MSG_DEBUG, "SEED_REACHED_MAX_COUNT");
			return false;

		case SEED_ERROR:
			disp(MSG_DEBUG, "SEED_ERROR");
			return false;
	}

	return true;

}

bool TrackingThread::canTry() const
{
	return (walker->action != KEEP) && (trialNo<TRACKER::seed.trials) && (!TRACKER::countIsReached) && (!TRACKER::runtimeLimitReached) && (!TRACKER::idletimeLimitReached);
}

void TrackingThread::startStreamline(bool isInitialized)
{

	appended = false;

	// Algorithm could not initialize at the this point
	if (!isInitialized) {

		disp(MSG_DEBUG, "Tracker failed to initialize, trial: %d", trialNo);

		walker->action 		  = FAIL;
		walker->failingReason = FAILED_BY_THE_ALGORITHM_AT_INITIALIZATION;
		return;

	}

	// Algorithm initialized correctly, now check the pathway rules
	disp(MSG_DEBUG, "Tracker is initialized, trial: %d", trialNo);

	walker->seedInd = 0;
	walker->begInd  = 0;
	walker->endInd  = 0;
	// TRACKER::pw.printWalker(walker);

	if (TRACKER::pw.directionality==ONE_SIDED) {

		walker->terminationReasonSideA = SEED_POINT;

		if (TRACKER::pw.checkSeed(walker,side_B)!=DISCARD) {
			// This will set to discard if seed point is inside a discard_if_inside region
			TRACKER::pw.checkEndsInside(walker->streamline->at(walker->seedInd).data(),walker);
		} else {
			disp(MSG_DEBUG, "checkSeed failed, discarding trial: %d", trialNo);
		}

	} else {
		
		// Checks the initialization and sets the seedInd of the walker in step
		// step can return CONTINUE or DISCARD
		if (TRACKER::pw.checkSeed(walker) != DISCARD) {
			disp(MSG_DEBUG, "checkSeed success, seed point is appended, trial: %d", trialNo);
		} else {
			disp(MSG_DEBUG, "checkSeed failed, discarding trial: %d", trialNo);
		}

	}

}

void TrackingThread::checkNewPoint()
{
	TRACKER::pw.checkWalker(walker);
	walker->endInd = streamline.size()-1;
	appended = true;
}

bool TrackingThread::finishFirstSide()
{

	if (TRACKER::pw.directionality==ONE_SIDED) {

		TRACKER::pw.tieEnd(walker); // walker->action is either DISCARD or KEEP

		if (TRACKER::pw.skipSeedROI) {
			// Changes the beginning position of the streamline.
			// Sets walker->action to DISCARD if streamline is TOO_SHORT
			TRACKER::pw.skipSeed(walker,false); 
		}

		return false;

	}

	TRACKER::pw.tieFirstEnd(walker); // walker->action is either DISCARD or STOP

	return (walker->action != DISCARD) && (walker->action != FAIL);

}

void TrackingThread::startOtherSide()
{
	disp(MSG_DEBUG, "Starting tracking of the second end");

	// seedInd is now at the end
	walker->seedInd = walker->streamline->size()-1;
	TRACKER::pw.flipSide(walker);
}

void TrackingThread::finishOtherSide()
{
	TRACKER::pw.tieSecondEnd(walker); // walker->action is either DISCARD or KEEP

	// TWO_SIDED tracking is now finished.
	// If walker->action is DISCARD, we will check the rules also with the switch sides.
	// if (walker->action == DISCARD) {

	// 	// We will not check if discardingReason is TOO_SHORT, TOO_LONG or REACHED_TIME_LIMIT
	// 	switch (walker->discardingReason) {
	// 		case TOO_SHORT:
	// 		case TOO_LONG:
	// 		case REACHED_TIME_LIMIT: break;
	// 		default: {
	// 			TRACKER::pw.softReset(walker);
	// 			if (TRACKER::pw.checkSeed(walker)!=DISCARD) {
	// 				TRACKER::pw.walkSecondEnd(walker);
	// 				TRACKER::pw.tieFirstEnd(walker);
	// 				if (walker->action!=DISCARD) {
	// 					TRACKER::pw.flipSide(walker);
	// 					TRACKER::pw.walkFirstEnd(walker);
	// 					TRACKER::pw.tieSecondEnd(walker);
	// 				}
	// 			}
	// 			break;
	// 		}
	// 	}
	// }
}

bool TrackingThread::track(TractogramWriter* writer)
{

	if (!begin()) return false;

	switch (TRACKER::algorithm) {
	case PTT:
		method	= new TrackWith_PTT();
		break;
	case LOCAL_PROBABILISTIC:
		// method	= new TrackWith_Local_Probabilistic(this);
		break;
	default :
		break;
	}

	method->setThread(this);

	while (canTry()) {

		method->reset();
		method->setSeed();

        Propagation_Decision algDecision = PROP_STOP;
		int propCounter = 0;
				
		// This is a good place to check the runTimeLimit
        if (!hitTimeLimit(walker)) {
			disp(MSG_DEBUG, "Initializing tracker, trial: %d", trialNo);
			algDecision = method->initialize();
        }

		auto appendAndCheckPw = [&]()->void {
			if (!appended) {
				method->append();
				checkNewPoint();
			}
		};

		auto algProp = [&]()->void {

			// First propagate the algorithm and then move the point
			// Note: algDecision is for the next propagation!
			// i.e. if initialization is successful, that means the method can propagate to the next point.
			// Therefore, we immediately move to the next point. THEN check whether the algorithm can move to the next point.
			// So, if algDecision below is PROP_FAIL, that means we can propagate but this is the last one.
			// If algDecision is PROP_STOP, that means we can propagate but we need to stop there.
			// We are doing it this way because after the algDecision, we still need to check the pw rules.
			algDecision = method->propagate();
			propCounter++;
			appended = false;

			// TRACKER::pw.printWalker(walker);

			if ((propCounter % method->appendInterval()) == 0) {
				appendAndCheckPw();
			}

			// PROP_FAIL case
			if (algDecision == PROP_FAIL) {
				walker->action 		  = FAIL;
				walker->failingReason = FAILED_BY_THE_ALGORITHM;
			}

		};

		// Checking the time at each step is slow
		auto isTimeUp = [&]()->bool {return ((propCounter % method->appendInterval()) == 0) && hitTimeLimit(walker);};

		auto trackSide = [&]()->void {

			while ( (walker->action == CONTINUE) && (algDecision == PROP_CONTINUE) && !isTimeUp() ) {
				algProp();
				// disp(MSG_DEBUG, "propCounter: %d",propCounter);
			}

			if ( (walker->action != DISCARD) && (walker->action != FAIL) ) {
				appendAndCheckPw();
			}

		};

		if (algDecision == PROP_CONTINUE) method->append(); // Append the seed point in the algorithm
		startStreamline(algDecision == PROP_CONTINUE);

		if (walker->action != FAIL) {

			trackSide();

			if (finishFirstSide()) {

				// Flip and get the algorithm decision for whether a propagation can be made towards the other end or not
				algDecision = method->flip();

				// Flipping was not possible, e.g. because posteriorMax was exceeded during flip when using ptt algorithm
				if (algDecision==PROP_FAIL) {

					walker->action 		  = FAIL;
					walker->failingReason = FAILED_BY_THE_ALGORITHM;
					disp(MSG_DEBUG, "Flipping was not possible");

				} else {
					startOtherSide();
					propCounter = 0;
					trackSide();
					finishOtherSide();
				}

			}

		}

		finishTrial();

	}

	return save(writer);

}

void TrackingThread::finishTrial()
{

	if ( (walker->action != DISCARD) && (walker->action != FAIL)) walker->action = KEEP;

	// The last step of a side has no length if it is cut completely, e.g. when the first side has already reached the maximum length
	if (walker->action == KEEP) {
		if ((streamline.size() > 2) && (streamline.back() == streamline[streamline.size()-2])) {
			streamline.pop_back();
			walker->seedInd = std::min(walker->seedInd, int(streamline.size())-1);
		}
		if ((streamline.size() > 2) && (streamline[0] == streamline[1])) {
			streamline.erase(streamline.begin());
			walker->seedInd = std::max(walker->seedInd-1, 0);
		}
	}

	if (TRACKER::harp.isReady()) {

		auto discardByHarp = [&](const HarpResult& result) {
			walker->action 			 = DISCARD;
			walker->discardingReason = result.isPlausible() ? DISCARDED_BY_HARP_UNKEEP : DiscardingReason(DISCARDED_BY_HARP_L1 + result.level - 1);
			harpLabel 				 = result.getLabel();
			for (int no : result.brokenRules) TRACKER::trackerLogger.log_discard_HARP_RULE[no].fetch_add(1);
		};

		if (walker->action == KEEP) {
			const HarpResult result = TRACKER::harp.evaluate(streamline);
			harpLabel = result.getLabel();
			if (!TRACKER::harp.isKept(result)) discardByHarp(result);

		// The pathway rules of HARP discard most of the implausible streamlines before they are complete, e.g. when they enter CSF
		} else if ( (walker->action == DISCARD) && ((walker->discardingReason == DISCARD_REGION_REACHED) || (walker->discardingReason == REQUIRED_ROI_NOT_MET)) ) {
			const HarpResult result = TRACKER::harp.evaluateUnfinished(streamline, walker->discardingReason == REQUIRED_ROI_NOT_MET);
			if (!result.brokenRules.empty() && !TRACKER::harp.isKept(result)) discardByHarp(result);
		}
	}
        
        // At this point tracking of the streamline is complete and one of the following decisions is made:
        // - DISCARD
        // - FAIL
	// - KEEP

	if (walker->action == DISCARD) {

		switch (walker->discardingReason) {
		case TOO_SHORT:
			disp(MSG_DEBUG, "TOO_SHORT");
			TRACKER::trackerLogger.log_discard_TOO_SHORT.fetch_add(1);
			break;
		case TOO_LONG:
			disp(MSG_DEBUG, "TOO_LONG");
			TRACKER::trackerLogger.log_discard_TOO_LONG.fetch_add(1);
			break;
		case DISCARD_REGION_REACHED:
			disp(MSG_DEBUG, "DISCARD_REGION_REACHED");
			TRACKER::trackerLogger.log_discard_DISCARD_ROI_REACHED.fetch_add(1);
			break;
		case REQUIRED_ROI_NOT_MET:
			disp(MSG_DEBUG, "REQUIRED_ROI_NOT_MET");
			TRACKER::trackerLogger.log_discard_REQUIRED_ROI_NOT_MET.fetch_add(1);
			break;
		case REQUIRED_ORDER_NOT_MET:
			disp(MSG_DEBUG, "REQUIRED_ROI_ORDER_NOT_MET");
			TRACKER::trackerLogger.log_discard_REQUIRED_ROI_ORDER_NOT_MET.fetch_add(1);
			break;
		case CANT_MEET_STOP_CONDITION:
			disp(MSG_DEBUG, "CANT_MEET_STOP_CONDITION");
			TRACKER::trackerLogger.log_discard_CANT_MEET_STOP_CONDITION.fetch_add(1);
			break;
		case ENDED_INSIDE_DISCARD_ROI:
			disp(MSG_DEBUG, "ENDED_INSIDE_DISCARD_ROI");
			TRACKER::trackerLogger.log_discard_ENDED_INSIDE_DISCARD_ROI.fetch_add(1);
			break;
		case REACHED_TIME_LIMIT:
			disp(MSG_DEBUG, "REACHED_TIME_LIMIT");
			TRACKER::trackerLogger.log_discard_REACHED_TIME_LIMIT.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L1:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L1: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L1.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L2:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L2: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L2.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L3:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L3: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L3.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L4:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L4: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L4.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L5:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L5: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L5.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L6:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L6: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L6.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L7:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L7: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L7.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_L8:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_L8: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_L8.fetch_add(1);
			break;
		case DISCARDED_BY_HARP_UNKEEP:
			disp(MSG_DEBUG, "DISCARDED_BY_HARP_UNKEEP: %s", getHarpDictionary().getLabelName(harpLabel).c_str());
			TRACKER::trackerLogger.log_discard_HARP_UNKEEP.fetch_add(1);
			break;
		default:
			break;
		}

	}

	if (walker->action == FAIL) {

		switch (walker->failingReason) {
		case FAILED_BY_THE_ALGORITHM_AT_INITIALIZATION:
			disp(MSG_DEBUG, "FAILED_BY_THE_ALGORITHM_AT_INITIALIZATION");
			TRACKER::trackerLogger.log_failed_BY_THE_ALGORITHM_AT_INITIALIZATION.fetch_add(1);
			break;
		case FAILED_BY_THE_ALGORITHM:
			disp(MSG_DEBUG, "FAILED_BY_THE_ALGORITHM");
			TRACKER::trackerLogger.log_failed_BY_THE_ALGORITHM.fetch_add(1);
			break;
		default:
			break;
		}

	}

	if (walker->action != KEEP) {
		delete walker;
		streamline.clear();
		walker = TRACKER::pw.createWalker(&streamline,trialNo+1);
	}
	
	trialNo++;

}

bool TrackingThread::save(TractogramWriter* writer)
{

	if (walker->action == KEEP) {

		{
			std::lock_guard<std::mutex> lock(TRACKER::trackKeeper);

			TRACKER::countIsReached = (TRACKER::currentCount==std::size_t(TRACKER::seed.getCount()));

			if (!TRACKER::countIsReached) {

				if (writer != NULL) {
					writer->writeStreamline(streamline);
				} else {
					TRACKER::tractogram.push_back(streamline);
				}

				TRACKER::currentCount++;

				if (TRACKER::harp.isReady()) TRACKER::harpLabels.push_back(harpLabel);

				if (TRACKER::saveSeedIndex) {
					TRACKER::seedIndex.push_back(walker->seedInd);
					TRACKER::streamlineLength.push_back(streamline.size());
				}

				TRACKER::lastTime = std::chrono::steady_clock::now();
			
				if      ((walker->terminationReasonSideA==MAX_LENGTH_REACHED)      || (walker->terminationReasonSideB==MAX_LENGTH_REACHED)     )
					TRACKER::trackerLogger.log_success_REACHED_MAXLENGTH_LIMIT.fetch_add(1);
				else if ((walker->terminationReasonSideA==MIN_DATASUPPORT_REACHED) || (walker->terminationReasonSideB==MIN_DATASUPPORT_REACHED))
					TRACKER::trackerLogger.log_success_REACHED_MINDATASUPPORT_LIMIT.fetch_add(1);
				else
					TRACKER::trackerLogger.log_success_SATISFIED_PATHWAY_RULES.fetch_add(1);

			}

			TRACKER::countIsReached = (TRACKER::currentCount==std::size_t(TRACKER::seed.getCount()));

		}

		disp(MSG_DETAIL, "Tracked %d in %d trials.", id, trialNo);

		return true;

	}

	disp(MSG_DETAIL, "Failed tracking %d in %d trials.", id, trialNo);
	return false;	

}
