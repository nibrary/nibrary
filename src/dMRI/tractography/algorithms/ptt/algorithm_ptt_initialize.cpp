#include "../../tracker/tracker.h"
#include "algorithm_ptt.h"
#include "ptf.h"

using namespace NIBR;

// Returns false if the data support can not reach the minimum for any candidate, because the FOD is too low around p.
// This is much faster than testing the candidates.
bool TrackWith_PTT::canStartAt(float* p) {

	auto& params = TRACKER::params_ptt;

	// Probes can have slightly more samples if these are not integers. 1.001 is for rounding errors.
	const float ratio = 1.001f * std::ceil(probeQuality-1)/(probeQuality-1) * std::ceil(probeCount)/probeCount;
	const float reach = (probeLength + probeRadius) * ratio;

	if (std::pow(params.img_FOD->getMaxFODamp(p,reach)*ratio,dataSupportExponent) >= modMinDataSupport) return true;

	// Superpeaks can support tracking where the FOD is low
	return (params.img_peaks != NULL) && params.hasSuperbias(p,reach);

}

Propagation_Decision TrackWith_PTT::initialize() {

	if (!canStartAt(curve->p)) return PROP_FAIL;

	// Sample initial curve by rejection sampling
	int   tries  	  = 0;
	bool  failed 	  = false;
	float dataSupport = 0;

    
	// Initial max estimate
	posteriorMax 	= 0;

	for (tries=0; tries < initMaxEstTrials; tries++) {
		curve->getInitCandidate(trackingThread->seed_init_direction);
		if (curve->likelihood > posteriorMax) {
			posteriorMax = curve->likelihood;
			initial_curve->copy(curve);			// Saved for useBestAtInit
		}
	}

	posteriorMax = std::pow(posteriorMax*DEFAULT_PTT_MAXPOSTESTCOMPENS,dataSupportExponent);
	// disp(MSG_DEBUG,"posteriorMax: %f", posteriorMax);

	if (TRACKER::params_ptt.useBestAtInit) {

		dataSupport = std::pow(initial_curve->likelihood,dataSupportExponent);

		// Skip rejection sampling for initialization
		if ((initial_curve->likelihood == 0) || (dataSupport < modMinDataSupport)) {
			failed = true;
		} else {
			// curve is selected, and next it will be propagated-first value can be reset here
			curve->copy(initial_curve);
			curve->resetFirstVal();
		}

	} else {

		// Do rejection sampling for initialization
		for (tries=0; tries<triesPerRejectionSampling; tries++) {

			curve->getInitCandidate(trackingThread->seed_init_direction);

			dataSupport = applyExponent(curve->likelihood);

			if (dataSupport > posteriorMax) {
				failed = true;
				break;
			} else if ((modMinDataSupport<=dataSupport) && (curve->doRandomThings.uniform_01()*posteriorMax <= dataSupport )) { // Equal helps to sample extrema
                // This candidate is now selected and it will be propagated
				initial_curve->copy(curve);
				// curve is selected, and next it will be propagated-first value can be reset here
				curve->resetFirstVal();
				break;
			}

		}
		
        if (tries==triesPerRejectionSampling)
            return PROP_STOP;

	}
	
	stepCounter = 0;
	initial_curve->setInitPosteriorMax(posteriorMax);

    if (failed) {
		// disp(MSG_DEBUG,"Initialization failed");
        return PROP_FAIL;
	} else {
		// disp(MSG_DEBUG,"Initialization successful. posteriorMax: %f, dataSupport: %f", posteriorMax, dataSupport);
		// disp(MSG_DEBUG,"Initial curve:");
		// initial_curve->print();
    	return PROP_CONTINUE;
	}

}

