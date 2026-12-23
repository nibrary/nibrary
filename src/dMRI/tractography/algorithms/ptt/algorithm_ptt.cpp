#include <algorithm>
#include <cmath>
#include "../../tracker/tracker.h"
#include "math/disc.h"
#include "algorithm_ptt.h"
#include "algorithm_ptt_params.h"
#include "ptf.h"

using namespace NIBR;

TrackWith_PTT::TrackWith_PTT() {
	curve 				= new PTF(this);
	initial_curve 		= new PTF(this);

	cdfVertVal.resize(TRACKER::params_ptt.cdfVertCnt);
	cdf.resize(TRACKER::params_ptt.cdfFaceCnt);

	// Initialize parameter to global ones
	outputStep 					= TRACKER::params_ptt.outputStep_global;
	stepSize   					= TRACKER::params_ptt.stepSize_global;

	minRadiusOfCurvature 		= TRACKER::params_ptt.minRadiusOfCurvature_global;
	minDataSupport 		 		= TRACKER::params_ptt.minDataSupport_global;
	dataSupportExponent  		= TRACKER::params_ptt.dataSupportExponent_global;

	maxEstInterval 				= TRACKER::params_ptt.maxEstInterval_global;
	initMaxEstTrials 			= TRACKER::params_ptt.initMaxEstTrials_global;
	propMaxEstTrials 			= TRACKER::params_ptt.propMaxEstTrials_global;
	triesPerRejectionSampling 	= TRACKER::params_ptt.triesPerRejectionSampling_global;

	probeCount   				= TRACKER::params_ptt.probeCount_global;
	probeRadius  				= TRACKER::params_ptt.probeRadius_global;
	probeLength  				= TRACKER::params_ptt.probeLength_global;
	probeQuality 				= TRACKER::params_ptt.probeQuality_global;

	maxCurvature 	  			= TRACKER::params_ptt.maxCurvature_global;
	modMinDataSupport 			= TRACKER::params_ptt.modMinDataSupport_global;

	cdfFace 					= &TRACKER::params_ptt.cdfFace_global;

	setCDF();

	
}

TrackWith_PTT::~TrackWith_PTT() {
	if (initial_curve!=NULL) 	delete 	 initial_curve;
	if (curve!=NULL) 			delete   curve;
}

void TrackWith_PTT::setSeed() {
	fetchParams(trackingThread->seed_coordinates);
	curve->setPosition(trackingThread->seed_coordinates);
	curve->refreshParams();
}

void TrackWith_PTT::setCDF() {
	auto maxCurvIdx = findFirstGreaterIndex(TRACKER::params_ptt.cdfCurvatures,maxCurvature);
	maxCurvIdx      = std::min(maxCurvIdx,TRACKER::params_ptt.cdfk1k2_global.size()-1); // Rounding might place maxCurvature just after the last one
	cdfk1k2 = &TRACKER::params_ptt.cdfk1k2_global[maxCurvIdx];
}

void TrackWith_PTT::reset() {
	if (initial_curve!=NULL) 	delete 	 initial_curve;
	if (curve!=NULL) 			delete   curve;
	curve 			= new PTF(this);
	initial_curve 	= new PTF(this);

	// Reset parameters
	outputStep 					= TRACKER::params_ptt.outputStep_global;
	stepSize   					= TRACKER::params_ptt.stepSize_global;

	minRadiusOfCurvature 		= TRACKER::params_ptt.minRadiusOfCurvature_global;
	minDataSupport 		 		= TRACKER::params_ptt.minDataSupport_global;
	dataSupportExponent  		= TRACKER::params_ptt.dataSupportExponent_global;

	maxEstInterval 				= TRACKER::params_ptt.maxEstInterval_global;
	initMaxEstTrials 			= TRACKER::params_ptt.initMaxEstTrials_global;
	propMaxEstTrials 			= TRACKER::params_ptt.propMaxEstTrials_global;
	triesPerRejectionSampling 	= TRACKER::params_ptt.triesPerRejectionSampling_global;

	probeCount   				= TRACKER::params_ptt.probeCount_global;
	probeRadius  				= TRACKER::params_ptt.probeRadius_global;
	probeLength  				= TRACKER::params_ptt.probeLength_global;
	probeQuality 				= TRACKER::params_ptt.probeQuality_global;

	maxCurvature 	  			= TRACKER::params_ptt.maxCurvature_global;
	modMinDataSupport 			= TRACKER::params_ptt.modMinDataSupport_global;

	setCDF();
	
}

void TrackWith_PTT::append() {

    trackingThread->walker->streamline->push_back({curve->p[0],curve->p[1],curve->p[2]});
	// disp(MSG_DEBUG,"trackingThread->walker->streamline[%d]=[%.2f,%.2f,%.2f]",trackingThread->walker->streamline->size()-1,curve->p[0],curve->p[1],curve->p[2]);

	/*
	if (TRACKER::params_ptt.saveFrame) {
		tangent.push_back({curve->F[0][0],curve->F[0][1],curve->F[0][2]});
		k1axis.push_back ({curve->F[1][0],curve->F[1][1],curve->F[1][2]});
		k2axis.push_back ({curve->F[2][0],curve->F[2][1],curve->F[2][2]});
		k1.push_back(curve->k1);
		k2.push_back(curve->k2);
		likelihood.push_back(curve->likelihood);
	}
	*/

}

float TrackWith_PTT::writeStepSize() {
	return outputStep;
}

int TrackWith_PTT::appendInterval() {
	return std::max( int(outputStep / stepSize),1);
}

Propagation_Decision TrackWith_PTT::flip() {

	curve->getFlippedCopy(initial_curve);
	fetchParams(curve->p);
	curve->refreshParams();

	std::reverse(trackingThread->walker->streamline->begin(),trackingThread->walker->streamline->end());
	
	/*
	if (TRACKER::params_ptt.saveFrame) {
		std::reverse(tangent.begin(),tangent.end());
		std::reverse(k1axis.begin(),k1axis.end());
		std::reverse(k2axis.begin(),k2axis.end());
		std::reverse(k1.begin(),k1.end());
		std::reverse(k2.begin(),k2.end());
		std::reverse(likelihood.begin(),likelihood.end());
	}
	*/

	// Already find the next curve! 
	// Because next call for propagate needs to know the curve in order to walk.
	
	if (TRACKER::params_ptt.useLegacySampling) {

		// Get init posteriorMax
    	posteriorMax = curve->getInitPosteriorMax();

		// Rejection sample
		return rejectionSample();

	} else {

		// Sample from CDF
		return sampleFromCDF();

	}

}

void TrackWith_PTT::fetchParams(float *p) {

	// If no parameter image is provided, we will use the global parameters, which were initially set
	if (TRACKER::params_ptt.toRefresh.empty())
		return;

	// probeCount and probeRadius are adjusted together below, so both need to start from their original values
	auto& toRefresh        = TRACKER::params_ptt.toRefresh;
	bool  refreshProbeDisc = (toRefresh.find("probeCount") != toRefresh.end()) || (toRefresh.find("probeRadius") != toRefresh.end());
	if (refreshProbeDisc) {
		probeCount  = TRACKER::params_ptt.probeCount_global;
		probeRadius = TRACKER::params_ptt.probeRadius_global;
	}

	// Returns the image value at p. The global value is used where the image is NAN, which includes outside of the image.
	// It is also used in place of values that don't work for tracking, e.g. a step size of 0.
	// Parameters that have two values change with the superbias. Superbias is NAN where they are not used.
	auto& superParams = TRACKER::params_ptt.superParams;
	const float superWeight = superParams.empty() ? NAN : TRACKER::params_ptt.getSuperbias(p);

	auto getVal = [&](const std::string& name, auto* img, auto globalVal, bool zeroIsValid, int minVal) {

		typedef decltype(globalVal) T;

		auto super = superParams.find(name);

		float val = NAN;
		if (super != superParams.end()) {
			if (!std::isnan(superWeight)) {
				val = super->second.second + (super->second.first - super->second.second) * superWeight;
				if (std::is_integral<T>::value || (name == "probeCount") || (name == "probeQuality")) val = std::round(val);
			}
		} else {
			val = float((*img)(p));
		}

		return ((val >= minVal) && (zeroIsValid || (val > 0))) ? T(val) : globalVal;
	};

	for (const auto& s : TRACKER::params_ptt.toRefresh) {

		if (s == "outputStep") {
			outputStep = getVal(s, TRACKER::params_ptt.outputStep_img, TRACKER::params_ptt.outputStep_global, false, 0);
		}
		else if (s == "stepSize") {
			stepSize   = getVal(s, TRACKER::params_ptt.stepSize_img, TRACKER::params_ptt.stepSize_global, false, 0);
		}
		else if (s == "minRadiusOfCurvature") {
			minRadiusOfCurvature = getVal(s, TRACKER::params_ptt.minRadiusOfCurvature_img, TRACKER::params_ptt.minRadiusOfCurvature_global, false, 0);
			maxCurvature = 1.0f / minRadiusOfCurvature;
			if (maxCurvature < 1e-4) maxCurvature = 1e-4;
			setCDF();
		}
		else if (s == "minDataSupport") {
			minDataSupport = getVal(s, TRACKER::params_ptt.minDataSupport_img, TRACKER::params_ptt.minDataSupport_global, true, 0);
		}
		else if (s == "dataSupportExponent") {
			dataSupportExponent = getVal(s, TRACKER::params_ptt.dataSupportExponent_img, TRACKER::params_ptt.dataSupportExponent_global, true, 0);
		}
		else if (s == "maxEstInterval") {
			maxEstInterval = getVal(s, TRACKER::params_ptt.maxEstInterval_img, TRACKER::params_ptt.maxEstInterval_global, false, 1);
		}
		else if (s == "initMaxEstTrials") {
			initMaxEstTrials = getVal(s, TRACKER::params_ptt.initMaxEstTrials_img, TRACKER::params_ptt.initMaxEstTrials_global, false, 1);
		}
		else if (s == "propMaxEstTrials") {
			propMaxEstTrials = getVal(s, TRACKER::params_ptt.propMaxEstTrials_img, TRACKER::params_ptt.propMaxEstTrials_global, false, 1);
		}
		else if (s == "triesPerRejectionSampling") {
			triesPerRejectionSampling = getVal(s, TRACKER::params_ptt.triesPerRejectionSampling_img, TRACKER::params_ptt.triesPerRejectionSampling_global, false, 1);
		}
		else if (s == "probeLength") {
			probeLength  = getVal(s, TRACKER::params_ptt.probeLength_img, TRACKER::params_ptt.probeLength_global, false, 0);
		}
		else if (s == "probeQuality") {
			probeQuality = getVal(s, TRACKER::params_ptt.probeQuality_img, TRACKER::params_ptt.probeQuality_global, false, 2);
		}
		else if (s == "probeCount") {
			probeCount 	 = getVal(s, TRACKER::params_ptt.probeCount_img, TRACKER::params_ptt.probeCount_global, false, 1);
		}
		else if (s == "probeRadius") {
			probeRadius  = getVal(s, TRACKER::params_ptt.probeRadius_img, TRACKER::params_ptt.probeRadius_global, true, 0);
		}

	}

	if ((TRACKER::params_ptt.toRefresh.find("minDataSupport") != TRACKER::params_ptt.toRefresh.end()) || (TRACKER::params_ptt.toRefresh.find("dataSupportExponent") != TRACKER::params_ptt.toRefresh.end())) {
		modMinDataSupport = std::pow(minDataSupport,dataSupportExponent);
	}

	if (refreshProbeDisc) {

		if (probeCount==1.0f) {
			probeRadius=0.0f;
		} else {
			if (probeRadius==0.0f) {
				probeCount=1.0f;
			} else {
				if (probeRadius > minRadiusOfCurvature) {
					probeRadius = minRadiusOfCurvature;
				}
			}
		}
	}

}
