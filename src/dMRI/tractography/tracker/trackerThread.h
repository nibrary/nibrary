#pragma once

#include "base/nibr.h"
#include "../pathway/pathway.h"
#include "../pathway/harp.h"
#include "../io/tractogramWriter.h"

namespace NIBR {

class TractographyAlgorithm;

class TrackingThread {
public:

	TrackingThread(int _id, int _threadId); // _threadId is the thread that runs this object. It must be smaller than TRACKER::nThreads.
	~TrackingThread();

	int                     id;
	int 					threadId;

	TractographyAlgorithm  *method;
	Walker             	   *walker;
	Streamline 				streamline;
	
	float*             		seed_coordinates;
	float*             		seed_init_direction;

	void                    init();
	void                    reset();
	void                    clear();
	bool 		            track(TractogramWriter* writer = NULL); // returns true if tracking was successful. It no writer is provided, then saves in internal tractogram.

	// Parts of track. They are separate, because they are also used when the streamline is propagated on the GPU.
	bool                    begin();                            // Clears everything and gets a new seed. Returns false if there is no seed.
	bool                    canTry() const;                     // Returns false if there is a streamline to keep, or if there should not be any more trials
	void                    startStreamline(bool isInitialized);// Checks the seed point, which must already be appended if isInitialized is true
	void                    checkNewPoint();                    // Checks the pathway rules after a point is appended
	bool                    finishFirstSide();                  // Returns true if the other side should be tracked too
	void                    startOtherSide();                   // Order of the points must already be reversed
	void                    finishOtherSide();
	void                    finishTrial();                      // Makes the final decision, updates the logger, and prepares for the next trial if streamline is not kept
	bool                    save(TractogramWriter* writer);     // Returns false if there is no streamline to keep

private:

	int                     trialNo;
	bool                    appended;   // True if the last position is in the streamline
	HarpLabel               harpLabel;

};

}
