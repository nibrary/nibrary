#include "tracker.h"
#include <climits>
#include <cstdint>

namespace NIBR {
    namespace TRACKER 
    {
        // User parameters
        Algorithm_Type  algorithm;
        int             nThreads;
        int             runTimeLimit;
        int             idleTimeLimit;
        bool            useCuda{false};
        Seed            seed;
        bool            saveSeedIndex;
        Pathway         pw;
        Params_PTT      params_ptt;
        Harp            harp;

        // Derived parameters
        Tractogram                              tractogram;
        std::vector<int>                        streamlineLength;
        std::vector<int>                        seedIndex;
        TractogramField                         seedIndexField;
        std::vector<HarpLabel>                  harpLabels;
        std::chrono::steady_clock::time_point   initTime;
        std::chrono::steady_clock::time_point   lastTime;
        bool                                    runtimeLimitReached;
        bool                                    idletimeLimitReached;
        std::size_t                             currentCount;
        bool                                    countIsReached;
        int                                     ready_thread_id;
        std::mutex                              trackKeeper;
        Logger                                  trackerLogger;

    }
}

using namespace NIBR;


// Loggers

Tractogram&      TRACKER::getTractogram()   {return TRACKER::tractogram;   }

TRACKER::Logger& TRACKER::getLogger()       {return TRACKER::trackerLogger;}

// Uses streamlineLength and currentCount, so it must be called before they are reset
static void clearSeedIndexField() {

    using namespace TRACKER;

    if (seedIndexField.data != NULL) {
        int*** toDel = reinterpret_cast<int***>(seedIndexField.data);
        for (size_t s = 0; s < currentCount; s++) {
            for (int l = 0; l < streamlineLength[s]; l++) {
                delete[] toDel[s][l];
            }
            delete[] toDel[s];
        }
        delete[] toDel;
        seedIndexField.data = NULL;
    }

}

TractogramField& TRACKER::getSeedIndexField() {

    // Clear existing values if any
    clearSeedIndexField();

    // Prepare seed index field
    int*** idx = new int**[currentCount];

    for (size_t n = 0; n < currentCount; n++) {
        idx[n]  = new int*[streamlineLength[n]];
        for (int l = 0; l < streamlineLength[n]; l++) {
            idx[n][l]    = new int[1];
            idx[n][l][0] = (int(l) == seedIndex[n]);
        }
    }

    seedIndexField.owner      = POINT_OWNER;
    seedIndexField.name       = "seedIndex";
    seedIndexField.datatype   = INT32_DT;
    seedIndexField.dimension  = 1;
    seedIndexField.data       = reinterpret_cast<void*>(idx);

    return seedIndexField;
}

Seed&       TRACKER::getSeed()      {return TRACKER::seed;}
Pathway&    TRACKER::getPathway()   {return TRACKER::pw;}
Params_PTT& TRACKER::getParamsPTT() {return TRACKER::params_ptt;}
Harp&       TRACKER::getHarp()      {return TRACKER::harp;}

std::vector<HarpLabel>& TRACKER::getHarpLabels() {return TRACKER::harpLabels;}


void TRACKER::reset() {

    // Reset seed
    seed.reset(); // Sets the seed counter to zero
    runTimeLimit  = (runTimeLimit<=0)  ? INT32_MAX             : runTimeLimit;
    idleTimeLimit = (idleTimeLimit<=0) ? DEFAULT_IDLETIMELIMIT : idleTimeLimit;
    
    // Reset seedIndex and seedIndexField
    clearSeedIndexField();
    seedIndex.clear();
    streamlineLength.clear();
    harpLabels.clear();

    // Reset derived parameters
    tractogram.clear();
    initTime               = std::chrono::steady_clock::now();
    lastTime               = initTime;
    runtimeLimitReached    = false;
    currentCount           = 0;
    countIsReached         = false;
    ready_thread_id        = 0;

    // Reset logger
    trackerLogger.log_success_REACHED_MAXLENGTH_LIMIT           = 0;
    trackerLogger.log_success_REACHED_MINDATASUPPORT_LIMIT      = 0;
    trackerLogger.log_success_SATISFIED_PATHWAY_RULES           = 0;

    trackerLogger.log_discard_TOO_SHORT                         = 0;
    trackerLogger.log_discard_TOO_LONG                          = 0;
    trackerLogger.log_discard_DISCARD_ROI_REACHED               = 0;
    trackerLogger.log_discard_REQUIRED_ROI_NOT_MET              = 0;
    trackerLogger.log_discard_REQUIRED_ROI_ORDER_NOT_MET        = 0;
    trackerLogger.log_discard_CANT_MEET_STOP_CONDITION          = 0;
    trackerLogger.log_discard_ENDED_INSIDE_DISCARD_ROI          = 0;
    trackerLogger.log_discard_REACHED_TIME_LIMIT                = 0;
    trackerLogger.log_discard_HARP_L1                           = 0;
    trackerLogger.log_discard_HARP_L2                           = 0;
    trackerLogger.log_discard_HARP_L3                           = 0;
    trackerLogger.log_discard_HARP_L4                           = 0;
    trackerLogger.log_discard_HARP_L5                           = 0;
    trackerLogger.log_discard_HARP_L6                           = 0;
    trackerLogger.log_discard_HARP_L7                           = 0;
    trackerLogger.log_discard_HARP_L8                           = 0;
    trackerLogger.log_discard_HARP_UNKEEP                       = 0;
    for (auto& count : trackerLogger.log_discard_HARP_RULE) count = 0;

    trackerLogger.log_failed_UNKNOWN_REASON                     = 0;
    trackerLogger.log_failed_BY_THE_ALGORITHM_AT_INITIALIZATION = 0;
    trackerLogger.log_failed_BY_THE_ALGORITHM                   = 0;

    trackerLogger.log_unexpected_TRACKING_STATUS                = 0;

}

void TRACKER::print() {

    disp(MSG_INFO,"GENERAL OPTIONS");

    std::cout << "\033[32m";

    std::cout << "numberOfThreads : " << nThreads  << std::endl;
    if (runTimeLimit==INT32_MAX) {
	    std::cout << "runTimeLimit    : infinite " << std::endl;
    } else {
        std::cout << "runTimeLimit    : " << runTimeLimit/60 << " min"<< std::endl;
    }

    std::cout << "idleTimeLimit   : " << idleTimeLimit/60 << " min" << std::endl;

    std::cout << "\033[0m";
}

int TRACKER::runTime() {
    return int(std::chrono::duration_cast<std::chrono::seconds>(std::chrono::steady_clock::now()-TRACKER::initTime).count());
}

int TRACKER::idleTime() {
    return int(std::chrono::duration_cast<std::chrono::seconds>(std::chrono::steady_clock::now()-TRACKER::lastTime).count());
}

bool TRACKER::isWithinTimeLimits() {
    TRACKER::idletimeLimitReached = (TRACKER::idleTime() > TRACKER::idleTimeLimit);
    TRACKER::runtimeLimitReached  = (TRACKER::runTime()  > TRACKER::runTimeLimit );

    return !(TRACKER::idletimeLimitReached||TRACKER::runtimeLimitReached);
}

