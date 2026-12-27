#pragma once

#include "base/nibr.h"
#include "../algorithms/tractographyAlgorithm.h"
#include "../algorithms/ptt/algorithm_ptt_params.h"
#include "../seed/seed.h"
#include "../pathway/pathway.h"
#include "../pathway/harp.h"
#include "../io/tractogramField.h"

#define DEFAULT_IDLETIMELIMIT 120 // If not streamline is computed in the last 120 sec idleTimeLimitReached will be set to true

namespace NIBR {

class PTT_CUDA;

namespace TRACKER 
{

// User parameters
extern Algorithm_Type  algorithm;
extern int             nThreads;
extern int             runTimeLimit;
extern int             idleTimeLimit;
extern bool            useCuda;             // Streamlines are propagated on the GPU
extern Seed            seed;
extern bool            saveSeedIndex;
extern Pathway 		   pw;
extern Params_PTT      params_ptt;
extern Harp            harp;                 // Used if it is ready

// Derived parameters
extern Tractogram                                   tractogram;
extern std::vector<int>                             streamlineLength;
extern std::vector<int>                             seedIndex;
extern TractogramField                              seedIndexField;
extern std::vector<HarpLabel>                       harpLabels;           // Label of each streamline. Empty if HARP is not used.
extern std::chrono::steady_clock::time_point        initTime;
extern std::chrono::steady_clock::time_point        lastTime;
extern bool                                         runtimeLimitReached;  // time passed since the TRACKER was initialized or reset
extern bool                                         idletimeLimitReached; // time passed since the last successful streamline was computed and appended on the tractogram
extern std::size_t                                  currentCount;
extern bool                                         countIsReached;
extern int                                          ready_thread_id;
extern std::mutex                                   trackKeeper;

// Logger
struct Logger {

    std::atomic<std::size_t> log_success_REACHED_MAXLENGTH_LIMIT{0};
    std::atomic<std::size_t> log_success_REACHED_MINDATASUPPORT_LIMIT{0};
    std::atomic<std::size_t> log_success_SATISFIED_PATHWAY_RULES{0};

    std::atomic<std::size_t> log_discard_TOO_SHORT{0};
    std::atomic<std::size_t> log_discard_TOO_LONG{0};
    std::atomic<std::size_t> log_discard_DISCARD_ROI_REACHED{0};
    std::atomic<std::size_t> log_discard_REQUIRED_ROI_NOT_MET{0};
    std::atomic<std::size_t> log_discard_REQUIRED_ROI_ORDER_NOT_MET{0};
    std::atomic<std::size_t> log_discard_CANT_MEET_STOP_CONDITION{0};
    std::atomic<std::size_t> log_discard_ENDED_INSIDE_DISCARD_ROI{0};
    std::atomic<std::size_t> log_discard_REACHED_TIME_LIMIT{0};
    std::atomic<std::size_t> log_discard_HARP_L1{0};
    std::atomic<std::size_t> log_discard_HARP_L2{0};
    std::atomic<std::size_t> log_discard_HARP_L3{0};
    std::atomic<std::size_t> log_discard_HARP_L4{0};
    std::atomic<std::size_t> log_discard_HARP_L5{0};
    std::atomic<std::size_t> log_discard_HARP_L6{0};
    std::atomic<std::size_t> log_discard_HARP_L7{0};
    std::atomic<std::size_t> log_discard_HARP_L8{0};
    std::atomic<std::size_t> log_discard_HARP_UNKEEP{0};
    std::atomic<std::size_t> log_discard_HARP_RULE[HARP_RULE_LIMIT]{};    // For each rule number. Streamlines can break several rules.

    std::atomic<std::size_t> log_failed_UNKNOWN_REASON{0};
    std::atomic<std::size_t> log_failed_BY_THE_ALGORITHM_AT_INITIALIZATION{0};
    std::atomic<std::size_t> log_failed_BY_THE_ALGORITHM{0};

    std::atomic<std::size_t> log_unexpected_TRACKING_STATUS{0};
};

extern Logger trackerLogger;



Tractogram&             getTractogram();
Logger&                 getLogger();
TractogramField&        getSeedIndexField();
Seed&                   getSeed();
Pathway&                getPathway();
Params_PTT&             getParamsPTT();
Harp&                   getHarp();
std::vector<HarpLabel>& getHarpLabels();    // Same order as the streamlines

// Same as running TrackingThread::track for all the seeds, but streamlines are propagated on the GPU. Returns false if there was a problem with the GPU.
bool trackWithCuda(PTT_CUDA& gpu, TractogramWriter* writer);

int  runTime();
int  idleTime();
bool isWithinTimeLimits();

void reset();
void print();

}

}