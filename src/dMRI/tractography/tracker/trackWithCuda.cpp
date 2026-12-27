#ifdef HAVE_CUDA

#include <algorithm>
#include <memory>
#include "tracker.h"
#include "trackerThread.h"
#include "../algorithms/ptt/algorithm_ptt.h"
#include "../algorithms/ptt/pttCuda.cuh"

using namespace NIBR;

namespace {

// Decides when to start with new seeds, and which streamlines are saved.
// Short streamlines finish before the others. In order not to favor them, the first streamlines in the order of seeds are saved, not the first ones to finish.
class SeedKeeper {

public:

    SeedKeeper(TractogramWriter* _writer) : writer(_writer), count(TRACKER::seed.getCount()) {}

    // Returns the order of the new seed, or -1 if there should not be a new one now
    long start() {
        std::lock_guard<std::mutex> lock(mx);
        // Number of streamlines that are expected, if those in progress are kept as often as the others until now
        const double expected = kept + double(inProgress)*(kept+1)/(finished+1);
        if (!hasSeeds || (expected >= count)) return -1;
        inProgress++;
        return seedCnt++;
    }

    void noMoreSeeds() {std::lock_guard<std::mutex> lock(mx); inProgress--; hasSeeds = false;}
    void fail()        {std::lock_guard<std::mutex> lock(mx); inProgress--; finished++;}

    void keep(long order, std::unique_ptr<TrackingThread>& t) {
        {
            std::lock_guard<std::mutex> lock(mx);
            const bool isCertain = (kept + inProgress) <= count;   // There can't be enough streamlines from earlier seeds to replace this one
            inProgress--;
            finished++;
            kept++;
            if (!isCertain) {
                const int id = t->id;
                waiting.emplace_back(order,std::move(t));
                t = std::make_unique<TrackingThread>(id,0);
                TRACKER::lastTime = std::chrono::steady_clock::now();
                return;
            }
        }
        t->save(writer);
    }

    void saveWaiting() {
        std::sort(waiting.begin(),waiting.end(),[](const auto& a, const auto& b) {return a.first < b.first;});
        for (auto& w : waiting) {
            if (TRACKER::countIsReached) break;
            w.second->save(writer);
        }
        waiting.clear();
    }

    bool isFinished() {std::lock_guard<std::mutex> lock(mx); return inProgress == 0;}

private:

    std::mutex        mx;
    TractogramWriter* writer;
    long              count;           // Number of streamlines that are needed
    bool              hasSeeds{true};
    long              seedCnt{0}, inProgress{0}, finished{0}, kept{0};
    std::vector<std::pair<long,std::unique_ptr<TrackingThread>>> waiting;

};

struct Slot {
    std::unique_ptr<TrackingThread> tracker;
    long                            order{-1};      // Order of the seed
    bool                            isOtherSide{false};
};

}

bool TRACKER::trackWithCuda(PTT_CUDA& gpu, TractogramWriter* writer) {

    constexpr int TASKSIZE = 256;   // Slots that are given to a thread at once

    const int slotCount = gpu.getSlotCount();
    const int taskCount = (slotCount+TASKSIZE-1)/TASKSIZE;

    SeedKeeper keeper(writer);

    std::vector<std::unique_ptr<TrackWith_PTT>> algorithms;     // Used only for canStartAt
    for (int n=0; n<nThreads; n++) algorithms.push_back(std::make_unique<TrackWith_PTT>());

    std::vector<Slot>              slots[PTT_CUDA::GROUPS];
    std::vector<PTT_CUDA::Command> commands[PTT_CUDA::GROUPS];
    std::vector<PTT_CUDA::Seed>    seeds[PTT_CUDA::GROUPS];

    for (int g=0; g<PTT_CUDA::GROUPS; g++) {
        slots[g].resize(slotCount);
        for (int n=0; n<slotCount; n++) slots[g][n].tracker = std::make_unique<TrackingThread>(g*slotCount+n,0);
        commands[g].assign(slotCount,PTT_CUDA::SKIP);
        seeds[g].assign(slotCount,{});
    }

    // Uses the result of the last run, and decides what to do next. This is the same as TrackingThread::track.
    auto update = [&](Slot& slot, PTT_CUDA::Command& command, PTT_CUDA::Seed& seed, const PTT_CUDA::Result& result, int threadId) {

        auto& t = slot.tracker;

        // Starts the next trial at the same seed
        auto startTrial = [&]()->bool {
            while (t->canTry()) {
                algorithms[threadId]->fetchParams(t->seed_coordinates);
                if (algorithms[threadId]->canStartAt(t->seed_coordinates)) {
                    std::copy_n(t->seed_coordinates,3,seed.p);
                    if (t->seed_init_direction != NULL) std::copy_n(t->seed_init_direction,3,seed.dir);
                    slot.isOtherSide = false;
                    command          = PTT_CUDA::START;
                    return true;
                }
                t->startStreamline(false);
                t->finishTrial();
            }
            return false;
        };

        if (command != PTT_CUDA::SKIP) {

            if (command == PTT_CUDA::START) {
                if (result.status != PTT_CUDA::FAILED) t->streamline.push_back({seed.p[0],seed.p[1],seed.p[2]});
                t->startStreamline(result.status != PTT_CUDA::FAILED);
            }

            auto& action = t->walker->action;

            auto setFailed = [&]() {
                action                   = FAIL;
                t->walker->failingReason = FAILED_BY_THE_ALGORITHM;
            };

            if ((command == PTT_CUDA::FLIP) && (result.status == PTT_CUDA::FAILED)) {

                setFailed();

            } else if (action != FAIL) {

                for (int n=0; (action == CONTINUE) && (n < result.pointCnt); n++) {
                    t->streamline.push_back({result.p[n][0],result.p[n][1],result.p[n][2]});
                    t->checkNewPoint();
                }

                if ((action == CONTINUE) && (result.status == PTT_CUDA::RUNNING)) {
                    command = PTT_CUDA::CONTINUE;
                    return;
                }

                if ((action == CONTINUE) && (result.status == PTT_CUDA::BROKEN)) setFailed();

                if (slot.isOtherSide) {
                    t->finishOtherSide();
                } else if (t->finishFirstSide()) {
                    std::reverse(t->streamline.begin(),t->streamline.end());
                    t->startOtherSide();
                    if (action == CONTINUE) {
                        slot.isOtherSide = true;
                        command          = PTT_CUDA::FLIP;
                        return;
                    }
                    t->finishOtherSide();
                }

            }

            t->finishTrial();

            if (startTrial()) return;

            if (t->walker->action == KEEP) keeper.keep(slot.order,t);
            else                           keeper.fail();

        }

        // Get a new seed where tracking can start
        command    = PTT_CUDA::SKIP;
        slot.order = keeper.start();
        if (slot.order < 0) return;

        t->threadId = threadId;
        while (t->begin()) {
            if (startTrial()) return;
            if (runtimeLimitReached || idletimeLimitReached) {
                keeper.fail();
                return;
            }
        }
        keeper.noMoreSeeds();

    };

    bool isSuccessful = true;

    // While the GPU works on a group, results of the other group are used here
    for (int g=0; isWithinTimeLimits(); g=(g+1)%PTT_CUDA::GROUPS) {

        const PTT_CUDA::Result* results = gpu.wait(g);
        if (results == NULL) {isSuccessful = false; break;}

        MT::MTRUN(taskCount, nThreads, [&](const MT::TASK& task) {
            for (int n=task.no*TASKSIZE; n<std::min(int(task.no+1)*TASKSIZE,slotCount); n++)
                update(slots[g][n],commands[g][n],seeds[g][n],results[n],task.threadId);
        });

        if (keeper.isFinished()) break;

        if (!gpu.run(g,commands[g],seeds[g])) {isSuccessful = false; break;}
    }

    // Unfinished streamlines are only possible when there is no time left or if there was a problem
    for (int g=0; g<PTT_CUDA::GROUPS; g++) {
        for (int n=0; n<slotCount; n++) {
            if (!isSuccessful || (commands[g][n] == PTT_CUDA::SKIP)) continue;
            auto& walker = slots[g][n].tracker->walker;
            if (walker == NULL) continue;
            walker->action           = DISCARD;
            walker->discardingReason = REACHED_TIME_LIMIT;
            slots[g][n].tracker->finishTrial();
        }
    }

    keeper.saveWaiting();

    if (!isSuccessful) disp(MSG_ERROR, "Tracking stopped because of a problem with the GPU");
    return isSuccessful;

}

#endif
