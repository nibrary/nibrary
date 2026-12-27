#pragma once

// Moves many streamlines at the same time on the GPU using PTT. Rules and seeding stay on the CPU.
// Each streamline is in a slot, and commands tell what to do with it. There are two groups of slots, so that
// the CPU can work on one of them while the GPU works on the other. This header can be used without CUDA.

#include <cstdint>
#include <memory>
#include <vector>

namespace NIBR {

class Params_PTT;

class PTT_CUDA {

public:

    enum Command : uint8_t {
        SKIP,
        START,      // Finds a starting curve at the seed, and tracks the first side
        FLIP,       // Tracks the other side
        CONTINUE
    };

    enum Status : int16_t {
        NOT_RUN,
        RUNNING,
        STOPPED,    // Streamline ends at the last point
        BROKEN,     // Sampling failed after the last point. Only possible with useLegacySampling.
        FAILED      // No starting curve for this side
    };

    static constexpr int GROUPS = 2;
    static constexpr int POINTS = 20;    // Highest number of points in a run

    struct Seed {
        float p[3];
        float dir[3];   // Not used, unless seeds have directions
    };

    struct Result {
        float   p[POINTS][3];
        int16_t status;
        int16_t pointCnt;   // Last point is also included when the streamline stops before reaching the next output step
    };

    PTT_CUDA();
    ~PTT_CUDA();

    static bool isAvailable();  // Returns false if there is no GPU that can be used

    // Copies the images and parameters to the GPU. Returns false if this is not possible.
    bool init(const Params_PTT& params, int slotCount, bool seedsHaveDirections = false);
    int  getSlotCount() const; // In a group

    // Finds the next points. Returns immediately. Inputs can be changed after that, but results are ready only after wait. Seeds are only used with START.
    bool          run(int group, const std::vector<Command>& commands, const std::vector<Seed>& seeds);
    const Result* wait(int group);  // Returns NULL if there was an error. Results are valid until the group runs again.

    // Data support at the positions p for directions dir, and for the probes with frames F and curvatures k. For tests.
    std::vector<float> calcLocalDataSupport(const std::vector<float>& p, const std::vector<float>& dir);
    std::vector<float> calcDataSupport(const std::vector<float>& p, const std::vector<float>& F, const std::vector<float>& k);

private:

    struct Impl;
    std::unique_ptr<Impl> impl;

};

}
