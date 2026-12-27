#include "seedList.h"

using namespace NIBR;

SeederOutputState SeedList::getSeed(float* p, int) {

    const long n = takeSeed();
    if (n < 0) return SEED_REACHED_MAX_COUNT;

    p[0] = seed_coordinates->at(n)[0];
    p[1] = seed_coordinates->at(n)[1];
    p[2] = seed_coordinates->at(n)[2];

    return SEED_OK;

}

SeederOutputState SeedList::getSeed(float* p, float* dir, int) {

    const long n = takeSeed();
    if (n < 0) return SEED_REACHED_MAX_COUNT;
    
    p[0]    = seed_coordinates->at(n)[0];
    p[1]    = seed_coordinates->at(n)[1];
    p[2]    = seed_coordinates->at(n)[2];

    if (!seed_directions->empty()) {
        dir[0]  = seed_directions->at(n)[0];
        dir[1]  = seed_directions->at(n)[1];
        dir[2]  = seed_directions->at(n)[2];
    }

    return SEED_OK;
}

void SeedList::computeSeedCountAndDensity() {
    if (hasDensity) {
        disp(MSG_WARN,"Density is ignored when seed coordinates are explicity defined.");
        count   = maxPossibleSeedCount;
    } else {
        density = 0;
    }
}

void SeedList::computeMaxPossibleSeedCount() {
    maxPossibleSeedCount = seed_coordinates->size();
}

bool SeedList::setSeed(std::vector<Point3D>& p) {

    seed_coordinates = &p;

    threadCount = 1;
    computeMaxPossibleSeedCount();
    computeSeedCountAndDensity();

    mode = SEED_LIST;
    return true;
}

bool SeedList::setSeed(std::vector<Point3D>& p, std::vector<Point3D>& dir) {

    seed_coordinates = &p;
    seed_directions  = &dir;

    if (p.size() != dir.size()) {
        disp(MSG_ERROR,"Size of seed coordinates and directions must be same");
        return false;
    }
    
    threadCount = 1;
    computeMaxPossibleSeedCount();
    computeSeedCountAndDensity();

    mode = SEED_LIST_WITH_DIRECTIONS;
    return true;
}

void SeedList::setNumberOfThreads(int) {
    disp(MSG_WARN,"Can't multithread when seeding from a list.");
    threadCount = 1;
    return;
}