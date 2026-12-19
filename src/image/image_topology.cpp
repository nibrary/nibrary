#include "image_topology.h"
#include "image_morphological.h"
#include <algorithm>
#include <array>
#include <queue>

using namespace NIBR;

namespace {

    // Neighbors of each voxel in a 3x3x3 block, where the index of a voxel is x + 3*y + 9*z, and the center is 13
    struct BlockNeighbors {

        std::array<std::vector<int>,27> inside;  // 27-connected. The center is not included.
        std::array<std::vector<int>,27> outside; // 6-connected.  The center and the corners are not included.

        BlockNeighbors() {

            auto isCorner = [](int n)->bool {return (n%3 != 1) && ((n/3)%3 != 1) && (n/9 != 1);};

            for (int a = 0; a < 27; a++) {
                for (int b = 0; b < 27; b++) {

                    if ((a == b) || (a == 13) || (b == 13)) continue;

                    int dx = std::abs(a%3     - b%3);
                    int dy = std::abs((a/3)%3 - (b/3)%3);
                    int dz = std::abs(a/9     - b/9);

                    if ((dx < 2) && (dy < 2) && (dz < 2)) inside[a].push_back(b);

                    if ((dx + dy + dz == 1) && !isCorner(a) && !isCorner(b)) outside[a].push_back(b);

                }
            }

        }

    };

    // The topology does not change when the center voxel is added or removed, if and only if within the 3x3x3 block
    // (i)  the remaining inside voxels make a single 27-connected component, and
    // (ii) the outside voxels, which touch a face of the center voxel, belong to a single 6-connected component without using the corners
    bool isSimple(const std::array<bool,27>& block)
    {
        static const BlockNeighbors neighbors;

        auto isSingleComponent = [&](bool val, const std::array<std::vector<int>,27>& conn, const std::vector<int>& seeds)->bool {

            std::array<bool,27> visited{};
            std::array<int,27>  stack;
            int count = 0;

            for (int seed : seeds) {

                if ((block[seed] != val) || visited[seed]) continue;

                if (++count > 1) return false;

                int top = 0;
                stack[top++]  = seed;
                visited[seed] = true;

                while (top > 0) {
                    int cur = stack[--top];
                    for (int n : conn[cur]) {
                        if ((block[n] == val) && !visited[n]) {
                            visited[n]   = true;
                            stack[top++] = n;
                        }
                    }
                }
            }

            return count == 1;

        };

        static const std::vector<int> faces = {4,10,12,14,16,22};
        static const std::vector<int> all   = {0,1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,23,24,25,26};

        return isSingleComponent(false, neighbors.outside, faces) && isSingleComponent(true, neighbors.inside, all);
    }

    bool haveSameDimensions(Image<bool>& a, Image<bool>& b, Image<float>& c)
    {
        for (int d = 0; d < 3; d++) {
            if ((a.imgDims[d] != b.imgDims[d]) || (a.imgDims[d] != c.imgDims[d])) {
                disp(MSG_ERROR,"Images must have the same dimensions");
                return false;
            }
        }
        return true;
    }

    // Changes the voxels with the value "from" to the opposite, if they are "allowed" and the topology stays the same.
    // Voxels with the smallest priority value are changed first.
    template<typename Allowed, typename Priority>
    void changeSimpleVoxels(Image<bool>& mask, bool from, Allowed allowed, Priority priority)
    {

        auto isInMask = [&](int64_t i, int64_t j, int64_t k)->bool {
            return mask.isInside(i,j,k) && mask.data[mask.sub2ind(i,j,k)];
        };

        // Ties are ordered by the voxel index, so results are always the same
        typedef std::pair<float,int64_t> Candidate;
        std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>> candidates;
        std::vector<bool> isQueued(mask.voxCnt,false);

        auto addCandidate = [&](int64_t n)->void {
            if ((mask.data[n] == from) && !isQueued[n] && allowed(n)) {
                isQueued[n] = true;
                candidates.push(std::make_pair(priority(n),n));
            }
        };

        // Start from the voxels, which have a face between the inside and the outside
        for (int64_t n = 0; n < mask.voxCnt; n++) {

            if (mask.data[n] != from) continue;

            int64_t i,j,k;
            mask.ind2sub(n,i,j,k);

            for (const auto& o : N6) {
                if (isInMask(i+o[0],j+o[1],k+o[2]) != from) {
                    addCandidate(n);
                    break;
                }
            }
        }

        while (!candidates.empty()) {

            int64_t n = candidates.top().second;
            candidates.pop();
            isQueued[n] = false;

            int64_t i,j,k;
            mask.ind2sub(n,i,j,k);

            std::array<bool,27> block;
            for (int b = 0; b < 27; b++) block[b] = isInMask(i+b%3-1, j+(b/3)%3-1, k+b/9-1);

            if (!isSimple(block)) continue;

            mask.data[n] = !from;

            // It might be possible to change the neighbors now
            for (const auto& o : N27) {
                if (mask.isInside(i+o[0],j+o[1],k+o[2])) addCandidate(mask.sub2ind(i+o[0],j+o[1],k+o[2]));
            }

        }

    }

}

bool NIBR::imgPeel(Image<bool>& mask, Image<bool>& keep, Image<float>& order)
{
    if (!haveSameDimensions(mask,keep,order)) return false;

    changeSimpleVoxels(mask, true, [&](int64_t n)->bool {return !keep.data[n];}, [&](int64_t n)->float {return order.data[n];});

    return true;
}

bool NIBR::imgGrow(Image<bool>& mask, Image<bool>& limit, Image<float>& order)
{
    if (!haveSameDimensions(mask,limit,order)) return false;

    changeSimpleVoxels(mask, false, [&](int64_t n)->bool {return limit.data[n];}, [&](int64_t n)->float {return -order.data[n];});

    return true;
}

bool NIBR::imgMakeSolid(Image<bool>& mask, Image<float>& order)
{
    if (!haveSameDimensions(mask,mask,order)) return false;

    // Marks the largest component
    auto findLargest = [](Image<bool>& img, CONN3D conn)->Image<bool> {

        auto  components = imgConnectedComponents(img,conn);
        auto& labels     = std::get<0>(components);
        auto& counts     = std::get<1>(components); // counts[0] is for the background, and it is 0

        int largest = std::distance(counts.begin(), std::max_element(counts.begin(),counts.end()));

        Image<bool> out;
        out.createFromTemplate(img,true);
        for (int64_t n = 0; n < img.voxCnt; n++) out.data[n] = img.data[n] && (labels.data[n] == largest);
        return out;

    };

    Image<bool> solid = findLargest(mask,CONN27);

    // Fill the cavities, which are the outside voxels that are not connected to the edges of the image
    Image<bool> visited;
    visited.createFromTemplate(mask,true);
    for (int64_t n = 0; n < mask.voxCnt; n++) visited.data[n] = false;
    std::vector<int64_t> stack;

    auto visit = [&](int64_t i, int64_t j, int64_t k)->void {
        if (!solid.isInside(i,j,k)) return;
        int64_t n = solid.sub2ind(i,j,k);
        if (solid.data[n] || visited.data[n]) return;
        visited.data[n] = true;
        stack.push_back(n);
    };

    int64_t seed = -1;

    for (int64_t n = 0; n < solid.voxCnt; n++) {
        int64_t i,j,k;
        solid.ind2sub(n,i,j,k);
        if ((i==0) || (j==0) || (k==0) || (i==solid.imgDims[0]-1) || (j==solid.imgDims[1]-1) || (k==solid.imgDims[2]-1)) visit(i,j,k);
        if (solid.data[n] && ((seed == -1) || (order.data[n] > order.data[seed]))) seed = n;
    }

    if (seed == -1) return true; // Mask is empty

    while (!stack.empty()) {
        int64_t i,j,k;
        solid.ind2sub(stack.back(),i,j,k);
        stack.pop_back();
        for (const auto& o : N6) visit(i+o[0],j+o[1],k+o[2]);
    }

    for (int64_t n = 0; n < solid.voxCnt; n++) solid.data[n] = !visited.data[n];

    // A single voxel does not have any tunnels or cavities, and they can't appear when it grows
    for (int64_t n = 0; n < mask.voxCnt; n++) mask.data[n] = (n == seed);

    return imgGrow(mask,solid,order);
}
