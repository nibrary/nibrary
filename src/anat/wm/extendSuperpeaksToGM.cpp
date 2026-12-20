#include "wm.h"
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <unordered_map>

bool NIBR::extendSuperpeaksToGM(
        Image<int8_t>& wmLabel,
        Image<float>*  peaks,
        Surface&       wmSurf,
        Surface&       pialSurf,
        SurfaceField&  cortexLabels
)
{
    disp(MSG_INFO,"Extending superpeaks to gray matter");

    bool isMatching = (wmSurf.nv == pialSurf.nv) && (wmSurf.nf == pialSurf.nf);
    for (int f = 0; isMatching && (f < wmSurf.nf); f++) {
        for (int i = 0; i < 3; i++) isMatching = isMatching && (wmSurf.faces[f][i] == pialSurf.faces[f][i]);
    }
    if (!isMatching) {
        disp(MSG_ERROR,"White matter and pial surfaces must have the same vertices and faces");
        return false;
    }

    if ((cortexLabels.owner != VERTEX) || (cortexLabels.idata == NULL)) {
        disp(MSG_ERROR,"Cortex labels must be an integer field of the vertices");
        return false;
    }

    // Lines go from the white matter surface to the pial surface. Peaks are along the lines, and they have the length that they have on the white matter surface.
    std::vector<std::array<float,3>> lines(wmSurf.nv);
    std::vector<double>              peakLengths(wmSurf.nv,0);

    double sum   = 0;
    int    count = 0;

    for (int v = 0; v < wmSurf.nv; v++) {

        for (int d = 0; d < 3; d++) lines[v][d] = pialSurf.vertices[v][d] - wmSurf.vertices[v][d];

        if ((peaks == NULL) || (cortexLabels.idata[v][0] == 0)) continue;

        float peak[3];
        (*peaks)(wmSurf.vertices[v],peak);
        peakLengths[v] = norm(peak);

        if (peakLengths[v] >= FLT_MIN) {
            sum += peakLengths[v];
            count++;
        }
    }

    // If there are no superpeaks around a vertex, then the average length is used
    const double meanLength = (count > 0) ? (sum/count) : 1.0;

    std::vector<std::array<float,3>> vertexPeaks(wmSurf.nv);
    for (int v = 0; v < wmSurf.nv; v++) {
        const double lineLength = norm(lines[v].data());
        const double peakLength = (peakLengths[v] >= FLT_MIN) ? peakLengths[v] : meanLength;
        for (int d = 0; d < 3; d++) vertexPeaks[v][d] = (lineLength > 0) ? float(lines[v][d]*peakLength/lineLength) : 0.0f;
    }

    // Space between each white matter face and the matching pial face is filled with points, which are at most half a voxel apart.
    // Each voxel has the average of the peaks of the points that are in it.
    struct VoxelPeak { std::array<double,3> sum = {0,0,0}; int64_t count = 0; };
    std::unordered_map<int64_t,VoxelPeak> gm;

    const double maxGap = wmLabel.smallestPixDim * 0.5;

    for (int f = 0; f < wmSurf.nf; f++) {

        const int* face = wmSurf.faces[f];

        if ((cortexLabels.idata[face[0]][0] == 0) || (cortexLabels.idata[face[1]][0] == 0) || (cortexLabels.idata[face[2]][0] == 0)) continue;

        double maxEdge = 0;
        double maxLine = 0;
        for (int i = 0; i < 3; i++) {
            maxEdge = std::max(maxEdge, dist(wmSurf.vertices[face[i]],   wmSurf.vertices[face[(i+1)%3]]));
            maxEdge = std::max(maxEdge, dist(pialSurf.vertices[face[i]], pialSurf.vertices[face[(i+1)%3]]));
            maxLine = std::max(maxLine, norm(lines[face[i]].data()));
        }

        const int edgeSteps = std::max(1, int(std::ceil(maxEdge/maxGap)));
        const int lineSteps = std::max(1, int(std::ceil(maxLine/maxGap)));

        for (int a = 0; a <= edgeSteps; a++) {
            for (int b = 0; b <= (edgeSteps-a); b++) {

                const float w[3] = {float(a)/edgeSteps, float(b)/edgeSteps, float(edgeSteps-a-b)/edgeSteps};

                float start[3] = {0,0,0};
                float line[3]  = {0,0,0};
                float peak[3]  = {0,0,0};
                for (int i = 0; i < 3; i++) {
                    for (int d = 0; d < 3; d++) {
                        start[d] += w[i] * wmSurf.vertices[face[i]][d];
                        line[d]  += w[i] * lines[face[i]][d];
                        peak[d]  += w[i] * vertexPeaks[face[i]][d];
                    }
                }

                for (int s = 0; s <= lineSteps; s++) {

                    const float t    = float(s)/lineSteps;
                    const float p[3] = {start[0] + t*line[0], start[1] + t*line[1], start[2] + t*line[2]};

                    int64_t ijk[3];
                    wmLabel.to_ijk(p,ijk);
                    if (!wmLabel.isInside(ijk)) continue;

                    const int64_t n = wmLabel.sub2ind(ijk[0],ijk[1],ijk[2]);
                    if (wmLabel.data[n] != OUTSIDE) continue;

                    auto& voxel = gm[n];
                    for (int d = 0; d < 3; d++) voxel.sum[d] += peak[d];
                    voxel.count++;
                }
            }
        }
    }

    for (const auto& voxel : gm) {

        wmLabel.data[voxel.first] = WM_CORTICAL_GM;
        if (peaks == NULL) continue;

        int64_t i,j,k;
        wmLabel.ind2sub(voxel.first,i,j,k);
        for (int d = 0; d < 3; d++) *peaks->at(i,j,k,d) = static_cast<float>(voxel.second.sum[d]/double(voxel.second.count));
    }

    disp(MSG_DETAIL,"Superpeaks are extended to %d voxels in gray matter", int(gm.size()));

    return true;
}
