
#include "wm.h"
#include "math/PDE/FDM.h"
#include "image/image_marchingCubes.h"
#include <array>
#include <unordered_map>

bool NIBR::superpeaks(
        Image<int8_t>& wmLabel,
        Image<double>& solution,
        Image<float>&  peaks,
        Surface*       cortexSurf
)
{
    disp(MSG_INFO,"Computing superpeaks");

    // Create the problem image
    disp(MSG_INFO,"Setting FDM domain and boundary conditions");

    // The solution is 1 at the cortex and 0 at deep white matter. Within thin gyri, it is so close to 1 that the differences between
    // the voxels are lost. These are kept when the problem is solved the other way around, i.e., 0 at the cortex and 1 at deep white matter.
    Image<double> problem;
    problem.create(3, wmLabel.imgDims, wmLabel.pixDims, wmLabel.ijk2xyz, true);

    Image<int8_t> connectedDeepWM;
    connectedDeepWM.createFromTemplate(wmLabel,true);
    imgThresh(connectedDeepWM,wmLabel,WM_DEEP,WM_DEEP);
    auto deepWMcomponents = imgConnectedComponents(connectedDeepWM,CONN27);

    NIBR::Image<int>         deepWMlabels = std::get<0>(deepWMcomponents);
    std::vector<std::size_t> deepWMcounts = std::get<1>(deepWMcomponents);

    Image<int8_t> procWMLabel(wmLabel);

    int selectLabel = 0;
    if (deepWMcounts.size() > 2) {

        std::size_t selectCount = 0;
        std::size_t totalCount  = 0;

        for (std::size_t label = 1; label < deepWMcounts.size(); label++) {
            if (deepWMcounts[label] > selectCount) {
                selectLabel = label;
                selectCount = deepWMcounts[label];
            }
            totalCount += deepWMcounts[label];
        }
        
        double ratio = 100.0 * double(selectCount) /double(totalCount);
        disp(MSG_WARN,"Deep WM has %d connected components. We will use the largest one (%.2f%% of the total volume).", deepWMcounts.size()-1, ratio);

        for (auto n = 0; n < deepWMlabels.numel; n++) {
            if ((deepWMlabels.data[n] != 0) && (deepWMlabels.data[n] != selectLabel)) procWMLabel.data[n] = WM_SUPERFICIAL;
        }

        // deepWMlabels.write("deepWMlabels.nii.gz");
        // procWMLabel.write("procWMLabel.nii.gz");
    }
    
    


    // Neighbor offsets for 27-connected grid.
    // This is needed since we will later interpolate values for gradient computation.
    // If we use a 6-connected grid for setting boundary conditions, 
    // then we will end up with NAN values when interpolating, which contaminates the peaks.
    auto neighborOffsets = get3DNeighbors(CONN27);

    for (int64_t n = 0; n < problem.voxCnt; n++) {
        
        problem.data[n] = FDM_EXTERIOR; // Initialize all points as FDM_EXTERIOR        

        int64_t ijk[7];
        problem.ind2sub(n,ijk);

        int8_t wmVal = procWMLabel.data[n];

        // Outside
        if (wmVal == OUTSIDE) {

            for (const auto& offset : neighborOffsets) {
                int64_t nijk[3] = {ijk[0] + offset[0], ijk[1] + offset[1], ijk[2] + offset[2]};
                if (procWMLabel.isInside(nijk) && (procWMLabel(nijk[0],nijk[1],nijk[2]) > WM_DEEP) ) { // any voxel that is OUTSIDE but neighbors superficial WM
                    problem.data[n] = 0.0; // Dirichlet BC = 0.0
                    break;
                }
            }

        }
        
        // Deep white matter
        if (wmVal == WM_DEEP) {

            for (const auto& offset : neighborOffsets) {
                int64_t nijk[3] = {ijk[0] + offset[0], ijk[1] + offset[1], ijk[2] + offset[2]};
                if (procWMLabel.isInside(nijk) && (procWMLabel(nijk[0],nijk[1],nijk[2]) > WM_DEEP) ) { // any voxel that is within WM_DEEP but neighbors superficial WM
                    problem.data[n] = 1.0; // Dirichlet BC = 1.0
                    break;
                }
            }           

        }
        
        // Superficial white matter
        if (wmVal > WM_DEEP) {
            // Centers of WM_BOUNDARY voxels are outside the surface. If the surface is known, then they are not solved but extrapolated below.
            problem.data[n] = ((cortexSurf != NULL) && (wmVal == WM_BOUNDARY)) ? 0.0 : FDM_INTERIOR; // Unknown value to solve for
        }
        // Else, remains FDM_EXTERIOR
        
    }

    // problem.write("PDE_problem.nii.gz");

    // Distances of the voxels, which are next to the surface, to the surface
    Image<float>         distToSurf;
    std::vector<int64_t> outer; // These voxels are outside the surface and next to superficial white matter

    if (cortexSurf != NULL) {

        distToSurf.createFromTemplate(wmLabel,true);
        for (int64_t n = 0; n < distToSurf.numel; n++) distToSurf.data[n] = NAN;

        auto isOuter = [&](int64_t n)->bool {return (problem.data[n] == 0.0);};

        std::vector<int64_t> nextToSurf;
        for (int64_t n = 0; n < problem.voxCnt; n++) {

            if (isOuter(n)) {
                outer.push_back(n);
                nextToSurf.push_back(n);
            } else if (problem.data[n] == FDM_INTERIOR) {
                int64_t ijk[7];
                problem.ind2sub(n,ijk);
                for (const auto& offset : neighborOffsets) {
                    int64_t nijk[3] = {ijk[0] + offset[0], ijk[1] + offset[1], ijk[2] + offset[2]};
                    if (problem.isInside(nijk) && isOuter(problem.sub2ind(nijk[0],nijk[1],nijk[2]))) {
                        nextToSurf.push_back(n);
                        break;
                    }
                }
            }

        }

        cortexSurf->enablePointCheck(wmLabel.smallestPixDim);

        NIBR::MT::MTRUN(nextToSurf.size(), "Computing distances to surface", [&](const NIBR::MT::TASK& task)->void {
            float p[3];
            distToSurf.to_xyz(nextToSurf[task.no],p);
            distToSurf.data[nextToSurf[task.no]] = std::sqrt(cortexSurf->squaredDistToPoint(p));
        });

    }

    // Solve Laplace's equation using the FDM solver
    if (!FDMsolveLaplacianWithDirichletBC(problem, solution, (cortexSurf != NULL) ? &distToSurf : NULL)) {
        disp(MSG_ERROR,"FDM solver failed");
        return false;
    }

    // The solution is 0 on the surface. Next, it is linearly extrapolated to the voxels outside the surface, using the slopes inside.
    // This is needed for computing the gradients next to the surface. Voxels that are not next to the inside use the slopes of the outer voxels.
    if (cortexSurf != NULL) {

        std::unordered_map<int64_t,double> slopes;

        for (int step = 0; step < 2; step++) {

            std::vector<std::pair<int64_t,double>> newSlopes;

            for (auto n : outer) {

                if (slopes.count(n) > 0) continue;

                int64_t ijk[7];
                problem.ind2sub(n,ijk);

                double sum = 0, total = 0;

                for (const auto& offset : neighborOffsets) {
                    int64_t nijk[3] = {ijk[0] + offset[0], ijk[1] + offset[1], ijk[2] + offset[2]};
                    if (!problem.isInside(nijk)) continue;
                    int64_t m = problem.sub2ind(nijk[0],nijk[1],nijk[2]);
                    if (step == 0) {
                        if (problem.data[m] == FDM_INTERIOR) {sum += solution.data[m]; total += distToSurf.data[m];}
                    } else {
                        auto slope = slopes.find(m);
                        if (slope != slopes.end()) {sum += slope->second; total += 1.0;}
                    }
                }

                if (total > 0) newSlopes.push_back(std::make_pair(n, sum/total));
            }

            slopes.insert(newSlopes.begin(),newSlopes.end());
        }

        for (const auto& slope : slopes) solution.data[slope.first] = -slope.second * distToSurf.data[slope.first];
    }

    // solution.write("solution.nii.gz");

    // Compute gradient field
    disp(MSG_INFO,"Computing gradient field");


    const int64_t   imgDims[7] = {wmLabel.imgDims[0],wmLabel.imgDims[1],wmLabel.imgDims[2],3,1,1,1};
    const float     pixDims[7] = {wmLabel.pixDims[0],wmLabel.pixDims[1],wmLabel.pixDims[2],1,1,1,1};

    peaks.create(4, imgDims, pixDims, wmLabel.ijk2xyz, true);

    for (int64_t n = 0; n < peaks.numel; n++)   peaks.data[n] = 0.0f;

    const double s = wmLabel.smallestPixDim * 0.1;

    auto computePeaks = [&](NIBR::MT::TASK task)->void {

        if (procWMLabel.data[task.no] <= WM_DEEP) return;
        
        int64_t i,j,k;
        peaks.ind2sub(task.no,i,j,k);

        double p[3];
        peaks.to_xyz(task.no,p);

        auto getVal = [&](double dx, double dy, double dz)->double { 
            double q[3] = {p[0] + dx, p[1] + dy, p[2] + dz};
            return solution(q);
        };

        // Gx
        double xh = getVal( s,0,0);
        double xl = getVal(-s,0,0);

        // Gy
        double yh = getVal(0, s,0);
        double yl = getVal(0,-s,0);

        // Gz
        double zh = getVal(0,0, s);
        double zl = getVal(0,0,-s);

        // Gx, Gy, Gz. Peaks point towards the cortex.
        *peaks.at(i,j,k,0) = static_cast<float>((xl-xh) / (2.0*s));
        *peaks.at(i,j,k,1) = static_cast<float>((yl-yh) / (2.0*s));
        *peaks.at(i,j,k,2) = static_cast<float>((zl-zh) / (2.0*s));        

    };

    NIBR::MT::MTRUN(peaks.voxCnt, "Computing super peaks", computePeaks);

    // When the surface is known, a few voxels can be separated from the rest by WM_BOUNDARY voxels. These get the average of the peaks around them.
    if (cortexSurf != NULL) {

        auto isEmpty = [&](int64_t n)->bool {
            int64_t i,j,k;
            wmLabel.ind2sub(n,i,j,k);
            return (*peaks.at(i,j,k,0) == 0.0f) && (*peaks.at(i,j,k,1) == 0.0f) && (*peaks.at(i,j,k,2) == 0.0f);
        };

        std::vector<int64_t> empty;
        for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
            if ((procWMLabel.data[n] > WM_DEEP) && isEmpty(n)) empty.push_back(n);
        }
        const std::size_t emptyCount = empty.size();

        while (!empty.empty()) {

            std::vector<std::pair<int64_t,std::array<double,3>>> filled;
            std::vector<int64_t> remaining;

            for (auto n : empty) {

                int64_t i,j,k;
                wmLabel.ind2sub(n,i,j,k);

                std::array<double,3> sum = {0,0,0};
                int count = 0;

                for (const auto& offset : neighborOffsets) {
                    int64_t nijk[3] = {i + offset[0], j + offset[1], k + offset[2]};
                    if (!wmLabel.isInside(nijk) || (procWMLabel(nijk[0],nijk[1],nijk[2]) <= WM_DEEP)) continue;
                    if (isEmpty(wmLabel.sub2ind(nijk[0],nijk[1],nijk[2]))) continue;
                    for (int d = 0; d < 3; d++) sum[d] += *peaks.at(nijk[0],nijk[1],nijk[2],d);
                    count++;
                }

                if ((count > 0) && ((sum[0] != 0) || (sum[1] != 0) || (sum[2] != 0))) {
                    filled.push_back(std::make_pair(n, std::array<double,3>{sum[0]/count, sum[1]/count, sum[2]/count}));
                } else {
                    remaining.push_back(n);
                }
            }

            if (filled.empty()) break;

            for (const auto& f : filled) {
                int64_t i,j,k;
                wmLabel.ind2sub(f.first,i,j,k);
                for (int d = 0; d < 3; d++) *peaks.at(i,j,k,d) = static_cast<float>(f.second[d]);
            }

            empty = remaining;
        }

        if (emptyCount > 0) disp(MSG_DETAIL,"%d voxels use the superpeaks around them. %d voxels don't have superpeaks.", int(emptyCount-empty.size()), int(empty.size()));
    }

    // Solution is returned as 1 at the cortex and 0 at deep white matter
    for (int64_t n = 0; n < solution.numel; n++) solution.data[n] = 1.0 - solution.data[n];

    return true;
}
