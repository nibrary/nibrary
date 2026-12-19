
#include "wm.h"
#include "math/PDE/FDM.h"
#include "image/image_marchingCubes.h"

bool NIBR::superpeaks(
        Image<int8_t>& wmLabel,
        Image<double>& solution,
        Image<float>&  peaks
)
{
    disp(MSG_INFO,"Computing superpeaks");

    // Create the problem image
    disp(MSG_INFO,"Setting FDM domain and boundary conditions");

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
                    problem.data[n] = 1.0; // Dirichlet BC = 1.0
                    break;
                }
            }

        }
        
        // Deep white matter
        if (wmVal == WM_DEEP) {

            for (const auto& offset : neighborOffsets) {
                int64_t nijk[3] = {ijk[0] + offset[0], ijk[1] + offset[1], ijk[2] + offset[2]};
                if (procWMLabel.isInside(nijk) && (procWMLabel(nijk[0],nijk[1],nijk[2]) > WM_DEEP) ) { // any voxel that is within WM_DEEP but neighbors superficial WM
                    problem.data[n] = 0.0; // Dirichlet BC = 0.0
                    break;
                }
            }           

        }
        
        // Superficial white matter
        if (wmVal > WM_DEEP) {
            problem.data[n] = FDM_INTERIOR; // Unknown value to solve for
        }
        // Else, remains FDM_EXTERIOR
        
    }

    // problem.write("PDE_problem.nii.gz");

    // Solve Laplace's equation using the FDM solver
    if (!FDMsolveLaplacianWithDirichletBC(problem, solution)) {
        disp(MSG_ERROR,"FDM solver failed");
        return false;
    }

    // solution.write("solution.nii.gz");

    // Compute gradient field
    disp(MSG_INFO,"Computing gradient field");


    const int64_t   imgDims[7] = {wmLabel.imgDims[0],wmLabel.imgDims[1],wmLabel.imgDims[2],3,1,1,1};
    const float     pixDims[7] = {wmLabel.pixDims[0],wmLabel.pixDims[1],wmLabel.pixDims[2],1,1,1,1};

    peaks.create(4, imgDims, pixDims, wmLabel.ijk2xyz, true);

    for (int64_t n = 0; n < peaks.numel; n++)   peaks.data[n] = 0.0f;

    float s = wmLabel.smallestPixDim * 0.1f;

    auto computePeaks = [&](NIBR::MT::TASK task)->void {

        if (problem.data[task.no] != FDM_INTERIOR) return;
        
        int64_t i,j,k;
        peaks.ind2sub(task.no,i,j,k);

        float p[3];
        peaks.to_xyz(task.no,p);

        auto getVal = [&](float dx, float dy, float dz)->double { 
            float q[3]  = {p[0] + dx, p[1] + dy, p[2] + dz};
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

        // Gx, Gy, Gz
        *peaks.at(i,j,k,0) = static_cast<float>((xh-xl) / (2.0*s));
        *peaks.at(i,j,k,1) = static_cast<float>((yh-yl) / (2.0*s));
        *peaks.at(i,j,k,2) = static_cast<float>((zh-zl) / (2.0*s));        

    };

    NIBR::MT::MTRUN(peaks.voxCnt, "Computing super peaks", computePeaks);

    return true;
}
