#include "tractogramDerivatives.h"
#include "dMRI/tractography/utility/streamline_operators.h"

using namespace NIBR;

namespace {

// Computes (connectivity at forwShift*step) - (connectivity at backShift*step)
bool computeDiff_nosurf_weighted_direct(const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step, float forwShift, float backShift)
{

    if (!prepDerivative(temp,maskImg,tractogram,dirs,dirList,step)) return false;

    bool*** mask = new bool**[maskImg.imgDims[0]];
    for (int i = 0; i < maskImg.imgDims[0]; i++) {
        mask[i] = new bool*[maskImg.imgDims[1]];
        for (int j = 0; j < maskImg.imgDims[1]; j++) {
            mask[i][j] = new bool[maskImg.imgDims[2]];
            for (int k = 0; k < maskImg.imgDims[2]; k++)
                mask[i][j][k] = (maskImg(i,j,k)>0);
        }
    }

    Gaussian3D_evaluator_4squaredDist G(4*temp.pixDims[0]*temp.pixDims[0], temp.pixDims[0]*0.5, 1000000);

    // Create mutex for each voxel for saving img
    std::vector<std::mutex> voxMutex(temp.voxCnt);

    auto func = std::function<void (std::unordered_map<int64_t,float>*, NIBR::Image<int>*, int*, NIBR::Segment&,void*)>(save3DGaussianLineIntegral<int>);

    bool success = true;

    for (auto no : dirList) {

        Image<float> img;
        img.createFromTemplate(temp,true);

        Image<int> shiftForw = shiftImage(temp, dirs[no], step*forwShift);
        Image<int> shiftBack = shiftImage(temp, dirs[no], step*backShift);

        auto processStreamline = [&](const MT::TASK& task)->void {

            std::unordered_map<int64_t,float> voxIdxForw = traceStreamline<int>(&tractogram, task.no, shiftForw, mask, func, (void*)(&G));
            std::unordered_map<int64_t,float> voxIdxBack = traceStreamline<int>(&tractogram, task.no, shiftBack, mask, func, (void*)(&G));

            // Compute the derivative contribution from this streamline for the traced voxels
            std::unordered_map<int64_t, float> derivativeContribution;

            // Iterate over the positive contributions
            for (const auto& [voxId, pos] : voxIdxForw) {
                auto itNeg = voxIdxBack.find(voxId);
                float neg = (itNeg != voxIdxBack.end()) ? itNeg->second : 0.0f;
                derivativeContribution[voxId] = pos - neg;
            }

            // Insert missing negative contributions
            for (const auto& [voxId, neg] : voxIdxBack) {
                derivativeContribution.insert({voxId, -neg});
            }

            for (const auto& [voxId, der] : derivativeContribution) {
                std::lock_guard<std::mutex> lock(voxMutex[voxId]);
                img.data[voxId] += der / step;
            }

        };
        MT::MTRUN(tractogram.numberOfStreamlines,"Computing direction: " + std::to_string(no+1),processStreamline);

        const std::string fname = prefix + "_weighted-direct_dir-" + std::to_string(no+1) + ".nii.gz";
        img.write(fname);
        if (!existsFile(fname)) {
            disp(MSG_ERROR,"Can't write %s", fname.c_str());
            success = false;
            break;
        }
        
    }

    // Clean up
    for (int i = 0; i < maskImg.imgDims[0]; i++) {
        for (int j = 0; j < maskImg.imgDims[1]; j++) {
            delete[] mask[i][j];
        }
        delete[] mask[i];
    }
    delete[] mask;

    return success;
    
}

}

bool NIBR::structuralConnectivityForwardDiff_nosurf_weighted_direct(const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step)
{
    return computeDiff_nosurf_weighted_direct(prefix,temp,maskImg,tractogram,dirs,dirList,step,1.0f,0.0f);
}

bool NIBR::structuralConnectivityCentralDiff_nosurf_weighted_direct(const std::string& prefix,Image<float>& temp,Image<int8_t>& maskImg,TractogramReader& tractogram, std::vector<Point3D>& dirs, std::vector<int>& dirList, float step)
{
    return computeDiff_nosurf_weighted_direct(prefix,temp,maskImg,tractogram,dirs,dirList,step,0.5f,-0.5f);
}
