#include "tractogramDerivatives.h"
#include "dMRI/tractography/mappers/tractogram2imageMapper.h"
#include "dMRI/tractography/mappers/gridder_4mask.h"

#define DEFAULTSTEPSCALER 0.25 // By default we will shift the voxel by 25%

using namespace NIBR;

Image<int> NIBR::shiftImage(const Image<float>& temp, const Point3D& dir, float step)
{
    // Only the translation is changed, so voxel indices are the same as in temp, also when temp is rotated or flipped
    float ijk2xyz[3][4];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 4; j++) {
            ijk2xyz[i][j] = temp.ijk2xyz[i][j];
        }
        ijk2xyz[i][3] += dir[i]*step;
    }

    Image<int> shiftImg;
    shiftImg.create(3, temp.imgDims, temp.pixDims, ijk2xyz, false);

    return shiftImg;
}

bool NIBR::prepDerivative(Image<float>& temp, Image<int8_t>& maskImg, TractogramReader& tractogram, const std::vector<Point3D>& dirs, const std::vector<int>& dirList, float& step)
{

    for (const auto& n : dirList) {
        if ((n < 0) || (n >= int(dirs.size()))) {
            disp(MSG_ERROR,"Direction %d does not exist. There are %d directions.", n+1, int(dirs.size()));
            return false;
        }
    }

    if (std::isnan(step) || (step<=0)) {
        step = temp.pixDims[0]*DEFAULTSTEPSCALER;
    }

    disp(MSG_DETAIL,"Derivative will be computed along %d directions with step size %.2f", int(dirList.size()),step);
    for (const auto& n : dirList) {
        disp(MSG_DETAIL,"Dir %d: [%.2f,%.2f,%.2f]",n+1,dirs[n][0],dirs[n][1],dirs[n][2]);
    }

    if (maskImg.imgDims[0]==0) {
        maskImg.create(3, temp.imgDims, temp.pixDims, temp.ijk2xyz, false);
        Tractogram2ImageMapper<int8_t> maskMaker(&tractogram,&maskImg);
        allocateGrid_4mask(&maskMaker);
        maskMaker.run(processor_4mask<int8_t>, outputCompiler_4mask<int8_t>);
        deallocateGrid_4mask(&maskMaker);
    } else if (!hasSameGrid(temp,maskImg)) {
        disp(MSG_ERROR,"Mask and output images must have the same dimensions and coordinate space.");
        return false;
    }

    return true;
}
