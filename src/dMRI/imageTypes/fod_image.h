#pragma once

#include "base/nibr.h"
#include "math/core.h"
#include "math/sphericalHarmonics_aux.h"
#include "math/sphericalHarmonics.h"
#include "image/image.h"
#include "vector"

namespace NIBR
{

    class FOD_Image : public NIBR::Image<float> {
        
    public:
        FOD_Image();
        FOD_Image(std::string _filePath);
        FOD_Image(const char* _filePath) : FOD_Image(std::string(_filePath)) {}

        FOD_Image(std::string _filePath,std::string _sphereFilePath);
        FOD_Image(const char* _filePath,const char* _sphereFilePath) : FOD_Image(std::string(_filePath), std::string(_sphereFilePath)) {}


        ~FOD_Image();
        
        bool    read();
        float   getFODamp(float *p, float* tan) { return fodAmp(this,p,tan);}
        float   getMaxFODamp(float *p, float radius); // getFODamp is not higher than this within the given distance (mm) to p, in any direction
        int     getSHorder() {return shOrder;}
        
        void                            setOrderOfDirections(NIBR::OrderOfDirections ord)   {orderOfDirections=ord;}
        NIBR::OrderOfDirections         getOrderOfDirections()                              {return orderOfDirections;}  
        
        void                            setSHprecomputationResolution(int num)              {SHprecomputationResolution=num;}
        int                             getSHprecomputationResolution()                     {return SHprecomputationResolution;}  
        
        void                            setdiscretizationFlag(bool f) {discretizationFlag=f;}
        bool                            getdiscretizationFlag()       {return discretizationFlag;}

        bool                            getIsSphereSliced() {return isspheresliced;}        
        std::string                     getSphereFileName() {return sphereFileName;}

        void                            fodIsAsym()   {isAsym = true;}
        void                            fodIsSym()    {isAsym = false;}
        bool                            isFodAsym()   {return  isAsym;}
        bool                            isFodSym()    {return !isAsym;}

        // Volume of each direction when discretized. See vertexCoord2volInd for how to use it.
        const int*                      getDirectionTable()     {return discVolSphInds;}
        int                             getDirectionTableDim()  {return discVolSphDim;}
        const SH*                       getSH()                 {return sh;}                // NULL when discretized

        std::vector<Point3D>            getCoordinates() { return isspheresliced ? sphereCoords : discVolSphCoords;}


    private:
        bool                                isAsym;
        bool                                hasNoOddCoeffs;
        int                                 shOrder;
        int                                 SHprecomputationResolution;
        NIBR::OrderOfDirections             orderOfDirections;
        bool                                discretizationFlag;
        SH*                                 sh;
        void                                setSH();
        
        int                                 discVolSphDim;
        int*                                discVolSphInds;
        std::vector<Point3D>                discVolSphCoords;
        float                               discVolSphRadius;
        float                               discVolSphShift;
        
        void                                fillDiscVolSph();
        int64_t                             vertexCoord2volInd(float* vertexCoord);
        
        bool                                isspheresliced;
        std::vector<float>                  maxAmp;     // Highest amplitude of each voxel

        std::string                         sphereFileName;
        std::vector<Point3D>                sphereCoords;
        
        std::function<float(FOD_Image*, float *p, float* tan)> fodAmp;
        
        float ampWithDiscretizationON(float *p, float* tan);
        float ampWithDiscretizationOFF(float *p, float* tan);
        
    };

}
