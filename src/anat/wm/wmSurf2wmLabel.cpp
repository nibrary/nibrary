#include "wm.h"
#include "surface/surface_operators.h"
#include "surface/surface2imageMapper.h"
#include "image/image_marchingCubes.h"

bool NIBR::wmSurf2wmLabel(
        NIBR::Image<int8_t>& wmLabel,
        NIBR::Image<float>&  wmDist,
        NIBR::Image<float>&  wmDepth,
        bool                 computeOpenSurfaces,
        NIBR::Surface&       openWmSurf,
        NIBR::Surface&       openDeepWmSurf,
        NIBR::Surface&       closedWmSurf, 
        NIBR::SurfaceField&  closedWmSurfLabels,
        NIBR::Image<int8_t>& templateImg,
        float voxDim,
        float sulcalDepth,                  // determines WM_SULCAL_FUNDUS, e.g., 5 mm
        float wallDepth,                    // determines WM_SULCAL_WALL and WM_GYRAL_CROWN, e.g., 1 mm
        float minThicknessOfSuperficialWM,  // superficialWM will be at least this thick, e.g., 1 mm
        float maxThicknessOfSuperficialWM)  // superficialWM will be at most this thick, e.g., 5 mm
{

    disp(MSG_DEBUG,"wmSurf2wmLabel()");

    if (templateImg.numberOfDimensions==0) {
        if (voxDim==0)
            voxDim = 1;
        surfBbox2Img(wmLabel,closedWmSurf,voxDim);
    } else {

        if ( (std::fabs(templateImg.pixDims[0]-templateImg.pixDims[1])>EPS6) || (std::fabs(templateImg.pixDims[0]-templateImg.pixDims[2])>EPS6) || (std::fabs(templateImg.pixDims[1]-templateImg.pixDims[2])>EPS6) ) {
            NIBR::disp(MSG_ERROR,"Template needs to have isotropic voxel dimensions.");
            return false;
        }

        if (voxDim==0)
            wmLabel.createFromTemplate(templateImg,true);
        else
            wmLabel.createFromTemplate(templateImg, templateImg.pixDims[0]/voxDim, true);

    }  

    voxDim = wmLabel.pixDims[0];  

    // if (NIBR::VERBOSE() == VERBOSE_DEBUG) wmLabel.printInfo();

    disp(MSG_DEBUG,"created output images...mapSurface2Image()");

    NIBR::Image<bool> wmMask;
    wmMask.createFromTemplate(wmLabel,true);

    disp(MSG_DEBUG,"continuing wmSurf2wmLabel()...mapSurface2Image()");
    mapSurface2Image(&closedWmSurf,&wmMask,0,NULL,NULL,MASK);
    wmMask.setInterpolationMethod(NEAREST);
    // wmMask.write("wmMask.nii.gz");

    disp(MSG_DEBUG,"continuing wmSurf2wmLabel()...selectVertices()");
    selectVertices(&openWmSurf, &closedWmSurf, &closedWmSurfLabels);

    // Below is a modified version of surfaceMIS
    disp(MSG_DEBUG,"continuing wmSurf2wmLabel()...enablePointCheck()");
    openWmSurf.enablePointCheck(wmLabel.smallestPixDim);


    // Compute white matter depth image
    struct ComparePairs {
    bool operator()(const std::pair<int64_t, float>& a, const std::pair<int64_t, float>& b) const {
        return a.second > b.second;  // Compare based on the distance in descending order
        }
    };

    std::vector<std::set<std::pair<int64_t, float>, ComparePairs>> edt;
    edt.resize(MT::MAXNUMBEROFTHREADS());

    bool needsResample = false;
    float depthVoxDim  = (voxDim < 0.5f) ? 0.5f : voxDim;
    if (voxDim < 0.5f) {
        auto bb = wmLabel.getBoundingBox();
        wmDepth.createFromBoundingBox(3, bb, depthVoxDim, true);
        needsResample = true;
    } else {
        wmDepth.createFromTemplate(wmLabel, true);
    }
    wmDist.createFromTemplate(wmDepth,true);

    float smallestSphere = wmDepth.pixDims[0]*std::sqrt(3)+EPS4;

    auto getEDTpair = [&](NIBR::MT::TASK task)->void {

        int64_t ind = task.no;
        float xyz[3];
        wmDepth.to_xyz(ind,xyz);

        if (wmMask(xyz)==INSIDE) { // If inside

            float p[3];

            wmDepth.to_xyz(ind,p);

            float radius     = std::sqrt(openWmSurf.squaredDistToPoint(p));
            wmDist.data[ind] = radius;

            edt[task.threadId].insert(std::make_pair(ind, radius));
            
            // These are already the smallest values.
            if (radius <= smallestSphere) {
                wmDepth.data[ind] = radius;
            }
            
        }

    };    
    
    NIBR::MT::MTRUN(wmDepth.numel, "Indexing EDT", getEDTpair);
    

    // Merge threads
    for (int t = 1; t < MT::MAXNUMBEROFTHREADS(); t++) {
        std::set_union(
            edt[0].begin(), edt[0].end(),
            edt[t].begin(), edt[t].end(),
            std::inserter(edt[0], edt[0].end()),
            ComparePairs()
        );
        edt[t].clear();
    }


    // We will save 1/8 of the biggest sphere
    std::vector<std::vector<std::vector<float>>> s;

    // First process the biggest sphere
    auto it = edt[0].begin();
    if (!edt[0].empty()) {

        float maxRadius = it->second;
        int R           = std::ceil(maxRadius/wmDepth.pixDims[0]);    // We assume isotropic voxel size

        s.resize(R+1);
        for (int i = 0; i <= R; i++) {
            s[i].resize(R+1);
            for (int j = 0; j <= R; j++) {
                s[i][j].resize(R+1);
                for (int k = 0; k <= R; k++) {
                    float r = std::sqrt(float(i*i + j*j + k*k))*wmDepth.pixDims[0];
                    s[i][j][k] = r;
                }
            }
        }
    }

    std::vector<std::pair<int64_t, float>> vedt;
    while(it!=edt[0].end()) {
        vedt.push_back(*it);
        it++;
    }
    edt[0].clear();

    std::mutex* ijkAvailability = new std::mutex[wmDepth.voxCnt];
    std::mutex  modifier;

    auto getMaximalSpheres = [&](NIBR::MT::TASK task)->void {

        int64_t idx;
        float radius;

        {
            std::lock_guard<std::mutex> lock(modifier);
            idx     = vedt[task.no].first;
            radius  = vedt[task.no].second;
        }

        int R = std::ceil(radius/wmDepth.pixDims[0]);    // We assume isotropic voxel size

        int64_t ci,cj,ck; // i,j,k of sphere center
        wmDepth.ind2sub(idx,ci,cj,ck);

        for (int i = ci-R; i <= ci+R; i++)
            for (int j = cj-R; j <= cj+R; j++)
                for (int k = ck-R; k <= ck+R; k++) 
            {
                if (wmDepth.isInside(i, j, k)) {

                    int64_t index = wmDepth.sub2ind(i,j,k);
                    float r = s[std::abs(ci - i)][std::abs(cj - j)][std::abs(ck - k)];

                    if (r<=radius) {
                        {
                            std::lock_guard<std::mutex> lock(ijkAvailability[index]);

                            if (r > wmDepth.data[index]) {
                                wmDepth.data[index] = radius;
                            }
                            
                        }
                    }
                }
            }        

    };

    NIBR::MT::MTRUN(vedt.size(), "Computing white matter depth", getMaximalSpheres);

    delete[] ijkAvailability;

    if (needsResample) {
        NIBR::Image<float> tmp(wmDepth);
        auto bb = tmp.getBoundingBox();

        wmDepth.deallocData();
        wmDepth.createFromTemplate(wmLabel,true);
        imgResample(&wmDepth,&tmp);

        tmp = wmDist;
        wmDist.deallocData();
        wmDist.createFromTemplate(wmLabel,true);
        imgResample(&wmDist,&tmp);
    }

    //------------------------------------

    std::vector<int64_t> minSupWMInds;
    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        if (wmDepth.data[n] <= minThicknessOfSuperficialWM) {
            minSupWMInds.push_back(n);
        }
    }

    disp(MSG_INFO,"Assigning white matter labels");

    mapSurface2Image(&openWmSurf,&wmLabel,0,NULL,NULL,ONLY_BOUNDARY); // Marks all voxels that includes triangle(s) regardless of the voxel center being inside the surface or not

    std::set<int64_t> boundary; // if inside the mask, these will be labeled as WM_GRAY_CROWN, WM_SULCAL_WALL or WM_SULCAL_FUNDUS

    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {

        if (wmLabel.data[n]==1) {

            int64_t i,j,k;
            wmLabel.ind2sub(n,i,j,k);
            
            boundary.insert(n);
        
            if (wmMask.data[n] == 0) {
                if (wmMask(i-1,j,  k  )) boundary.insert(wmLabel.sub2ind(i-1,j,  k  ));
                if (wmMask(i+1,j,  k  )) boundary.insert(wmLabel.sub2ind(i+1,j,  k  ));
                if (wmMask(i,  j-1,k  )) boundary.insert(wmLabel.sub2ind(i,  j-1,k  ));
                if (wmMask(i,  j+1,k  )) boundary.insert(wmLabel.sub2ind(i,  j+1,k  ));
                if (wmMask(i,  j,  k-1)) boundary.insert(wmLabel.sub2ind(i,  j,  k-1));
                if (wmMask(i,  j,  k+1)) boundary.insert(wmLabel.sub2ind(i,  j,  k+1));
            }
        }

    }

    // First mark everything inside as WM_DEEP
    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        wmLabel.data[n] = wmMask.data[n]; // Note that WM_DEEP = 1 so this line works
    }

    // Then mark WM_SULCAL_FUNDUS and WM_GYRAL_CROWN
    std::set<int64_t> sulciInds;
    for (auto n : boundary) {
        if (wmMask.data[n]) {
            if (wmDepth.data[n] > sulcalDepth) {
                wmLabel.data[n] = WM_SULCAL_FUNDUS;
                sulciInds.insert(n);
            } else {
                wmLabel.data[n] = WM_GYRAL_CROWN;
            }
        }
    }

    // Then region grow WM_SULCAL_FUNDUS to mark WM_SULCAL_WALL
    std::set<int64_t> walls;

    for (auto n : sulciInds) {

        int64_t i,j,k,ind;
        wmLabel.ind2sub(n,i,j,k);

        ind = wmLabel.sub2ind(i-1,j,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
        ind = wmLabel.sub2ind(i+1,j,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
        ind = wmLabel.sub2ind(i,j-1,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
        ind = wmLabel.sub2ind(i,j+1,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
        ind = wmLabel.sub2ind(i,j,k-1); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
        ind = wmLabel.sub2ind(i,j,k+1); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){walls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}

    }

    auto thereAreWalls = !walls.empty();   
    
    std::set<int64_t> newWalls;

    while (thereAreWalls) {

        for (auto n : walls) {

            int64_t i,j,k,ind;
            wmLabel.ind2sub(n,i,j,k);

            ind = wmLabel.sub2ind(i-1,j,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
            ind = wmLabel.sub2ind(i+1,j,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
            ind = wmLabel.sub2ind(i,j-1,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
            ind = wmLabel.sub2ind(i,j+1,k); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
            ind = wmLabel.sub2ind(i,j,k-1); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}
            ind = wmLabel.sub2ind(i,j,k+1); if ((wmLabel.data[ind] == WM_GYRAL_CROWN) && (wmDepth.data[ind] > wallDepth) ){newWalls.insert(ind); wmLabel.data[ind] = WM_SULCAL_WALL;}

        }

        walls         = newWalls;
        newWalls.clear();
        thereAreWalls = !walls.empty();   
        
    }
    // WM_SULCAL_FUNDUS, WM_SULCAL_WALL and WM_GYRAL_CROWN are now marked, and won't change
    // wmLabel.write("wmLabel_FUNDUS_WALL_CROWN.nii.gz");

    // Next label WM_SUPERFICIAL 

    // First mark all those in WM_DEEP that are less deep than maxThicknessOfSuperficialWM as WM_SUPERFICIAL
    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        if ( (wmLabel.data[n] == WM_DEEP) && (wmDepth.data[n] <= maxThicknessOfSuperficialWM) ) {
            wmLabel.data[n] = WM_SUPERFICIAL;
        }
    }
    // wmLabel.write("wmLabel_WM_SUPERFICIAL_1.nii.gz");

    // Then mark all those in WM_DEEP that are within minThicknessOfSuperficialWM
    for (auto n : minSupWMInds) {
        if (wmLabel.data[n] == WM_DEEP) {
            wmLabel.data[n] = WM_SUPERFICIAL;
        }
    }
    // wmLabel.write("wmLabel_WM_SUPERFICIAL_2.nii.gz");

    // Lastly, make a thin line of WM_DEEP so all WM_SUPERFICIAL touches WM_DEEP
    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        if (wmLabel.data[n] == WM_SUPERFICIAL) {
            
            int64_t i,j,k,ind;
            wmLabel.ind2sub(n,i,j,k);

            ind = wmLabel.sub2ind(i-1,j,k); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;}
            ind = wmLabel.sub2ind(i+1,j,k); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;}
            ind = wmLabel.sub2ind(i,j-1,k); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;} 
            ind = wmLabel.sub2ind(i,j+1,k); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;} 
            ind = wmLabel.sub2ind(i,j,k-1); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;} 
            ind = wmLabel.sub2ind(i,j,k+1); if (wmLabel.data[ind] == 0) {wmLabel.data[n] = WM_DEEP; continue;} 

        }
    }

    // Mark WM_BOUNDARY, which are the voxels that have triangles but the voxel centers are not within WM
    for (auto n : boundary) {
        if (wmLabel.data[n] == 0) {
            wmLabel.data[n] = WM_BOUNDARY;
        }
    }


    if (computeOpenSurfaces) {
        disp(MSG_INFO,"Generating open surfaces");

        // Generate open white matter surface
        openWmSurf = surfRepair(openWmSurf);
        openWmSurf = surfMakeItSingleOpen(openWmSurf);
        openWmSurf.calcArea();
        int newVertCnt = openWmSurf.area*2;
        openWmSurf = surfRemesh(openWmSurf,newVertCnt,1,0);
        openWmSurf = surfRepair(openWmSurf);
        openWmSurf = surfMakeItSingleOpen(openWmSurf);
        // -------------------------------------

        // Generate open deep white matter surface
        auto closedDeepWmSurf = label2surface(wmLabel, 1, 0);
        auto tmpSurf = surfMoveVerticesAlongNormal(closedDeepWmSurf, 0.1);
        int** mapping = new int*[tmpSurf.nv];
        for (int n=0; n<tmpSurf.nv; n++) {
            mapping[n]    = new int[1];
            mapping[n][0] = (wmLabel(tmpSurf.vertices[n]) < 1) ? 0 : 1;
        }   
        
        NIBR::SurfaceField deepLabelField;
        deepLabelField.name      = "deep";
        deepLabelField.datatype  = "int";
        deepLabelField.dimension = 1;
        deepLabelField.owner     = NIBR::VERTEX;
        deepLabelField.fdata     = NULL;
        deepLabelField.idata     = mapping;

        selectVertices(&openDeepWmSurf, &closedDeepWmSurf, &deepLabelField);
        tmpSurf.clearField(deepLabelField);
        openDeepWmSurf = surfRepair(openDeepWmSurf);
        openDeepWmSurf = surfMakeItSingleOpen(openDeepWmSurf);
        openDeepWmSurf.calcArea();
        newVertCnt = openDeepWmSurf.area*2;
        openDeepWmSurf = surfRemesh(openDeepWmSurf,newVertCnt,1,0);
        openDeepWmSurf = surfRepair(openDeepWmSurf);
        openDeepWmSurf = surfMakeItSingleOpen(openDeepWmSurf);
        // ------------------------------------- 
    }

    disp(MSG_DEBUG,"Done wmSurf2wmLabel()");

    return true;

}