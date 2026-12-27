#include "wm.h"
#include "surface/surface_operators.h"
#include "surface/surface2imageMapper.h"
#include "image/image_marchingCubes.h"
#include "image/image_morphological.h"
#include "image/image_topology.h"

namespace {

    // Computes a smooth map, which shows how deep a voxel is within white matter, by solving u - L^2*laplacian(u) = 1.
    // u is 0 on the cortex, and increases towards 1 deep inside. It increases with both the distance to the cortex and the thickness of white matter,
    // therefore it stays low within thin gyri. Where there is no cortex, e.g., on the medial wall, the map does not decrease towards the outside.
    // On the axis of a long, round bundle with radius L, the value is WM_CORE_THRESHOLD.
    const float WM_CORE_THRESHOLD = 0.21f; // 1-1/I0(1), where I0 is the modified Bessel function of the first kind

    void computeWmCore(NIBR::Image<float>& core, NIBR::Image<bool>& wmMask, std::vector<bool>& isCortex, NIBR::Image<float>& wmDist, float L)
    {
        using namespace NIBR;

        const int64_t* dims = wmMask.imgDims;
        const double   h    = wmMask.pixDims[0];
        const double   w    = (L/h)*(L/h);

        core.createFromTemplate(wmMask,true);

        // Voxels are in two groups like on a checkerboard. Neighbors of a voxel are always in the other group, so the result does not depend on the number of threads.
        std::vector<std::vector<int64_t>> voxels[2];
        voxels[0].resize(dims[2]);
        voxels[1].resize(dims[2]);

        float maxDist = 0;

        for (int64_t n = 0; n < wmMask.voxCnt; n++) {
            core.data[n] = 0;
            if (!wmMask.data[n]) continue;
            int64_t i,j,k;
            wmMask.ind2sub(n,i,j,k);
            voxels[(i+j+k)%2][k].push_back(n);
            maxDist = std::max(maxDist,wmDist.data[n]);
        }

        // Successive over-relaxation with the optimal factor for a slab with the same thickness
        const double size  = std::max(2.0*maxDist/h, 2.0);
        const double rho   = std::cos(PI/size) / (1.0 + 1.0/(6.0*w));
        const double omega = 2.0 / (1.0 + std::sqrt(1.0 - rho*rho));

        std::vector<double> change(dims[2]);

        auto update = [&](int64_t n)->double {

            int64_t i,j,k;
            wmMask.ind2sub(n,i,j,k);

            double sum    = 0;
            double weight = 0;

            for (const auto& o : N6) {
                if (!wmMask.isInside(i+o[0],j+o[1],k+o[2])) continue;
                int64_t m = wmMask.sub2ind(i+o[0],j+o[1],k+o[2]);
                if (wmMask.data[m]) {
                    sum    += core.data[m];
                    weight += 1;
                } else if (isCortex[m]) {
                    weight += 1.0 / std::min(1.0, std::max(0.1, wmDist.data[n]/h)); // The cortex, where the value is 0, can be closer than a voxel
                }
            }

            double delta  = (1.0 + w*sum) / (1.0 + w*weight) - core.data[n];
            core.data[n] += omega*delta;

            return std::fabs(delta);

        };

        for (int iter = 0; iter < 5000; iter++) {

            std::fill(change.begin(),change.end(),0.0);

            for (auto& group : voxels) {
                MT::MTRUN(dims[2], [&](const MT::TASK& task)->void {
                    for (int64_t n : group[task.no]) change[task.no] = std::max(change[task.no],update(n));
                });
            }

            if (*std::max_element(change.begin(),change.end()) < 1e-5) break;

        }

    }

}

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
        float maxThicknessOfSuperficialWM)  // WM is superficial where it is thinner than a round bundle with this radius, e.g., 5 mm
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
    // Each inside voxel is the center of a sphere that touches the closest point on the surface.
    // The depth of a voxel is the radius of the biggest sphere that includes it.
    std::vector<std::vector<std::pair<int64_t, float>>> edt; // Center index and radius of the spheres, for each thread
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

    auto getEDTpair = [&](NIBR::MT::TASK task)->void {

        int64_t ind = task.no;
        float xyz[3];
        wmDepth.to_xyz(ind,xyz);

        if (wmMask(xyz)==INSIDE) { // If inside

            float p[3];

            wmDepth.to_xyz(ind,p);

            float radius     = std::sqrt(openWmSurf.squaredDistToPoint(p));
            wmDist.data[ind] = radius;

            edt[task.threadId].push_back(std::make_pair(ind, radius));
            
        }

    };    
    
    NIBR::MT::MTRUN(wmDepth.numel, "Indexing EDT", getEDTpair);
    

    // Merge threads
    std::vector<std::pair<int64_t, float>> vedt;
    float maxRadius = 0;
    for (auto& spheres : edt) {
        for (const auto& sphere : spheres) maxRadius = std::max(maxRadius, sphere.second);
        vedt.insert(vedt.end(), spheres.begin(), spheres.end());
        std::vector<std::pair<int64_t, float>>().swap(spheres);
    }

    // We will save 1/8 of the biggest sphere
    std::vector<std::vector<std::vector<float>>> s;
    {
        int R = std::ceil(maxRadius/wmDepth.pixDims[0]);    // We assume isotropic voxel size

        s.resize(R+1);
        for (int i = 0; i <= R; i++) {
            s[i].resize(R+1);
            for (int j = 0; j <= R; j++) {
                s[i][j].resize(R+1);
                for (int k = 0; k <= R; k++) {
                    s[i][j][k] = std::sqrt(float(i*i + j*j + k*k))*wmDepth.pixDims[0];
                }
            }
        }
    }

    std::mutex* ijkAvailability = new std::mutex[wmDepth.voxCnt];

    auto getMaximalSpheres = [&](NIBR::MT::TASK task)->void {

        int64_t idx   = vedt[task.no].first;
        float radius  = vedt[task.no].second;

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

                            if (radius > wmDepth.data[index]) {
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
    // WM_SULCAL_FUNDUS, WM_SULCAL_WALL and WM_GYRAL_CROWN are now marked. They won't change, except the few voxels that close the holes of WM_DEEP below.
    // wmLabel.write("wmLabel_FUNDUS_WALL_CROWN.nii.gz");

    // Next separate WM_DEEP and WM_SUPERFICIAL

    // WM_DEEP is where the map below is above a threshold. Thin gyri are WM_SUPERFICIAL, and
    // the map is smooth, so the thick parts of white matter are normally connected.
    NIBR::Image<float> wmCore;
    float coreThreshold = WM_CORE_THRESHOLD;

    if (maxThicknessOfSuperficialWM > 0) {
        std::vector<bool> isCortex(wmLabel.voxCnt,false);
        for (auto n : boundary) isCortex[n] = !wmMask.data[n];
        computeWmCore(wmCore, wmMask, isCortex, wmDist, maxThicknessOfSuperficialWM);
    } else {
        wmCore        = wmDist;
        coreThreshold = 0;
    }

    // These voxels must be WM_DEEP
    NIBR::Image<bool> deep;  // Thick parts of white matter
    NIBR::Image<bool> layer; // Thin layer where there is no cortex
    deep.createFromTemplate(wmLabel,true);
    layer.createFromTemplate(wmLabel,true);

    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {

        if (wmLabel.data[n] != WM_DEEP) continue;

        deep.data[n] = (wmCore.data[n] > coreThreshold) && (wmDist.data[n] > minThicknessOfSuperficialWM);

        // There is no cortex where the surface is open, e.g., on the medial wall. Here, a thin layer of WM_DEEP separates WM_SUPERFICIAL from outside.
        int64_t i,j,k;
        wmLabel.ind2sub(n,i,j,k);

        for (const auto& o : N6) {
            int64_t ni = i + o[0];
            int64_t nj = j + o[1];
            int64_t nk = k + o[2];
            if (!wmLabel.isInside(ni,nj,nk) || (wmLabel.data[wmLabel.sub2ind(ni,nj,nk)] == OUTSIDE)) {
                layer.data[n] = true;
                break;
            }
        }
    }

    // White matter is a single piece without any tunnels or cavities. However, the voxels of the mask can have these defects,
    // for example, where the two sides of a narrow sulcus are within the same voxel. WM_DEEP is selected from a mask without these defects.
    NIBR::Image<bool> solidMask(wmMask);
    if (!imgMakeSolid(solidMask,wmDist)) return false;
    for (int64_t n = 0; n < deep.voxCnt; n++) {
        deep.data[n]  = deep.data[n]  && solidMask.data[n];
        layer.data[n] = layer.data[n] && solidMask.data[n];
    }

    // Small pieces, e.g., within thick gyri, are WM_SUPERFICIAL. The others are connected below.
    {
        auto  components = imgConnectedComponents(deep,CONN27);
        auto& labels     = std::get<0>(components);
        auto& counts     = std::get<1>(components); // counts[0] is for the background, and it is 0

        const std::size_t largest = *std::max_element(counts.begin(),counts.end());
        const double      minSize = 4.0/3.0*PI*std::pow(0.5*maxThicknessOfSuperficialWM/voxDim,3); // Sphere with the diameter of maxThicknessOfSuperficialWM

        auto isSmall = [&](std::size_t count)->bool {return (count < largest) && (count < minSize);};

        int     pieces     = 0;
        int     smallCount = 0;
        int64_t removed    = 0;

        for (std::size_t c = 1; c < counts.size(); c++) {
            if (isSmall(counts[c])) {
                smallCount++;
                removed += counts[c];
            } else {
                pieces++;
            }
        }

        for (int64_t n = 0; n < deep.voxCnt; n++) {
            deep.data[n] = (deep.data[n] && !isSmall(counts[labels.data[n]])) || layer.data[n];
        }

        if (smallCount > 0) disp(MSG_INFO,"Deep WM has %d small pieces (%d voxels) that are separate. They are labelled as superficial WM.", smallCount, int(removed));
        if (pieces > 1) disp(MSG_INFO,"Deep WM has %d large pieces. They are connected with thin bridges.", pieces);
    }

    // White matter is peeled from its surface towards inside without changing the topology. So WM_DEEP is always a single piece without any holes.
    // The few voxels that can't be peeled connect the pieces and close the holes. These are the deepest ones, since voxels with the smallest values are peeled first.
    if (!imgPeel(solidMask,deep,wmCore)) return false;

    for (int64_t n = 0; n < wmLabel.voxCnt; n++) {
        if (solidMask.data[n]) {
            wmLabel.data[n] = WM_DEEP;
        } else if (wmLabel.data[n] == WM_DEEP) {
            wmLabel.data[n] = WM_SUPERFICIAL;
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