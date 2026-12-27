#include "surface.h"
#include "findSegmentTriangleIntersection.h"
#include <algorithm>
#include <cfloat>
#include <tuple>

// Checks if a segment intersects the surface or not. 
// <isSegBegInside,isSegEndInside,distFromSegBegToMesh,intersectingFaceIndex,intersectionIsInsideToOutside,sheetTransitionDist>
// distFromBegToMesh      ≠ NAN if the segment is intersecting the mesh. Then intersectingFaceIndex and intersectionIsInsideToOutside are valid.
// sheetTransitionDist    ≠ NAN if the surface has a sheet, and the segment enters the surface when it begins outside, or exits when it begins inside.
// This is not the same as the intersection. A segment coming from the inner side enters the sheet before it reaches the mesh.
std::tuple<bool,bool,double,int,bool,double> NIBR::Surface::intersectSegment(const LineSegment* seg, LastPoint* lastPoint) 
{  

    // Compute ijk of segment.beg and segment.end
    double p0[3];
    maskAndBoundary.to_ijk(seg->beg,p0);
    int A[3] = {int(std::round(p0[0])), int(std::round(p0[1])), int(std::round(p0[2]))};
    // disp(MSG_DEBUG,"A: [%d,%d,%d]",A[0],A[1],A[2]);

    double p1[3];
    maskAndBoundary.to_ijk(seg->end,p1);
    int B[3] = {int(std::round(p1[0])), int(std::round(p1[1])), int(std::round(p1[2]))};
    // disp(MSG_DEBUG,"B: [%d,%d,%d]",B[0],B[1],B[2]);

    
    // Skip the segment if it can't reach the surface. All voxels closer than safeDist to the beginning are outside. These make a cube,
    // so if the end is also in it, then the whole segment is outside. One voxel is left as a margin.
    const double begVoxel[3] = {std::round(p0[0]), std::round(p0[1]), std::round(p0[2])};
    const double safeDist    = getVoxelDist(begVoxel);
    bool         isInReach   = false;
    for (int m = 0; m < 3; m++)
        if (!(std::abs(std::round(p1[m]) - begVoxel[m]) + 1 < safeDist)) isInReach = true; // also when there is a NAN

    if (!isInReach) return std::make_tuple(false,false,NAN,INT_MIN,false,NAN);

    // Returns <isBegInside,isEndInside,dist,intFaceInd,towardsOutside,sheetTransitionDist>
    bool    begIsInside             = false;
    bool    endIsInside             = false;
    double  dist                    = NAN;
    int     intFaceInd              = INT_MIN;
    bool    towardsOutside          = false;

    bool    computedBegAndEnd       = false;
    std::set<int> facesDone;
    double  minDist = DBL_MAX;

    auto checkEnds=[&]() {
        const bool isKnown = (lastPoint != NULL) && std::equal(seg->beg,seg->beg+3,lastPoint->p);
        begIsInside = isKnown ? lastPoint->isInside : this->isPointInside(seg->beg);
        endIsInside = this->isPointInside(seg->end);
        if (lastPoint != NULL) {
            std::copy_n(seg->end,3,lastPoint->p);
            lastPoint->isInside = endIsInside;
        }
        computedBegAndEnd = true;
    };

    // Sheets are thinner than the voxels, so voxels don't tell where the ends are
    const bool isSheet    = hasSheet();
    bool       isNearMesh = false;
    if (isSheet) {
        checkEnds();
        isNearMesh = begIsInside || endIsInside;
    }

    // Check segment intersection. Operates on voxel A.
    // Returns <doesIntersect,towardsOutside,faceInd,dist>
    auto checkFaceDistSign=[&](int i, int j, int k)->std::tuple<double,int,bool> {

        dist = NAN;

        bool doesIntersect  = (minDist != DBL_MAX);     // In a previous voxel

        // disp(MSG_DEBUG,"Checking faces");
        for (auto faceInd : grid[i][j][k]) {

            if (facesDone.find(faceInd) != facesDone.end()) 
                continue;
            
            facesDone.insert(faceInd);

            // disp(MSG_DEBUG,"faceInd: %d", faceInd);
            
            findSegmentTriangleIntersection(this, faceInd, seg->beg, seg->end, NULL, &dist);

            // disp(MSG_DEBUG,"faceInd: %d, dist: %f", faceInd, dist);

            if ( (!isnan(dist)) && (dist<minDist) ) {
                
                minDist       = dist;
                intFaceInd    = faceInd;
                doesIntersect = true;
                
                if (dot(seg->dir,this->normalsOfFaces[faceInd])>0)
                    towardsOutside = true;
                else
                    towardsOutside = false;
            }

        }
        // disp(MSG_DEBUG,"Face check done");

        dist = (minDist==DBL_MAX) ? NAN : minDist;

        if (doesIntersect) {
            return std::make_tuple(dist,intFaceInd,towardsOutside);
        } else {
            return std::make_tuple(NAN,INT_MIN,false);
        }

    };

    auto isInside=[&]()->std::tuple<bool,bool,double,int,bool,double> {

        int8_t val = maskAndBoundary(A[0],A[1],A[2]);

        // Ends are already tested. The current voxel doesn't tell where they are.
        if (computedBegAndEnd && (val != BOUNDARY)) return std::make_tuple(begIsInside,endIsInside,NAN,INT_MIN,false,NAN);

        if (val==OUTSIDE) {

            // Voxel is OUTSIDE
            // disp(MSG_DEBUG, "Outside.");
            begIsInside = endIsInside = false;
            return std::make_tuple(begIsInside,endIsInside,NAN,INT_MIN,false,NAN);

        } else if (val==INSIDE) {

            // Voxel is INSIDE
            // disp(MSG_DEBUG, "Inside.");
            begIsInside = endIsInside = true;
            return std::make_tuple(begIsInside,endIsInside,NAN,INT_MIN,false,NAN);

        } else {

            // Voxel is on the BOUNDARY
            // disp(MSG_DEBUG, "Boundary.");
            if (!computedBegAndEnd) checkEnds();
            isNearMesh = true;

            auto [dist,faceId,towardOutside] = checkFaceDistSign(A[0],A[1],A[2]); 
            return std::make_tuple(begIsInside,endIsInside,dist,faceId,towardOutside,NAN);

        }

    };

    
    auto getOutput=[&]()->std::tuple<bool,bool,double,int,bool,double> {
        dist = (minDist==DBL_MAX) ? NAN : minDist;
        double transition = NAN;
        if (isSheet && isNearMesh) {
            transition = findSheetTransition(seg, !begIsInside);
            if (isnan(transition) && !begIsInside)               transition = dist;       // All segments that cross the mesh enter the sheet
            if (isnan(transition) && (begIsInside!=endIsInside)) transition = seg->len;
        }
        return std::make_tuple(begIsInside,endIsInside,dist,intFaceInd,towardsOutside,transition);
    };

    // Segment does not leave the voxel
    if ( (A[0]==B[0]) && (A[1]==B[1]) && (A[2]==B[2]) ) {
        isInside();
        return getOutput();
    }



    // Segment leaves the voxel
    
    // Find length and direction of segment in grid space
    double pt0[3], pt1[3];
    for (int m=0;m<3;m++) {
        pt0[m] = p0[m];
        pt1[m] = p1[m];
    }

    double dir[3], length, t;
    vec3sub(dir,pt1,pt0);
    length = norm(dir);
    vec3scale(dir,1.0/length);
    const double fullLength = length;

    // int voxCnt = 0;
    while (length>0.0) {

        // disp(MSG_DEBUG, "Doing vox: %d", voxCnt++);

        isInside();

        if (!rayTraceVoxel(A,pt0,dir,t)) 
            t = 0.0; // so t is not NAN

        // Faces can be hit outside of the voxel. There can be closer ones in the next voxels.
        if ((minDist != DBL_MAX) && (minDist*fullLength <= (fullLength-length+t)*seg->len)) break;

        if (t>length) break;

        t += EPS4; // so that p0 enters the next voxel

        for (int m=0;m<3;m++) {
            pt0[m] += t*dir[m];
            A[m]    = std::round(pt0[m]);
        }

        length -= t;

    }

    // End of segment reached
    return getOutput();

}

double NIBR::Surface::findSheetTransition(const LineSegment* seg, bool toInside, double start)
{
    double distToMesh = 0;

    auto isDone = [&](double t)->bool {
        double p[3];
        float  closestPoint[3];
        int    faceInd;
        for (int m = 0; m < 3; m++) p[m] = seg->beg[m] + double(seg->dir[m])*t;
        distToMesh = signedDistToMesh(p,faceInd,closestPoint);
        bool isInside = (distToMesh >= 0) && (distToMesh <= SURFTHICKNESS);
        if (!isInside && !interpretAs2D) {                      // The surface can also have closed parts
            float q[3] = {float(p[0]),float(p[1]),float(p[2])};
            isInside = getClosedPart().isPointInside_basedOnWindingNumber(q);
        }
        distToMesh = std::fabs(distToMesh);
        return isInside == toInside;
    };

    if (isDone(start)) return start;

    // Side can only change on the mesh, or where the distance to it is SURFTHICKNESS. So it is safe to move until the closest one of these.
    const double minStep = 0.05*SURFTHICKNESS;
    double low = start;
    while (low < seg->len) {
        const double step = std::min(distToMesh, std::fabs(distToMesh-SURFTHICKNESS));
        double       high = std::min(low + std::max(step,minStep), double(seg->len));
        if (isDone(high)) {
            while (high-low > EPS7) {
                const double mid = 0.5*(low+high);
                (isDone(mid) ? high : low) = mid;
            }
            return high;
        }
        low = high;
    }

    return NAN;
}

double NIBR::Surface::findSideChange(const LineSegment* seg, bool toInside, bool isEndInside, double dist)
{
    float  beg[3];
    double start = 0;

    while (!std::isnan(dist)) {

        const double crossing = start + dist;
        const double next     = crossing + EPS3;
        if (next >= seg->len) return (isEndInside == toInside) ? crossing : NAN;

        for (int m = 0; m < 3; m++) beg[m] = seg->beg[m] + seg->dir[m]*next;
        if (isPointInside(beg) == toInside) return crossing;

        LineSegment rest = *seg;
        rest.beg = beg;
        rest.len = seg->len - next;
        dist     = std::get<2>(intersectSegment(&rest));
        start    = next;
    }

    return NAN;
}
