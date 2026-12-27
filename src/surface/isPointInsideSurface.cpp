#include "surface.h"
#include "math/sphere.h"
#include "surface2imageMapper.h"
#include "base/multithreader.h"
#include <algorithm>
#include <cmath>

// isPointInside_basedOnWindingNumber(p) uses libigl for computing winding number and determining whether p is inside the mesh or not.
// isPointInside(p) does an initial check using the mask image - only if necessary (p is on the boundary) then the winding number is computed.
// When testing large numbers of points, using the mask and grid noticable increases the computation speed.

void NIBR::Surface::enablePointCheck(float gridRes) {

    disp(MSG_DEBUG,"enablePointCheck()");

    if (enabledPointCheck) return;

    prepIglAABBTree();
    calcNormalsOfFaces();

    pointCheckGridRes = gridRes;
    mapSurface2Image(this,&maskAndBoundary,pointCheckGridRes,NULL,&grid,MASK_WITH_BOUNDARY);
    maskAndBoundary.setInterpolationMethod(NEAREST);
    prepDistImage();
    if (hasSheet()) getNeighboringFaces();

    if (getClosedPart().nv > 0) getClosedPart().prepIglAABBTree();
    if (getOpenPart().nv > 0)   getOpenPart().prepIglAABBTree();

    double signedVolume = 0;
    for (int n = 0; n < nf; n++) {
        const float *a = vertices[faces[n][0]], *b = vertices[faces[n][1]], *c = vertices[faces[n][2]];
        signedVolume += double(a[0])*(double(b[1])*c[2]-double(b[2])*c[1]) + double(a[1])*(double(b[2])*c[0]-double(b[0])*c[2]) + double(a[2])*(double(b[0])*c[1]-double(b[1])*c[0]);
    }
    hasInside = (signedVolume >= 0);

    enabledPointCheck = true;
    if (fastInsideTest) prepRefDepth();
    disp(MSG_DEBUG,"Done enablePointCheck()");

}

void NIBR::Surface::useFastInsideTest(bool use) {
    if (use == fastInsideTest) return;
    fastInsideTest = use;
    refDepth.clear();
    if (use && enabledPointCheck) prepRefDepth();
}

void NIBR::Surface::prepRefDepth() {

    refDepth.clear();
    if (interpretAs2D || (getOpenPart().nv > 0) || (getClosedPart().nv == 0)) return;

    refDepth.resize(maskAndBoundary.numel,0);
    MT::MTRUN(maskAndBoundary.numel, [&](const MT::TASK& task) {
        if (maskAndBoundary.data[task.no] != BOUNDARY) return;
        float p[3];
        maskAndBoundary.to_xyz(int64_t(task.no),p);
        refDepth[task.no] = getWindingNumber(p);
    });

}

// Number of closed parts that p is in. Parts with normals that point inwards count as -1.
int NIBR::Surface::getWindingNumber(const float* p) {
    Eigen::MatrixXd point(1,3);
    point << p[0], p[1], p[2];
    return int(std::lround(igl::fast_winding_number(getClosedPart().fwn_bvh,2,point)));
}

// Same as getWindingNumber, for points in a voxel on the boundary. Faces between the center of the voxel and p are all in the same voxel.
int NIBR::Surface::countDepth(const float* p, const int64_t* voxel) {

    const int64_t ind = maskAndBoundary.sub2ind(voxel[0],voxel[1],voxel[2]);
    float ref[3];
    maskAndBoundary.to_xyz(ind,ref);
    const double dir[3] = {double(p[0])-ref[0], double(p[1])-ref[1], double(p[2])-ref[2]};
    int depth = refDepth[ind];

    for (int f : grid[voxel[0]][voxel[1]][voxel[2]]) {

        // Same as findSegmentTriangleIntersection, but with a margin. u, v and t are multiplied with |det|.
        const float* a = vertices[faces[f][0]];
        const double T[3] = {double(ref[0])-a[0], double(ref[1])-a[1], double(ref[2])-a[2]};
        double h[3], q[3];
        cross(h,dir,triangleEdge2[f]);
        cross(q,T,triangleEdge1[f]);

        const double det  = dot(h,triangleEdge1[f]);
        const double sign = (det < 0) ? -1 : 1;
        const double u    = sign*dot(h,T), v = sign*dot(q,dir), t = sign*dot(q,triangleEdge2[f]);
        const double max  = std::fabs(det), margin = 1e-6*max + 1e-12;

        if ((u < -margin) || (v < -margin) || (u+v > max+margin) || (t < -margin) || (t > max+margin)) continue;

        // Crossing is at the edge of the face, or at one of the ends
        if ((u < margin) || (v < margin) || (u+v > max-margin) || (t < margin) || (t > max-margin)) return getWindingNumber(p);

        depth += (dot(dir,normalsOfFaces[f]) > 0) ? -1 : 1;
    }

    return depth;
}

bool NIBR::Surface::isCloserThan(float* p, float dist) {

    if (!fastInsideTest || !enabledPointCheck) return squaredDistToPoint(p) < (dist*dist);

    float ijk[3];
    maskAndBoundary.to_ijk(p,ijk);
    const float reach = dist/maskAndBoundary.smallestPixDim;
    int64_t beg[3], end[3];
    for (int m=0; m<3; m++) {
        beg[m] = std::max(int64_t(std::round(ijk[m]-reach)), int64_t(0));
        end[m] = std::min(int64_t(std::round(ijk[m]+reach)), maskAndBoundary.imgDims[m]-1);
    }

    const Eigen::RowVector3d point(p[0],p[1],p[2]);
    Eigen::RowVector3d closest;
    double sqrDist;
    for (int64_t i=beg[0]; i<=end[0]; i++)
        for (int64_t j=beg[1]; j<=end[1]; j++)
            for (int64_t k=beg[2]; k<=end[2]; k++)
                for (int f : grid[i][j][k]) {
                    igl::point_simplex_squared_distance<3>(point,V,F,f,sqrDist,closest);
                    if (sqrDist < (dist*dist)) return true;
                }
    return false;
}

bool NIBR::Surface::isPointInside_basedOnWindingNumber(float* p) {

    if (fwn_bvh.F.size()==0) return false; // Surface is empty, see prepIglAABBTree

    Eigen::MatrixXd point(1,3);

    point(0,0) = p[0];
    point(0,1) = p[1];
    point(0,2) = p[2];

    return (igl::fast_winding_number(fwn_bvh,2,point) > 0.5);
}

double NIBR::Surface::signedDistToMesh(const double* p, int& faceInd, float* closestPoint) {
    Eigen::RowVector3d point(p[0],p[1],p[2]), closest;
    const double dist = std::sqrt(AABB_tree.squared_distance(V,F,point,faceInd,closest));
    double v[3];
    for (int m = 0; m < 3; m++) {
        closestPoint[m] = closest(m);
        v[m]            = vertices[faces[faceInd][0]][m] - p[m];
    }

    double normal[3] = {normalsOfFaces[faceInd][0], normalsOfFaces[faceInd][1], normalsOfFaces[faceInd][2]};

    // On edges and vertices, faces that share the closest point can disagree about the side. The sum of their normals, weighted with
    // their angles, gives the correct side (Baerentzen and Aanaes, 2005). This only matters near the sheet.
    if ((neighboringFaces != NULL) && (dist < 2*SURFTHICKNESS)) {

        Eigen::RowVector3d bary;
        double sqrDist;
        igl::point_simplex_squared_distance<3>(point,V,F,faceInd,sqrDist,closest,bary);

        int shared[3], count = 0;                   // Vertices of the edge, or the vertex, that has the closest point
        for (int m = 0; m < 3; m++) if (bary(m) > 0) shared[count++] = faces[faceInd][m];

        if ((count == 1) || (count == 2)) {
            double sum[3] = {0,0,0};
            for (int f : neighboringFaces[shared[0]]) {
                if ((count == 2) && (neighboringFaces[shared[1]].count(f) == 0)) continue;
                double weight = 1;
                if (count == 1) {
                    const int m = (faces[f][0] == shared[0]) ? 0 : (faces[f][1] == shared[0]) ? 1 : 2;
                    const Eigen::RowVector3d a = V.row(faces[f][(m+1)%3]) - V.row(shared[0]), b = V.row(faces[f][(m+2)%3]) - V.row(shared[0]);
                    weight = std::atan2(a.cross(b).norm(), a.dot(b));
                }
                for (int m = 0; m < 3; m++) sum[m] += weight*normalsOfFaces[f][m];
            }
            for (int m = 0; m < 3; m++) {
                normal[m] = sum[m];
                v[m]      = closest(m) - p[m];
            }
        }
    }

    return (dot(normal,v) > 0.0) ? dist : -dist;
}

bool NIBR::Surface::isNextToBoundary(const float* ijk) {
    const float reach = SURFTHICKNESS/maskAndBoundary.smallestPixDim;
    int64_t beg[3], end[3];
    bool    isClose = false;
    for (int m = 0; m < 3; m++) {
        beg[m]   = int64_t(std::round(ijk[m]-reach));
        end[m]   = int64_t(std::round(ijk[m]+reach));
        isClose |= (beg[m] != end[m]);
    }
    if (!isClose) return false;
    for (int64_t i = beg[0]; i <= end[0]; i++)
        for (int64_t j = beg[1]; j <= end[1]; j++)
            for (int64_t k = beg[2]; k <= end[2]; k++)
                if (maskAndBoundary(i,j,k) == BOUNDARY) return true;
    return false;
}

// OUTSIDE  -> dist = DBL_MIN
// INSIDE   -> dist = DBL_MAX
// BOUNDARY -> dist = dist to surface mesh
bool NIBR::Surface::isPointInside(float* p, double& dist, int& faceInd, float* closestPoint) {

    if (!enabledPointCheck) {
        disp(MSG_FATAL, "enablePointCheck is not initialized");
        return false;
    }

    float ijk[3];
    maskAndBoundary.to_ijk(p,ijk);
    int64_t A[3] = {int64_t(std::round(ijk[0])), int64_t(std::round(ijk[1])), int64_t(std::round(ijk[2]))};

    int8_t vox = (maskAndBoundary)(A[0],A[1],A[2]);

    auto isOnBoundary = [&]()->bool {
        const double point[3] = {p[0],p[1],p[2]};
        dist = signedDistToMesh(point, faceInd, closestPoint);

        // disp(MSG_DEBUG, "dist: %.12f",dist);

        if (dist < 0.0)             return false;
        if (dist <= SURFTHICKNESS)  return true;
        
        dist = -dist;
        return false;
        
    };

    if (vox == OUTSIDE) {
        if (hasSheet() && isNextToBoundary(ijk)) return isOnBoundary();
        dist = DBL_MIN;
        return false;
    }

    if (interpretAs2D == false) {

        if (vox == INSIDE)  {dist = DBL_MAX; return true;}

        // The point is close to the boundary

        if (!refDepth.empty()) {
            const bool isInside = countDepth(p,A) > 0;
            dist = isInside ? DBL_MAX : DBL_MIN;
            return isInside;
        }

        // If the surface has closed components
        if (getClosedPart().nv > 0) {
            if (getClosedPart().isPointInside_basedOnWindingNumber(p)) {
                dist = DBL_MAX;
                return true;
            }
        }

        // If the surface has open components,
        // the point is inside if it is within boundary
        if (getOpenPart().nv > 0) {
            return isOnBoundary();
        }

        dist = DBL_MIN;
        return false;

    }

    return isOnBoundary();

}

// Returns true if a point is inside a surface mesh
bool NIBR::Surface::isPointInside(float* p) {
    double dist;
    int faceInd;
    float closestPoint[3];
    return isPointInside(p, dist, faceInd, &closestPoint[0]);
}

// Returns the location of the point:
// OUTSIDE   0
// INSIDE    1
// BOUNDARY  2
short NIBR::Surface::whereIsPoint(float* p) {

    if (!enabledPointCheck) {
        disp(MSG_FATAL, "enablePointCheck is not initialized");
        return false;
    }

    float ijk[3];
    maskAndBoundary.to_ijk(p,ijk);
    int64_t A[3] = {int64_t(std::round(ijk[0])), int64_t(std::round(ijk[1])), int64_t(std::round(ijk[2]))};

    int8_t vox = (maskAndBoundary)(A[0],A[1],A[2]);

    auto isOnBoundary = [&]()->bool {
        int faceInd;
        double v[3];
        double dist = squaredDistToPoint(p, faceInd);
        vec3sub(v,vertices[faces[faceInd][0]],p);
        dist = (dot(normalsOfFaces[faceInd],v) > 0.0) ? std::sqrt(dist) : -std::sqrt(dist);
        return ((dist <= SURFTHICKNESS) && (dist > 0.0));
    };

    if (interpretAs2D == false) {

        if (vox == OUTSIDE) return OUTSIDE;
        if (vox == INSIDE)  return INSIDE;

        // Check if the point is on the boundary
        if (isOnBoundary()) return BOUNDARY;

        // If the surface has closed components
        if (getClosedPart().nv > 0) {
            return getClosedPart().isPointInside_basedOnWindingNumber(p);
        }

        return OUTSIDE;
    }

    return (isOnBoundary()) ? BOUNDARY : OUTSIDE;

}
