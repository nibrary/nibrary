#pragma once

#include <stdio.h>
#include <fstream>
#include <iostream>
#include <string>
#include <cstring>
#include <iomanip>
#include <assert.h>

#include "base/nibr.h"
#include "image/image.h"
#include "math/core.h"

extern "C" {
#include "gifticlib/gifti_io.h"
}

#undef DT_UNKNOWN
#undef PI

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#pragma GCC diagnostic ignored "-Wall"
#pragma GCC diagnostic ignored "-Wextra"
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#pragma GCC diagnostic ignored "-Wunused-local-typedefs"
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wstringop-overread"
#pragma GCC diagnostic ignored "-Warray-bounds"
#pragma GCC diagnostic ignored "-Wclass-memaccess"
#pragma GCC diagnostic ignored "-Wtype-limits"
#pragma GCC diagnostic ignored "-Wunused-variable"
#pragma GCC diagnostic ignored "-Wreorder"
#pragma GCC diagnostic ignored "-Wunknown-pragmas"
#pragma GCC diagnostic ignored "-Wstringop-overflow"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-result"
#pragma GCC diagnostic ignored "-Wcomment"
#pragma GCC diagnostic ignored "-Wfree-nonheap-object"
#elif defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunknown-warning-option"
#pragma clang diagnostic ignored "-Wpedantic"
#pragma clang diagnostic ignored "-Wall"
#pragma clang diagnostic ignored "-Wextra"
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#pragma clang diagnostic ignored "-Wunused-local-typedefs"
#pragma clang diagnostic ignored "-Wsign-compare"
#pragma clang diagnostic ignored "-Warray-bounds"
#pragma clang diagnostic ignored "-Wtype-limits"
#pragma clang diagnostic ignored "-Wunused-variable"
#pragma clang diagnostic ignored "-Wreorder"
#pragma clang diagnostic ignored "-Wunknown-pragmas"
#pragma clang diagnostic ignored "-Wuninitialized"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-result"
#pragma clang diagnostic ignored "-Wcomment"
#pragma clang diagnostic ignored "-Winvalid-offsetof"
#endif

#include <igl/AABB.h>
#include <igl/fast_winding_number.h>

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#elif defined(__clang__)
#pragma clang diagnostic pop
#endif

#include <Eigen/Core>
#include <Eigen/Dense>

namespace NIBR
{
    // This is not nice but NIBR::PI has to be redefined because compiler does not like it together with igl::PI
    #define PI 		   3.14159265358979323846264338327950288419716939937510582

    // We assume:
    // - the normals are pointing outwards,
    // - closed surfaces are volumes. The winding number shows which points are inside. They have no thickness,
    // - open surfaces, and the ones that are interpreted as 2D, are sheets. Points that are on the inner side of the mesh, and
    //   not farther than SURFTHICKNESS (in mm), are inside. The outer side has no border.
    // The thickness is twice the distance that the stop before/after rules move (EPS3). So ends that are moved into a sheet are in it, despite
    // the precision of float, which is around 0.00001 mm for coordinates that are 100 mm away from the origin.
    #define SURFTHICKNESS    0.002

    #define OUTSIDE          0
    #define INSIDE           1
    #define BOUNDARY         2
    
    typedef enum
    {
        FACE,
        VERTEX,
        NOTSET
    } SurfaceFieldOwnerType;

    typedef enum
    {
        OPENORCLOSEDUNSET,
        CLOSED,
        OPEN,
        OPENANDCLOSED
    } OpenOrClosed;

    typedef enum
    {
        MANIFOLD,
        NOTMANIFOLD,
        MANIFOLDORNOT
    } ManifoldOrNot;

    struct SurfaceField
    {
        SurfaceFieldOwnerType owner{NOTSET};
        std::string name{""};
        std::string datatype{""};
        int dimension{0};
        float **fdata{NULL}; // For FACE data, data is nf x DataDimensions. For vertex data, it is nv x DataDimensions
        int **idata{NULL};
    };

    class Surface
    {

    public:
        Surface();
        Surface(std::string _filePath);
        Surface(const Surface &obj);
        Surface(const Surface &obj,bool copyMeshOnly);
        Surface(std::vector<std::vector<float>>& vertexList, std::vector<std::vector<int>>& faceList);
        ~Surface();
        void printInfo();

        bool readHeader(std::string _filePath);        
        bool readMesh();
        void init();
        void clear();
        void reset();
        bool write(std::string _filename);
        
        // TODO: These are only supported for VTK files at the moment. Gifti data fields are not currently processed.
        bool readFields();
        SurfaceField readField(std::string fieldName);
        void deleteField(std::string fieldName);
        SurfaceField copyField(std::string fieldName);
        SurfaceField copyField(SurfaceField& field);
        void clearField(SurfaceField& field);
        void convert2FaceField(SurfaceField& field);
        void convert2VertField(SurfaceField& field);
        void convert2IntField(SurfaceField& field);
        void convert2FloatField(SurfaceField& field);
        std::vector<float> readFloatFieldData(SurfaceField& field,int d);
        std::vector<int>   readIntFieldData  (SurfaceField& field,int d);
        SurfaceField makeVertField(const std::string& name, const std::vector<std::vector<int>>&   idata);
        SurfaceField makeFaceField(const std::string& name, const std::vector<std::vector<int>>&   idata);
        SurfaceField makeVertField(const std::string& name, const std::vector<std::vector<float>>& fdata);
        SurfaceField makeFaceField(const std::string& name, const std::vector<std::vector<float>>& fdata);
        SurfaceField makeVertField(const std::string& name, const std::vector<int>&   idata);
        SurfaceField makeFaceField(const std::string& name, const std::vector<int>&   idata);
        SurfaceField makeVertField(const std::string& name, const std::vector<float>& fdata);
        SurfaceField makeFaceField(const std::string& name, const std::vector<float>& fdata);

        void calcCentersOfFaces();
        void calcNormalsOfFaces();
        void flipNormalsOfFaces();
        void calcAreasOfFaces();
        void calcArea();
        void calcVolume();
        void getNeighboringVertices();
        void getNeighboringFaces();
        void getConnectedComponents();
        void getClosedAndOpenComponents();
        // The following can be used after getClosedAndOpenComponents. They return this surface itself, if all of it is closed or open.
        Surface& getClosedPart() {return (openOrClosed == CLOSED) ? *this : compClosedAndOpen[0];}
        Surface& getOpenPart()   {return (openOrClosed == OPEN)   ? *this : compClosedAndOpen[1];}
        void calcNormalsOfVertices();
        void calcTriangleVectors();
        void calcGaussianCurvature();
        void calcMeanCurvature();
        bool isManifold();
        bool isClosed();
        std::vector<double> calcAreasOfConnectedComponents();
        std::vector<double> calcVolumesOfConnectedComponents();

        void toEigen();
        void fromEigen();
        void prepIglAABBTree();

        double squaredDistToPoint(float *p);
        double squaredDistToPoint(float *p, int& faceInd);
        double squaredDistToPoint(float *p, int& faceInd, float* closestPoint);
        double distToPoint(float *p);
        double distToPoint(float *p, int& faceInd);
        double distToPoint(float *p, int& faceInd, float* closestPoint);

        // Enables the use to isPointInside based on a voxelized grid.
        void  enablePointCheck(float gridRes);
        void  make2D() {interpretAs2D = true;}
        void  make3D() {interpretAs2D = false;}

        // Returns how far a voxel of maskAndBoundary is to the surface. All voxels closer than this are outside. It is 0 without enablePointCheck.
        double getVoxelDist(const double* ijk) const;

        short whereIsPoint(float* p);
        bool  isPointInside(float* p);
        bool  isPointInside(float* p, double& dist, int& faceInd, float* closestPoint);
        bool  isPointInside_basedOnWindingNumber(float* p); // This function might return true, also for open surfaces, if the winding_number > 0.5
        
        // Checks if a segment intersects the surface or not. 
        // <isSegBegInside,isSegEndInside,distFromSegBegToMesh,intersectingFaceIndex,intersectionIsInsideToOutside,sheetTransitionDist>
        // distFromBegToMesh      ≠ NAN if the segment is intersecting the mesh. Then intersectingFaceIndex and intersectionIsInsideToOutside are valid.
        // sheetTransitionDist    ≠ NAN if the surface has a sheet, and the segment enters the surface when it begins outside, or exits when it begins inside.
        // Finding if a point is inside is slow. Consecutive segments share a point, so its result can be kept here for the next segment.
        struct LastPoint {
            float p[3]{NAN,NAN,NAN};
            bool  isInside{false};
        };

        // By default, the winding number is computed to find if a point is inside. The fast test computes it only once for each voxel on the boundary, at a reference
        // point. It then counts the faces between the point and the reference, and uses the winding number of the point only when a crossing is not clear.
        // This has no effect on surfaces that are interpreted as 2D, or that have open parts.
        void useFastInsideTest(bool use);

        // True if distance to the surface is less than dist. With the fast test, only the faces in the voxels around the point are checked, so dist should be small.
        bool isCloserThan(float* p, float dist);

        std::tuple<bool,bool,double,int,bool,double> intersectSegment(const LineSegment* seg, LastPoint* lastPoint = NULL);

        // True if the surface is a sheet, or has parts that are, see SURFTHICKNESS
        bool hasSheet() {return interpretAs2D || (getOpenPart().nv > 0);}

        // Distance from the beginning of the segment to the first point after start, which is inside (or outside) of a surface with a sheet. NAN if there is none.
        double findSheetTransition(const LineSegment* seg, bool toInside, double start = 0);

        // True if the side can be checked after a crossing, i.e. closed surfaces that are not 2D, and that are not completely inside out
        bool canCheckSide() {return hasInside && !hasSheet();}

        // Distance to the crossing after which the segment is really on the given side, or NAN. Other crossings are skipped. These exist where parts of
        // the surface overlap or are inside out. isEndInside and dist are the outputs of intersectSegment. Only for surfaces with canCheckSide.
        double findSideChange(const LineSegment* seg, bool toInside, bool isEndInside, double dist);

        // TODO: The following should be moved to surface_operators and they should generate new surfaces.
        // Because they modify vertices and/or faces of the surface
        void applyAffineTransform(float **affT);
        void convertFSLsurface2RASmm(std::string inp_template);
        void convertFreesurferSurface2RASmm(std::string inp_template);
        //--------------------

        int nv;          // Number of vertices
        int nf;          // Number of faces
        int ne;          // Number of unique edges
        OpenOrClosed  openOrClosed;
        ManifoldOrNot manifoldOrNot;
        bool interpretAs2D;

        std::string extension;
        float **vertices;
        int **faces;

        // Eigen variables
        Eigen::MatrixXd V;
        Eigen::MatrixXi F;

        // Igl variables
        igl::FastWindingNumberBVH fwn_bvh;
        igl::AABB<Eigen::MatrixXd,3> AABB_tree;        

        std::vector<SurfaceField> fields;

        float **centersOfFaces;
        float **normalsOfFaces;
        float *areasOfFaces;
        float **normalsOfVertices;
        float **triangleNormal;
        float **triangleEdge0;
        float **triangleEdge1;
        float **triangleEdge2;
        float  *gaussianCurvature;
        float  *meanCurvature;

        std::set<int> *neighboringVertices;
        std::set<int> *neighboringFaces;
        float area;
        float volume;

        std::vector<SurfaceField> findFields();
        static std::tuple<SurfaceField, std::vector<std::tuple<std::string, int, int, int, int>>> readFreesurferAnnot(std::string filePath, std::string LUTfname);

        SurfaceField readFreesurferLabel(std::string filePath);
        SurfaceField makeFieldFromFile(std::string filePath, std::string name, std::string owner, std::string dataType, int dimension, std::string LUTfname, bool isASCII);

        Surface& operator=(const Surface &surf);
        void copyMeshFrom(const Surface& obj);

        // Connected components
        std::vector<Surface>        comp;
        std::vector<OpenOrClosed>   compOpenOrClosed;
        std::vector<Surface>        compClosedAndOpen;  // Only has the parts when the surface has both. Otherwise the parts are empty. See getClosedPart and getOpenPart.
        std::vector<double>         compArea;
        std::vector<double>         compVolume;

        // Ordered boundaries
        void computeBoundaries();
        std::vector<std::vector<int>> boundaries; // For each boundary, there is a list of vertices
        std::vector<double>           boundaryLengths;
        std::vector<double>           boundaryAreas;

        // Vertex categorization
        void categorizeVertices();
        bool verticesCategorized;
        std::vector<int> singularVertices;
        std::vector<int> boundaryVertices;
        std::vector<int> overconnectedVertices;
        // std::vector<int> manifoldVertices;

        // Edge categorization
        void categorizeEdges();
        bool edgesCategorized;
        std::vector<std::pair<int, int>> boundaryEdges;
        std::vector<std::pair<int, int>> overconnectedEdges;
        // std::vector<std::pair<int, int>> manifoldEdges;

        // The following are used in isPointInside
        bool  enabledPointCheck;
        float pointCheckGridRes;
        std::vector<std::vector<std::vector<std::vector<int>>>> grid;
        NIBR::Image<int8_t> maskAndBoundary;
        std::vector<uint8_t> distImage;                 // Same size as maskAndBoundary, see prepDistImage. Used by intersectSegment to skip segments that can't reach the surface.

    private:
        std::string filePath;
        void copyFrom(const Surface& obj);
        void clearIglVariables();
        void prepDistImage();
        bool fastInsideTest{false};
        bool hasInside{true};                           // False if the surface is completely inside out, e.g. with flipNormals. Set by enablePointCheck.
        std::vector<int> refDepth;                      // Winding numbers at the centers of the voxels on the boundary. Empty when the fast test can't be used.
        void prepRefDepth();
        int  getWindingNumber(const float* p);
        int  countDepth(const float* p, const int64_t* voxel);
        double signedDistToMesh(const double* p, int& faceInd, float* closestPoint);     // Positive on the inner side
        bool   isNextToBoundary(const float* ijk);      // True if a sheet can reach ijk from another voxel

        bool readVTKMeshHeader();
        bool readGIIMeshHeader();
        bool readFreesurferMeshHeader();

        bool readVTKMesh();
        bool readGIIMesh();
        bool readFreesurferMesh();

        bool writeVTK(std::string _filePath);
        bool writeGII(std::string _filename);

        bool isClosedComp();       
        
    };

}
