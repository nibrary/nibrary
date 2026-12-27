#pragma once

#include "base/nibr.h"
#include "image/image.h"
#include "surface/surface.h"
#include "dMRI/tractography/tractogram.h"
#include "dMRI/tractography/pathway/harp.h"

#include <array>
#include <map>
#include <string>
#include <vector>

namespace NIBR
{

    // Measurements for the quality control of a tractogram, and compact objects for showing them.
    // All measurements use the original files. Streamlines and surfaces are simplified only after that.
    class TractogramReport {

    public:

        struct Options {
            std::string harp{""};              // Files. Parts without an input are skipped.
            std::string cortex{""};            // By default, this is the surface between neocortical white and gray matter of harp if it is a surface, at level 2 or higher
            std::string subcortex{""};         // By default, this is the subcortex of harp if it is a surface
            std::string outline{""};           // By default, this is the white matter and brain stem of harp if it is a surface, or cortex
            bool  fastInsideTest{false};
            float voxDim{2};                   // mm, for the images

            // Sizes of the objects for showing
            int streamlineCount{1500};         // Random sample of all streamlines
            int streamlineCountPerLabel{60};   // Each HARP label has its own sample, so the small ones can also be seen
            int pointCount{30};
            int outlineVertexCount{24000};
            int cortexVertexCount{40000};
            int subcortexVertexCount{12000};
        };

        // Lengths are in mm
        struct Lengths {
            std::size_t count{0};
            double      mean{0}, median{0}, longest{0};
            double      below10mm{0};                       // Fraction of the streamlines
            std::vector<std::size_t> histogram;
        };

        struct Mesh {
            std::vector<Point3D>            vertices;
            std::vector<std::array<int,3>>  faces;
        };

        struct SurfaceMap {
            struct Side {double area{0}, reached{0}, crossings{0}, density{0}, angle{0};};      // reached: fraction of the area with streamlines, angle: mean of all crossings

            // Measurements on the original surface
            int  faceCount{0};
            Side left, right;

            // For showing. Faces have the mean of the original ones that they cover. Faces of the left side are first.
            Mesh                 mesh;
            std::vector<Point3D> unfolded;                  // Vertices of the unfolded surface, only for cortex
            std::vector<float>   density, angle;            // density is 0 if there are no streamlines
            int                  leftFaceCount{0};
        };

        struct HarpCount {HarpLabel label; std::string name; std::size_t count;};
        struct Sample    {std::size_t begin{0}, count{0};};

        // Returns false if there is an error
        bool run(const std::string& tractogram, const Options& options);

        bool                              hasHarp{false};
        std::map<std::string, Lengths>    lengths;          // "all", and with HARP, also "plausible" and "implausible"
        float                             histogramWidth{5};
        std::vector<HarpCount>            harpCounts;       // Only the labels that have streamlines

        Image<uint32_t>                   streamlineCount;
        Image<float>                      direction;        // 4D, total length of the streamlines along x, y and z

        std::map<std::string, SurfaceMap> surfaces;         // "cortex" and "subcortex"

        Tractogram                        streamlines;      // Samples for showing
        std::map<std::string, Sample>     samples;          // Names are the same as in lengths, or HARP labels, e.g. "201,202"
        Mesh                              outline;

    };

    // Measures how the streamlines cross a surface
    bool mapTractogramForReport(TractogramReader& tractogram, Surface& surf, int shownVertexCount, bool unfold, TractogramReport::SurfaceMap& out);

}
