#include "tractogramReport.h"
#include "dMRI/tractography/io/tractogramReader.h"
#include "dMRI/tractography/mappers/gridder_4DECsegmentLength.h"
#include "dMRI/tractography/mappers/gridder_4streamlineCount.h"
#include "dMRI/tractography/mappers/tractogram2surfaceMapper.h"
#include "dMRI/tractography/pathway/harpSegmentation.h"
#include "dMRI/tractography/utility/resampleStreamline.h"
#include "surface/surface_operators.h"

#include <algorithm>
#include <numeric>
#include <set>

using namespace NIBR;

namespace {

    using Report = TractogramReport;

    // Streamlines with the smallest values are in the sample. This makes it random, but always the same for the same tractogram.
    uint64_t randomValue(uint64_t n)
    {
        n += 0x9e3779b97f4a7c15ULL;
        n  = (n ^ (n >> 30)) * 0xbf58476d1ce4e5b9ULL;
        n  = (n ^ (n >> 27)) * 0x94d049bb133111ebULL;
        return n ^ (n >> 31);
    }

    struct Sampler {
        std::size_t limit{0};
        std::map<uint64_t, std::pair<std::string, Streamline>> chosen;      // Random value, group and streamline

        void add(uint64_t value, const std::string& group, const Streamline& streamline, int pointCount)
        {
            if ((limit == 0) || ((chosen.size() == limit) && (value > chosen.rbegin()->first))) return;
            Streamline points = (streamline.size() > 1) ? resampleStreamline_withStepCount(streamline, pointCount) : streamline;
            if (points.empty()) return;
            points.resize(pointCount, points.back());
            chosen[value] = {group, std::move(points)};
            if (chosen.size() > limit) chosen.erase(std::prev(chosen.end()));
        }
    };

    Report::Lengths measureLengths(std::vector<float> values, float width, std::size_t binCount)
    {
        Report::Lengths out;
        out.count = values.size();
        out.histogram.assign(binCount, 0);
        if (values.empty()) return out;

        for (float v : values) {
            out.mean      += v;
            out.below10mm += (v < 10);
            out.histogram[std::min(std::size_t(v / width), binCount - 1)]++;
        }
        out.mean      /= double(values.size());
        out.below10mm /= double(values.size());

        const std::size_t half = values.size()/2;
        std::nth_element(values.begin(), values.begin() + half, values.end());
        out.median = values[half];
        if (values.size() % 2 == 0) out.median = 0.5*(out.median + *std::max_element(values.begin(), values.begin() + half));
        out.longest = *std::max_element(values.begin() + half, values.end());
        return out;
    }

    Report::Mesh toMesh(const Surface& surf)
    {
        Report::Mesh out;
        for (int n = 0; n < surf.nv; n++) out.vertices.push_back({surf.vertices[n][0], surf.vertices[n][1], surf.vertices[n][2]});
        for (int n = 0; n < surf.nf; n++) out.faces.push_back({surf.faces[n][0], surf.faces[n][1], surf.faces[n][2]});
        return out;
    }

    // Parts that are not connected are either on the left or on the right, i.e. the mean of their x coordinates is negative or positive
    std::vector<bool> findLeftVertices(const Surface& surf)
    {
        std::vector<int> root(surf.nv);
        std::iota(root.begin(), root.end(), 0);
        auto find = [&](int n) {
            while (root[n] != n) n = root[n] = root[root[n]];
            return n;
        };
        for (int n = 0; n < surf.nf; n++)
            for (int m = 1; m < 3; m++) root[find(surf.faces[n][m])] = find(surf.faces[n][0]);

        std::vector<double> sum(surf.nv, 0);
        for (int n = 0; n < surf.nv; n++) sum[find(n)] += surf.vertices[n][0];

        std::vector<bool> isLeft(surf.nv);
        for (int n = 0; n < surf.nv; n++) isLeft[n] = (sum[find(n)] < 0);
        return isLeft;
    }

    std::vector<Point3D> unfoldVertices(const Report::Mesh& mesh, const std::vector<bool>& isLeft)
    {
        const std::size_t N = mesh.vertices.size();

        std::set<std::pair<int,int>> edges;
        for (const auto& f : mesh.faces)
            for (int m = 0; m < 3; m++) edges.insert(std::minmax(f[m], f[(m+1)%3]));

        std::vector<std::array<double,3>> v(N), sum;
        std::vector<int> count(N, 0);
        for (std::size_t n = 0; n < N; n++) v[n] = {mesh.vertices[n][0], mesh.vertices[n][1], mesh.vertices[n][2]};
        for (const auto& e : edges) {count[e.first]++; count[e.second]++;}

        for (int iter = 0; iter < 80; iter++) {
            sum.assign(N, {0,0,0});
            for (const auto& e : edges)
                for (int m = 0; m < 3; m++) {
                    sum[e.first][m]  += v[e.second][m];
                    sum[e.second][m] += v[e.first][m];
                }
            for (std::size_t n = 0; n < N; n++)
                for (int m = 0; (m < 3) && (count[n] > 0); m++) v[n][m] = 0.5*(v[n][m] + sum[n][m]/count[n]);
        }

        // This shrinks the surface, so each side is scaled back to its original size
        std::vector<Point3D> out(mesh.vertices);
        for (bool side : {false, true})
            for (int m = 0; m < 3; m++) {
                double lo[2] = {DBL_MAX, DBL_MAX}, hi[2] = {-DBL_MAX, -DBL_MAX};       // Original, unfolded
                for (std::size_t n = 0; n < N; n++) {
                    if (isLeft[n] != side) continue;
                    lo[0] = std::min(lo[0], double(mesh.vertices[n][m]));   hi[0] = std::max(hi[0], double(mesh.vertices[n][m]));
                    lo[1] = std::min(lo[1], v[n][m]);                       hi[1] = std::max(hi[1], v[n][m]);
                }
                const double scale = (hi[1] > lo[1]) ? (hi[0] - lo[0]) / (hi[1] - lo[1]) : 1;
                for (std::size_t n = 0; n < N; n++)
                    if (isLeft[n] == side) out[n][m] = float(lo[0] + scale*(v[n][m] - lo[1]));
            }
        return out;
    }

    bool readReportSurface(Surface& surf, const std::string& fname)
    {
        if (existsFile(fname) && surf.readHeader(fname) && surf.readMesh() && (surf.nf > 0)) return true;
        disp(MSG_ERROR, "Can't read the surface %s", fname.c_str());
        return false;
    }

    // Merges the surfaces of the selected tissues
    Surface mergeTissues(const std::map<HarpRegion, Surface>& regions, const std::set<HarpRegion>& tissues)
    {
        Surface out;
        for (const auto& [region, surf] : regions)
            if (tissues.count(getHarpTissue(region))) out = (out.nv < 1) ? surf : surfMerge(out, surf);
        return out;
    }

    // Surface between neocortical white and gray matter. White matter surfaces are closed over the medial wall, but there is no gray matter there.
    Surface getCortex(const std::map<HarpRegion, Surface>& regions)
    {
        Surface out;
        for (const auto& [WM, GM] : {std::make_pair(HarpRegion::LN_WM, HarpRegion::LN_GM), std::make_pair(HarpRegion::RN_WM, HarpRegion::RN_GM)}) {

            Surface white, gray;
            for (const auto& [region, surf] : regions) {
                if (isHarpPartOf(region, WM)) white = (white.nv < 1) ? surf : surfMerge(white, surf);
                if (isHarpPartOf(region, GM)) gray  = (gray.nv  < 1) ? surf : surfMerge(gray,  surf);
            }
            if ((white.nf < 1) || (gray.nf < 1)) continue;

            // The two surfaces have different triangles, so there is a small distance between them that depends on the triangle size
            white.calcArea();
            const double limit = std::min(2.0, std::sqrt(double(white.area) / white.nf));

            std::vector<char> isNear(white.nv);
            gray.prepIglAABBTree();
            MT::MTRUN(white.nv, [&](const MT::TASK& task) {
                int face;
                isNear[task.no] = (gray.squaredDistToPoint(white.vertices[task.no], face) < limit*limit);
            });

            std::vector<bool> mask(isNear.begin(), isNear.end());
            const Surface part = applyMask(white, mask);
            if (part.nf > 0) out = (out.nv < 1) ? part : surfMerge(out, part);
        }
        return out;
    }

    void growBox(std::array<float,6>& box, const float* p)
    {
        for (int m = 0; m < 3; m++) {
            box[2*m]     = std::min(box[2*m],     p[m]);
            box[2*m + 1] = std::max(box[2*m + 1], p[m]);
        }
    }

}

bool NIBR::mapTractogramForReport(TractogramReader& tractogram, Surface& surf, int shownVertexCount, bool unfold, TractogramReport::SurfaceMap& out)
{
    if (surf.nf < 1) return false;

    surf.calcNormalsOfFaces();
    surf.calcCentersOfFaces();
    surf.calcTriangleVectors();
    surf.calcAreasOfFaces();

    std::vector<float> count, angle;
    {
        std::vector<std::vector<streamline2faceMap>> mapping;
        tractogram2surfaceMapper(&tractogram, &surf, mapping, true);
        count = getFaceFeature(&surf, mapping, "streamlineCount")[0];
        angle = getFaceFeature(&surf, mapping, "contactAngle")[0];
    }

    // Measurements
    out = TractogramReport::SurfaceMap();
    out.faceCount = surf.nf;

    const auto isLeft = findLeftVertices(surf);
    for (int n = 0; n < surf.nf; n++) {
        auto& side = isLeft[surf.faces[n][0]] ? out.left : out.right;
        side.area      += surf.areasOfFaces[n];
        side.reached   += (count[n] > 0) ? surf.areasOfFaces[n] : 0;
        side.crossings += count[n];
        side.angle     += double(count[n])*angle[n];
    }
    for (auto* side : {&out.left, &out.right}) {
        if (side->crossings > 0) side->angle /= side->crossings;
        if (side->area      > 0) {side->reached /= side->area; side->density = side->crossings / side->area;}
    }

    // The rest is for showing
    Surface simple(surf, true);
    if (surf.nv > shownVertexCount) {
        simple = surfRemesh(surf, shownVertexCount, 1, 0);
        if (simple.nf < 1) return false;
    }

    out.mesh = toMesh(simple);
    const auto isLeftShown = findLeftVertices(simple);
    if (unfold) out.unfolded = unfoldVertices(out.mesh, isLeftShown);

    // Original faces that each face covers
    std::vector<int> owner(surf.nf);
    if (simple.nf == surf.nf) {
        std::iota(owner.begin(), owner.end(), 0);
    } else {
        simple.prepIglAABBTree();
        MT::MTRUN(surf.nf, [&](const MT::TASK& task) {simple.squaredDistToPoint(surf.centersOfFaces[task.no], owner[task.no]);});
    }

    std::vector<double> area(simple.nf, 0), crossings(simple.nf, 0), angles(simple.nf, 0);
    auto cover = [&](int shown, int original) {
        area[shown]      += surf.areasOfFaces[original];
        crossings[shown] += count[original];
        angles[shown]    += double(count[original])*angle[original];
    };
    for (int n = 0; n < surf.nf; n++) cover(owner[n], n);

    // The few faces that don't cover any original face have the value of the closest one
    std::vector<int> empty;
    for (int n = 0; n < simple.nf; n++) if (area[n] == 0) empty.push_back(n);
    simple.calcCentersOfFaces();
    MT::MTRUN(empty.size(), [&](const MT::TASK& task) {
        const int   n = empty[task.no];
        const float* c = simple.centersOfFaces[n];
        int    closest  = 0;
        double shortest = DBL_MAX;
        for (int k = 0; k < surf.nf; k++) {
            const float* p = surf.centersOfFaces[k];
            const double d = double(p[0]-c[0])*(p[0]-c[0]) + double(p[1]-c[1])*(p[1]-c[1]) + double(p[2]-c[2])*(p[2]-c[2]);
            if (d < shortest) {shortest = d; closest = k;}
        }
        cover(n, closest);
    });

    std::vector<int> order(simple.nf);
    std::iota(order.begin(), order.end(), 0);
    std::stable_partition(order.begin(), order.end(), [&](int n) {return bool(isLeftShown[simple.faces[n][0]]);});

    const auto faces = out.mesh.faces;
    for (int k = 0; k < simple.nf; k++) {
        const int n = order[k];
        out.mesh.faces[k] = faces[n];
        out.density.push_back((area[n]      > 0) ? float(crossings[n] / area[n])   : 0);
        out.angle.push_back  ((crossings[n] > 0) ? float(angles[n] / crossings[n]) : 0);
        out.leftFaceCount += isLeftShown[faces[n][0]];
    }
    return true;
}

bool NIBR::TractogramReport::run(const std::string& tractogramFile, const Options& options)
{
    *this = TractogramReport();

    if ((options.voxDim <= 0) || (options.pointCount < 2)) {
        disp(MSG_ERROR, "Voxel dimension must be larger than 0, and streamlines must have at least 2 points");
        return false;
    }

    TractogramReader tractogram(tractogramFile);
    if (!tractogram.isReady()) return false;
    if (tractogram.numberOfStreamlines < 1) {
        disp(MSG_ERROR, "The tractogram is empty");
        return false;
    }

    // Read the inputs first, so that errors are found early
    Harp    harp;
    Surface cortex, subcortex, outlineSurf;

    hasHarp = (options.harp != "");
    if (hasHarp) {
        disp(MSG_INFO, "Preparing the HARP segmentation");
        if (!harp.init(options.harp, options.fastInsideTest)) return false;

        if (isHarpSurface(options.harp) && ((options.cortex == "") || (options.subcortex == "") || (options.outline == ""))) {
            std::map<HarpRegion, Surface> regions;
            if (!readHarpSurface(options.harp, regions)) return false;
            cortex      = getCortex(regions);
            subcortex   = mergeTissues(regions, {HarpRegion::SUB});
            outlineSurf = mergeTissues(regions, {HarpRegion::WM, HarpRegion::BS});
        }
    }
    if ((options.cortex    != "") && !readReportSurface(cortex,      options.cortex))    return false;
    if ((options.subcortex != "") && !readReportSurface(subcortex,   options.subcortex)) return false;
    if ((options.outline   != "") && !readReportSurface(outlineSurf, options.outline))   return false;
    if (outlineSurf.nf < 1) outlineSurf = cortex;

    // Lengths, HARP labels and samples
    disp(MSG_INFO, "Measuring the streamlines");

    const std::size_t batchSize = 50000;
    std::vector<float>               length;
    std::vector<HarpLabel>           label;
    std::map<HarpLabel, std::size_t> labelCount;
    std::map<std::string, Sampler>   samplers;                  // "" is for all streamlines
    std::array<float,6>              box = {FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX};

    samplers[""].limit = std::max(0, options.streamlineCount);

    while (true) {

        const StreamlineBatch batch = tractogram.getNextStreamlineBatch(batchSize);
        if (batch.empty()) break;

        const std::size_t offset = length.size();
        length.resize(offset + batch.size());
        if (hasHarp) label.resize(offset + batch.size());

        MT::MTRUN(batch.size(), [&](const MT::TASK& task) {
            const Streamline& s = batch[task.no];
            double sum = 0;
            for (std::size_t n = 1; n < s.size(); n++) sum += dist(s[n-1], s[n]);
            length[offset + task.no] = float(sum);
            if (hasHarp) label[offset + task.no] = harp.evaluate(s).getLabel();
        });

        for (std::size_t n = 0; n < batch.size(); n++) {
            for (const auto& p : batch[n]) growBox(box, p.data());

            const uint64_t value = randomValue(offset + n);
            if (!hasHarp) {
                samplers[""].add(value, "all", batch[n], options.pointCount);
                continue;
            }
            const HarpLabel& l = label[offset + n];
            labelCount[l]++;
            if (l[0] == 0) continue;                            // No points
            samplers[""].add(value, (l[0] > 0) ? "plausible" : "implausible", batch[n], options.pointCount);

            Sampler& sampler = samplers[std::to_string(l[0]) + "," + std::to_string(l[1])];
            sampler.limit = std::max(0, options.streamlineCountPerLabel);
            sampler.add(value, "", batch[n], options.pointCount);
        }
    }
    if (length.size() != tractogram.numberOfStreamlines) {
        disp(MSG_ERROR, "Read %zu of %zu streamlines", length.size(), tractogram.numberOfStreamlines);
        return false;
    }
    if (box[0] > box[1]) {
        disp(MSG_ERROR, "Streamlines don't have any points");
        return false;
    }

    const float       longest  = *std::max_element(length.begin(), length.end());
    const std::size_t binCount = std::max<std::size_t>(1, std::size_t(std::ceil(longest / histogramWidth)));
    lengths["all"] = measureLengths(length, histogramWidth, binCount);
    if (hasHarp) {
        std::vector<float> plausible, implausible;
        for (std::size_t n = 0; n < length.size(); n++) {
            if (label[n][0] > 0) plausible.push_back(length[n]);
            if (label[n][0] < 0) implausible.push_back(length[n]);
        }
        lengths["plausible"]   = measureLengths(std::move(plausible),   histogramWidth, binCount);
        lengths["implausible"] = measureLengths(std::move(implausible), histogramWidth, binCount);
    }
    for (const auto& l : labelCount) harpCounts.push_back({l.first, getHarpDictionary().getLabelName(l.first), l.second});

    for (const std::string group : {"all", "plausible", "implausible"}) {
        if (hasHarp == (group == "all")) continue;
        samples[group].begin = streamlines.size();
        for (const auto& c : samplers[""].chosen) if (c.second.first == group) streamlines.push_back(c.second.second);
        samples[group].count = streamlines.size() - samples[group].begin;
    }
    for (const auto& [name, sampler] : samplers) {
        if (name == "") continue;
        samples[name] = {streamlines.size(), sampler.chosen.size()};
        for (const auto& c : sampler.chosen) streamlines.push_back(c.second.second);
    }

    // Images. There is some space around the streamlines and the outline.
    for (int n = 0; n < outlineSurf.nv; n++) growBox(box, outlineSurf.vertices[n]);
    std::vector<float> bbox;
    double voxelCount = 1;
    for (int m = 0; m < 3; m++) {
        bbox.push_back(std::floor(box[2*m])   - 3*options.voxDim);
        bbox.push_back(std::ceil(box[2*m + 1]) + 3*options.voxDim);
        voxelCount *= (double(bbox[2*m + 1]) - bbox[2*m]) / options.voxDim;
    }
    if (!(voxelCount < 2e7)) {
        disp(MSG_ERROR, "The density image is too large. Please use larger voxels.");
        return false;
    }

    streamlineCount.createFromBoundingBox(3, bbox, options.voxDim, false);
    {
        Tractogram2ImageMapper<uint32_t> gridder(&tractogram, &streamlineCount);
        gridder.setMapOnce(true);
        allocateGrid_4streamlineCount(&gridder);
        gridder.run(processor_4streamlineCount<uint32_t>, outputCompiler_4streamlineCount<uint32_t>);
        deallocateGrid_4streamlineCount(&gridder);
    }

    bbox.push_back(-0.5f);
    bbox.push_back( 2.5f);
    direction.createFromBoundingBox(4, bbox, std::vector<float>{options.voxDim, options.voxDim, options.voxDim, 1.0f}, false);
    {
        Tractogram2ImageMapper<float> gridder(&tractogram, &direction);
        allocateGrid_4DECsegmentLength(&gridder);
        gridder.run(processor_4DECsegmentLength<float>, outputCompiler_4DECsegmentLength<float>);
        deallocateGrid_4DECsegmentLength(&gridder);
    }

    // Surfaces
    if (outlineSurf.nf > 0) outline = toMesh((outlineSurf.nv > options.outlineVertexCount) ? surfRemesh(outlineSurf, options.outlineVertexCount, 1, 0) : outlineSurf);

    if ((cortex.nf    > 0) && !mapTractogramForReport(tractogram, cortex,    options.cortexVertexCount,    true,  surfaces["cortex"]))    return false;
    if ((subcortex.nf > 0) && !mapTractogramForReport(tractogram, subcortex, options.subcortexVertexCount, false, surfaces["subcortex"])) return false;

    return true;
}
