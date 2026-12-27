#include "harpSegmentation.h"
#include "base/multithreader.h"
#include "surface/surface_operators.h"

#include <sstream>

using namespace NIBR;

bool NIBR::isHarpSurface(const std::string& fname) {return getFileExtension(fname) == "vtk";}

static bool fail(const std::string& fname, const std::string& problem)
{
    disp(MSG_ERROR,"%s. It must be created with prepHarp: %s", problem.c_str(), fname.c_str());
    return false;
}

bool NIBR::readHarpSurface(const std::string& fname, std::map<HarpRegion, Surface>& surfaces)
{
    Surface surf;
    surfaces.clear();
    if (!existsFile(fname) || !surf.readHeader(fname) || !surf.readMesh() || (surf.nv < 1)) return fail(fname, "Can't read the HARP surface");

    SurfaceField field = surf.readField("harp");
    std::vector<int> labels;
    if ((field.owner == VERTEX) && (field.idata != NULL) && (field.dimension == 1))
        for (int n = 0; n < surf.nv; n++) labels.push_back(field.idata[n][0]);
    surf.clearField(field);

    if (labels.empty()) return fail(fname, "The HARP surface must have an integer field named \"harp\" for its vertices");

    std::map<HarpRegion, std::vector<bool>> masks;
    for (int n = 0; n < surf.nv; n++) {
        if (labels[n] == 0) continue;
        const HarpRegion region = HarpRegion(labels[n]);
        auto& mask = masks[region];
        if (mask.empty()) {
            if (!getHarpDictionary().find(region)) return fail(fname, "Label " + std::to_string(labels[n]) + " is not for any HARP region");
            mask.resize(surf.nv, false);
        }
        mask[n] = true;
    }
    if (masks.empty()) return fail(fname, "The surface does not have any HARP region");

    std::vector<HarpRegion> regions;
    for (const auto& m : masks) {
        regions.push_back(m.first);
        surfaces[m.first];
    }
    MT::MTRUN(regions.size(), [&](const MT::TASK& task) {
        Surface& part = surfaces.at(regions[task.no]);
        part = applyMask(surf, masks.at(regions[task.no]));
        part.isClosed();
    });

    bool isClosed = true;
    for (auto& [region, part] : surfaces)
        if ((part.nf < 1) || !part.isClosed()) isClosed = fail(fname, "The surface of " + getHarpDictionary().getName(region) + " is not closed");
    return isClosed;
}

bool NIBR::readHarpImage(const std::string& fname, Image<int>& img, std::map<HarpRegion, int>& regions)
{
    const std::string ext = getFileExtension(fname);
    if ((ext != "nii") && (ext != "nii.gz")) return fail(fname, "The HARP segmentation must be a .vtk, .nii or .nii.gz file");

    Image<double> file(fname);      // double is exact for all region numbers
    file.setKeepNaN(true);          // Otherwise NaN becomes 0
    if (!existsFile(fname) || !file.read() || (file.getDimension() != 3)) return fail(fname, "Can't read the HARP image");

    img.createFromTemplate(file, true);
    img.setInterpolationMethod(NEAREST);
    regions.clear();

    const auto& all = getHarpDictionary().regions;
    double previous = 0;
    int    value    = 0;
    for (int64_t n = 0; n < file.numel; n++) {
        const double label = file.data[n];
        if (label != previous) {
            const auto found = std::find_if(all.begin(), all.end(), [&](const HarpRegionInfo& r) {return double(int64_t(r.region)) == label;});
            if ((found == all.end()) && (label != 0)) {
                std::ostringstream message;
                message << "Label " << label << " is not for any HARP region";
                return fail(fname, message.str());
            }
            value    = (label == 0) ? 0 : int(found - all.begin()) + 1;
            previous = label;
            if (value > 0) regions[found->region] = value;
        }
        img.data[n] = value;
    }
    return !regions.empty() || fail(fname, "The image does not have any HARP region");
}

bool HarpSegmentation::read(const std::string& fname, bool fastInsideTest)
{
    pathway = std::make_unique<Pathway>();
    pathway->enableTracking(false);
    pathway->useFastInsideTest(fastInsideTest);
    ruleNos.clear();

    auto add = [&](HarpRegion region, PathwayRule rule) {
        rule.type       = req_entry;
        ruleNos[region] = int(pathway->prules.size());
        return pathway->add(rule);
    };

    if (isHarpSurface(fname)) {
        std::map<HarpRegion, Surface> surfaces;
        if (!readHarpSurface(fname, surfaces)) return false;
        std::vector<Surface*> parts;                            // Deleted by the pathway
        for (const auto& s : surfaces) parts.push_back(new Surface(s.second));
        MT::MTRUN(parts.size(), [&](const MT::TASK& task) {parts[task.no]->prepIglAABBTree();});

        std::size_t n = 0;
        for (const auto& s : surfaces) {
            const HarpRegion region = s.first;
            PathwayRule rule;
            rule.src                      = surf_src;
            rule.surfaceSource            = "HARP - " + getHarpDictionary().getName(region);
            rule.surfaceUseDim            = surf_useDim_3D;
            rule.surfaceDiscretizationRes = 1;
            rule.surfSrc                  = parts[n++];
            if (!add(region, rule)) {
                for (; n < parts.size(); n++) delete parts[n];
                return false;
            }
        }
        return true;
    }

    auto img = std::make_unique<Image<int>>();
    std::map<HarpRegion, int> regions;
    if (!readHarpImage(fname, *img, regions)) return false;

    PathwayRule rule;
    rule.src              = img_label_src;
    rule.imageLabelSource = fname;
    rule.imgLabelSrc      = img.release();      // Deleted by the pathway
    rule.useLabel         = true;
    for (const auto& r : regions) {
        rule.label = r.second;
        if (!add(r.first, rule)) return false;
    }
    return true;
}

bool HarpSegmentation::isComplete(HarpRegion region) const
{
    if (isLabelled(region)) return true;
    bool hasParts = false;
    for (const auto& r : getHarpDictionary().regions) {
        if (int64_t(r.region)/100 != int64_t(region)) continue;
        if (!isComplete(r.region)) return false;
        hasParts = true;
    }
    return hasParts;
}

bool HarpSegmentation::isInside(HarpRegion region, Point3D p) const
{
    return isAny(region, [&](int ruleNo) {return pathway->isPointInsideRule(p.data(), ruleNo);});
}

bool HarpSegmentation::isEntering(HarpRegion region, const Streamline& streamline) const
{
    return isAny(region, [&](int ruleNo) {return pathway->isStreamlineEntering(streamline, ruleNo);});
}

bool HarpSegmentation::isStayingIn(HarpRegion region, const Streamline& streamline) const
{
    return !streamline.empty() && isAny(region, [&](int ruleNo) {return !pathway->isStreamlineExiting(streamline, ruleNo);});
}

HarpRegion HarpSegmentation::findFinestPart(HarpRegion region, Point3D p) const
{
    for (const auto& [part, ruleNo] : ruleNos)
        if (isHarpPartOf(part, region) && pathway->isPointInsideRule(p.data(), ruleNo)) return part;
    return HarpRegion::NONE;
}
