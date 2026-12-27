#include "pathwayRule.h"
#include "parseRule.h"
#include "harpSegmentation.h"
#include "surface/surface_operators.h"
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <map>
#include <regex>
#include <set>

using namespace NIBR;

std::unordered_map<std::string, std::tuple<Pathway_Type, Tracking_Side>> table = {
    {"discard_seed",               std::make_tuple(Pathway_Type::discard_seed,           Tracking_Side::either)},
    {"require_entry",              std::make_tuple(Pathway_Type::req_entry,              Tracking_Side::either)},
    {"require_exit",               std::make_tuple(Pathway_Type::req_exit,               Tracking_Side::either)},
    {"require_end_inside",         std::make_tuple(Pathway_Type::req_end_inside,         Tracking_Side::either)},
    {"stop_before_entry",          std::make_tuple(Pathway_Type::stop_before_entry,      Tracking_Side::either)},
    {"stop_at_entry",              std::make_tuple(Pathway_Type::stop_at_entry,          Tracking_Side::either)},
    {"stop_after_entry",           std::make_tuple(Pathway_Type::stop_after_entry,       Tracking_Side::either)},
    {"stop_before_exit",           std::make_tuple(Pathway_Type::stop_before_exit,       Tracking_Side::either)},
    {"stop_at_exit",               std::make_tuple(Pathway_Type::stop_at_exit,           Tracking_Side::either)},
    {"stop_after_exit",            std::make_tuple(Pathway_Type::stop_after_exit,        Tracking_Side::either)},
    {"discard_if_enters",          std::make_tuple(Pathway_Type::discard_if_enters,      Tracking_Side::either)},
    {"discard_if_exits",           std::make_tuple(Pathway_Type::discard_if_exits,       Tracking_Side::either)},
    {"discard_if_ends_inside",     std::make_tuple(Pathway_Type::discard_if_ends_inside, Tracking_Side::either)},
    {"require_entry_A",            std::make_tuple(Pathway_Type::req_entry,              Tracking_Side::side_A)},
    {"require_exit_A",             std::make_tuple(Pathway_Type::req_exit,               Tracking_Side::side_A)},
    {"require_end_inside_A",       std::make_tuple(Pathway_Type::req_end_inside,         Tracking_Side::side_A)},
    {"stop_before_entry_A",        std::make_tuple(Pathway_Type::stop_before_entry,      Tracking_Side::side_A)},
    {"stop_at_entry_A",            std::make_tuple(Pathway_Type::stop_at_entry,          Tracking_Side::side_A)},
    {"stop_after_entry_A",         std::make_tuple(Pathway_Type::stop_after_entry,       Tracking_Side::side_A)},
    {"stop_before_exit_A",         std::make_tuple(Pathway_Type::stop_before_exit,       Tracking_Side::side_A)},
    {"stop_at_exit_A",             std::make_tuple(Pathway_Type::stop_at_exit,           Tracking_Side::side_A)},
    {"stop_after_exit_A",          std::make_tuple(Pathway_Type::stop_after_exit,        Tracking_Side::side_A)},
    {"discard_if_enters_A",        std::make_tuple(Pathway_Type::discard_if_enters,      Tracking_Side::side_A)},
    {"discard_if_exits_A",         std::make_tuple(Pathway_Type::discard_if_exits,       Tracking_Side::side_A)},
    {"discard_if_ends_inside_A",   std::make_tuple(Pathway_Type::discard_if_ends_inside, Tracking_Side::side_A)},
    {"require_entry_B",            std::make_tuple(Pathway_Type::req_entry,              Tracking_Side::side_B)},
    {"require_exit_B",             std::make_tuple(Pathway_Type::req_exit,               Tracking_Side::side_B)},
    {"require_end_inside_B",       std::make_tuple(Pathway_Type::req_end_inside,         Tracking_Side::side_B)},
    {"stop_before_entry_B",        std::make_tuple(Pathway_Type::stop_before_entry,      Tracking_Side::side_B)},
    {"stop_at_entry_B",            std::make_tuple(Pathway_Type::stop_at_entry,          Tracking_Side::side_B)},
    {"stop_after_entry_B",         std::make_tuple(Pathway_Type::stop_after_entry,       Tracking_Side::side_B)},
    {"stop_before_exit_B",         std::make_tuple(Pathway_Type::stop_before_exit,       Tracking_Side::side_B)},
    {"stop_at_exit_B",             std::make_tuple(Pathway_Type::stop_at_exit,           Tracking_Side::side_B)},
    {"stop_after_exit_B",          std::make_tuple(Pathway_Type::stop_after_exit,        Tracking_Side::side_B)},
    {"discard_if_enters_B",        std::make_tuple(Pathway_Type::discard_if_enters,      Tracking_Side::side_B)},
    {"discard_if_exits_B",         std::make_tuple(Pathway_Type::discard_if_exits,       Tracking_Side::side_B)},
    {"discard_if_ends_inside_B",   std::make_tuple(Pathway_Type::discard_if_ends_inside, Tracking_Side::side_B)} 
};

bool isRule(const std::vector<std::string>& inp, int q) 
{
    auto tableVals = table.find(inp[q]);
    return (tableVals != table.end());
}

int argCount(const std::vector<std::string>& inp, int q) 
{
    int k = 0;
    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n)) {break;}
        // std::cout << inp[n] << " ";
        k++;
    }
    // std::cout << std::endl;
    // NIBR::disp(MSG_INFO,"Found %d arguments", k);
    return k;
}

// Returns false if the input is not a complete integer
static bool parseInteger(const std::string& s, int& out)
{
    try {
        std::size_t end = 0;
        out = std::stoi(s, &end);
        return (end == s.size());
    }
    catch (const std::invalid_argument&) { return false; }
    catch (const std::out_of_range&)     { return false; }
}

std::tuple<bool,bool> surfArgIs2D(const std::vector<std::string>& inp, int q) 
{
    bool is2D = false;
    bool is3D = false;

    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n))  {break;}
        if (inp[n] == "2D") {is2D = true;}
        if (inp[n] == "3D") {is3D = true;}
    }
    
    if (!is2D && !is3D) return std::make_tuple(false,false);

    if (is2D  &&  is3D) {
        NIBR::disp(MSG_WARN,"Surface can't be interpreted both 2D and 3D. Using default interpretation, i.e., 3D if surface is closed, 2D otherwise.");
        return std::make_tuple(false,false);
    }

    if (is2D) return std::make_tuple(true,true);
    
    // is3D
    return std::make_tuple(true,false);

}

bool surfArgHasFlipNormals(const std::vector<std::string>& inp, int q) 
{
    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n))           {break;}
        if (inp[n] == "flipNormals") {return true;}
    }
    return false;
}

std::tuple<bool,float> surfArgHasDiscRes(const std::vector<std::string>& inp, int q)
{
    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n)) {return std::make_tuple(false,NAN);}
        else {
            auto val = isNumber(inp[n]);
            if (!isnan(val)) return std::make_tuple(true,val);
        }
    }
    return std::make_tuple(false,NAN);
}

std::tuple<bool,float,float,float,float> surfArgHasSphere(const std::vector<std::string>& inp, int q)
{
    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n)) {return std::make_tuple(false,NAN,NAN,NAN,NAN);}
        else {
            bool  isValid;
            Point3D p;
            float r;
            std::tie(isValid,p,r)  = getCenterAndRadius(inp[n]);

            if (isValid) return std::make_tuple(true,p[0],p[1],p[2],r);
        }
    }
    return std::make_tuple(false,NAN,NAN,NAN,NAN);
}

std::tuple<bool, std::string, std::string, std::string, double> surfArgHasMaskField(const std::vector<std::string>& inp, int q)
{
    auto parseStringAndInteger = [](const std::string& str) -> std::tuple<bool, std::string, std::string, std::string, double> {
        
        // Allow alphanumeric, underscore, dot, and hyphen in names
        const std::regex pattern1("^([a-zA-Z0-9_\\.-]+),(-?[0-9]+)$");
        // pattern2 has a file name, which can include a path. The data type is one of int, float or ascii.
        const std::regex pattern2("^(.+),(VERT|FACE),(INT|FLOAT|ASCII),(-?[0-9.]+)$", std::regex::ECMAScript | std::regex::icase);
        std::smatch match;

        const std::tuple<bool, std::string, std::string, std::string, double> notFound(false, "", "", "", std::numeric_limits<double>::quiet_NaN());

        // Check if the string matches pattern1
        if (std::regex_match(str, match, pattern1)) {
            std::string charString = match[1].str();
            int integer;
            if (!parseInteger(match[2].str(), integer)) return notFound;
            return std::make_tuple(true, charString, "", "", integer);
        } 
        // Check if the string matches pattern2
        else if (std::regex_match(str, match, pattern2)) {
            std::string charString = match[1].str();
            std::string vertOrFace = match[2].str();
            std::string intOrFloat = match[3].str();
            std::transform(vertOrFace.begin(), vertOrFace.end(), vertOrFace.begin(), ::toupper);
            std::transform(intOrFloat.begin(), intOrFloat.end(), intOrFloat.begin(), ::tolower); // Pathway expects "int", "float" or "ascii"
            double number = isNumber(match[4].str());
            if (isnan(number) || ((intOrFloat == "int") && (std::fabs(number) > INT_MAX))) return notFound;
            if (intOrFloat == "int") number = std::trunc(number);
            return std::make_tuple(true, charString, vertOrFace, intOrFloat, number);
        } 
        
        // If neither pattern matches, return false
        else {
            return std::make_tuple(false, "", "", "", std::numeric_limits<double>::quiet_NaN());
        }
    };

    for (int n = q; n < int(inp.size()); n++) {
        if (isRule(inp,n)) { return std::make_tuple(false, "", "", "", std::numeric_limits<double>::quiet_NaN()); }
        else {
            auto result = parseStringAndInteger(inp[n]);
            if (std::get<0>(result)) {
                return result;
            }
        }
    }

    return std::make_tuple(false, "", "", "", std::numeric_limits<double>::quiet_NaN());

}

std::tuple<PathwayRule,bool> parseSphere(std::vector<std::string> inp, std::size_t& i) 
{

    PathwayRule rule;
    bool isValid    = false;

    auto sph        = getCenterAndRadius(inp[i]);

    if (std::get<0>(sph)) {

        rule.src           = NIBR::sph_src;
        rule.center[0]     = std::get<1>(sph)[0];
        rule.center[1]     = std::get<1>(sph)[1];
        rule.center[2]     = std::get<1>(sph)[2];
        rule.radius        = std::get<2>(sph);
        
        if (rule.radius<0) {
            NIBR::disp(MSG_ERROR,"Sphere radius cannot be negative.");
        } else if (argCount(inp,i) > 1) {
            NIBR::disp(MSG_ERROR,"Unexpected argument after the sphere definition: %s", inp[i+1].c_str());
        } else {
            isValid = true;
            i++;
        }
        
    }

    return std::make_tuple(rule,isValid); 

}


std::tuple<PathwayRule,bool> parseImage(std::vector<std::string> inp, std::size_t& i) 
{

    PathwayRule rule;
    bool isValid    = false;

    std::string ext = getFileExtension(inp[i]);

    if ((ext == "nii.gz") || (ext == "nii") || (ext == "mgz"))
    {
        int k = argCount(inp,i);

        if (k==1) {

            auto dtype = getImageDataType(inp[i]);

            if ( (dtype ==  UINT8_DT) || (dtype ==   INT8_DT) || (dtype == UINT16_DT) || (dtype ==  INT16_DT) || (dtype == UINT32_DT) || (dtype ==  INT32_DT) || (dtype == UINT64_DT) || (dtype ==  INT64_DT) ) {
                rule.src             = NIBR::img_mask_src;
                rule.imageMaskSource = inp[i];
                isValid              = true;
            } else if ( (dtype ==   FLOAT32_DT) || (dtype ==   FLOAT64_DT) || (dtype ==  FLOAT128_DT) ) {
                rule.src             = NIBR::img_pvf_src;
                rule.imagePvfSource  = inp[i];
                isValid              = true;
            } else {
                NIBR::disp(MSG_ERROR,"Unknown image data type: %s", inp[i].c_str());
            }
        }

        if (k==2) {

            if (inp[i+1]=="label") {
                rule.src             = NIBR::img_mask_src;
                rule.imageMaskSource = inp[i];
                isValid              = true;
            } else if (inp[i+1]=="pvf") {
                rule.src             = NIBR::img_pvf_src;
                rule.imagePvfSource  = inp[i];
                isValid              = true;
            } else {
                NIBR::disp(MSG_ERROR,"Unknown image definition: %s. The supported options are \"label\" or \"pvf\".", inp[i+1].c_str());
            }

        }

        if (k==3) {

            if (inp[i+1]=="label") {
                rule.src              = NIBR::img_label_src;
                rule.imageLabelSource = inp[i];
                isValid               = true;
            } else if (inp[i+1]=="pvf") {
                rule.src              = NIBR::img_pvf_src;
                rule.imagePvfSource   = inp[i];
                isValid               = true;
            } else {
                NIBR::disp(MSG_ERROR,"Unknown image definition: %s. The supported options are \"label\" or \"pvf\".", inp[i+1].c_str());
            }

            int label     = 0;
            if (isValid && !parseInteger(inp[i+2], label)) {
                NIBR::disp(MSG_ERROR,"Invalid image label or volume index: %s. It must be an integer.", inp[i+2].c_str());
                isValid   = false;
            }

            rule.useLabel = true;
            rule.label    = label;

        }

        if (k>3) {
            NIBR::disp(MSG_ERROR,"Unexpected argument after the image definition: %s", inp[i+3].c_str());
        }

        if (isValid) {
            i += k;
        }

    }

    return std::make_tuple(rule,isValid);

}



// <rule> surf.vtk
// <rule> surf.vtk 2D
// <rule> surf.vtk 2D 0.5
// <rule> surf.vtk 0.5 2D

// <rule> surf.vtk 1.2,2.4,33,2,4


// <rule> surf.vtk 0.5 2D 1.2,2.4,33,2,4

// <rule> surf.vtk maskField,4
// <rule> surf.vtk maskFile,VERT,int,4

static void reportInvalidSurfaceArgs(const std::vector<std::string>& inp, std::size_t i, int k)
{
    for (std::size_t n = i+1; n < i+k; n++) {

        const std::vector<std::string> arg = {inp[n]};

        bool isKnown = (inp[n] == "2D") || (inp[n] == "3D") || surfArgHasFlipNormals(arg,0)
                        || std::get<0>(surfArgHasDiscRes(arg,0)) || std::get<0>(surfArgHasSphere(arg,0)) || std::get<0>(surfArgHasMaskField(arg,0));

        if (!isKnown) {
            NIBR::disp(MSG_ERROR,"Invalid surface argument: %s. Expected 2D, 3D, flipNormals, a discretization resolution, a disc (x,y,z,r), or a mask (field,label or file,VERT|FACE,int|float|ascii,label).", inp[n].c_str());
            return;
        }
    }

    NIBR::disp(MSG_ERROR,"Repeated or conflicting surface arguments for %s", inp[i].c_str());
}

std::tuple<PathwayRule,bool> parseSurface(std::vector<std::string> inp, std::size_t& i) 
{

    PathwayRule rule;
    bool isValid    = false;

    std::string ext = getFileExtension(inp[i]);

    if ((ext == "vtk") || (ext == "gii"))
    {

        int k           = argCount(inp,i);

        int foundArg    = 0;

        rule.src            = surf_src;
        rule.surfaceSource  = inp[i];
        foundArg++;

        // Handle boundary only
        bool has2D3D;
        bool is2D;
        std::tie(has2D3D,is2D)   = surfArgIs2D(inp,i);
        if (has2D3D) {
            rule.surfaceUseDim = (is2D) ? surf_useDim_2D : surf_useDim_3D;
            foundArg++;
        }

        // Handle flip normals
        bool flipNormals = surfArgHasFlipNormals(inp,i);
        if (flipNormals) {
            rule.surfaceFlipNormals = flipNormals;
            foundArg++;
        }

        // Handle discretization res
        bool  hasDiscRes;
        float resVal;
        std::tie(hasDiscRes,resVal)   = surfArgHasDiscRes(inp,i);
        if (hasDiscRes) {
            if (resVal > 0) {
                rule.surfaceDiscretizationRes = resVal;
                foundArg++;
            } else {
                NIBR::disp(MSG_ERROR,"Surface discretization resolution must be positive.");
                return std::make_tuple(rule,false);
            }
        }

        // Handle sphere
        bool hasSphere;
        float x,y,z,r;
        std::tie(hasSphere,x,y,z,r)   = surfArgHasSphere(inp,i);
        if (hasSphere) {
            if (r <= 0) {
                NIBR::disp(MSG_ERROR,"Disc radius must be positive.");
                return std::make_tuple(rule,false);
            }
            rule.surfaceUseDisc       = true;
            rule.surfaceDiscCenter[0] = x;
            rule.surfaceDiscCenter[1] = y;
            rule.surfaceDiscCenter[2] = z;
            rule.surfaceDiscRadius    = r;
            foundArg++;
        }

        // Handle mask fields
        bool hasMask;
        std::string str1, str2, str3;
        double label;
        std::tie(hasMask,str1,str2,str3,label) = surfArgHasMaskField(inp,i);

        if (hasMask) {

            rule.useLabel = true;
            rule.label    = label;

            if ( (str2 == "") && (str3 == "") ) {
                rule.surfaceFieldName4Mask = str1;
                NIBR::disp(MSG_DETAIL,"Mask field: %s", str1.c_str());
            } else {

                if (str2 == "VERT") {
                    rule.surfaceFieldFile4VertMask  = str1;
                } else {
                    rule.surfaceFieldFile4FaceMask  = str1;
                }

                rule.surfaceFieldFile4MaskDtype = str3;
                NIBR::disp(MSG_DETAIL,"Mask file: %s", str1.c_str());
            }

            foundArg++;
        }

        if (foundArg == k) {
            i += k;
            isValid = true;
        } else {
            reportInvalidSurfaceArgs(inp,i,k);
            return std::make_tuple(rule,false);
        }

    }    

    return std::make_tuple(rule,isValid);

}

// Reports the inputs that are not recognized as a sphere, image or surface.
// Problems with recognized inputs are already reported by parseSphere, parseImage and parseSurface.
static void reportUnknownInput(const std::string& inp)
{
    std::string ext = getFileExtension(inp);

    if ((ext == "nii.gz") || (ext == "nii") || (ext == "mgz") || (ext == "vtk") || (ext == "gii")) return;
    if (std::get<0>(getCenterAndRadius(inp))) return;

    if (inp.find(',') != std::string::npos) {
        NIBR::disp(MSG_ERROR,"Invalid sphere: %s. Expected four numbers as x,y,z,r.", inp.c_str());
    } else {
        NIBR::disp(MSG_ERROR,"Unknown region: %s. Expected a sphere (x,y,z,r), an image (.nii, .nii.gz, .mgz) or a surface (.vtk, .gii).", inp.c_str());
    }
}

// Handles following cases, otherwise returns empty.

// Sphere:
// <rule> 1.2,2.4,33,2,4                    -> sphere

// Image:
// <rule> img.nii.gz                        -> if image is integer  type, then it is considered as mask that is created by thresholding values above zero. Nearest neighbor interpolation is used.
// <rule> img.nii.gz                        -> if image is floating type, then it is considered as partial volume fraction. A value above zero is considered inside. Linear interpolation is used.
// <rule> img.nii.gz label                  -> a mask is created by thresholding values above zero. Nearest neighbor interpolation is used.
// <rule> img.nii.gz pvf                    -> image is considered as partial volume fraction. A value above zero is considered inside. Linear interpolation is used.
// <rule> img.nii.gz label 4                -> a mask is created using the provided label. Nearest neighbor interpolation is used.
// <rule> img.nii.gz pvf 4                  -> image is considered as partial volume fraction, and 4 is considered as volume index. A value above zero is considered inside. Linear interpolation is used.

// Surface:
// <rule> surf.vtk                          -> if surface is closed then the rule includes the interior of the surface, otherwise only the surface is used
// <rule> surf.vtk 1.2,2.4,33,2,4           -> a disk is extract and used as an open surface
// <rule> surf.vtk maskField,3              -> A mask is created using label 3 of SurfaceField maskField
// <rule> surf.vtk maskFile,VERT,int,3      -> A mask is created using label 3 from a maskFile for VERTices that uses int datatype

// <rule> surf.vtk 0.5                      -> if surface is closed then the rule includes the interior of the surface, otherwise only the surface is used
// <rule> surf.vtk 0.5 1.2,2.4,33,2,4       -> a disk is extract and used as an open surface
// <rule> surf.vtk 0.5 maskField,3          -> A mask is created using label 3 of SurfaceField maskField
// <rule> surf.vtk 0.5 maskFile,VERT,int,3  -> A mask is created using label 3 from a maskFile for VERTices that uses int datatype

std::vector<PathwayRule> NIBR::parsePathwayInput(std::vector<std::string> inp) {

    disp(MSG_DETAIL,"Parsing pathway input");
    std::vector<PathwayRule> out;

    if (inp.empty()) 
        return out;

    for (std::size_t i = 0; i < inp.size();)
    {

        if (!isRule(inp,i)) {
            disp(MSG_ERROR,"Unknown pathway rule type: %s", inp[i].c_str());
            return std::vector<PathwayRule>(); // Otherwise, the remaining rules would be silently ignored
        }

        disp(MSG_DETAIL,"Parsing pathway rule type: %s", inp[i].c_str());

        auto tableVals  = table.find(inp[i++]);

        if ((i >= inp.size()) || isRule(inp,i)) {
            disp(MSG_ERROR,"Pathway rule is missing its input: %s", inp[i-1].c_str());
            return std::vector<PathwayRule>();
        }

        bool isValid;

        PathwayRule rule;

        auto setRule = [&]() {
            rule.type       = std::get<0>(tableVals->second);
            rule.side       = std::get<1>(tableVals->second);
            rule.orig_side  = rule.side;
            out.push_back(rule);
        };

        std::tie(rule, isValid)  = parseSphere(inp,i);
        if (isValid) {setRule();  continue;}

        std::tie(rule, isValid)  = parseImage(inp,i);
        if (isValid) {setRule();  continue;}

        std::tie(rule, isValid)  = parseSurface(inp,i);
        if (isValid) {setRule();  continue;}

        reportUnknownInput(inp[i]);
        return std::vector<PathwayRule>();

    }

    disp(MSG_DETAIL,"Parsed %d pathway rules", out.size());
    return out;

}

// Handles the same cases as above but without the <rule> since this function is reserved for seed
// NAN -> is reserved for point source, i.e. list of coordinates

PathwayRule NIBR::parseSeedInput (std::vector<std::string> inp) {

    disp(MSG_DETAIL,"Parsing seed input");

    PathwayRule rule;

    if(inp.empty()) return rule;

    auto setRule = [&]() {
        rule.type = Pathway_Type::seed;
        if (rule.src == NIBR::res_pnt_src)
            NIBR::disp(MSG_DETAIL,"Parsing res_pnt_src type rule");
        else
            NIBR::disp(MSG_DETAIL,"Parsing seed successful");
            
        return;
    };

    // NAN case
    if ((inp.size()==1) && (inp[0]=="NAN")) {
        rule.src  = NIBR::res_pnt_src;
        setRule();
        return rule;
    }

    bool isValid;
    std::size_t i = 0;

    std::tie(rule, isValid)  = parseSphere(inp,i);
    if (isValid) {setRule();  return rule;}

    std::tie(rule, isValid)  = parseImage(inp,i);
    if (isValid) {setRule();  return rule;}

    std::tie(rule, isValid)  = parseSurface(inp,i);
    if (isValid) {setRule();  return rule;} 

    reportUnknownInput(inp[i]);
    return PathwayRule(); // rule can be partially filled

}


std::tuple<bool,PathwayRule,std::vector<PathwayRule>> NIBR::parseHarpInput(std::string harp_fname, int options)
{
    disp(MSG_INFO,"Parsing HARP file: %s", harp_fname.c_str());

    using R = HarpRegion;
    const auto failed = std::make_tuple(false,PathwayRule(),std::vector<PathwayRule>());

    std::map<R, Surface> surfaces;
    Image<int>           img;
    std::map<R, int>     values;        // of the regions in img
    std::set<R>          available;

    const bool isSurface = isHarpSurface(harp_fname);
    if (isSurface ? !readHarpSurface(harp_fname, surfaces) : !readHarpImage(harp_fname, img, values)) return failed;
    for (const auto& s : surfaces) available.insert(s.first);
    for (const auto& v : values)   available.insert(v.first);

    auto select = [&](auto check) {
        std::set<R> out;
        for (R r : available) if (check(r)) out.insert(r);
        return out;
    };
    auto isIn = [](std::set<R> tissues) {return [tissues](R r) {return tissues.count(getHarpTissue(r)) > 0;};};

    std::set<R> seedTissues = {R::WM, R::BS, R::SUB, R::ABN}, stopAfterEntry = {R::GM, R::BG}, stopBeforeExit;

    for (const auto& [option, tissue] : std::map<int, R>{{TRACK_INTRACORTICAL, R::GM}, {TRACK_CRANIAL, R::BG}, {TRACK_SUBCORTICAL_DEADEND, R::SUB}, {TRACK_ABNORMALITY_DEADEND, R::ABN}}) {
        if (!(options & option)) continue;
        if (select(isIn({tissue})).empty()) {
            disp(MSG_ERROR,"The tracking option can't be used, because the segmentation does not have this region: %s", getHarpDictionary().getName(tissue).c_str());
            return failed;
        }
        seedTissues.insert(tissue);
        stopAfterEntry.erase(tissue);
        stopBeforeExit.insert(tissue);
    }

    const std::set<R> seeds = select(isIn(seedTissues)), ends = select([](R r) {return getHarpDictionary().canEnd(r);});
    if (seeds.empty() || ends.empty()) {
        disp(MSG_ERROR,"The segmentation does not have any region where streamlines can %s", seeds.empty() ? "start" : "end");
        return failed;
    }

    std::map<std::set<R>, PathwayRule> made;                    // Rules with the same regions share the same source

    auto makeRule = [&](Pathway_Type type, const std::set<R>& regions) {
        PathwayRule& rule = made[regions];
        rule.type = type;
        if (rule.src != undef_src) return rule;
        if (isSurface) {
            rule.src                      = surf_src;
            rule.surfaceSource            = harp_fname;
            rule.surfaceUseDim            = surf_useDim_3D;
            rule.surfaceDiscretizationRes = 1;
            rule.surfSrc                  = new Surface();      // Deleted by the pathway
        } else {
            rule.src             = img_mask_src;
            rule.imageMaskSource = harp_fname;
            rule.imgMaskSrc      = new Image<int8_t>();         // Deleted by the pathway
            rule.imgMaskSrc->createFromTemplate(img, true);
            rule.imgMaskSrc->setInterpolationMethod(NEAREST);
            std::set<int> selected;
            for (R r : regions) selected.insert(values[r]);
            for (int64_t n = 0; n < img.numel; n++) rule.imgMaskSrc->data[n] = selected.count(img.data[n]) > 0;
        }
        return rule;
    };

    std::vector<PathwayRule> rules;

    auto addBothSides = [&](Pathway_Type type, const std::set<R>& regions) {
        if (regions.empty()) return;
        PathwayRule rule = makeRule(type, regions);
        for (Tracking_Side side : {side_A, side_B}) {
            rule.side = side;
            rules.push_back(rule);
        }
    };

    const std::set<R> stops = select(isIn(stopAfterEntry));
    if (!stops.empty()) rules.push_back(makeRule(discard_seed, stops));
    addBothSides(req_end_inside,    ends);
    addBothSides(discard_if_enters, select(isIn({R::CSF})));
    addBothSides(stop_after_entry,  stops);
    addBothSides(stop_before_exit,  select(isIn(stopBeforeExit)));

    const PathwayRule seedRule = makeRule(seed, seeds);

    // Merging the regions and preparing the search trees are slow, so this is done in parallel
    if (isSurface) {
        std::vector<const std::set<R>*> sources;
        for (const auto& m : made) sources.push_back(&m.first);
        MT::MTRUN(sources.size(), [&](const MT::TASK& task) {
            Surface* surf = made.at(*sources[task.no]).surfSrc;
            for (R r : *sources[task.no]) *surf = surfMerge(*surf, surfaces.at(r));
            surf->openOrClosed = CLOSED;                        // All the parts are closed, see readHarpSurface
            surf->prepIglAABBTree();
        });
    }

    return std::make_tuple(true, seedRule, rules);
}
