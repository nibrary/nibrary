#include "stringOperations.h"
#include <cmath>
#include <limits>
#include <regex>

using namespace NIBR;

std::vector<std::string> NIBR::splitString (const std::string &s, char delim) 
{
    
    std::vector<std::string> out;
    
    std::stringstream ss(s);
    
    std::string item;

    while (getline (ss, item, delim)) {
        out.push_back (item);
    }

    return out;
}




double NIBR::isNumber(const std::string &s)
{

    const std::regex pattern("^[+-]?([0-9]*[.])?[0-9]+$");

    if (std::regex_match(s, pattern)) {
        try {
            return std::stod(s); // Convert string to double
        } catch (const std::invalid_argument& e) {
            // If conversion fails, return NaN
            return std::numeric_limits<double>::quiet_NaN();
        } catch (const std::out_of_range& e) {
            // If the value is out of range for a double, return NaN
            return std::numeric_limits<double>::quiet_NaN();
        }
    } else {
        // If the string does not match the pattern, return NaN
        return std::numeric_limits<double>::quiet_NaN();
    }


}

// Returns false if the input is not made of four complete and finite numbers
std::tuple<bool,Point3D,float> NIBR::getCenterAndRadius(std::string inp) {
    
    Point3D p = {0,0,0};
    float   r = 0;

    std::vector<std::string> vals = NIBR::splitString(inp, ',');

    // std::stod ignores what follows the number, so "10mm" would otherwise be read as 10
    auto parseValue = [](const std::string& s, float& out) -> bool {
        try {
            std::size_t end = 0;
            double      val = std::stod(s, &end);
            if (s.find_first_not_of(" \t", end) != std::string::npos) return false;
            if (!(std::fabs(val) <= double(std::numeric_limits<float>::max()))) return false; // Also true for NAN
            out = float(val);
            return true;
        }
        catch (const std::invalid_argument&) { return false; }
        catch (const std::out_of_range&)     { return false; }
    };

    bool isValid = (vals.size()==4) && parseValue(vals[0],p[0]) && parseValue(vals[1],p[1]) && parseValue(vals[2],p[2]) && parseValue(vals[3],r);

    return std::make_tuple(isValid,p,r);

}
