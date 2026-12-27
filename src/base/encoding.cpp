#include "encoding.h"
#include "zlib.h"

#include <vector>

std::string NIBR::toBase64(const void* data, std::size_t numberOfBytes)
{
    static const char table[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    const auto* bytes = static_cast<const unsigned char*>(data);

    std::string out;
    out.reserve((numberOfBytes + 2)/3*4);
    for (std::size_t n = 0; n < numberOfBytes; n += 3) {
        const std::size_t left = numberOfBytes - n;
        const unsigned bits    = (unsigned(bytes[n]) << 16) | ((left > 1) ? (unsigned(bytes[n+1]) << 8) : 0u) | ((left > 2) ? unsigned(bytes[n+2]) : 0u);
        out += table[bits >> 18];
        out += table[(bits >> 12) & 63];
        out += (left > 1) ? table[(bits >> 6) & 63] : '=';
        out += (left > 2) ? table[bits & 63]        : '=';
    }
    return out;
}

std::string NIBR::compress2Base64(const void* data, std::size_t numberOfBytes)
{
    uLongf size = compressBound(uLong(numberOfBytes));
    std::vector<Bytef> compressed(size);
    static const Bytef nothing = 0;
    if (compress2(compressed.data(), &size, numberOfBytes ? static_cast<const Bytef*>(data) : &nothing, uLong(numberOfBytes), 9) != Z_OK) return "";
    return toBase64(compressed.data(), size);
}
