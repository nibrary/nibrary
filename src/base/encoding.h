#pragma once

#include <cstddef>
#include <string>

namespace NIBR
{
    // For writing binary data in text files. Compression is in zlib format, which browsers can also read. Returns "" if it fails.
    std::string compress2Base64(const void* data, std::size_t numberOfBytes);
    std::string toBase64       (const void* data, std::size_t numberOfBytes);
}
