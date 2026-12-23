#pragma once

#include "base/nibr.h"
#include "image/image.h"
#include "math/conn3D.h"

namespace NIBR
{

    // Peels voxels off a binary 3D image without changing its topology, i.e., the number of its connected components, tunnels and cavities stay the same.
    // Voxels are connected with 27-connectivity inside the mask, and with 6-connectivity outside.
    // Voxels that are marked in "keep" are never removed. All others are removed, unless removing them changes the topology.
    // Voxels with the smallest "order" value are removed first, so the voxels that must stay are those with large order values when possible.
    // All images must have the same dimensions.
    bool imgPeel(Image<bool>& mask, Image<bool>& keep, Image<float>& order);

    // Opposite of imgPeel. Adds voxels to a binary 3D image without changing its topology. Only the voxels that are marked in "limit" are added.
    // Voxels with the largest "order" value are added first, so the voxels that can't be added are those with small order values when possible.
    bool imgGrow(Image<bool>& mask, Image<bool>& limit, Image<float>& order);

    // Finds the part of a binary 3D image that is a single piece without any tunnels or cavities.
    // Only the largest piece of the mask is used. Its cavities are filled. Its tunnels are opened by cutting the part around them, where the order values are small.
    bool imgMakeSolid(Image<bool>& mask, Image<float>& order);

}
