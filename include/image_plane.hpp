#pragma once

#include "hamiltonian_types.hpp"
#include <numbers>

ScreenCoordinate image_plane_pixel_center(
    int i,
    int j,
    const ImagePlane& image_plane
);
