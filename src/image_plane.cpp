#include "image_plane.hpp"

#include <cmath>

ScreenCoordinate image_plane_pixel_center(
    int i,
    int j,
    const ImagePlane& image_plane
) {
    /*
    returns the pixel center for a given (i, j)
    */
    const double A_half_max = std::abs(image_plane.half_extent_A);
    const double B_half_max = std::abs(image_plane.half_extent_B);
    const int N_width = image_plane.N_width;
    const int N_height  = image_plane.N_height;
    
    const double dA = 2 * A_half_max / N_width;
    const double A_i = -A_half_max + (i + 0.5)* dA;

    const double dB = 2 * B_half_max / N_height;
    const double B_j = B_half_max - (j + 0.5)* dB;

    return ScreenCoordinate {A_i, B_j};
}