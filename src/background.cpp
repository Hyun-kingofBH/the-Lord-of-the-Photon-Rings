#include "background.hpp"

#include <cmath>
#include <numbers>

double checker_board(
    double theta,
    double phi, 
    int theta_bands, // this determines the number of theta_interval(tile number in theta direction) in the checker board
    int phi_bands // (must be even natural number for a physical checker board generation) 
    // ^ this determines the number of phi_interval(tile number in phi direction) in the checker board
) {
    const double pi = std::numbers::pi;
    const double two_pi = pi*2.0;
    double phi_wrapped = std::fmod(phi, two_pi);

    if (phi_wrapped < 0.0) {
        phi_wrapped = phi_wrapped + two_pi;
    }

    const double theta_fraction = theta / pi;
    const double phi_fraction = phi_wrapped / two_pi;
    //Determine the indices for checker allocation
    int theta_index = static_cast<int>(std::floor(theta_fraction * theta_bands));
    const int phi_index = static_cast<int>(std::floor(phi_fraction * phi_bands));

    if (theta_index == theta_bands) { 
        //theta = pi case. - only a single point: put them to the last tile
        theta_index = theta_bands - 1;
    }

    const int checker =  (theta_index + phi_index) % 2;

    if (checker == 0) {
        return 1.0; //bright tile for an even parity checker
    }

    else {
        return 0.2; // dark tile for an odd parity checker
    }
}