#include "background.hpp"
#include "hamiltonian_types.hpp"

#include <cmath>
#include <numbers>
#include <iostream>

double checker_board(
    const ObserverConfig& observer,
    double theta, //coordinate component of photon arrival point
    double phi, 
    int theta_bands, // this determines the number of theta_interval(tile number in theta direction) in the checker board
    int phi_bands // (must be even natural number for a physical checker board generation) 
    // ^ this determines the number of phi_interval(tile number in phi direction) in the checker board
) {
    const double pi = std::numbers::pi;
    const double two_pi = pi*2.0;

    /*
    Set the checker board's north pole as LOS direction of the observer looking directly at the BH
    convert coordinate angular component into checker board's component
    */
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin_phi = std::sin(phi);
    const double cos_phi = std::cos(phi);

    const double theta_obs = observer.theta_obs;
    const double phi_obs = observer.phi_obs;
    const double sin_theta_obs = std::sin(theta_obs);
    const double cos_theta_obs = std::cos(theta_obs);
    const double sin_phi_obs = std::sin(phi_obs);
    const double cos_phi_obs = std::cos(phi_obs);

    //unit cartesian coordinate (Original coordinate from theta, phi) 
    const double x_coord = sin_theta * cos_phi;
    const double y_coord = sin_theta * sin_phi;
    const double z_coord = cos_theta;

    //Transforms the coordinate axis twice with 3D rotation 
    //Rotate "axis" with phi_obs around z_original axis, pi - theta_obs around y_transformedonce axis  or..

    // In active vector transform formalism
    // q_checker = R_y(pi - theta_obs) R_z(-phi_obs) q_coord.
    //
    // The resulting checker-frame axes are:
    // x_checker = -e_theta(observer)
    // y_checker = +e_phi(observer)
    // z_checker = -e_r(observer), the central BH line of sight.

    const double x_checker = -x_coord*cos_theta_obs*cos_phi_obs - y_coord*cos_theta_obs*sin_phi_obs + z_coord*sin_theta_obs;
    const double y_checker = -x_coord*sin_phi_obs + y_coord*cos_phi_obs;
    const double z_checker = -x_coord*sin_theta_obs*cos_phi_obs - y_coord*sin_theta_obs*sin_phi_obs - z_coord*cos_theta_obs;
    const double rho_checker = std::sqrt(x_checker*x_checker + y_checker*y_checker);

    //reproduce angular component in the checker board frame (+polar point treatment)
    const double pole_tolerance = 1e-14;
    double phi_checker = 0.0;

    if (rho_checker > pole_tolerance) {
        phi_checker = std::atan2(y_checker, x_checker);
    }
    const double theta_checker = std::atan2(rho_checker, z_checker);
    
    //sanity check with obvious coordinate configurations
    //std::cout << "theta_checker: " << theta_checker << " phi_checker: " << phi_checker << "\n";

    double phi_wrapped = std::fmod(phi_checker, two_pi);

    if (phi_wrapped < 0.0) {
        phi_wrapped = phi_wrapped + two_pi;
    }

    const double theta_fraction = theta_checker / pi;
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

CheckerCoordinate flat_background_checker(
    double A,
    double B,
    const ObserverConfig& observer,
    double r_background
) {
    /*
    This function returns the observer oriented checker coordinate component for a given A, B pair
    */
    const double r_obs = observer.r_obs;
    const double r2_obs = r_obs*r_obs;
    const double r2_background = r_background*r_background;

    const double rho = std::sqrt(A*A + B*B);
    // gamma = The angle of the backward-emitted ray from axis started from the observer(not the center!)

    const double gamma = std::atan2(rho, 1);
    const double sin_gamma = std::sin(gamma);
    const double cos_gamma = std::cos(gamma);
    const double sin2_gamma = sin_gamma * sin_gamma;

    //distance from observer to the checker board
    const double d = r_obs * cos_gamma + std::sqrt(r2_background - r2_obs*sin2_gamma);
    const double theta_checker = std::atan2(d*sin_gamma, d*cos_gamma - r_obs);

    double phi_checker = 0.0;
    if (rho > 1e-14) {
        phi_checker = std::atan2(A, B);
    }

    return CheckerCoordinate{theta_checker, phi_checker};
}

CheckerResult background_checker_color(
    CheckerCoordinate coordinate,
    int theta_bands,
    int phi_bands
) {
    /*
    return checker intensity according to the checker's frame coordinate componenet
    */
    const double pi = std::numbers::pi;
    const double two_pi = pi*2.0;
    
    const double theta_checker = coordinate.theta;
    const double phi_checker = coordinate.phi;
    double phi_wrapped = std::fmod(phi_checker, two_pi);

    if (phi_wrapped < 0.0) {
        phi_wrapped = phi_wrapped + two_pi;
    }

    const double theta_fraction = theta_checker / pi;
    const double phi_fraction = phi_wrapped / two_pi;
    
    const double u_phi = phi_fraction * phi_bands;
    const double delta_phi = u_phi - std::round(u_phi);


    //Determine the indices for checker allocation
    int theta_index = static_cast<int>(std::floor(theta_fraction * theta_bands));
    const int phi_index = static_cast<int>(std::floor(phi_fraction * phi_bands));

    if (theta_index == theta_bands) { 
        //theta = pi case. - only a single point: put them to the last tile
        theta_index = theta_bands - 1;
    }

    const int checker =  (theta_index + phi_index) % 2;

    if (checker == 0) {
        return CheckerResult{
            1.0,
            u_phi,
            delta_phi,
            phi_index,
            theta_index
        }; //bright tile for an even parity checker
    }

    else {
        return CheckerResult{
            0.2,
            u_phi,
            delta_phi,
            phi_index,
            theta_index
        }; // dark tile for an odd parity checker
    }    
}