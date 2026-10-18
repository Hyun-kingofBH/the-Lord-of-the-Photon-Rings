#include "rk4.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"
#include "Schwarzschild_disc.hpp"
#include "Schwarzschild_initial_condition.hpp"
#include "ray_tracer.hpp"
#include "image_plane.hpp"
#include "background.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <array>
#include <fstream>
#include <vector>

PhaseState make_equatorial_photon(
    double r_initial,
    double b, // impact parameter
    const SchwarzschildParams& params
) {
    const double pi = std::numbers::pi;
    const double theta = pi/2.0;
    const double sin_theta = std::sin(theta);
    const double sin2_theta = sin_theta * sin_theta;

    const double f = Schwarzschild_f(r_initial, params);
    const double f2 = f*f;
    const double r2_initial = r_initial*r_initial;

    const double p_t = 1.0;
    const double p_theta = 0.0;
    const double p_phi = b;
    
    const double p_r2 = p_t*p_t/f2 - p_theta*p_theta/f/r2_initial - p_phi*p_phi/f/r2_initial/sin2_theta;
    const double p_r = std::sqrt(p_r2)* (-1.0); // backward

    return PhaseState{0, r_initial, theta, 0.0, p_t, p_r, p_theta, p_phi};
}

int main() {
    const double pi = std::numbers::pi;
    const SchwarzschildParams params{}; //make a default params initializer
    SchwarzschildParams params_nograv{};
    params_nograv.mass =0.0;

    const auto rhs = [&params](const PhaseState& state) {
        return Schwarzschild_RHS(state, params);
    };

    const auto rhs_nograv = [&params_nograv](const PhaseState& state) {
        return Schwarzschild_RHS(state, params_nograv);
    };

    //initial values
    const double r_initial = 100.0;
    const double dlambda = 1e-3;//0.01;


    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    observer.theta_obs = 0.0 * pi; // pi/2.0 - 50.0*pi/180.0;

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.18;
    image_plane.half_extent_B = 0.18;
    image_plane.N_height = 500;
    image_plane.N_width = 500;

    const int width = image_plane.N_width;
    const int height = image_plane.N_height;
    const int n_pixels = width * height;

    std::vector<double> intensity_gr(n_pixels, 0.0);
    std::vector<double> intensity_nogr(n_pixels, 0.0);

    std::vector<int> reason_gr(n_pixels, 0);
    std::vector<int> reason_nogr(n_pixels, 0);

    TraceConfig config{};
    config.dlambda = dlambda;

    //To generate plain BH and disc image if there was no gravity
    TraceConfig config_nograv{};
    config_nograv.dlambda = dlambda;
    config_nograv.r_capture = 2.0;
    

    std::ofstream image_output(
        "data/Schwarzshild/BH_disc_500mp_i0.csv"
    );
    std::ofstream nograv_output(
        "data/Schwarzshild/BH_nograv_500mp_i0.csv"
    );

    std::ofstream image_reason(
        "data/Schwarzshild/BH_reason_500mp_i0.csv"
    );

    std::ofstream nograv_reason(
        "data/Schwarzshild/BH_nograv_reason_500mp_i0.csv"
    );

    image_output << std::scientific << std::setprecision(16);
    nograv_output << std::scientific << std::setprecision(16);

    if (!image_output) {
        std::cerr << "Failed to open checkerboard output file.\n";
        return 1;
        }
    if (!nograv_output) {
        std::cerr << "Failed to open checkerboard background output file.\n";
        return 1;
        }
    if (!image_reason) {
        std::cerr << "Failed to open checkerboard output file.\n";
        return 1;
        }
    if (!nograv_reason) {
        std::cerr << "Failed to open checkerboard background output file.\n";
        return 1;
        }


    #pragma omp parallel for schedule(dynamic, 1)
    for (int j=0; j < image_plane.N_height; ++j) {
        for (int i=0; i < image_plane.N_width; ++i) {
            const int pixel = j * width + i; //this tells the pixel coordinate (jth row, ith column)

            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            const PhaseState initial_state = initialize_schwarzschild_ray(screen.A, screen.B, observer, params);
            const PhaseState initial_state_nograv = initialize_schwarzschild_ray(
                    screen.A, screen.B, observer, params_nograv
                );
            
            //Remove const for result and result_nograv to update their g_factors
            TraceResult result = trace_single_ray(initial_state, config, rhs);    
            TraceResult result_nograv = trace_single_ray(initial_state_nograv, config_nograv, rhs_nograv);
            double intensity_disk = 1.0;
            const double intensity_back = 0.2;
            double intensity = 0.0;
            double intensity_nograv = 0.0;
            
            const int reason_code = static_cast<int>(result.reason);
            const int reason_nograv_code = static_cast<int>(result_nograv.reason);
            
            if (result.reason == TerminationReason::DiscHit) {
                result.g_factor = Schwarzschild_g_factor(
                    initial_state,
                    result.final_state,
                    params
                );
            }


            if (result.reason == TerminationReason::Captured) {
                //std::cout << "O ";
            }
            else if (result.reason == TerminationReason::Escaped) {
                intensity = intensity_back;
                //std::cout << ". ";
            }

            else if (result.reason == TerminationReason::DiscHit  && result.g_factor.has_value()) {
                intensity_disk = Disc_intensity(result.final_state);

                const double g = *result.g_factor;
                const double g_fourth = g * g * g * g;
                intensity = g_fourth * intensity_disk;
                //std::cout << " * ";
            }

            // else {
            //     //std::cout << "? ";
            // }


            if (result_nograv.reason == TerminationReason::DiscHit) {
                result_nograv.g_factor = Schwarzschild_g_factor(
                    initial_state_nograv,
                    result_nograv.final_state,
                    params_nograv
                );
            }

            
            if (result_nograv.reason == TerminationReason::Captured) {
                //std::cout << "O ";
            }
            else if (result_nograv.reason == TerminationReason::Escaped) {
                intensity_nograv = intensity_back;
                //std::cout << ". ";
            }

            else if (result_nograv.reason == TerminationReason::DiscHit && result_nograv.g_factor.has_value()) {
                intensity_disk = Disc_intensity(result_nograv.final_state);
                
                const double g_nograv = *result_nograv.g_factor;
                const double g_nograv_fourth = g_nograv * g_nograv * g_nograv * g_nograv;

                intensity_nograv = g_nograv_fourth * intensity_disk;
                //std::cout << " * ";
            }

            // else {
            //     //std::cout << "? ";
            // }

            intensity_gr[pixel] = intensity;
            intensity_nogr[pixel] = intensity_nograv;

            reason_gr[pixel] = reason_code;
            reason_nogr[pixel] = reason_nograv_code;

        }
        // std::cout << '\n'; // j changes a row,
        std::cerr << j << "th row finished.\n";
    }

    for (int j = 0; j < height; ++j) {
        for (int i = 0; i < width; ++i) {
            const int pixel = j * width + i;

            image_output << intensity_gr[pixel];
            nograv_output << intensity_nogr[pixel];

            image_reason << reason_gr[pixel];
            nograv_reason << reason_nogr[pixel];

            if (i + 1 < width) {
                image_output << ",";
                nograv_output << ",";
                image_reason << ",";
                nograv_reason << ",";

            }
        }

        image_output << "\n";
        nograv_output << "\n";
        image_reason << "\n";
        nograv_reason << "\n";
    }

    image_output.close();
    nograv_output.close();
    image_reason.close();
    nograv_reason.close();

    std::cout << "Loop Iteration finished successfully." ;

    return 0;
}