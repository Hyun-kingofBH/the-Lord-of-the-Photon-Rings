#include "rk4.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "image_plane.hpp"
#include "ray_tracer.hpp"
#include "background.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <array>
#include <fstream>
#include <vector>
#include <limits>

int main() {
    const double spin = 0.9;
    const double pi = std::numbers::pi;
    const KerrParams params{1.0, spin};
    const KerrParams params_nograv{0.0, 0.0}; //make a M=0, a=0 params for background without gravity
    
    const auto rhs = [&params](const PhaseState& state) {
        return Kerr_RHS(state, params);
    };

    const auto rhs_nograv = [&params_nograv](const PhaseState& state) {
        return Kerr_RHS(state, params_nograv);
    };

    //initial values
    const double r_initial = 100.0;
    const double dlambda = 1e-3;//0.01;


    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    observer.theta_obs = pi/2.0;// - 45.0*pi/180.0;

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.10;
    image_plane.half_extent_B = 0.10;
    image_plane.N_height = 200;
    image_plane.N_width = 200;

    const int width = image_plane.N_width;
    const int height = image_plane.N_height;
    const int n_pixels = width * height;

    std::vector<double> intensity_gr(n_pixels, 0.0);
    std::vector<double> intensity_nogr(n_pixels, 0.0);

    std::vector<int> reason_gr(n_pixels, 0);
    std::vector<int> reason_nogr(n_pixels, 0);

    TraceConfig config{};
    config.dlambda = dlambda;
    config.enable_disc = false;

    // for Kerr capture condition
    const double r_plus =
        params.mass
        + std::sqrt(params.mass*params.mass - params.a*params.a);

    config.r_capture = 1.55;
    /* capture radius reference (minimum critical radius for each example spin parameter)
    spin: 0.1 - r_prograde 2.882193728
    spin: 0.2 - r_prograde 2.759193090
    spin: 0.3 - r_prograde 2.630025978
    spin: 0.4 - r_prograde 2.493362574	
    spin: 0.5 - r_prograde 2.347296355
    spin: 0.6 - r_prograde 2.188914020
    spin: 0.7 - r_prograde 2.013334124
    spin: 0.8 - r_prograde 1.811085980
    spin: 0.9 - r_prograde 1.557854627 
    */


    //To generate plain BH and disc image if there was no gravity
    TraceConfig config_nograv{};
    config_nograv.dlambda = dlambda;
    config_nograv.r_capture = r_plus;
    config_nograv.enable_disc = false;
    

    std::ofstream image_output(
        "data/Kerr/checker/equatorial_200/BH_checker_200mp_a09.csv"
    );
    std::ofstream nograv_output(
        "data/Kerr/checker/equatorial_200/NG_checker_200mp_a09.csv"
    );

    std::ofstream image_reason(
        "data/Kerr/checker/equatorial_200/BH_checker_reason_200mp_a09.csv"
    );

    std::ofstream nograv_reason(
        "data/Kerr/checker/equatorial_200/NG_checker_reason_200mp_a09.csv"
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

    const int theta_bands = 5;
    const int phi_bands = 10;


    #pragma omp parallel for schedule(dynamic, 1)
    for (int j=0; j < image_plane.N_height; ++j) {
        for (int i=0; i < image_plane.N_width; ++i) {
            const int pixel = j * width + i; //this tells the pixel coordinate (jth row, ith column)

            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            const PhaseState initial_state = initialize_kerr_ray(screen.A, screen.B, observer, params);
            const PhaseState initial_state_nograv = initialize_kerr_ray(
                    screen.A, screen.B, observer, params_nograv
                );
            
            //Remove const for result and result_nograv to update their g_factors
            TraceResult result = trace_single_ray(initial_state, config, rhs);    
            TraceResult result_nograv = trace_single_ray(initial_state_nograv, config_nograv, rhs_nograv);
            const CheckerCoordinate background_checker = flat_background_checker(screen.A, screen.B, observer, config_nograv.r_escape);
        
            double intensity = std::numeric_limits<double>::quiet_NaN();
            double intensity_back = std::numeric_limits<double>::quiet_NaN();
            
            const int reason_code = static_cast<int>(result.reason);
            const int reason_nograv_code = static_cast<int>(result_nograv.reason);
            
            if (result_nograv.reason == TerminationReason::DiscHit) {
                std::cout << "!nograv!";
            }

            if (result_nograv.reason == TerminationReason::Captured) {
                intensity_back = 0.0;
            }
            
            else if (result_nograv.reason == TerminationReason::Escaped) {
                const CheckerResult checker_result = background_checker_color(background_checker, theta_bands, phi_bands);
                intensity_back = checker_result.intensity;
                //std::cout << ". ";
            }

            else {
                std::cout << "?NG?";
            }



            if (result.reason == TerminationReason::DiscHit) {
                std::cout << "!BH!";
            }

            if (result.reason == TerminationReason::Captured) {
                //std::cout << "O ";
                intensity = 0.0;
            }
            else if (result.reason == TerminationReason::Escaped) {
                intensity = checker_board(observer, result.final_state.theta, result.final_state.phi, theta_bands, phi_bands);
                //std::cout << ". ";
            }

            else {
                std::cout << "?BH?";
            }

            intensity_gr[pixel] = intensity;
            intensity_nogr[pixel] = intensity_back;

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