//2026/11/05
#include "rk4.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "image_plane.hpp"
#include "ray_tracer.hpp"
#include "background.hpp"
#include "disc_common.hpp"
#include "Kerr_disc.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <array>
#include <fstream>
#include <vector>
#include <limits>
#include <string>
#include <sstream>

int main() {
    const double rot_sign = 1.0;
    const double spin = -1.0;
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
    observer.theta_obs = pi / 3.0;// - 45.0*pi/180.0;

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.10;
    image_plane.half_extent_B = 0.10;
    image_plane.N_height = 50;
    image_plane.N_width = 50;

    const int width = image_plane.N_width;
    const int height = image_plane.N_height;
    const int n_pixels = width * height;

    std::vector<double> intensity_gr(n_pixels, 0.0);
    std::vector<double> intensity_nogr(n_pixels, 0.0);

    std::vector<int> reason_gr(n_pixels, 0);
    std::vector<int> reason_nogr(n_pixels, 0);

    TraceConfig config{};
    config.dlambda = dlambda;
    config.enable_disc = true;

    // for Kerr capture condition
    const double r_ISCO = Kerr_isco_radius(params, rot_sign);
    config.r_ISCO = r_ISCO;

    const double r_plus =
        params.mass
        + std::sqrt(params.mass*params.mass - params.a*params.a);

    config.r_capture = r_plus + 0.05 * params.mass;

    //To generate plain BH and disc image if there was no gravity
    TraceConfig config_nograv{};
    config_nograv.dlambda = dlambda;
    config_nograv.r_capture = 2.0;
    config_nograv.enable_disc = true;
    config_nograv.r_ISCO = config.r_ISCO;
    config_nograv.r_outer = config.r_outer;

    const int inclination_deg =
        static_cast<int>(observer.theta_obs * 180.0 / pi);
    
    std::ostringstream tag;
    tag << std::setfill('0')
        << std::setw(3) << width
        << "mp_a_" << std::fixed << std::setprecision(1) << spin
        << "_i" << std::setw(2) << inclination_deg;

    const std::string suffix = tag.str() + ".csv";

    const std::string image_filename =
        "data/Kerr/test/BH_test_" + suffix;
    const std::string nograv_filename =
        "data/Kerr/test/NG_test_" + suffix;
    const std::string image_reason_filename =
        "data/Kerr/checker/BH_test_reason_" + suffix;
    const std::string nograv_reason_filename =
        "data/Kerr/checker/NG_test_reason_" + suffix;

    std::ofstream image_output(image_filename);
    std::ofstream nograv_output(nograv_filename);
    std::ofstream image_reason_output(image_reason_filename);
    std::ofstream nograv_reason_output(nograv_reason_filename);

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
    if (!image_reason_output) {
        std::cerr << "Failed to open checkerboard output file.\n";
        return 1;
        }
    if (!nograv_reason_output) {
        std::cerr << "Failed to open checkerboard background output file.\n";
        return 1;
        }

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
            
            const double intensity_back = 0.2;
            double intensity = std::numeric_limits<double>::quiet_NaN();
            double intensity_nograv = std::numeric_limits<double>::quiet_NaN();
            
            const int reason_code = static_cast<int>(result.reason);
            const int reason_nograv_code = static_cast<int>(result_nograv.reason);
            
            if (result_nograv.reason == TerminationReason::DiscHit) {
                result_nograv.g_factor = Kerr_g_factor(
                    initial_state_nograv,
                    result_nograv.final_state,
                    params_nograv,
                    rot_sign
                );
                //std::cout << "!nograv!";
            }

            if (result_nograv.reason == TerminationReason::Captured) {
                intensity_nograv = 0.0;
            }
            
            else if (result_nograv.reason == TerminationReason::Escaped) {
                intensity_nograv = intensity_back;
                //std::cout << ". ";
            }

            else if (result_nograv.reason == TerminationReason::DiscHit  && result_nograv.g_factor.has_value()) {
                const double intensity_disk_nograv = Disc_intensity(result_nograv.final_state);
                
                const double g_nograv = *result_nograv.g_factor;
                const double g_nograv_fourth = g_nograv * g_nograv * g_nograv * g_nograv;

                intensity_nograv = g_nograv_fourth * intensity_disk_nograv;
                
                //std::cout << " * ";
            }

            else {
                std::cout << "?NG?";
            }




            if (result.reason == TerminationReason::DiscHit) {
                result.g_factor = Kerr_g_factor(
                    initial_state, result.final_state, params, rot_sign
                );     
                // std::cout << "!BH!";
            }

            if (result.reason == TerminationReason::Captured) {
                //std::cout << "O ";
                intensity = 0.0;
            }
            else if (result.reason == TerminationReason::Escaped) {
                intensity = intensity_back;
                //std::cout << ". ";
            }

            else if (result.reason == TerminationReason::DiscHit  && result.g_factor.has_value()) {
                const double intensity_disk = Disc_intensity(result.final_state);

                const double g = *result.g_factor;
                const double g_fourth = g * g * g * g;
                intensity = g_fourth * intensity_disk;
                //std::cout << " * ";
            }

            else {
                std::cout << "?BH?";
            }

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

            image_reason_output << reason_gr[pixel];
            nograv_reason_output << reason_nogr[pixel];

            if (i + 1 < width) {
                image_output << ",";
                nograv_output << ",";
                image_reason_output << ",";
                nograv_reason_output << ",";

            }
        }

        image_output << "\n";
        nograv_output << "\n";
        image_reason_output << "\n";
        nograv_reason_output << "\n";
    }

    image_output.close();
    nograv_output.close();
    image_reason_output.close();
    nograv_reason_output.close();

    std::cout << "Loop Iteration finished successfully." ;

    return 0;
}