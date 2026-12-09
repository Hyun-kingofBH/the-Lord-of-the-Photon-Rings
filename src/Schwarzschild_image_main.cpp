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
#include <chrono>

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

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: executable <i_deg>\n";
        return 1;
    }
    const int i_deg = std::stoi(argv[1]);

    const double pi = std::numbers::pi;
    const SchwarzschildParams params{}; //make a default params initializer
    SchwarzschildParams params_nograv{};
    params_nograv.mass = 0.0;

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
    observer.theta_obs = i_deg * pi / 180.0;

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.18;
    image_plane.half_extent_B = 0.18;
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
    config.enable_disc = true;
    config.r_capture = 2.99;
    config.r_ISCO = 6.0;
    config.r_outer = 15;

    //To generate plain BH and disc image if there was no gravity
    TraceConfig config_nograv{};
    config_nograv.dlambda = dlambda;
    config_nograv.r_capture = 2.0;
    config_nograv.enable_disc = true;
    config_nograv.r_ISCO = 6.0;
    
    const int inclination_deg = static_cast<int>(std::lround(observer.theta_obs * 180.0 / pi));

    std::ostringstream tag;
    tag << std::setfill('0')
        << std::setw(3) << width
        << "_i" << std::setw(2) << inclination_deg;

    const std::string suffix = tag.str() + ".csv";

    const std::string image_filename =
        "data/Schwarzshild/Final_disk/BH_" + suffix;
    const std::string nograv_filename =
        "data/Schwarzshild/Final_disk/NG_" + suffix;
    const std::string image_reason_filename =
        "data/Schwarzshild/Final_disk/BH_reason_" + suffix;
    const std::string nograv_reason_filename =
        "data/Schwarzshild/Final_disk/NG_reason_" + suffix;

    std::ofstream image_output(image_filename);
    std::ofstream nograv_output(nograv_filename);
    std::ofstream image_reason_output(image_reason_filename);
    std::ofstream nograv_reason_output(nograv_reason_filename);

    image_output << std::scientific << std::setprecision(16);
    nograv_output << std::scientific << std::setprecision(16);

        if (!image_output) {
        std::cerr << "Failed to open output file.\n";
        return 1;
        }
    if (!nograv_output) {
        std::cerr << "Failed to open background output file.\n";
        return 1;
        }
    if (!image_reason_output) {
        std::cerr << "Failed to open output file.\n";
        return 1;
        }
    if (!nograv_reason_output) {
        std::cerr << "Failed to open background output file.\n";
        return 1;
        }

    const auto trace_start = std::chrono::steady_clock::now();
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
        if (j % 10 == 0) {
            #pragma omp critical
            {
                std::cerr << "Finished row j=" << j << '\n';
            }
        }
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

    std::cout << "Loop Iteration finished successfully.";
    const auto trace_end = std::chrono::steady_clock::now();
    const double elapsed_seconds = std::chrono::duration<double>(trace_end - trace_start).count();
    std::cerr << "Code Runtime: " << elapsed_seconds << " s\n";

    return 0;
}