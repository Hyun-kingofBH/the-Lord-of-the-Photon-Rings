#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "image_plane.hpp"
#include "ray_tracer.hpp"
#include "Schwarzschild_disc.hpp"

#include <cmath>
#include <limits>
#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>

int main() {
    const KerrParams params{1.0, -0.7};

    ObserverConfig observer{};
    observer.r_obs = 100.0 * params.mass;
    observer.theta_obs = 0.5 * std::numbers::pi;
    observer.omega_obs = 1.0;

    ImagePlane image_plane{};
    image_plane.N_width = 100;
    image_plane.N_height = 100;
    image_plane.half_extent_A = 0.10;
    image_plane.half_extent_B = 0.10;

    const double r_plus =
        params.mass
        + std::sqrt(params.mass*params.mass - params.a*params.a);

    //setup for Kerr BH

    TraceConfig config{};
    config.enable_disc = false;
    config.dlambda = 0.001 * params.mass;
    config.r_capture = r_plus + 0.05 * params.mass;
    config.r_escape = 300.0 * params.mass;
    config.max_steps = 10000000;
    config.phi_limit = std::numeric_limits<double>::infinity();

    const auto rhs = [&params](const PhaseState& state) {
        return Kerr_RHS(state, params);
    };

    const int width = image_plane.N_width;
    const int height = image_plane.N_height;
    const int n_pixels = width * height;

    std::vector<double> intensity_bh(n_pixels, 0.0);
    std::vector<int> reason(n_pixels, 0);

    std::ofstream image_output(
        "data/Kerr/BH_40_retro.csv"
    );

    std::ofstream image_reason(
        "data/Kerr/BH_reason_40_retro.csv"
    );

    if (!image_output || !image_reason) {
        std::cerr << "Failed to open output files.\n";
        return 1;
    }

    image_output << std::scientific << std::setprecision(16);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int j=0; j < image_plane.N_height; ++j) {
        for (int i=0; i < image_plane.N_width; ++i) {
            const int pixel = j * width + i; //this tells the pixel coordinate (jth row, ith column)

            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            const PhaseState initial_state = initialize_kerr_ray(screen.A, screen.B, observer, params);
            
            //Remove const for result and result_nograv to update their g_factors
            TraceResult result = trace_single_ray(initial_state, config, rhs);    

            double intensity_disk = 1.0;
            const double intensity_back = 1.0;
            double intensity = std::numeric_limits<double>::quiet_NaN();
            
            const int reason_code = static_cast<int>(result.reason);
            
            if (result.reason == TerminationReason::DiscHit) {
                result.g_factor = 1.0; // for now
            }


            if (result.reason == TerminationReason::Captured) {
                intensity = 0.0;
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
                //std::cout << " * "; //this must be shown for this test run (since we skipped them)
            }

            else {
                std::cout << "? ";
            }

            intensity_bh[pixel] = intensity;
            reason[pixel] = reason_code;
        }
        //std::cout << '\n'; // j changes a row,
        std::cerr << j << "th row finished.\n";
    }

    for (int j = 0; j < height; ++j) {
        for (int i = 0; i < width; ++i) {
            const int pixel = j * width + i;

            image_output << intensity_bh[pixel];

            image_reason << reason[pixel];

            if (i + 1 < width) {
                image_output << ",";
                image_reason << ",";

            }
        }

        image_output << "\n";
        image_reason << "\n";

    }

    image_output.close();
    image_reason.close();


    std::cout << "Loop Iteration finished successfully." ;

    return 0;
}