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
#include <cstddef>

// New structure for checking artifacts

struct RayDiagnostic {
    int i, j;
    double A, B;
    int reason;
    int steps;
    double r_min;
    double r_final;
    double theta_final;
    double phi_final;
    double intensity;
};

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
    const SchwarzschildParams params{}; //make a default params initializer
    const auto rhs = [&params](const PhaseState& state) {
        return Schwarzschild_RHS(state, params);
    };

    //initial values
    const double r_initial = 100.0;
    const double dlambda = 1e-3;//0.01;

    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.08;
    image_plane.half_extent_B = 0.08;
    image_plane.N_height = 200;
    image_plane.N_width = 200;

    const int height = image_plane.N_height;
    const int width = image_plane.N_width;

    // allocate memory in advanced. N has size & index, make width<- 64bit to prevent overflowing
    const std::size_t N = static_cast<std::size_t>(width) * height;
    std::vector<double> image_data(N, 0.0);
    std::vector<double> background_data(N, 0.0);
    std::vector<RayDiagnostic> diagnostic_data(N);
    std::vector<CheckerResult> background_diagnostic_data(N);

    TraceConfig config{};
    config.dlambda = dlambda;
    config.enable_disc = false;

    std::cout << std::scientific << std::setprecision(17); //demand printing out more significant numbers of precision

    const int theta_bands = 5;
    const int phi_bands = 10;

    #pragma omp parallel for schedule(dynamic, 1)

    for (int j = 0 ; j < height ; ++j) {
        for (int i = 0 ; i < width ; ++i) {

            const std::size_t idx = static_cast<std::size_t>(j) * width + i;

            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            const PhaseState initial_state = initialize_schwarzschild_ray(screen.A, screen.B, observer, params);
            const TraceResult result = trace_single_ray(initial_state, config, rhs);    
            const CheckerCoordinate background_checker = flat_background_checker(screen.A, screen.B, observer, config.r_escape);
            
            double intensity = 0.0;
            const CheckerResult checker_back = background_checker_color(background_checker, theta_bands, phi_bands); 
            
            const double intensity_back = checker_back.intensity;

            if(result.reason == TerminationReason::Escaped) {
                intensity = checker_board(observer, result.final_state.theta, result.final_state.phi, theta_bands, phi_bands);            
            }

            image_data[idx] = intensity;
            background_data[idx] = intensity_back;
            
            //Store Data from diagnostic
            diagnostic_data[idx] = RayDiagnostic{
                i,
                j,
                screen.A,
                screen.B,
                static_cast<int>(result.reason),
                result.step_count,
                result.r_min,
                result.final_state.r,
                result.final_state.theta,
                result.final_state.phi,
                intensity
            };

            background_diagnostic_data[idx] = checker_back;
        }
        std::cerr << j << "th row finished.\n";
    }
    // All parallel computations finished here

    std::ofstream image_output(
        "data/Schwarzshild/BH_checkerboard_image_Nov_test.csv"
    );

    std::ofstream bkgnd_output(
        "data/Schwarzshild/Background_checkerboard_image_Nov_test.csv"
    );

    std::ofstream diagnostic_output(
        "data/Schwarzshild/BH_checkerboard_diagnostics_Nov_test.csv"
    );

    std::ofstream background_diagnostic_output(
        "data/Schwarzshild/Background_diagnostics_Nov_test.csv"
    );

    if (!image_output || !bkgnd_output || !diagnostic_output || !background_diagnostic_output) {
        std::cerr << "Failed to open output files.\n";
        return 1;
    }

    //Keys
    diagnostic_output << "i,j,A,B,reason,steps,r_min,r_final,theta_final,phi_final,intensity\n";
    diagnostic_output
        << std::scientific << std::setprecision(17);
    //Keys
    background_diagnostic_output << "i,j,u_phi,delta_phi,theta_index,phi_index,intensity\n";
    background_diagnostic_output
        << std::scientific << std::setprecision(17);

    // CSV writing
    for (int j = 0; j < height; ++j) {

        for (int i = 0; i < width; ++i) {

            const std::size_t idx =
                static_cast<std::size_t>(j) * width + i;

            image_output << image_data[idx];
            bkgnd_output << background_data[idx];

            const auto& d = diagnostic_data[idx];
            const auto& d2 = background_diagnostic_data[idx];

            background_diagnostic_output
                << i << ","
                << j << ","
                << d2.u_phi << ","
                << d2.delta_phi << ","
                << d2.theta_index << ","
                << d2.phi_index << ","
                << d2.intensity << "\n";

            diagnostic_output
                << d.i << ","
                << d.j << ","
                << d.A << ","
                << d.B << ","
                << d.reason << ","
                << d.steps << ","
                << d.r_min << ","
                << d.r_final << ","
                << d.theta_final << ","
                << d.phi_final << ","
                << d.intensity << "\n";

            if (i + 1 < width) {
                image_output << ",";
                bkgnd_output << ",";
            }
        }

        image_output << "\n";
        bkgnd_output << "\n";
    }


    image_output.close();
    bkgnd_output.close();
    diagnostic_output.close();
    background_diagnostic_output.close();

    std::cout << "Parallel ray tracing finished successfully.\n";
    return 0;
}


    // for (const ScreenCoordinate& screen : screen_samples) {
    //     const PhaseState initial_state = initialize_schwarzschild_ray(screen.A, screen.B, observer, params);
    //     const double H_initial = Schwarzschild_hamiltonian(initial_state, params);
    //     const double L2_initial = Schwarzschild_L2(initial_state);
    //     std::cout << "A = " << screen.A <<"\n";
    //     std::cout << "B = " << screen.B << "\n";
    //     std::cout << "Initial H  = " << H_initial << '\n';
    //     std::cout << "Initial L2 = " << L2_initial << '\n';

    //     const TraceResult result = trace_single_ray(initial_state, config, rhs);
    //     std::cout << "steps = " << result.step_count << "\n";
    //     std::cout << "r_min = " << result.r_min << "\n";
    //     std::cout << "final r = " << result.final_state.r << "\n";

    //     const double H_final = Schwarzschild_hamiltonian(result.final_state, params);
    //     const double L2_final = Schwarzschild_L2(result.final_state);

    //     std::cout << "Final H = " << H_final << "\n";
    //     std::cout << "Final L2 = " << L2_final << "\n";
    //     std::cout << "Delta H  = " << H_final - H_initial << '\n';
    //     std::cout << "Delta L2 = " << L2_final - L2_initial << '\n';
    //     std::cout << "----------------------------------------\n"; 
    // }