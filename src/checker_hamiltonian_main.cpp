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

    TraceConfig config{};
    config.dlambda = dlambda;

    std::cout << std::scientific << std::setprecision(16); //demand printing out more significant numbers of precision

    std::ofstream image_output(
        "data/Schwarzshild/BH_checkerboard_image_200.csv"
    );
    std::ofstream bkgnd_output(
        "data/Schwarzshild/Background_checkerboard_image_200.csv"
    );

    if (!image_output) {
        std::cerr << "Failed to open checkerboard output file.\n";
        return 1;
        }
    if (!bkgnd_output) {
        std::cerr << "Failed to open checkerboard background output file.\n";
        return 1;
        }

    const int theta_bands = 5;
    const int phi_bands = 8;

    for (int j=0; j < image_plane.N_height; ++j) {
        for (int i=0; i < image_plane.N_width; ++i) {
            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            const PhaseState initial_state = initialize_schwarzschild_ray(screen.A, screen.B, observer, params);
            const TraceResult result = trace_single_ray(initial_state, config, rhs);    
            const CheckerCoordinate background_checker = flat_background_checker(screen.A, screen.B, observer, config.r_escape); 
            double intensity = 0.0;
            double intensity_back = 0.0;

            intensity_back = background_checker_color(background_checker, theta_bands, phi_bands);

            if (result.reason == TerminationReason::Captured) {
                //std::cout << "O ";
            }
            else if (result.reason == TerminationReason::Escaped) {
                intensity = checker_board(observer, result.final_state.theta, result.final_state.phi, theta_bands, phi_bands);
                //std::cout << ". ";
            }
            else {
                //std::cout << "? ";
            }

            image_output << intensity;
            bkgnd_output << intensity_back;

            if (i+1 < image_plane.N_width){
                image_output << ",";
                bkgnd_output << ",";
            }
        }
        image_output << "\n";
        bkgnd_output << "\n";
        //std::cout << '\n'; // j changes a row,
        std::cerr << j << "th row finished.\n";
    }

    image_output.close();
    bkgnd_output.close();

    std::cout << "Loop Iteration finished successfully." ;

    return 0;
}



    // const double b = 6.0;// 5.196153;

    // PhaseState initial_state = make_equatorial_photon(
    //     r_initial, b, params
    // );


    // const std::array<ScreenCoordinate, 5> screen_samples{
    //     ScreenCoordinate{0.0, 0.0},
    //     ScreenCoordinate{0.06, 0.0},
    //     ScreenCoordinate{-0.06, 0.0},
    //     ScreenCoordinate{0.0, 0.06},
    //     ScreenCoordinate{0.0, -0.06},
    // };
    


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