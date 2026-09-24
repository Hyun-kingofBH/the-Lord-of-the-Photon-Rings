#include "rk4.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_initial_condition.hpp"
#include "ray_tracer.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>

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
    // const double b = 6.0;// 5.196153;
    const double dlambda = 1e-4;//0.01;

    // PhaseState initial_state = make_equatorial_photon(
    //     r_initial, b, params
    // );

    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    const double A = 0.0;
    const double B = 0.0;
    const PhaseState initial_state = initialize_schwarzschild_ray(A, B, observer, params);


    const double H_initial = Schwarzschild_hamiltonian(initial_state, params);
    const double L2_initial = Schwarzschild_L2(initial_state);
    std::cout << std::scientific << std::setprecision(16); //demand printing out more significant numbers of precision
    std::cout << "Initial H  = " << H_initial << '\n';
    std::cout << "Initial L2 = " << L2_initial << '\n';

    TraceConfig config{};
    config.dlambda = dlambda;

    const TraceResult result = trace_single_ray(initial_state, config, rhs);
    std::cout << "steps = " << result.step_count << "\n";
    std::cout << "r_min = " << result.r_min << "\n";
    std::cout << "final r = " << result.final_state.r << "\n";

    const double H_final = Schwarzschild_hamiltonian(result.final_state, params);
    const double L2_final = Schwarzschild_L2(result.final_state);

    std::cout << "Final H = " << H_final << "\n";
    std::cout << "Final L2 = " << L2_final << "\n";
    std::cout << "Delta H  = " << H_final - H_initial << '\n';
    std::cout << "Delta L2 = " << L2_final - L2_initial << '\n';

    return 0;
}