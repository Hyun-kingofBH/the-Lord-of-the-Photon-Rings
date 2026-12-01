#include "rk4.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"
#include "Schwarzschild_initial_condition.hpp"
#include "ray_tracer.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <array>
#include <string>
#include <numbers>
#include <fstream>
#include <vector>
#include <cstddef>
#include <chrono>

// New structure for checking artifacts

struct RayType {
    std::string name;
    double b;
};

const double b_critical = 3.0 * std::sqrt(3.0);

const std::array<RayType, 3> rays{{
    {"capture", 1.0},
    {"near_crit", b_critical + 1.0e-5},
    {"escape", 8.0}
}};

const std::array<double, 9> dlambdas{{
    0.0001, 0.0005, 0.001, 0.005, 0.01,
    0.05, 0.1, 0.5, 1.0
}};

PhaseState make_sample_photon(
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
    const double p_theta = -b/std::sqrt(2.0);
    const double p_phi = b/std::sqrt(2.0);
    
    const double p_r2 = p_t*p_t/f2 - p_theta*p_theta/f/r2_initial - p_phi*p_phi/f/r2_initial/sin2_theta;
    const double p_r = std::sqrt(p_r2)* (-1.0); // backward

    return PhaseState{0, r_initial, theta, 0.0, p_t, p_r, p_theta, p_phi};
}

int main() {
    //initial values
    const double r_initial = 100.0;
    const SchwarzschildParams params{}; //make a default params initializer M = 1
    const auto rhs = [&params](const PhaseState& state) {
        return Schwarzschild_RHS(state, params);
    };

    std::ofstream history_csv("/home/hyun/projects/BH-raytracer/data/Schwarzshild/convergence/Schwarzschild_convergence_steps.csv");
    std::ofstream summary_csv("/home/hyun/projects/BH-raytracer/data/Schwarzshild/convergence/Schwarzschild_convergence_summary.csv");

    if (!history_csv || !summary_csv) {
        std::cerr << "Failed to open history or summary CSV.\n";
        return 1;
    }

    history_csv << std::scientific << std::setprecision(17);
    history_csv << "ray,b,dlambda,step,lambda,r,theta,phi,H,delta_H,L2,relative_L_drift\n";
    summary_csv << std::scientific << std::setprecision(17);
    summary_csv << "ray,b,dlambda,reason,steps,lambda_final,r_min,r_final,theta_final,phi_final, H_final, L_final, dH_max, dL_frac_max, runtime_ms\n";


    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;

    for (const RayType& ray : rays) {
        const PhaseState initial_state = make_sample_photon(observer.r_obs, ray.b, params);
        const double H0 = Schwarzschild_hamiltonian(initial_state, params);
        const double L2_initial = Schwarzschild_L2(initial_state);
        const double L_initial = std::sqrt(L2_initial);

        for (const double dlambda : dlambdas) {
            TraceConfig config{};
            config.dlambda = dlambda;
            config.enable_disc = false;

            const auto start_time = std::chrono::steady_clock::now();
            const TraceResult result = trace_single_ray(initial_state, config, rhs, true);
            const auto end_time = std::chrono::steady_clock::now();
            const double runtime_ms = std::chrono::duration<double, std::milli>(end_time - start_time).count();

            double max_abs_dH = std::abs(H0);
            double max_dL_frac = 0.0;

            for (std::size_t k = 0; k < result.history.size(); ++k) {
                const PhaseState& sample = result.history[k];
                const double lambda = static_cast<double>(k) * dlambda;

                const double H = Schwarzschild_hamiltonian(sample, params);

                const double L2_sample = Schwarzschild_L2(sample);
                const double L_sample = std::sqrt(L2_sample);
                const double delta_H = H - H0;
                const double delta_L_frac = std::abs(L_sample - L_initial) / L_initial;

                if (max_abs_dH < std::abs(H)) {
                    max_abs_dH = std::abs(H);
                }

                if (max_dL_frac < delta_L_frac) {
                    max_dL_frac = delta_L_frac;
                }

                history_csv << ray.name << ','
                            << ray.b << ','
                            << dlambda << ','
                            << k << ','
                            << lambda << ','
                            << sample.r << ','
                            << sample.theta << ','
                            << sample.phi << ','
                            << H << ','
                            << delta_H << ','
                            << L2_sample << ','
                            << delta_L_frac << '\n';
            }
            const double lambda_final = static_cast<double>(result.step_count) * dlambda;

            const double H_final = Schwarzschild_hamiltonian(result.final_state, params);

            const double L_final = std::sqrt(Schwarzschild_L2(result.final_state));
            
            summary_csv << ray.name << ','
                        << ray.b << ','
                        << dlambda << ','
                        << static_cast<int>(result.reason) << ','
                        << result.step_count << ','
                        << lambda_final << ','
                        << result.r_min << ','
                        << result.final_state.r << ','
                        << result.final_state.theta << ','
                        << result.final_state.phi << ','
                        << H_final << ","
                        << L_final << ","
                        << max_abs_dH << ","
                        << max_dL_frac << ","
                        << runtime_ms << '\n';       
        
}
        std::cerr << "Ray " << ray.name << " tracing finished successfully.\n";
    }

    history_csv.close();
    summary_csv.close();

    std::cout << "Schwarzcshild Ray Tracing for Convergence Test Finished Successfully.\n";
    return 0;
}
