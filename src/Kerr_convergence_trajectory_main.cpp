//2026/12/04
#include "rk4.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "ray_tracer.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <fstream>
#include <vector>
#include <limits>
#include <string>
#include <sstream>
#include <array>
#include <string_view>
#include <chrono>

struct RayType {
    std::string_view name;
    double A;
    double B;
};

constexpr std::array<RayType, 6> rays{{
    {"escape",               0.069,       0.0},
    {"capture",              0.03,        0.0},
    {"escape_ergo", -0.029,       0.0},
    {"inc_near_crit",   0.017839523601873204,  0.051515602833596463}, //1e-7 M outward from (A,B)
    {"pro_crit",       -0.02816849,  0.0},
    {"retro_crit",      0.06778811,  0.0},
}};

//const std::array<double, 3> dlambdas{{0.0005, 0.001, 0.005}};
const std::array<double, 10> dlambdas{{0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002, 0.0001, 0.00005, 0.00002, 0.00001}};

const double save_interval = 0.01;

int main() {
    const double r_initial = 100.0;

    KerrParams params{};
    params.mass = 1.0;
    params.a = 0.9;

    const auto rhs = [&params](const PhaseState& state) {
        return Kerr_RHS(state, params);
    };

    std::ofstream trajectory_csv("/home/hyun/projects/BH-raytracer/data/Kerr/convergence/Kerr_convergence_trajectory.csv");
    std::ofstream trajectory_summary_csv("/home/hyun/projects/BH-raytracer/data/Kerr/convergence/Kerr_convergence_trajectory_summary.csv");

    if (!trajectory_csv || !trajectory_summary_csv) {
        std::cerr << "Failed to open history or summary CSV.\n";
        return 1;
    }

    trajectory_csv << std::scientific << std::setprecision(17);
    trajectory_csv << "ray,A,B,dlambda,sample_index,step,lambda,t,r,theta,phi,dH,dQ\n";
    trajectory_summary_csv << std::scientific << std::setprecision(17);
    trajectory_summary_csv << "ray,A,B,dlambda,reason,steps,lambda_final,r_min,t_final,r_final,theta_final,phi_final,H_final,Q0,Q_final,abs_H_max,abs_dH_max,abs_dQ_max,runtime_ms\n";

    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    observer.theta_obs = std::numbers::pi / 2.0;
    observer.phi_obs = 0.0;
    observer.omega_obs = 1.0;

    for (const RayType& ray : rays) {
        const PhaseState initial_state = initialize_kerr_ray(ray.A, ray.B, observer, params);
        const double H0 = Kerr_hamiltonian(initial_state, params);
        const double Q0 = Kerr_Carter_Q(initial_state, params);
        
        for (const double dlambda : dlambdas) {
            TraceConfig config{};
            config.r_capture = 1.55;
            config.dlambda = dlambda;
            config.max_steps = 1.0e9;
            config.enable_disc = false;

            const auto start_time = std::chrono::steady_clock::now();
            const TraceResult result = trace_single_ray(initial_state, config, rhs, true);
            const auto end_time = std::chrono::steady_clock::now();
            const double runtime_ms = std::chrono::duration<double, std::milli>(end_time - start_time).count();

            double max_abs_H = std::abs(H0);
            double max_abs_dH = 0.0;
            double max_abs_dQ = 0.0;
            
            const int sample_stride = static_cast<int>(std::lround(save_interval / dlambda));
            
            for (std::size_t k = 0; k < result.history.size(); ++k) {
                const PhaseState& sample = result.history[k];
                const double lambda = static_cast<double>(k) * dlambda;
                const double H = Kerr_hamiltonian(sample, params);                
                const double Q_sample = Kerr_Carter_Q(sample, params);
                const double delta_H = H - H0;
                const double delta_Q = Q_sample - Q0;

                if (max_abs_H < std::abs(H)) {
                    max_abs_H = std::abs(H);
                }

                if (max_abs_dH < std::abs(delta_H)) {
                        max_abs_dH = std::abs(delta_H);
                    }

                if (max_abs_dQ < std::abs(delta_Q)) {
                        max_abs_dQ = std::abs(delta_Q);
                    }                


                if (k % sample_stride == 0) {
                    trajectory_csv << ray.name << ','
                                << ray.A << ','
                                <<ray.B << ","
                                << dlambda << ','
                                << k/sample_stride << ','
                                << k << ','
                                << lambda << ','
                                << sample.t << ","
                                << sample.r << ','
                                << sample.theta << ','
                                << sample.phi << ','
                                << delta_H << ','
                                << delta_Q << '\n';
                }

            }

            const double lambda_final = static_cast<double>(result.step_count) * dlambda;

            const double H_final = Kerr_hamiltonian(result.final_state, params);

            const double Q_final = Kerr_Carter_Q(result.final_state, params);
            
            trajectory_summary_csv << ray.name << ','
                        << ray.A << ','
                        << ray.B << ","
                        << dlambda << ','
                        << static_cast<int>(result.reason) << ','
                        << result.step_count << ','
                        << lambda_final << ','
                        << result.r_min << ','
                        << result.final_state.t << ","
                        << result.final_state.r << ','
                        << result.final_state.theta << ','
                        << result.final_state.phi << ','
                        << H_final << ","
                        << Q0 << ","
                        << Q_final << ","
                        << max_abs_H << ","
                        << max_abs_dH << ","
                        << max_abs_dQ << ","
                        << runtime_ms << '\n';
        }
        std::cerr << "Ray " << ray.name << " tracing finished successfully.\n";

    }

    trajectory_csv.close();
    trajectory_summary_csv.close();

    std::cout << "Kerr Ray Tracing for Convergence Trajectory Test Finished Successfully.\n";
    return 0;
}

