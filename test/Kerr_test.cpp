#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"
#include "rk4.hpp"

#include <numbers>
#include <cmath>
#include <iostream>

int main() {
    ObserverConfig observer{};
    observer.r_obs = 100.0;
    observer.theta_obs = std::numbers::pi;
    observer.omega_obs = 1.0;

    const KerrParams params_pole{1.0, 0.7};

    const auto ray =
        initialize_kerr_ray(0.03, 0.04, observer, params_pole);

    const auto rhs_function = [&params_pole](const PhaseState& s) {
        return Kerr_RHS(s, params_pole);
    };

    PhaseState evolved = ray;
    const double Q_initial = Kerr_Carter_Q(ray, params_pole);

    for (int step = 0 ; step < 1000; ++step) {
        evolved = RK4(evolved, 0.01, rhs_function);
    }

    std::cout << "final r: " << evolved.r << '\n';
    std::cout << "final theta: " << evolved.theta << '\n';
    std::cout << "final H: "
            << Kerr_hamiltonian(evolved, params_pole) << '\n';
    std::cout << "Q change: "
            << Kerr_Carter_Q(evolved, params_pole) - Q_initial
            << '\n';
    std::cout << "p_phi: " << evolved.p_phi << '\n';
    
    return 0;
}