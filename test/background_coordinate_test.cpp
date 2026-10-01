#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_initial_condition.hpp"
#include "hamiltonian_types.hpp"
#include "ray_tracer.hpp"
#include "image_plane.hpp"
#include "background.hpp"

#include <cmath>
#include <numbers>
#include <array>
#include <iostream>

int main() {
    const double r_initial = 100.0;
    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    observer.theta_obs = 0.0;

    checker_board(observer, 0, 0, 4, 4);
    checker_board(observer, std::numbers::pi, 0.0, 4, 4);
    return 0;
}