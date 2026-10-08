#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"
#include "Schwarzschild_disc.hpp"


#include <cmath>
#include <numbers>
#include <array>
#include <iostream>
#include <vector>

int main() {
    const std::vector<double> r_hits{6.0, 10.0, 15.0}; 

    for (double r_hit: r_hits) {
        const SchwarzschildParams params{};
        double f = Schwarzschild_f(r_hit, params);
        FourVelocity disc_u = circular_disc_u(r_hit, params, 1.0);

        double normalization = - f * disc_u.ut * disc_u.ut + disc_u.ur * disc_u.ur / f + r_hit * r_hit * (disc_u.utheta * disc_u.utheta + disc_u.uphi * disc_u.uphi);
        std::cout << "r       = " << r_hit << '\n';
        std::cout << "u^t     = " << disc_u.ut << '\n';
        std::cout << "u^phi   = " << disc_u.uphi << '\n';
        std::cout << "u.u     = " << normalization << '\n';
    }
}
