#pragma once

#include "hamiltonian_types.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"
#include "disc_common.hpp"

#include <numbers>
#include <optional>
#include <cmath>

//disk physics for Schwarzschild Black Holes

FourVelocity static_observer_u(double r_obs);

FourVelocity circular_disc_u(
    double r_hit,
    const SchwarzschildParams& params,
    double rot_sign = 1.0
);

double Schwarzschild_g_factor(
    const PhaseState& observer_state,
    const PhaseState& disc_hit_state,
    const SchwarzschildParams& params
);

