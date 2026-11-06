#pragma once
#include "hamiltonian_types.hpp"

#include <numbers>
#include <cmath>

double measured_freq(
    const PhaseState& photon_state,
    const FourVelocity& observer_u //this can either be gas particle or a static observer
);

double Disc_intensity(
    const PhaseState& disc_hit_state,
    const double q = 4.0,
    const double I_0 = 1.0
);

