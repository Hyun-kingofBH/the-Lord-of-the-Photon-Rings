#pragma once

#include "disc_common.hpp"
#include "hamiltonian_types.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"

FourVelocity Kerr_zamo_u(
    double r,
    double theta,
    const KerrParams& params
);

FourVelocity Kerr_disc_u(
    double r_hit,
    const KerrParams& params,
    double rot_sign = 1.0
);

double Kerr_isco_radius(
    const KerrParams& params,
    double rot_sign = 1.0
);

double Kerr_g_factor(
    const PhaseState& observer_state,
    const PhaseState& disc_hit_state,
    const KerrParams& params,
    double rot_sign = 1.0
);
