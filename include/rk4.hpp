#pragma once

#include "hamiltonian_types.hpp"

/*
    Here, RK4 doesn't know how the metric looks like, and which state of photon it is evolving. - enable us to reuse this for the Kerr metric
*/

// PhaseState a + PhaseSpace b
inline PhaseState operator+(const PhaseState& a, const PhaseState& b) {
    return PhaseState{
        a.t + b.t, a.r + b.r, a.theta + b.theta, a.phi + b.phi,
        a.p_t + b.p_t, a.p_r + b.p_r, a.p_theta + b.p_theta, a.p_phi + b.p_phi
    };
}

// double(scalar) * PhaseState multiplication
inline PhaseState operator*(double scale, const PhaseState& s) {
    return PhaseState{
        scale * s.t, scale * s.r, scale * s.theta, scale * s.phi,
        scale * s.p_t, scale * s.p_r, scale * s.p_theta, scale * s.p_phi
    };
}

//return current state + dlambda * derivs - helper function to calculate PhaseState
inline PhaseState phase_state_advance(
    const PhaseState& state,
    const PhaseState& derivative,
    double dlambda
) {
    return state + dlambda * derivative;
}

// Takes derivatives from the rhs(state) and evolves a state with RK4 integration.
//
// NOTE: When using a template, you must implement the function body within this .hpp file.
// If the RHS and RK4 functions are in separate .cpp files, the compiler cannot compile them
// at the same time for code generation, which leads to a linker error.
//
// This is highly efficient when we want to reuse this RK4 step function for various ODEs' RHSs.
// Using a template allows this function to act as an independent worker, regardless of the metric we assume.
template <typename RHSFunction>
PhaseState RK4(
    const PhaseState& state,
    double dlambda,
    RHSFunction rhs
) {
    const double dlambda_half = 0.5 * dlambda;
    const PhaseState k1 = rhs(state);
    const PhaseState input_k2 = phase_state_advance(state, k1, dlambda_half);
    const PhaseState k2 = rhs(input_k2);
    const PhaseState input_k3 = phase_state_advance(state, k2, dlambda_half);
    const PhaseState k3 = rhs(input_k3);
    const PhaseState input_k4 = phase_state_advance(state, k3, dlambda);
    const PhaseState k4 = rhs(input_k4);

    return state + (dlambda/6.0) * (k1+2.0*k2+2.0*k3+k4);
}