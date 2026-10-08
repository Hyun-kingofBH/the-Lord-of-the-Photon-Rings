#pragma once

#include "hamiltonian_types.hpp"
#include "Schwarzschild_params.hpp"

// (1-2GM/c^2/r) term form simpler metric expression
// find Schwarzchild_f in .cpp
double Schwarzschild_f(double r, const SchwarzschildParams& params);

//Hamiltonian ODEs: Right-Hand Sides
//d(state)/d(lambda)
PhaseState Schwarzschild_RHS(
    const PhaseState& state,
    const SchwarzschildParams& params 
);

// Diagnostic using Conserved quantities: H, L^2
double Schwarzschild_hamiltonian(
    const PhaseState& state,
    const SchwarzschildParams& params
);

//for testing L, we only need theta, p_phi, p_theta
double Schwarzschild_L2(
    const PhaseState& state
);
