#pragma once

#include "hamiltonian_types.hpp"
#include "Schwarzschild_hamiltonian.hpp"

PhaseState initialize_schwarzschild_ray( 
    double A, //A>0 denotes the right side on the image plane
    double B, //B>0 denotes the northern(upper) side of the image plane
    const ObserverConfig& observer,
    const SchwarzschildParams& params
);