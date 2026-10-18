#pragma once

#include "hamiltonian_types.hpp"
#include "Kerr_params.hpp"

PhaseState initialize_kerr_ray( 
    double A, //A>0 denotes the right side on the image plane
    double B, //B>0 denotes the northern(upper) side of the image plane
    const ObserverConfig& observer,
    const KerrParams& params
);