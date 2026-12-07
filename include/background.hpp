#pragma once

#include "hamiltonian_types.hpp"

double checker_board(
    const ObserverConfig& observer,
    double theta,
    double phi,
    int theta_bands = 5,
    int phi_bands = 8
);

struct CheckerCoordinate {
    double theta;
    double phi;
};

CheckerCoordinate flat_background_checker(
    double A,
    double B,
    const ObserverConfig& observer,
    double r_background
);

struct CheckerResult {
    double intensity;
    double u_phi;
    double delta_phi;
    int phi_index;
    int theta_index;
};

CheckerResult background_checker_color(
    CheckerCoordinate coordinate,
    int theta_bands,
    int phi_bands
);