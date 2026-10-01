#pragma once

#include "hamiltonian_types.hpp"

double checker_board(
    const ObserverConfig& observer,
    double theta,
    double phi,
    int theta_bands = 9,
    int phi_bands = 18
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

double background_checker_color(
    CheckerCoordinate coordinate,
    int theta_bands,
    int phi_bands
);