#pragma once

#include "Kerr_params.hpp"
#include "hamiltonian_types.hpp"

struct KerrCovariantMetric {
    double tt;
    double tphi;
    double rr;
    double thetatheta;
    double phiphi;
};

KerrCovariantMetric Kerr_covariant_metric(
    double r,
    double theta,
    const KerrParams& params
);

struct KerrInverseMetric {
    double tt;
    double tphi;
    double rr;
    double thetatheta;
    double phiphi;
};

KerrInverseMetric Kerr_inverse_metric(
    double r,
    double theta,
    const KerrParams& params
);

struct KerrInverseMetricDeriv {
    KerrInverseMetric dr;
    KerrInverseMetric dtheta;
};

KerrInverseMetricDeriv Kerr_inverse_metric_deriv(
    double r,
    double theta,
    const KerrParams& params
);

//Hamiltonian ODEs: Right-Hand Sides
//d(state)/d(lambda)
PhaseState Kerr_RHS(
    const PhaseState& state,
    const KerrParams& params 
);

double Kerr_hamiltonian(
    const PhaseState& state,
    const KerrParams& params
);

double Kerr_Carter_Q(
    const PhaseState& state,
    const KerrParams& params
);

