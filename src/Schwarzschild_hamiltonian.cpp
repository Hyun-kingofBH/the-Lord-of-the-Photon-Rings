#include "Schwarzschild_hamiltonian.hpp"

#include <cmath>

//(1-2M/r)
double Schwarzschild_f(
    double r,
    const SchwarzschildParams& params
) {
    return 1 - 2.0 * params.mass / r;
}

//This RHS function returns a result in PhaseState format
//And this returns the RHS (change rate of each coordinates and canonical momentum)
// Schwarzschild metric is independent of t and phi.
// Therefore state.t and state.phi are not needed to evaluate
// the RHS, although dt/dlambda and dphi/dlambda are generally nonzero.
PhaseState Schwarzschild_RHS(
    const PhaseState& state,
    const SchwarzschildParams& params
) {
    const double M = params.mass;

    const double r = state.r;
    const double theta = state.theta;

    const double p_t = state.p_t;
    const double p_r = state.p_r;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;

    const double f = Schwarzschild_f(r, params);

    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);

    //r_squared
    const double r2 = r*r;
    //r_cuded
    const double r3 = r2*r;
    //sin^2 theta & cos^2 theta
    const double sin2_theta = sin_theta*sin_theta;
    const double sin3_theta = sin2_theta*sin_theta;

    return PhaseState{
        //coordinate derivatives in order of (t, r, theta, phi)
        //x_t dot
        -p_t/f,
        //x_r dot
        f*p_r,
        //x_theta dot
        p_theta/r2,
        // x_phi dot
        p_phi/r2/sin2_theta,

        //Covariant canonical momentum
        //p_t dot
        0.0,
        //p_r dot
        -M/r2 * (p_t*p_t/(f*f) + p_r*p_r) + p_theta*p_theta/r3 + p_phi*p_phi/r3/sin2_theta,
        //p_theta dot
        p_phi*p_phi*cos_theta/r2/sin3_theta,
        //p_phi dot
        0.0
    };
}

double Schwarzschild_hamiltonian(
    /*
    This function calculate Hamiltonian(conserved quantity) for each step for verification, code diagnostic
    The Hamiltonian must not deviate out of significant tolerance from the initial value, 0 zero.
    */
    const PhaseState& state,
    const SchwarzschildParams& params
) {
    const double r = state.r;
    const double theta = state.theta;

    const double p_t = state.p_t;
    const double p_r = state.p_r;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;

    const double f = Schwarzschild_f(r, params);

    const double r2 = r*r;
    const double sin_theta = std::sin(theta);
    const double sin2_theta = sin_theta * sin_theta;

    return 0.5 * (-p_t*p_t / f + f*p_r*p_r + p_theta*p_theta / r2 + p_phi*p_phi / r2 / sin2_theta); 
}

double Schwarzschild_L2(
    /* 
    p_phi is conserved because of axial symmetry.
    p_theta generally changes, but the total angular momentum squared,
    L^2 = p_theta^2 + p_phi^2 / sin^2(theta), is conserved in Schwarzschild.
    */
   const PhaseState& state
) {
    const double theta = state.theta;
    const double sin_theta = std::sin(theta);

    const double sin2_theta = sin_theta * sin_theta;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;

    //p_theta = r^2 * theta_dot & p_phi = r^2 sin2_theta * phi_dot
    // L_theta = r^2 theta_dot = p_theta & L_phi = r* r sin_theta * phi_dot = p_phi / sin_theta
    // L2 = L_theta^2 + L_phi^2
    // The local tangential momentum squared is L^2 / r^2.
    // The factors of r are already included in p_theta and p_phi.
    return p_theta*p_theta + p_phi * p_phi / sin2_theta;
}

