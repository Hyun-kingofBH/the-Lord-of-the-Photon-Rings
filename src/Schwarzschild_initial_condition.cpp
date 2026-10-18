#include "Schwarzschild_initial_condition.hpp"

#include <cmath>

PhaseState initialize_schwarzschild_ray(
    double A, //A>0 denotes the right side on the image plane
    double B, //B>0 denotes the northern(upper) side of the image plane
    const ObserverConfig& observer,
    const SchwarzschildParams& params
) {
    double N2 = 1.0 + A*A + B*B;
    double N = std::sqrt(N2);

    PhaseState initial_state{}; // we will fill this structure with the initial "photon" state

    double t_obs = observer.t_obs;
    double r_obs = observer.r_obs;
    double theta_obs = observer.theta_obs;
    double phi_obs = observer.phi_obs;
    double omega_obs = observer.omega_obs;

    double r2_obs = r_obs * r_obs;
    double sin_theta_obs = std::sin(theta_obs);
    double sin2_theta_obs = sin_theta_obs * sin_theta_obs;

    double M = params.mass;
    double f = 1 - 2.0 * M / r_obs;
    double f_sqrt = std::sqrt(f);
    
    initial_state.t = t_obs;
    initial_state.r = r_obs;
    initial_state.theta = theta_obs;
    initial_state.phi = phi_obs;

    NullTangent local_tangent{}; // variables belows are the tangent vector expressed based on the local tetrad - not coordinate basis yet! 
    local_tangent.omega_obs = omega_obs;
    local_tangent.t_tangent = -omega_obs;
    local_tangent.r_tangent = -omega_obs / N ;
    local_tangent.theta_tangent = -omega_obs * B / N;
    local_tangent.phi_tangent = omega_obs * A / N;

    NullTangent Schwarzschild_tangent{}; // we will fill this 4-vector with Schwarzschild Coordinate component represenatation. (convert local_tangent) 
    Schwarzschild_tangent.omega_obs = omega_obs;
    Schwarzschild_tangent.t_tangent = local_tangent.t_tangent / f_sqrt;
    Schwarzschild_tangent.r_tangent = local_tangent.r_tangent * f_sqrt;
    Schwarzschild_tangent.theta_tangent = local_tangent.theta_tangent / r_obs;
    Schwarzschild_tangent.phi_tangent = local_tangent.phi_tangent / r_obs / sin_theta_obs;

    initial_state.p_t = (-1.0)*f*Schwarzschild_tangent.t_tangent;
    initial_state.p_r = Schwarzschild_tangent.r_tangent / f;
    initial_state.p_theta = Schwarzschild_tangent.theta_tangent * r2_obs;
    initial_state.p_phi = Schwarzschild_tangent.phi_tangent * r2_obs * sin2_theta_obs;

    return initial_state;
}