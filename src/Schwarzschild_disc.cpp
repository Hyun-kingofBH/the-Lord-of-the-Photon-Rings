#include "hamiltonian_types.hpp"
#include "Schwarzschild_disc.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_params.hpp"

#include <numbers>
#include <optional>
#include <cmath>

FourVelocity static_observer_u(
    double r_obs,
    const SchwarzschildParams& params 
) {
    double f = Schwarzschild_f(r_obs, params);
    double ut_obs = 1.0/std::sqrt(f);
    return FourVelocity {ut_obs, 0, 0, 0};
}

FourVelocity circular_disc_u(
    double r_hit,
    const SchwarzschildParams& params,
    double rot_sign
) {
    const double M = params.mass;
    const double f = Schwarzschild_f(r_hit, params);

    const double Omega = rot_sign * std::sqrt(M / (r_hit*r_hit*r_hit)); // pro or retro grade orbit with respect to increasing phi direction
    const double ut = 1 / std::sqrt(f - r_hit*r_hit*Omega*Omega); 
    const double ur = 0.0;
    const double utheta = 0.0;
    const double uphi = Omega * ut;  //circular motion on the equitorial plane

    return FourVelocity {ut, ur, utheta, uphi};
}

double measured_freq(
    // photon_state stores the past-directed covariant tracer momentum p_mu.
    // Returns the positive physical frequency p_mu u^mu.
    const PhaseState& photon_state, //this stores covariant four momentum of a photon
    const FourVelocity& observer_u //this can either be gas particle or a static observer
) {
    const double term_t = photon_state.p_t * observer_u.ut;
    const double term_r = photon_state.p_r * observer_u.ur;
    const double term_theta = photon_state.p_theta * observer_u.utheta;
    const double term_phi = photon_state.p_phi * observer_u.uphi;
    
    // photon_state stores the past-directed covariant photon momentum.
    // This returns the positive physical frequency measured by observer_u.
    // Note that
    // For a future-directed photon, E = -P_mu u^mu 
    // For a past-directed photon, P_mu,past = - P_mu,future

    return term_t + term_r + term_theta + term_phi ;
}

double Schwarzschild_g_factor(
    const PhaseState& observer_state,
    const PhaseState& disc_hit_state,
    const SchwarzschildParams& params
) {
    const FourVelocity u_obs = static_observer_u(observer_state.r, params);
    const double r_hit = disc_hit_state.r; // in disc_hit_state is the input from disc_hit_state from ray_traer.hpp
    const FourVelocity u_disc = circular_disc_u(r_hit, params); // if retro orbit is to be analyzed, put -1.0 at last.
    
    // hbar omega = p_mu,past u^mu
    const double omega_obs = measured_freq(observer_state, u_obs);
    const double omega_em  = measured_freq(disc_hit_state, u_disc);

    const double g = omega_obs / omega_em;
    return g;
}

double Disc_intensity(
    const PhaseState& disc_hit_state,
    const double q,
    const double I_0
) {
    const double r_hit = disc_hit_state.r;
    const double intensity_rest = I_0 * std::pow(r_hit, -q);
    return intensity_rest;
}