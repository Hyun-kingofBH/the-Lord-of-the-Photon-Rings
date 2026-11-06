#include "hamiltonian_types.hpp"

#include <numbers>
#include <cmath>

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

double Disc_intensity(
    const PhaseState& disc_hit_state,
    const double q,
    const double I_0
) {
    const double r_hit = disc_hit_state.r;
    const double intensity_rest = I_0 * std::pow(r_hit, -q);
    return intensity_rest;
}