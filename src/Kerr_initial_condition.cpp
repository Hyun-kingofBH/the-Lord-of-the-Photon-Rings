#include "hamiltonian_types.hpp"
#include "Kerr_params.hpp"
#include "Kerr_initial_condition.hpp"
#include "Kerr_hamiltonian.hpp"

#include <cmath>
#include <numbers>

PhaseState initialize_kerr_ray(
    double A,
    double B,
    const ObserverConfig& observer,
    const KerrParams& params
) {
    const double M = params.mass;
    const double a = params.a;
    const double a2 = a*a;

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
    double cos_theta_obs = std::cos(theta_obs);
    double cos2_theta_obs = cos_theta_obs * cos_theta_obs;

    // these Sigma, Delta, Acal are needed to transform tetrad representation into BL coordinate representation
    const double Sigma = r2_obs + a2*cos2_theta_obs;
    const double Delta = r2_obs - 2*M*r_obs +a2;
    const double Acal = (r2_obs +a2)*(r2_obs +a2) -a2*Delta*sin2_theta_obs;

    KerrCovariantMetric g_cov = Kerr_covariant_metric(r_obs, theta_obs, params);

    const double alpha = std::sqrt(Sigma*Delta / Acal);
    const double ut = 1.0/alpha;
    const double Omega_FD = 2*M*a*r_obs/Acal;

    initial_state.t = t_obs;
    initial_state.r = r_obs;
    initial_state.phi = phi_obs;
    initial_state.theta = theta_obs;

    //to handle observer at polar coord
    if (theta_obs == 0.0 || theta_obs == std::numbers::pi) {
        const double pole_sign = (theta_obs == 0.0) ? 1.0 : -1.0; 
        const double rho = std::sqrt(A*A + B*B);

        if (rho > 0.0) {
            initial_state.phi =
                phi_obs + std::atan2(A, -pole_sign * B);
        }

        NullTangent local_tangent_pole{};
        local_tangent_pole.omega_obs = omega_obs;
        local_tangent_pole.t_tangent = -omega_obs;
        local_tangent_pole.r_tangent = -omega_obs / N;
        local_tangent_pole.theta_tangent = pole_sign * omega_obs * rho / N;
        local_tangent_pole.phi_tangent = 0.0;

        NullTangent Kerr_tangent_pole{};
        Kerr_tangent_pole.omega_obs = omega_obs;
        Kerr_tangent_pole.t_tangent = ut * local_tangent_pole.t_tangent;
        Kerr_tangent_pole.r_tangent = local_tangent_pole.r_tangent * std::sqrt(Delta/Sigma);
        Kerr_tangent_pole.theta_tangent = local_tangent_pole.theta_tangent * 1.0 / std::sqrt(Sigma);
        Kerr_tangent_pole.phi_tangent = Omega_FD*ut * local_tangent_pole.t_tangent;

        initial_state.p_t = g_cov.tt*Kerr_tangent_pole.t_tangent + g_cov.tphi*Kerr_tangent_pole.phi_tangent;
        initial_state.p_r = g_cov.rr*Kerr_tangent_pole.r_tangent;
        initial_state.p_theta = g_cov.thetatheta * Kerr_tangent_pole.theta_tangent;
        initial_state.p_phi = 0.0;
        
        return initial_state;
    }

    NullTangent local_tangent{}; 
    // Past-directed null tangent expressed in the observer's local ZAMO tetrad.
    // Component order: (hat t, hat r, hat theta, hat phi).
    local_tangent.omega_obs = omega_obs;
    local_tangent.t_tangent = -omega_obs;
    local_tangent.r_tangent = -omega_obs / N ;
    local_tangent.theta_tangent = -omega_obs * B / N;
    local_tangent.phi_tangent = omega_obs * A / N;

    NullTangent Kerr_tangent{}; 
    // The same null tangent expressed in BL coordinates: k^mu = E^mu_(hat a) k^(hat a).
    //use e^mu_(a) to convert the local_tangent into Boyer-Lindquist coordinate representation (still contravariant components)
    Kerr_tangent.omega_obs = omega_obs;
    Kerr_tangent.t_tangent = ut * local_tangent.t_tangent;
    Kerr_tangent.r_tangent = local_tangent.r_tangent * std::sqrt(Delta/Sigma);
    Kerr_tangent.theta_tangent = local_tangent.theta_tangent * 1.0 / std::sqrt(Sigma);
    Kerr_tangent.phi_tangent = Omega_FD*ut * local_tangent.t_tangent + local_tangent.phi_tangent * std::sqrt(Sigma/Acal)/sin_theta_obs;

    initial_state.p_t = g_cov.tt*Kerr_tangent.t_tangent + g_cov.tphi*Kerr_tangent.phi_tangent;
    initial_state.p_r = g_cov.rr*Kerr_tangent.r_tangent;
    initial_state.p_theta = g_cov.thetatheta * Kerr_tangent.theta_tangent;
    initial_state.p_phi = g_cov.phiphi*Kerr_tangent.phi_tangent + g_cov.tphi*Kerr_tangent.t_tangent;

    return initial_state;
}