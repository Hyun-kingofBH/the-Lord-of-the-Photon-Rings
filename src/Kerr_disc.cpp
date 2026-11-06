#include "hamiltonian_types.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "disc_common.hpp"

#include <numbers>
#include <cmath>

FourVelocity Kerr_zamo_u(
    double r,
    double theta,
    const KerrParams& params
) {
    const double M = params.mass;
    const double a = params.a;

    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta =std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    const double Sigma = r2 + a2*cos2_theta;
    const double Delta = r2 - 2*M*r +a2;
    const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;

    const double alpha = std::sqrt(Sigma*Delta / Acal);
    const double ut = 1.0/alpha;
    const double Omega_FD = 2*M*a*r/Acal;

    return FourVelocity {ut, 0, 0, Omega_FD/alpha};
}

FourVelocity Kerr_disc_u(
    double r_hit,
    const KerrParams& params,
    double rot_sign
) {
    const double M = params.mass;
    const double a = params.a;
    const double sqrt_M = std::sqrt(M);

    const double r2_hit = r_hit*r_hit;
    const double rsqrt_hit = std::sqrt(r_hit);

    const double Cs = r_hit*r_hit - 3*r_hit*M + 2*rot_sign*a*sqrt_M*rsqrt_hit;
    const double sqrt_Cs = std::sqrt(Cs);

    const double ut = (r2_hit+rot_sign * a * sqrt_M*rsqrt_hit) / (r_hit*sqrt_Cs);
    const double ur = 0.0;
    const double utheta = 0.0;
    const double uphi = (rot_sign * sqrt_M * rsqrt_hit) / (r_hit*sqrt_Cs);

    // const double Omega_gas = rot_sign*sqrt_M / (r_hit*rsqrt_hit + rot_sign * a * sqrt_M);
    return FourVelocity {ut, ur, utheta, uphi};
}

double Kerr_isco_radius(
    const KerrParams& params,
    double rot_sign
) {
    const double a = params.a;
    const double M = params.mass;
    const double X = a/M;
    const double Xminus_3 = std::cbrt(1-X);
    const double Xplus_3 = std::cbrt(1+X);
    
    const double Z1 = 1 + Xminus_3*Xplus_3*(Xminus_3+Xplus_3);
    const double Z2 = std::sqrt(3*X*X + Z1*Z1);

    const double D2_ISCO = (3-Z1)*(3+Z1+2*Z2);
    const double D_ISCO = std::sqrt(D2_ISCO);
    if(rot_sign * a >= 0) {
        return M*(3+Z2-D_ISCO);
    }

    else {
        return M*(3+Z2+D_ISCO);
    }
}

double Kerr_g_factor(
    const PhaseState& observer_state,
    const PhaseState& disc_hit_state,
    const KerrParams& params,
    double rot_sign
) {
    const FourVelocity u_obs = Kerr_zamo_u(observer_state.r, observer_state.theta, params);
    const double r_hit = disc_hit_state.r; // in disc_hit_state is the input from disc_hit_state from ray_traer.hpp
    const FourVelocity u_disc = Kerr_disc_u(r_hit, params, rot_sign); // if retro orbit is to be analyzed, put -1.0 at last.
    
    // hbar omega = p_mu,past u^mu
    const double omega_obs = measured_freq(observer_state, u_obs);
    const double omega_em  = measured_freq(disc_hit_state, u_disc);

    const double g = omega_obs / omega_em;
    return g;
}