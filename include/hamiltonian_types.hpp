#pragma once

#include <numbers>

// Hamiltonian phase-space state for a null ray.
//
// Coordinates: x^mu = (t, r, theta, phi)
// Momenta:     p_mu = (p_t, p_r, p_theta, p_phi)
//
// The momenta are "covariant" canonical momenta. (with lower index)
// Our ray-tracing code will use past-directed rays.

const double epsilon = 0.5; // photon ring in principle stops near r = 3. Thus we don't need to put epsilon a very small value

struct PhaseState {
    double t;
    double r;
    double theta;
    double phi;

    double p_t;
    double p_r;
    double p_theta;
    double p_phi;
};

enum class TerminationReason {
    Escaped, // 0 
    Captured, // 1
    ReachedPhiLimit, // 2
    MaxSteps // 3
};

struct TraceConfig {
    double dlambda = 0.01;
    double r_capture = 2.0+epsilon;
    double r_escape = 1000.0;
    double phi_limit = 20.0 * std::numbers::pi;
    int max_steps = 10000000;
};

struct ObserverConfig {
    double t_obs = 0.0;
    double r_obs = 100.0;
    double theta_obs = 0.5 * std::numbers::pi;
    double phi_obs = 0.0;
    double omega_obs = 1.0;
};

struct NullTangent {
    double omega_obs = 1.0;
    double t_tangent = -omega_obs;
    double r_tangent = -omega_obs;
    double theta_tangent = 0.0;
    double phi_tangent = 0.0;
};

struct TraceResult {
    PhaseState final_state;
    double r_min; 
    int step_count = 0;
    TerminationReason reason;
};

//ScreenCoordinates structure denotes the photon orientation from the image plane 
struct ScreenCoordinate {
    double A;
    double B;
};

struct ImagePlane {
    int N_width = 10;
    int N_height = 10;
    double half_extent_A = 0.05;
    double half_extent_B = 0.05;
};

