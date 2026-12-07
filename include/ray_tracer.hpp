#pragma once

#include "hamiltonian_types.hpp"
#include "rk4.hpp"
#include <numbers>
#include <cmath>
#include <vector>

template <typename RHSFunction> //this template enables use to reuse this trace_single_ray for every RHS(ODEs).
TraceResult trace_single_ray(
    const PhaseState& initial_state, 
    const TraceConfig& config,
    RHSFunction rhs,
    bool save_history = false
) {
    const double pi = std::numbers::pi;
    //for disc crossing condition recording
    const int max_diskcrossing_iteration = 20;
    const double theta_tolerance = 1e-7; //need to be check if it is sufficient through the convergence test

    TraceResult result{};
    result.reason = TerminationReason::MaxSteps;
    PhaseState state = initial_state; //initialize state as initial state, and update this as interation goes
    int step = 0;
    double r_min = initial_state.r;
    double phi_start = initial_state.phi;

    if (save_history) { // save history from the initial state
        result.history.push_back(state);
    }
/*
[NOTE]
For escape/capture/phi-limit, final_state is the first full-step
endpoint satisfying the termination condition.

For DiscHit, final_state is the disk-surface event state found by
bisection, or the nearest pre-disk lower-bracket state if the
bisection tolerance is not reached.
*/

    while (step < config.max_steps) {
            PhaseState next = RK4(state, config.dlambda, rhs);
            step += 1;
            
            if (config.enable_disc && (state.theta - 0.5*pi) * (next.theta - 0.5*pi) < 0.0) {
                const PhaseState state0 = state; //this will be fixed to prevent RK4 error accumulation 
                PhaseState state_low = state0; 
                PhaseState state_hit = state_low;
                
                double a_low = 0.0;
                double a_high = 1.0;

                //apply the bisection root finding method 
                for (int iter = 0 ; iter<max_diskcrossing_iteration ; iter++) {
                    double dtheta_low = state_low.theta - 0.5*pi;
                    const double a_mid = 0.5 * (a_high + a_low);

                    const PhaseState state_mid = RK4(state0, a_mid*config.dlambda, rhs);

                    const double dtheta_mid = state_mid.theta - 0.5*pi;
                        
                    if (std::abs(dtheta_mid) < theta_tolerance) {
                        state_hit = state_mid;
                        break;
                    }

                    if (dtheta_low * dtheta_mid < 0) {
                        a_high = a_mid; //to cut dlambda half for RK4
                        //no state_hit renewal because I want to consider the photon state before it hit the disc 
                        //if the root within our tolerance cannot be found.
                    }

                    else {
                        a_low = a_mid; // renew a_low to determine greater dlambda (1/2 dlambda_prev)
                        state_hit = state_mid;  // renew state_hit(contemporalily) for the result saving
                        state_low = state_mid;
                    }
                }

                const double r_hit = state_hit.r;

                if (r_hit >= config.r_ISCO && r_hit <= config.r_outer) {
                    result.r_hit = r_hit;
                    result.reason = TerminationReason::DiscHit;

                    if (r_hit < r_min) {
                        r_min = r_hit;
                    }

                    state = state_hit;
                    break;
                }

                // if (state_hit.r >= config.r_ISCO and state_hit.r <= config.r_outer) {
                //     result.r_hit = state_hit.r;
                //     result.reason = TerminationReason::DiscHit;

                //     state = state_hit;
                    
                //     // result.r_hit is an optional double dtype data, additional check and ways to insert is required
                //     if (result.r_hit.has_value() && *result.r_hit < r_min) {
                //         r_min = *result.r_hit;
                //     }
                //     break;
                // }
            }         

            state = next;
            
            if (save_history) { // save history from the initial state
                result.history.push_back(state);
            }
            
            if (next.r < r_min) {
                r_min = next.r;
            } 

            if (next.r >= config.r_escape) {
                result.reason = TerminationReason::Escaped;
                break;
                }

            else if (next.r <= config.r_capture) {
                result.reason = TerminationReason::Captured;
                break;
                }

            else if (std::abs(next.phi - phi_start) >= config.phi_limit) {
                result.reason = TerminationReason::ReachedPhiLimit;
                break;
                }
        }

    result.final_state = state;
    result.r_min = r_min;
    result.step_count = step;

    return result;
}


