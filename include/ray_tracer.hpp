#pragma once

#include "hamiltonian_types.hpp"
#include "rk4.hpp"

#include <cmath>

template <typename RHSFunction> //this template enables use to reuse this trace_single_ray for every RHS(ODEs).
TraceResult trace_single_ray(
    const PhaseState& initial_state, 
    const TraceConfig& config,
    RHSFunction rhs
) {
    TraceResult result{};
    result.reason = TerminationReason::MaxSteps;
    PhaseState state = initial_state; //initialize state as initial state, and update this as interation goes
    int step = 0;
    double r_min = initial_state.r;
    double phi_start = initial_state.phi;

    while (step < config.max_steps) {
            PhaseState next = RK4(state, config.dlambda, rhs);
            step += 1;
            if (next.r < r_min) {
                r_min = next.r;
            }
            state = next;

                if (state.r >= config.r_escape) {
                    result.reason = TerminationReason::Escaped;
                    break;
                }

                else if (state.r <= config.r_capture) {
                    result.reason = TerminationReason::Captured;
                    break;
                }

                else if (std::abs(state.phi - phi_start) >= config.phi_limit) {
                    result.reason = TerminationReason::ReachedPhiLimit;
                    break;
                }
        }
    result.final_state = state;
    result.r_min = r_min;
    result.step_count = step;

    return result;
}


/*
    while (state.phi <= phi_end 
        && result.step_count <= step_limit
        && state.u >= u_ini 
        && state.u <= u_horizon) 
*/