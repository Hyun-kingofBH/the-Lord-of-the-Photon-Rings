#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"

#include <numbers>
#include <cmath>

KerrCovariantMetric Kerr_covariant_metric(
    double r,
    double theta,
    const KerrParams& params
) {
    const double M = params.mass;
    const double a = params.a;
    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    const double Sigma = r2 + a2*cos2_theta;
    const double Delta = r2 - 2*M*r +a2;
    const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;
    
    const double tt = - (1 - 2*M*r / Sigma);
    const double tphi = -2*M*a*r*sin2_theta / Sigma;
    const double rr = Sigma/Delta;
    const double thetatheta = Sigma;
    const double phiphi = Acal * sin2_theta / Sigma;

    return KerrCovariantMetric{tt, tphi, rr, thetatheta, phiphi};
}


KerrInverseMetric Kerr_inverse_metric(
    double r,
    double theta,
    const KerrParams& params 
) {
    const double M = params.mass;
    const double a = params.a;
    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    const double Sigma = r2 + a2*cos2_theta;
    const double Delta = r2 - 2*M*r +a2;
    const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;

    const double tt = - Acal / (Sigma * Delta);
    const double tphi = -2*M*a*r / (Sigma*Delta);
    const double rr = Delta / Sigma;
    const double thetatheta = 1/Sigma;
    const double phiphi = (Delta - a2*sin2_theta) / (Sigma*Delta*sin2_theta);

    return KerrInverseMetric{tt, tphi, rr, thetatheta, phiphi};
}

KerrInverseMetricDeriv Kerr_inverse_metric_deriv(
    double r,
    double theta,
    const KerrParams& params
) {
    const double M = params.mass;
    const double a = params.a;
    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    const double Sigma = r2 + a2*cos2_theta;
    const double Delta = r2 - 2*M*r +a2;
    const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;

    const double dSigmadr = 2*r;
    const double dDeltadr = 2*r - 2*M;
    const double dAcaldr = 2*(r2+a2)*2*r-a2*sin2_theta*dDeltadr;

    const double dSigmadtheta = -2*a2*cos_theta*sin_theta;
    //const double dDeltadtheta = 0.0;
    const double dAcaldtheta = -a2*Delta*2*sin_theta*cos_theta;

    const double dtt_dr = -Acal/(Sigma*Delta) * (-dSigmadr/Sigma - dDeltadr/Delta + dAcaldr/Acal);
    const double dtphi_dr = -2*M*a*r/(Sigma*Delta) * (1/r - dSigmadr/Sigma - dDeltadr/Delta);
    const double drr_dr = Delta/Sigma * (dDeltadr/Delta - dSigmadr/Sigma);
    const double dthetatheta_dr = -dSigmadr/(Sigma*Sigma);
    const double dphiphi_dr = 1/(Sigma*sin2_theta)*(-dSigmadr/Sigma) - a2/(Sigma*Delta) * (-dSigmadr/Sigma - dDeltadr/Delta);


    const double dtt_dtheta = -Acal/(Delta*Sigma) * (dAcaldtheta/Acal - dSigmadtheta/Sigma);
    const double dtphi_dtheta = 2*M*a*r/Delta * dSigmadtheta/(Sigma*Sigma);
    const double drr_dtheta = -Delta * dSigmadtheta / (Sigma*Sigma);
    const double dthetatheta_dtheta = -dSigmadtheta/(Sigma*Sigma);
    const double dphiphi_dtheta = 1/(Sigma*sin2_theta) * (-dSigmadtheta/Sigma - 2* cos_theta/sin_theta) +a2/Delta * dSigmadtheta/(Sigma*Sigma);

    KerrInverseMetric dr{dtt_dr, dtphi_dr, drr_dr, dthetatheta_dr, dphiphi_dr};
    KerrInverseMetric dtheta{dtt_dtheta, dtphi_dtheta, drr_dtheta, dthetatheta_dtheta, dphiphi_dtheta};

    return KerrInverseMetricDeriv {dr, dtheta};
}

PhaseState Kerr_RHS(
    const PhaseState& state,
    const KerrParams& params
) {
    const double r = state.r;
    const double theta = state.theta;

    const double p_t = state.p_t;
    const double p_r = state.p_r;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;

    const double M = params.mass;
    const double a = params.a;
    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    const double Sigma = r2 + a2*cos2_theta;
    const double Delta = r2 - 2*M*r +a2;
    const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;
    const double dSigmadr = 2*r;
    const double dDeltadr = 2*r - 2*M;
    const double dAcaldr = 2*(r2+a2)*2*r-a2*sin2_theta*dDeltadr;

    const double dSigmadtheta = -2*a2*cos_theta*sin_theta;
    //const double dDeltadtheta = 0.0;
    const double dAcaldtheta = -a2*Delta*2*sin_theta*cos_theta;

    const double dp_t = 0.0;
    const double dp_phi = 0.0;

    if (p_phi == 0.0) {

        // L_z = 0, polar case
        const double dphi_pole = -2*M*a*r/(Sigma*Delta) * p_t; //this must be considered to take frame dragging into account, while p_phi = 0.0
        
        const double dt_pole = -Acal / (Sigma*Delta) * p_t;
        const double dr_pole = Delta/Sigma * p_r;
        const double dtheta_pole = p_theta / Sigma;

        const double dtt_dr = -Acal/(Sigma*Delta) * (-dSigmadr/Sigma - dDeltadr/Delta + dAcaldr/Acal);
        const double drr_dr = Delta/Sigma * (dDeltadr/Delta - dSigmadr/Sigma);
        const double dthetatheta_dr = -dSigmadr/(Sigma*Sigma);

        const double dtt_dtheta = -Acal/(Delta*Sigma) * (dAcaldtheta/Acal - dSigmadtheta/Sigma);
        const double drr_dtheta = -Delta * dSigmadtheta / (Sigma*Sigma);
        const double dthetatheta_dtheta = -dSigmadtheta/(Sigma*Sigma);


        const double dp_r_pole = -0.5 * (
            dtt_dr*p_t*p_t
            + drr_dr*p_r*p_r
            + dthetatheta_dr*p_theta*p_theta
        );

        const double dp_theta_pole = -0.5 * (
            dtt_dtheta*p_t*p_t
            + drr_dtheta*p_r*p_r
            + dthetatheta_dtheta*p_theta*p_theta
        );

        return PhaseState {
            //coordinate derivatives in order of (t, r, theta, phi)
            dt_pole,
            dr_pole,
            dtheta_pole,
            dphi_pole,
            //Covariant canonical momentum
            dp_t,
            dp_r_pole,
            dp_theta_pole,
            dp_phi
        };
    }

    const KerrInverseMetric InvMetric = Kerr_inverse_metric(r, theta, params);
    const KerrInverseMetricDeriv InvMetricDeriv = Kerr_inverse_metric_deriv(r, theta, params);

    const double tt = InvMetric.tt;
    const double tphi = InvMetric.tphi;
    const double rr = InvMetric.rr;
    const double thetatheta = InvMetric.thetatheta;
    const double phiphi = InvMetric.phiphi;

    const double dttdr = InvMetricDeriv.dr.tt;
    const double dtphidr = InvMetricDeriv.dr.tphi;
    const double drrdr = InvMetricDeriv.dr.rr;
    const double dthetathetadr = InvMetricDeriv.dr.thetatheta;
    const double dphiphidr = InvMetricDeriv.dr.phiphi;    

    const double dttdtheta = InvMetricDeriv.dtheta.tt;
    const double dtphidtheta = InvMetricDeriv.dtheta.tphi;
    const double drrdtheta = InvMetricDeriv.dtheta.rr;
    const double dthetathetadtheta = InvMetricDeriv.dtheta.thetatheta;
    const double dphiphidtheta = InvMetricDeriv.dtheta.phiphi;    

    const double dt = tt * p_t + tphi*p_phi;
    const double dr = rr * p_r;
    const double dtheta = thetatheta * p_theta;
    const double dphi = phiphi * p_phi + tphi * p_t;

    const double dp_r = -0.5 * (
        dttdr*p_t*p_t
        + 2*dtphidr*p_t*p_phi
        + drrdr*p_r*p_r
        + dthetathetadr*p_theta*p_theta
        + dphiphidr*p_phi*p_phi
    );

    const double dp_theta = -0.5 * (
        dttdtheta*p_t*p_t
        + 2*dtphidtheta*p_t*p_phi
        + drrdtheta*p_r*p_r
        + dthetathetadtheta*p_theta*p_theta
        + dphiphidtheta*p_phi*p_phi
    );

    return PhaseState {
        //coordinate derivatives in order of (t, r, theta, phi)
        dt,
        dr,
        dtheta,
        dphi,
        //Covariant canonical momentum
        dp_t,
        dp_r,
        dp_theta,
        dp_phi
    };
}


double Kerr_hamiltonian(
    const PhaseState& state,
    const KerrParams& params
) {
    const double M = params.mass;
    const double a = params.a;
    const double p_t = state.p_t;
    const double p_r = state.p_r;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;
    const double r = state.r;
    const double theta = state.theta;
    const double r2 = r*r;
    const double a2 = a*a;
    const double sin_theta = std::sin(theta);
    const double cos_theta = std::cos(theta);
    const double sin2_theta = sin_theta * sin_theta;
    const double cos2_theta = cos_theta * cos_theta;

    if (state.p_phi == 0.0) {
        // for polar observer
        const double Sigma = r2 + a2*cos2_theta;
        const double Delta = r2 - 2*M*r +a2;
        const double Acal = (r2 +a2)*(r2 +a2) -a2*Delta*sin2_theta;

        const double H_reduced = 1/(2*Sigma) * (-Acal / Delta * p_t*p_t + Delta * p_r * p_r + p_theta * p_theta);

        return H_reduced;
    }

    const auto inv = Kerr_inverse_metric(r, theta, params);
    
    // Hamiltonian = 1/2 g^munu p_mu p_nu
    const double H = 0.5 * (inv.tt*p_t*p_t + 2*inv.tphi*p_t*p_phi + inv.rr*p_r*p_r + inv.thetatheta*p_theta*p_theta + inv.phiphi*p_phi*p_phi);
    return H;
}

double Kerr_Carter_Q(
    const PhaseState& state,
    const KerrParams& params
) {
    const double a = params.a;
    const double a2 = a*a;

    const double theta = state.theta;
    const double sin_theta = std::sin(theta);
    const double sin2_theta = sin_theta* sin_theta;
    const double cos_theta = std::cos(theta);
    const double cos2_theta = cos_theta * cos_theta;

    const double p_t = state.p_t;
    const double p_theta = state.p_theta;
    const double p_phi = state.p_phi;

        if (p_phi == 0.0) {
            const double Q_reduced = p_theta*p_theta - a2 * p_t*p_t*cos2_theta;
            return Q_reduced;
        }
    const double Q = p_theta*p_theta + (p_phi*p_phi/sin2_theta - a2 * p_t*p_t)*cos2_theta;
    return Q;
}

