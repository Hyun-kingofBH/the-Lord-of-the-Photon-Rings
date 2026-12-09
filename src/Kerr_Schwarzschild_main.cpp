//2026/12/08
#include "rk4.hpp"
#include "Kerr_params.hpp"
#include "Kerr_hamiltonian.hpp"
#include "Kerr_initial_condition.hpp"
#include "image_plane.hpp"
#include "ray_tracer.hpp"
#include "background.hpp"
#include "disc_common.hpp"
#include "Kerr_disc.hpp"
#include "Schwarzschild_hamiltonian.hpp"
#include "Schwarzschild_initial_condition.hpp"
#include "Schwarzschild_disc.hpp"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <array>
#include <fstream>
#include <vector>
#include <limits>
#include <string>
#include <sstream>
#include <chrono>

struct PixelRecord {
    int i = -1;
    int j = -1;
    double A = std::numeric_limits<double>::quiet_NaN();
    double B = std::numeric_limits<double>::quiet_NaN();
    int reason = -1;
    bool disk_hit = false;    
    double t_final = std::numeric_limits<double>::quiet_NaN();
    double r_final = std::numeric_limits<double>::quiet_NaN();
    double theta_final = std::numeric_limits<double>::quiet_NaN();
    double phi_final = std::numeric_limits<double>::quiet_NaN();
    double r_min = std::numeric_limits<double>::quiet_NaN();
    double r_hit = std::numeric_limits<double>::quiet_NaN();
    double g_factor = std::numeric_limits<double>::quiet_NaN();
    double I_em = std::numeric_limits<double>::quiet_NaN();
    double I_obs = std::numeric_limits<double>::quiet_NaN();
    int step_count = -1;
    double pt_initial = std::numeric_limits<double>::quiet_NaN();
    double pr_initial = std::numeric_limits<double>::quiet_NaN();
    double ptheta_initial = std::numeric_limits<double>::quiet_NaN();
    double pphi_initial = std::numeric_limits<double>::quiet_NaN();
    double pt_final = std::numeric_limits<double>::quiet_NaN();
    double pr_final = std::numeric_limits<double>::quiet_NaN();
    double ptheta_final = std::numeric_limits<double>::quiet_NaN();
    double pphi_final = std::numeric_limits<double>::quiet_NaN();
};

inline std::ostream& operator<<(std::ostream& os, const PixelRecord& record) {
    return os << record.i << "," << record.j << "," << record.A << "," << record.B 
    << "," << record.reason << "," << record.disk_hit 
    << "," << record.t_final << "," << record.r_final << "," << record.theta_final << "," << record.phi_final
    << "," << record.r_min << "," << record.r_hit
    << "," << record.g_factor << "," << record.I_em << "," << record.I_obs
    << "," << record.step_count
    << "," << record.pt_initial << "," << record.pr_initial << "," << record.ptheta_initial << "," << record.pphi_initial
    << "," << record.pt_final << "," << record.pr_final << "," << record.ptheta_final << "," << record.pphi_final;
}

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: executable <i_deg>\n";
        return 1;
    }
    const int i_deg = std::stoi(argv[1]);

    const double mass = 1.0;
    const double spin = 0.0;
    const double rot_sign = 1.0;
    const double pi = std::numbers::pi;
    const KerrParams params_kerr{mass, spin}; //Kerr
    const SchwarzschildParams params_schwarz{mass}; //Schwarzschild
    
    const auto rhs_kerr = [&params_kerr](const PhaseState& state) {
        return Kerr_RHS(state, params_kerr);
    };

    const auto rhs_schwarz = [&params_schwarz](const PhaseState& state) {
        return Schwarzschild_RHS(state, params_schwarz);
    };

    //initial values
    const double r_initial = 100.0;
    const double dlambda = 1e-3;//0.01;


    ObserverConfig observer{}; // setup an observer
    observer.r_obs = r_initial;
    observer.theta_obs = i_deg * pi / 180.0;
    observer.phi_obs = 0.0; 

    ImagePlane image_plane{};
    image_plane.half_extent_A = 0.18;
    image_plane.half_extent_B = 0.18;
    image_plane.N_height = 200;
    image_plane.N_width = 200;

    const int width = image_plane.N_width;
    const int height = image_plane.N_height;
    const int n_pixels = width * height;

    std::vector<PixelRecord> kerr_records(n_pixels);
    std::vector<PixelRecord> schwarz_records(n_pixels);

    TraceConfig config_kerr{};
    config_kerr.dlambda = dlambda;
    config_kerr.enable_disc = true;

    // for Kerr capture condition
    const double r_ISCO = Kerr_isco_radius(params_kerr, rot_sign);
    config_kerr.r_ISCO = r_ISCO;

    // const double r_plus =
    //     params_kerr.mass
    //     + std::sqrt(params_kerr.mass*params_kerr.mass - params_kerr.a*params_kerr.a);

    config_kerr.r_capture = 2.95 * params_kerr.mass;
    config_kerr.r_outer = 15.0;

    //To generate plain BH and disc image if there was no gravity
    TraceConfig config_schwarz{};
    config_schwarz.dlambda = dlambda;
    config_schwarz.r_capture = 2.95 * params_schwarz.mass;
    config_schwarz.enable_disc = true;
    config_schwarz.r_ISCO = 6.0 * params_schwarz.mass;
    config_schwarz.r_outer = config_kerr.r_outer;

    //round
    //const int spin_label = static_cast<int>(std::lround(spin * 10.0));
    const int inclination_deg = static_cast<int>(std::lround(observer.theta_obs * 180.0 / pi));

    std::ostringstream tag;
    tag << std::setfill('0')
        << "N" << std::setw(3) << width
        << "_i" << std::setw(2) << inclination_deg;

    const std::string suffix = tag.str() + ".csv";

    const std::string Kerr_filename =
        "data/Comparison/Kerr_nonzerophi_" + suffix;
    const std::string Schwarz_filename =
        "data/Comparison/Schwarzschild_nonzerophi_" + suffix;

    std::ofstream kerr_output(Kerr_filename);
    std::ofstream schwarz_output(Schwarz_filename);

    if (!kerr_output || !schwarz_output) {
        std::cerr << "Failed to open output file.\n";
        return 1;
        }
    kerr_output << "i,j,A,B,reason,disk_hit,t_final,r_final,theta_final,phi_final,"
     << "r_min,r_hit,g_factor,I_em,I_obs,step_count,"
     << "pt_initial,pr_initial,ptheta_initial,pphi_initial,"
     << "pt_final,pr_final,ptheta_final,pphi_final\n";

    schwarz_output << "i,j,A,B,reason,disk_hit,t_final,r_final,theta_final,phi_final,"
     << "r_min,r_hit,g_factor,I_em,I_obs,step_count,"
     << "pt_initial,pr_initial,ptheta_initial,pphi_initial,"
     << "pt_final,pr_final,ptheta_final,pphi_final\n";
    
    kerr_output << std::scientific << std::setprecision(16);
    schwarz_output << std::scientific << std::setprecision(16);

    const auto trace_start = std::chrono::steady_clock::now();

    #pragma omp parallel for schedule(dynamic, 1)
    for (int j=0; j < image_plane.N_height; ++j) {
        for (int i=0; i < image_plane.N_width; ++i) {
            const int pixel = j * width + i; //this tells the pixel coordinate (jth row, ith column)

            const ScreenCoordinate screen = image_plane_pixel_center(i, j, image_plane);
            
            PixelRecord& kerr_record = kerr_records[pixel];
            PixelRecord& schwarz_record = schwarz_records[pixel];

            kerr_record.i = i;
            kerr_record.j = j;
            kerr_record.A = screen.A;
            kerr_record.B = screen.B;

            schwarz_record.i = i;
            schwarz_record.j = j;
            schwarz_record.A = screen.A;
            schwarz_record.B = screen.B;

            const PhaseState initial_state_kerr = initialize_kerr_ray(screen.A, screen.B, observer, params_kerr);
            const PhaseState initial_state_schwarz = initialize_schwarzschild_ray(
                    screen.A, screen.B, observer, params_schwarz
                );

            kerr_record.pt_initial = initial_state_kerr.p_t;
            kerr_record.pr_initial = initial_state_kerr.p_r;
            kerr_record.ptheta_initial = initial_state_kerr.p_theta;
            kerr_record.pphi_initial = initial_state_kerr.p_phi;

            schwarz_record.pt_initial = initial_state_schwarz.p_t;
            schwarz_record.pr_initial = initial_state_schwarz.p_r;
            schwarz_record.ptheta_initial = initial_state_schwarz.p_theta;
            schwarz_record.pphi_initial = initial_state_schwarz.p_phi;
            
            //Remove const for result and result_nograv to update their g_factors
            TraceResult result_kerr = trace_single_ray(initial_state_kerr, config_kerr, rhs_kerr);    
            TraceResult result_schwarz = trace_single_ray(initial_state_schwarz, config_schwarz, rhs_schwarz);
            
            kerr_record.reason = static_cast<int>(result_kerr.reason);
            schwarz_record.reason = static_cast<int>(result_schwarz.reason);

            const double intensity_back = 0.2;
            double intensity_kerr = std::numeric_limits<double>::quiet_NaN();
            double intensity_schwarz = std::numeric_limits<double>::quiet_NaN();
            
            if (result_kerr.reason == TerminationReason::DiscHit) {
                result_kerr.g_factor = Kerr_g_factor(
                    initial_state_kerr,
                    result_kerr.final_state,
                    params_kerr,
                    rot_sign
                );

                kerr_record.disk_hit = true;
                kerr_record.r_hit = result_kerr.final_state.r;
            }

            kerr_record.t_final = result_kerr.final_state.t;
            kerr_record.r_final = result_kerr.final_state.r;
            kerr_record.theta_final = result_kerr.final_state.theta;
            kerr_record.phi_final = result_kerr.final_state.phi;
            kerr_record.r_min = result_kerr.r_min;

            kerr_record.pt_final = result_kerr.final_state.p_t;
            kerr_record.pr_final = result_kerr.final_state.p_r;
            kerr_record.ptheta_final = result_kerr.final_state.p_theta;
            kerr_record.pphi_final = result_kerr.final_state.p_phi;

            kerr_record.step_count = result_kerr.step_count;


            if (result_kerr.reason == TerminationReason::Captured) {
                intensity_kerr = 0.0;
            }
            
            else if (result_kerr.reason == TerminationReason::Escaped) {
                intensity_kerr = intensity_back;
                //std::cout << ". ";
            }

            else if (result_kerr.reason == TerminationReason::DiscHit  && result_kerr.g_factor.has_value()) {
                const double intensity_disk_kerr = Disc_intensity(result_kerr.final_state);
                
                kerr_record.I_em = intensity_disk_kerr;

                const double g_kerr = *result_kerr.g_factor;
                const double g_kerr4 = g_kerr * g_kerr * g_kerr * g_kerr;

                intensity_kerr = g_kerr4 * intensity_disk_kerr;

                kerr_record.g_factor = g_kerr;
                //std::cout << " * ";
            }

            else {
                std::cout << "Maxsteps or Phi limit are reached in Kerr i=" << i << ", j=" << j;
            }

            kerr_record.I_obs = intensity_kerr;


            if (result_schwarz.reason == TerminationReason::DiscHit) {
                result_schwarz.g_factor = Schwarzschild_g_factor(
                    initial_state_schwarz,
                    result_schwarz.final_state,
                    params_schwarz,
                    rot_sign
                );

                schwarz_record.disk_hit = true;
                schwarz_record.r_hit = result_schwarz.final_state.r;
            }

            schwarz_record.t_final = result_schwarz.final_state.t;
            schwarz_record.r_final = result_schwarz.final_state.r;
            schwarz_record.theta_final = result_schwarz.final_state.theta;
            schwarz_record.phi_final = result_schwarz.final_state.phi;
            schwarz_record.r_min = result_schwarz.r_min;

            schwarz_record.pt_final = result_schwarz.final_state.p_t;
            schwarz_record.pr_final = result_schwarz.final_state.p_r;
            schwarz_record.ptheta_final = result_schwarz.final_state.p_theta;
            schwarz_record.pphi_final = result_schwarz.final_state.p_phi;

            schwarz_record.step_count = result_schwarz.step_count;


            if (result_schwarz.reason == TerminationReason::Captured) {
                intensity_schwarz = 0.0;
            }
            
            else if (result_schwarz.reason == TerminationReason::Escaped) {
                intensity_schwarz = intensity_back;
                //std::cout << ". ";
            }

            else if (result_schwarz.reason == TerminationReason::DiscHit  && result_schwarz.g_factor.has_value()) {
                const double intensity_disk_schwarz = Disc_intensity(result_schwarz.final_state);
                
                schwarz_record.I_em = intensity_disk_schwarz;

                const double g_schwarz = *result_schwarz.g_factor;
                const double g_schwarz4 = g_schwarz * g_schwarz * g_schwarz * g_schwarz;

                intensity_schwarz = g_schwarz4 * intensity_disk_schwarz;

                schwarz_record.g_factor = g_schwarz;
                //std::cout << " * ";
            }

            else {
                std::cout << "Maxsteps or Phi limit are reached in Schwarzschild i=" << i << ", j=" << j;
            }

            schwarz_record.I_obs = intensity_schwarz;

        }

        // Checking brief progress
        if (j % 10 == 0) {
            #pragma omp critical
            {
                std::cerr << "Finished row j=" << j << '\n';
            }
        }
    }

    for (int j = 0; j < height; ++j) {
        for (int i = 0; i < width; ++i) {
            const int pixel = j * width + i;

            kerr_output << kerr_records[pixel] << "\n";
            schwarz_output << schwarz_records[pixel] << "\n";
            }
        }

    const auto trace_end = std::chrono::steady_clock::now();
    const double elapsed_seconds = std::chrono::duration<double>(trace_end - trace_start).count();
    std::cerr << "Code Runtime: " << elapsed_seconds << " s\n";

    kerr_output.close();
    schwarz_output.close();
    
    std::cout << "Loop Iteration finished successfully." ;
    
    return 0;
}