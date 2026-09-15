#include <iostream>
#include <vector>
#include <cmath>
#include <numbers>
#include <string_view>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <H5Cpp.h>
#include <cstdint>
#include <string>

const std::string OUTPUT_DIR = "/home/hyun/projects/BH-raytracer/data/Schwarzshild/";
const std::string CSV_NAME = "n_of_b_0910.csv";
const std::string CSV_PATH = OUTPUT_DIR + CSV_NAME;
const std::string HDF5_FILE_NAME =
    "schwarzschild_ultranearcrit_b_trajectories_0910.h5";

const std::string HDF5_FULL_PATH =
    OUTPUT_DIR + HDF5_FILE_NAME;

const double G = 1.0;
const double c = 1.0;
const double M = 1.0; // Normalized M
const double epsilon = 1e-9;
const int step_limit = 10000000;

// define new dataclass to record the termination reasons
enum class TerminationReason {
    Escaped, // 0 
    Captured, // 1
    ReachedPhiLimit, // 2
    MaxSteps // 3
};

std::string_view reason_to_string(TerminationReason reason) {
    switch (reason) {
        case TerminationReason::Escaped:
            return "Escaped";

        case TerminationReason::Captured:
            return "Captured";

        case TerminationReason::ReachedPhiLimit:
            return "ReachedPhiLimit";

        case TerminationReason::MaxSteps:
            return "MaxSteps";
    }

    return "Unknown";
}

// This source code is for simple photon trajectory calculation around a Schwarzshild BH
struct RayState {
    double phi; // azimuthal angle in radian
    double u; //u=1/r
    double v; // v = du/dphi (to change one second order ODE into a double 1st order ODEs)
    
    RayState operator+ (const RayState& other) const {
    RayState results;
    // Add appropriate variables in this structure
    // "other" RayState structure object will contain derivatives of each variables
    results.phi = this->phi+other.phi;
    results.u = this->u+other.u;
    results.v = this->v+other.v;
    return results;
    }
    RayState operator*(double scalar) const {
        return {phi * scalar, u * scalar, v * scalar};
    }
};    

RayState rhs(const RayState& prev) {

    RayState deriv;
    deriv.phi = 1; // dphi/dphi is always 1
    deriv.u = prev.v; // v =du/dphi
    deriv.v = -prev.u + 3.0* G * M * prev.u * prev.u / c / c; //dv/dphi
        
    return deriv;
}

//Runge-Kutta 4!
RayState rk4(const RayState& a, double dphi) {
    RayState k1 = rhs(a); // slope at a beggining point
    RayState k2 = rhs(a + k1 * (dphi*0.5)); //slope at the midpoint of the step using k1
    RayState k3 = rhs(a + k2 * (dphi *0.5)); //slope at the midpoitn of the step using k2
    RayState k4 = rhs(a + k3 * dphi); //slope at the end of the step using k3 for a full step
    return a + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dphi/6.0);
}

// This RayResult structure saves only the needed result data for each ray
struct RayResult {
    double phi_ini;
    double phi_fin;
    double n; // n = (phi_fin - phi_ini)/2pi
    
    double b; // impact parameter
    double r_min; // minimum radius from the origin(BH)
    
    double intensity;
    double redshift;
   
    int step_count;
    TerminationReason reason;

    // std::cout print overloading
    friend std::ostream& operator<<(std::ostream& os, const RayResult& res) {
        os << "======= Ray Simulation Result =======\n"
           << "  Initial Phi  : " << res.phi_ini << "\n"
           << "  Final Phi    : " << res.phi_fin << "\n"
           << "  n (turns)    : " << res.n << "\n"
           << "  Impact Param : " << res.b << "\n"
           << "  Min Radius   : " << res.r_min << "\n"
           << "  Intensity    : " << res.intensity << "\n"
           << "  Redshift     : " << res.redshift << "\n"
           << "  Step Count   : " << res.step_count << "\n"
           << "  Termination Reason  : " << reason_to_string(res.reason) << "\n"
           << "=====================================";
        return os;
    }
};

struct RayTrajectory {
    /* To save photon trajectory at each step & final result*/
    RayResult result;
    std::vector<RayState> states;
};

//This function fills the original vector if the pointer is given
RayResult trace_ray_impl(double b, std::vector<RayState>* path) {
    //initial values
    double u_ini = 0.0001; // initially tried u_ini = 0.01
    double phi_ini = std::asin(b * u_ini); // initial azimuthal angle in radian
    double v_ini = std::sqrt(1.0 / (b * b) - u_ini * u_ini
                         + 2.0 * G * M * u_ini * u_ini * u_ini / (c * c));
    double dphi = 0.0001;

    double pi = std::numbers::pi;
    double phi_end =  20 * pi;
    double u_horizon = 1/((2.0 * G * M) / (c*c) + epsilon);

    RayState state{phi_ini, u_ini, v_ini};
    RayResult result{};
    result.b = b;
    result.phi_ini = phi_ini;

    double u_max = u_ini;

        if (path != nullptr) {
        path->clear();
        path->push_back(state);  // initial state
    }

    while (state.phi <= phi_end 
        && result.step_count <= step_limit
        && state.u >= u_ini 
        && state.u <= u_horizon) {

        RayState next = rk4(state, dphi);
        result.step_count += 1;
        state = next;
        
        if (u_max < state.u) {
            u_max = state.u;
        }

        if (path != nullptr) {
            path->push_back(state); //append each state if pointer(path) is given
        }
    }

    // Testing escaping condition in advanced to fill RayResult - we want to save the last value (not last + 1's value)
    if (state.u < u_ini) {
        result.reason = TerminationReason::Escaped;
    }

    else if (state.u > u_horizon) {
        result.reason = TerminationReason::Captured;
    }

    else if (state.phi > phi_end) {
        result.reason = TerminationReason::ReachedPhiLimit;
    }

    else if (result.step_count > step_limit) {
        result.reason = TerminationReason::MaxSteps;
    }

    result.phi_fin = state.phi;
    result.n = (result.phi_fin - result.phi_ini)/(2 * pi); 
    result.r_min = 1.0 / u_max;

    return result;
}

RayResult trace_ray(double b) {
    /* 
    save only the result of each ray
    */
    return trace_ray_impl(b, nullptr);
    }

RayTrajectory trace_ray_for_trajectory(double b) {
    RayTrajectory trajectory{};
    trajectory.result = trace_ray_impl(b, &trajectory.states);
    // states are automatically saved by the trace_ray_impl function
    return trajectory;
}

std::vector<double> linspace(double start, double end, int count) {
    /* 
    *define a linspace function as python's np.linspace  
    */
    std::vector<double> values;
    values.reserve(count); //securing the expected memory in advanced

    double step = (end - start) / static_cast<double>(count-1); //force to divide real numbers
    
    for (int i = 0 ; i < count ; ++i) {
        values.push_back(start + i * step);
    }
    return values;
}

void write_csv_row(std::ofstream& file, const RayResult& result) {
    file << std::setprecision(17) //secure the maximum precision as possible for double numbers
         << result.b << ","
         << result.n << ","
         << result.r_min << ","
         << result.step_count << ","
         << reason_to_string(result.reason) << "\n";
}

void write_double_dataset(
    H5::Group& group,
    const std::string& name,
    const std::vector<double>& data 
){
    /*
    Write a vector<double> as a dataset labeled with its name
    */
    hsize_t dims[1] = {static_cast<hsize_t>(data.size())};

    H5::DataSpace space(1, dims);
    H5::DataSet dataset = group.createDataSet(
        name,
        H5::PredType::NATIVE_DOUBLE,
        space
    );

    dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE);
}

void write_int_dataset(
    H5::Group& group,
    const std::string& name,
    const std::vector<int>& data
){
    hsize_t dims[1] = {
        static_cast<hsize_t>(data.size())
    };

    H5::DataSpace space(1, dims);
    H5::DataSet dataset = group.createDataSet(
        name,
        H5::PredType::NATIVE_INT,
        space
    );

    dataset.write(data.data(), H5::PredType::NATIVE_INT);
}

void write_uint64_dataset(
    H5::Group& group,
    const std::string& name,
    const std::vector<std::uint64_t>& data
){
    hsize_t dims[1] = {
        static_cast<hsize_t>(data.size())
    };

    H5::DataSpace space(1, dims);

    H5::DataSet dataset = group.createDataSet(
        name,
        H5::PredType::NATIVE_UINT64,
        space
    );

    dataset.write(data.data(), H5::PredType::NATIVE_UINT64);
}

void write_string_attribute(
    H5::Group& group,
    const std::string& name,
    const std::string& value
){
    /*
    Writing string-like information for the attribute
    */
    H5::DataSpace scalar_space(H5S_SCALAR);

    H5::StrType string_type(
        H5::PredType::C_S1,
        value.size()
    );

    H5::Attribute attribute = group.createAttribute(
        name,
        string_type,
        scalar_space
    );

    attribute.write(string_type, value);
}

void write_trajectory_hdf5(
    const std::string& filename,
    const std::vector<RayResult>& results,
    const std::vector<std::uint64_t>& path_offset,
    const std::vector<double>& all_phi,
    const std::vector<double>& all_u,
    const std::vector<double>& all_v
){
    H5::H5File file(filename, H5F_ACC_TRUNC);

    H5::Group rays_group = file.createGroup("/rays");
    H5::Group trajectory_group = file.createGroup("/trajectory");
    H5::Group metadata_group = file.createGroup("/metadata");

    std::vector<double> ray_b; //impact parameter
    std::vector<double> ray_n; //number of turns
    std::vector<double> ray_r_min; //minimum radial position
    std::vector<int> ray_step_count; //steps
    std::vector<int> ray_reason; //iteration excaping reason

    ray_b.reserve(results.size());
    ray_n.reserve(results.size());
    ray_r_min.reserve(results.size());
    ray_step_count.reserve(results.size());
    ray_reason.reserve(results.size());

    for (const RayResult& result : results){
        ray_b.push_back(result.b);
        ray_n.push_back(result.n);
        ray_r_min.push_back(result.r_min);
        ray_step_count.push_back(result.step_count);

        ray_reason.push_back(static_cast<int>(result.reason));
    }

    //from rays group
    write_double_dataset(rays_group, "b", ray_b);
    write_double_dataset(rays_group, "n", ray_n);
    write_double_dataset(rays_group, "r_min", ray_r_min);
    write_int_dataset(rays_group, "step_count", ray_step_count);
    write_int_dataset(rays_group, "termination_reason", ray_reason);
    write_uint64_dataset(rays_group, "path_offset", path_offset);

    //from trajectory group
    write_double_dataset(trajectory_group, "phi", all_phi);
    write_double_dataset(trajectory_group, "u", all_u);
    write_double_dataset(trajectory_group, "v", all_v);

    //metadata
    write_string_attribute(metadata_group, "metric", "Schwarzschild");
    write_string_attribute(metadata_group, "units", "G = c = M = 1");
    write_string_attribute(metadata_group, "integrator", "RK4");
    write_string_attribute(
        metadata_group,
        "termination_reason_codes",
        "0=Escaped, 1=Captured, 2=ReachedPhiLimit, 3=MaxSteps"
    );
}

int main() {
    std::cout << "Black-hole ray tracer: setup works!" << '\n';
    int N_ray = 100;
    std::vector<double> b_array = linspace(5.195, 5.199, N_ray);
    std::vector<RayResult> results;
    results.reserve(N_ray);
    
    std::vector<std::uint64_t> path_offset;
    path_offset.reserve(N_ray+1);
    // M_ray + 1 because it starts from 0 and ends with the last row number(to know the last ray's own length easily)
    path_offset.push_back(0);

    // All variable-length paths concatenated into these arrays
    std::vector<double> all_phi;
    std::vector<double> all_u;
    std::vector<double> all_v;

    for (int i ; i<N_ray ; i++) {
        double b = b_array[i];

        RayTrajectory traj = trace_ray_for_trajectory(b);
        
        results.push_back(traj.result);

        for (const RayState& state : traj.states) {
            all_phi.push_back(state.phi);
            all_u.push_back(state.u);
            all_v.push_back(state.v);
        }

        //Save path_offset (0, 0+len(ray1), ..., sum(every rays' length)-> last index of the entire data)
        path_offset.push_back(static_cast<std::uint64_t>(all_phi.size()));
        // note that the phis of each ray is kept accumulated within all_phi
    }

    std::cout << "Stored " << results.size() << " rays and "
              << all_phi.size() << " total trajectory samples.\n";

    write_trajectory_hdf5(HDF5_FULL_PATH, results, path_offset, all_phi, all_u, all_v);
    
    std::cout << "HDF5 file saved to: " << HDF5_FULL_PATH << '\n';

/*
void write_trajectory_hdf5(
    const std::string& filename,
    const std::vector<RayResult>& results,
    const std::vector<std::uint64_t>& path_offset,
    const std::vector<double>& all_phi,
    const std::vector<double>& all_u,
    const std::vector<double>& all_v
)
*/
    

/*  csv saving for n(b) plot
    std::cout << "Black-hole ray tracer: n(b) scan starts." << '\n';

    std::vector<double> b_array_loose = linspace(1, 10, 10001);
    std::vector<double> b_array_fine = linspace(5.1,5.3, 100001);

    std::vector<double> b_array;
    b_array.reserve(b_array_loose.size() + b_array_fine.size());
    // simply obtained by the set_union since both vectors are already sorted increasingly
    std::set_union(b_array_loose.begin(), b_array_loose.end(),
                   b_array_fine.begin(),  b_array_fine.end(),
                   std::back_inserter(b_array));

    std::ofstream csv_file(FULL_PATH);
    csv_file << "b,n,r_min,step_count,reason\n";

    for (double b: b_array) {
        RayResult result = trace_ray(b);

        write_csv_row(csv_file, result);
        std::cout << "b = " << b
                  << ", n = " << result.n
                  << ", " << reason_to_string(result.reason)
                  << '\n';
    }

    csv_file.close();

    std::cout << "Calculation Finished" << std::endl;
    std::cout << "The data is saved in the following file: " << FULL_PATH << std::endl;
*/


    return 0;
}