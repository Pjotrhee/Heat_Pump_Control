#include "heat_pump_simulator.h"

#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <Eigen/Dense>
using namespace Eigen;
using namespace std;

//Linear simulator function
Vector3d linear_simulate(
    const Matrix3d& A_d,
    const Matrix3d& B_u_d,
    const Vector3d& B_d_d,
    const Vector3d& current_state,
    const Vector3d& control_input,
    double disturbance_input)
{
    return A_d * current_state
        + B_u_d * control_input
        + B_d_d * disturbance_input;
}

//Nonlinear simulator function
Vector3d nonlinear_simulate(
    const Vector3d& current_state,
    const Vector3d& control_deviation,
    double disturbance_input,
    double time_step)
{
    // Reference temperatures and controls used by the linear model.
    const double t_cold_reference = 2.0;
    const double t_hot_reference = 40.0;
    const double t_b_reference = 20.0;
    const double u_1_reference = 285.0/434.0;
    const double u_2_reference = 15.0/32.0;
    const double u_3_reference = 75.0/217.0;

    const double x_1 = current_state[0] + t_cold_reference;
    const double x_2 = current_state[1] + t_hot_reference;
    const double x_3 = current_state[2] + t_b_reference;

    const double u_1 = control_deviation[0] + u_1_reference;
    const double u_2 = control_deviation[1] + u_2_reference;
    const double u_3 = control_deviation[2] + u_3_reference;
    const double d = disturbance_input;

    const double c1 = 600.0;
    const double c2 = 160.0;
    const double c3 = 100.0;
    const double c4 = 35.0;
    const double c5 = 4750.0;

    const double b0 = 500.0;
    const double b1 = 12.0;

    const double c_building = 5000000.0;
    const double c_cold = 5000.0;
    const double c_hot = 4000.0;

    const double t_amb = 5.0;

    const double Qexp  = u_3 * c4 * (x_2 - x_1);
    const double Qs    = u_3 * c5;
    const double Pel = u_3 * (b0 + b1 * (x_2 - t_amb));

    const double next_x_1 = x_1 + time_step * ((c1*u_1*(t_amb - x_1) + Qexp - Qs)/c_cold);
    const double next_x_2 = x_2 + time_step * ((c2*u_2*(x_3 - x_2) + Qs + Pel - Qexp)/c_hot);
    const double next_x_3 = x_3 + time_step * ((c2*u_2*(x_2 - x_3) + c3*(t_amb - x_3) - d)/c_building);

    Eigen::Vector3d next_state;
    next_state << next_x_1 - t_cold_reference,
        next_x_2 - t_hot_reference,
        next_x_3 - t_b_reference;

    return next_state;
}

// Load linear model function
std::tuple<
    Eigen::Matrix3d,
    Eigen::Matrix3d,
    Eigen::Vector3d,
    Eigen::Matrix3d,
    Eigen::Matrix<double, 3, 4>,
    double
> load_linear_model(const filesystem::path& model_path)
{
    ifstream model_file(model_path);
    if (!model_file) {
        throw runtime_error("Could not open linear model file: " + model_path.string());
    }

    Matrix3d A;
    Matrix3d B_u;
    Vector3d B_d;
    Matrix3d C;
    Matrix<double, 3, 4> D;
    double time_step = 0.0;

    bool has_A_d = false;
    bool has_B_u_d = false;
    bool has_B_d_d = false;
    bool has_C = false;
    bool has_D = false;
    bool has_time_step = false;

    string line;
    while (getline(model_file, line)) {
        const size_t separator = line.find(',');
        const string name = line.substr(0, separator);

        if (name == "A_d") {
            read_matrix(line.substr(separator + 1), A);
            has_A_d = true;
        } else if (name == "B_u_d") {
            read_matrix(line.substr(separator + 1), B_u);
            has_B_u_d = true;
        } else if (name == "B_d_d") {
            read_matrix(line.substr(separator + 1), B_d);
            has_B_d_d = true;
        } else if (name == "C") {
            read_matrix(line.substr(separator + 1), C);
            has_C = true;
        } else if (name == "D") {
            read_matrix(line.substr(separator + 1), D);
            has_D = true;
        } else if (name == "time_step") {
            std::stringstream value_stream(line.substr(separator + 1));
            if (!(value_stream >> time_step) || time_step <= 0.0) {
                throw runtime_error("Invalid time step in linear model file");
            }
            has_time_step = true;
        } else {
            throw runtime_error("Unknown matrix in linear model file: " + name);
        }
    }

    if (!has_A_d || !has_B_u_d || !has_B_d_d || !has_C || !has_D || !has_time_step) {
        throw runtime_error("Linear model file is missing one or more required values");
    }

    return {A, B_u, B_d, C, D, time_step};
}

int main(){
    // Define model path
    const filesystem::path model_path =
        filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "linear_model.csv";

    // Load the model before creating the simulation output.
    auto [A_d, B_u_d, B_d_d, C, D, time_step] =
        load_linear_model(model_path);

    //Define simulation data output path and file
    const filesystem::path csv_path =
        filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    filesystem::create_directories(csv_path.parent_path());
    ofstream csv_file(csv_path);
    if (!csv_file) {
        throw runtime_error("Could not create CSV file: " + csv_path.string());
    }

    // Define simulation parameters
    const int number_of_steps = 300;

    //Define initial state
    Vector3d initial_state;
    initial_state << 0.0, 0.0, 0.0;

    //Define control and disturbance input functions
    const function<Vector3d(double)> control_input =
        [](double) { return Vector3d::Zero(); };

    const double disturbance_step_time = 5.0;
    const function<double(double)> disturbance_input =
        [disturbance_step_time](double time) {
            return time >= disturbance_step_time ? 50.0 : 0.0;
        };

    // Write CSV header and run simulation
    csv_file << "time,T_cold,T_hot,T_b\n";
    cout << endl << "Initial-condition response:" << endl;

    // Initialize state and run simulation loop
    Vector3d state = initial_state;
    for (int step = 0; step <= number_of_steps; ++step) {
        const double time = step * time_step;
        csv_file << fixed << setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        // state = linear_simulate(
        //     A_d,
        //     B_u_d,
        //     B_d_d,
        //     state,
        //     control_input(time),
        //     disturbance_input(time));
        state = nonlinear_simulate(
            state,
            control_input(time),
            disturbance_input(time),
            time_step);
    }
    // Print final state and simulation data file path
    cout << "Initial state: " << initial_state.transpose() << endl;
    cout << "Final state:   " << state.transpose() << endl;
    cout << "Simulation data written to " << csv_path.string() << endl;
}
