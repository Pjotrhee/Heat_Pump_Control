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
    const Vector3d& control_input,
    double disturbance_input,
    double time_step)
{
    return current_state;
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

        state = linear_simulate(
            A_d,
            B_u_d,
            B_d_d,
            state,
            control_input(time),
            disturbance_input(time));
    }
    // Print final state and simulation data file path
    cout << "Initial state: " << initial_state.transpose() << endl;
    cout << "Final state:   " << state.transpose() << endl;
    cout << "Simulation data written to " << csv_path.string() << endl;
}
