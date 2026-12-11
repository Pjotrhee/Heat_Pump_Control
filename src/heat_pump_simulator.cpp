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

template <typename MatrixType>
void read_matrix(
    const string& values,
    MatrixType& matrix)
{
    stringstream stream(values);
    string value;
    for (Index row = 0; row < matrix.rows(); ++row) {
        for (Index column = 0; column < matrix.cols(); ++column) {
            if (!getline(stream, value, ',') || !(stringstream(value) >> matrix(row, column))) {
                throw runtime_error("Invalid matrix data in linear model file");
            }
        }
    }
}


Vector3d simulate(
    const Matrix3d& A,
    const Matrix3d& B_u,
    const Vector3d& B_d,
    const Vector3d& current_state,
    const Vector3d& control_input,
    double disturbance_input,
    double time_step)
{
    return current_state
        + time_step * (A * current_state + B_u * control_input
                       + B_d * disturbance_input);
}


int main(){
    const filesystem::path model_path =
        filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "linear_model.csv";
    ifstream model_file(model_path);
    if (!model_file) {
        throw runtime_error("Could not open linear model file: " + model_path.string());
    }

    Matrix3d A;
    Matrix3d B_u;
    Vector3d B_d;
    Matrix3d C;
    Matrix<double, 3, 4> D;

    string line;
    while (getline(model_file, line)) {
        const size_t separator = line.find(',');
        const string name = line.substr(0, separator);

        if (name == "A") {
            read_matrix(line.substr(separator + 1), A);
        } else if (name == "B_u") {
            read_matrix(line.substr(separator + 1), B_u);
        } else if (name == "B_d") {
            read_matrix(line.substr(separator + 1), B_d);
        } else if (name == "C") {
            read_matrix(line.substr(separator + 1), C);
        } else if (name == "D") {
            read_matrix(line.substr(separator + 1), D);
        } else {
            throw runtime_error("Unknown matrix in linear model file: " + name);
        }
    }

    Vector3d initial_state;
    initial_state << 0.0, 0.0, 0.0;

    const double disturbance_step_time = 5.0;
    const filesystem::path csv_path =
        filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    error_code filesystem_error;
    filesystem::create_directories(csv_path.parent_path(), filesystem_error);
    if (filesystem_error) {
        throw runtime_error(
            "Could not create output directory: " +
            csv_path.parent_path().string() + " (" +
            filesystem_error.message() + ")");
    }

    const double time_step = 0.1;
    const int number_of_steps = 300;
    const function<Vector3d(double)> control_input =
        [](double) { return Vector3d::Zero(); };
    const function<double(double)> disturbance_input =
        [disturbance_step_time](double time) {
            return time >= disturbance_step_time ? 50.0 : 0.0;
        };

    ofstream csv_file(csv_path);
    if (!csv_file) {
        throw runtime_error("Could not create CSV file: " + csv_path.string());
    }

    csv_file << "time,T_cold,T_hot,T_b\n";
    cout << endl << "Initial-condition response:" << endl;

    Vector3d state = initial_state;
    for (int step = 0; step <= number_of_steps; ++step) {
        const double time = step * time_step;
        csv_file << fixed << setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        state = simulate(
            A,
            B_u,
            B_d,
            state,
            control_input(time),
            disturbance_input(time),
            time_step);
    }

    cout << "Initial state: " << initial_state.transpose() << endl;
    cout << "Final state:   " << state.transpose() << endl;
    cout << "Simulation data written to " << csv_path.string() << endl;
}
