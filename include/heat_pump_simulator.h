#ifndef __HEAT_PUMP_SIMULATOR_H__
#define __HEAT_PUMP_SIMULATOR_H__

#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <Eigen/Dense>
#include <tuple>
using namespace Eigen;
using namespace std;

// Template function to write a matrix to a file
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

// Function declarations
Vector3d linear_simulate(
    const Matrix3d& A_d,
    const Matrix3d& B_u_d,
    const Vector3d& B_d_d,
    const Vector3d& current_state,
    const Vector3d& control_input,
    double disturbance_input);

Vector3d nonlinear_simulate(
    const Vector3d& current_state,
    const Vector3d& control_deviation,
    double disturbance_input,
    double time_step);


#endif