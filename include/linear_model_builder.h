#ifndef __LINEAR_MODEL_BUILDER_H__
#define __LINEAR_MODEL_BUILDER_H__

#include <iosfwd>
#include <string>
#include <tuple>
#include <Eigen/Dense>

// Template function to write a matrix to a file
template <typename MatrixType>
void write_matrix(
    std::ostream& file,
    const std::string& name,
    const MatrixType& matrix)
{
    file << name;
    for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
        for (Eigen::Index column = 0; column < matrix.cols(); ++column) {
            file << ',' << matrix(row, column);
        }
    }
    file << '\n';
}

// Function declaration
std::tuple<
    Eigen::Matrix3d,
    Eigen::Matrix3d,
    Eigen::Vector3d,
    Eigen::Matrix3d,
    Eigen::Matrix<double, 3, 4>
> build_model();

#endif