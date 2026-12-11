#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <Eigen/Dense>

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

std::tuple<
    Eigen::Matrix3d,
    Eigen::Matrix3d,
    Eigen::Vector3d,
    Eigen::Matrix3d,
    Eigen::Matrix<double, 3, 4>
> build_model()
{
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

    const double t_cold = 2.0;
    const double t_hot = 40.0;
    const double t_b = 20.0;
    const double t_amb = 5.0;
    const double u1 = 1.0;
    const double u2 = 1.0;
    const double u3 = 1.0;

    Eigen::Matrix3d A;
    A << -(c1 * u1 + c4 * u3) / c_cold, c4 * u3 / c_cold, 0.0,
        c4 * u3 / c_hot, (-c2 * u2 - c4 * u3 + b1 * u3) / c_hot,
        c2 * u2 / c_hot,
        0.0, c2 * u2 / c_building, (-c2 * u2 - c3) / c_building;

    Eigen::Matrix3d B_u;
    B_u << c1 * (t_amb - t_cold) / c_cold, 0.0,
        (c4 * (t_hot - t_cold) - c5) / c_cold,
        0.0, c2 * (t_b - t_hot) / c_hot,
        (-c4 * (t_hot - t_cold) + c5 + b0 + b1 * (t_hot - t_amb)) / c_hot,
        0.0, c2 * (t_hot - t_b) / c_building, 0.0;

    Eigen::Vector3d B_d;
    B_d << 0.0, 0.0, -1.0 / c_building;

    const Eigen::Matrix3d C = Eigen::Matrix3d::Identity();
    const Eigen::Matrix<double, 3, 4> D =
        Eigen::Matrix<double, 3, 4>::Zero();

    return {A, B_u, B_d, C, D};
}

int main(int argument_count, char* arguments[])
{
    if (argument_count != 2) {
        std::cerr << "Usage: linear_model_builder <output-file>\n";
        return 1;
    }

    const std::filesystem::path output_path(arguments[1]);
    std::filesystem::create_directories(output_path.parent_path());
    std::ofstream model_file(output_path);
    if (!model_file) {
        std::cerr << "Could not create linear model file: "
                  << output_path << '\n';
        return 1;
    }

    model_file << std::setprecision(17);

    auto [A, B_u, B_d, C, D] = build_model();
    write_matrix(model_file, "A", A);
    write_matrix(model_file, "B_u", B_u);
    write_matrix(model_file, "B_d", B_d);
    write_matrix(model_file, "C", C);
    write_matrix(model_file, "D", D);
    return 0;
}
