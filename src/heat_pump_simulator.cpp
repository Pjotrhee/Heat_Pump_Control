#include "heat_pump_simulator.h"

#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>

#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>

LinearModel build_linear_model(
    const PhysicalParameters& parameters,
    double time_step)
{
    Eigen::Matrix3d A;
    A << -(parameters.c1 * parameters.u1_reference
           + parameters.c4 * parameters.u3_reference) / parameters.c_cold,
        parameters.c4 * parameters.u3_reference / parameters.c_cold, 0.0,
        parameters.c4 * parameters.u3_reference / parameters.c_hot,
        (-parameters.c2 * parameters.u2_reference
         - parameters.c4 * parameters.u3_reference
         + parameters.b1 * parameters.u3_reference) / parameters.c_hot,
        parameters.c2 * parameters.u2_reference / parameters.c_hot,
        0.0,
        parameters.c2 * parameters.u2_reference / parameters.c_building,
        (-parameters.c2 * parameters.u2_reference - parameters.c3)
            / parameters.c_building;

    Eigen::Matrix3d B_u;
    B_u << parameters.c1
                * (parameters.t_ambient - parameters.t_cold_reference)
                / parameters.c_cold,
        0.0,
        (parameters.c4
             * (parameters.t_hot_reference - parameters.t_cold_reference)
         - parameters.c5) / parameters.c_cold,
        0.0,
        parameters.c2
            * (parameters.t_b_reference - parameters.t_hot_reference)
            / parameters.c_hot,
        (-parameters.c4
             * (parameters.t_hot_reference - parameters.t_cold_reference)
         + parameters.c5 + parameters.b0
         + parameters.b1 * (parameters.t_hot_reference - parameters.t_ambient))
            / parameters.c_hot,
        0.0,
        parameters.c2
            * (parameters.t_hot_reference - parameters.t_b_reference)
            / parameters.c_building,
        0.0;

    Eigen::Vector3d B_d;
    B_d << 0.0, 0.0, -1.0 / parameters.c_building;

    LinearModel model;
    model.A_d = (time_step * A).exp();

    Eigen::Matrix<double, 6, 6> augmented_B_u =
        Eigen::Matrix<double, 6, 6>::Zero();
    augmented_B_u.block<3, 3>(0, 0) = A;
    augmented_B_u.block<3, 3>(0, 3) = B_u;
    const Eigen::Matrix<double, 6, 6> discrete_B_u =
        (time_step * augmented_B_u).exp();
    model.B_u_d = discrete_B_u.block<3, 3>(0, 3);

    Eigen::Matrix<double, 4, 4> augmented_B_d =
        Eigen::Matrix<double, 4, 4>::Zero();
    augmented_B_d.block<3, 3>(0, 0) = A;
    augmented_B_d.block<3, 1>(0, 3) = B_d;
    const Eigen::Matrix<double, 4, 4> discrete_B_d =
        (time_step * augmented_B_d).exp();
    model.B_d_d = discrete_B_d.block<3, 1>(0, 3);

    model.C = Eigen::Matrix3d::Identity();
    model.D = Eigen::Matrix<double, 3, 4>::Zero();

    return model;
}

Eigen::Vector3d linear_simulate(
    const LinearModel& model,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance)
{
    return model.A_d * current_state
        + model.B_u_d * control_deviation
        + model.B_d_d * disturbance;
}

Eigen::Vector3d nonlinear_simulate(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance,
    double time_step)
{
    const double t_cold = current_state[0] + parameters.t_cold_reference;
    const double t_hot = current_state[1] + parameters.t_hot_reference;
    const double t_b = current_state[2] + parameters.t_b_reference;

    const double u1 = control_deviation[0] + parameters.u1_reference;
    const double u2 = control_deviation[1] + parameters.u2_reference;
    const double u3 = control_deviation[2] + parameters.u3_reference;

    const double q_exp = u3 * parameters.c4 * (t_hot - t_cold);
    const double q_s = u3 * parameters.c5;
    const double p_el =
        u3 * (parameters.b0 + parameters.b1 * (t_hot - parameters.t_ambient));

    const double next_t_cold = t_cold + time_step
        * (parameters.c1 * u1 * (parameters.t_ambient - t_cold)
           + q_exp - q_s) / parameters.c_cold;
    const double next_t_hot = t_hot + time_step
        * (parameters.c2 * u2 * (t_b - t_hot)
           + q_s + p_el - q_exp) / parameters.c_hot;
    const double next_t_b = t_b + time_step
        * (parameters.c2 * u2 * (t_hot - t_b)
           + parameters.c3 * (parameters.t_ambient - t_b) - disturbance)
            / parameters.c_building;

    return {
        next_t_cold - parameters.t_cold_reference,
        next_t_hot - parameters.t_hot_reference,
        next_t_b - parameters.t_b_reference
    };
}

Eigen::Matrix3d lqr_gain(
    const LinearModel& model,
    const Eigen::Matrix3d& Q,
    const Eigen::Matrix3d& R
)
{
    // Solve the continuous-time algebraic Riccati equation (CARE)
    Eigen::Matrix3d P = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d A = model.A_d;
    Eigen::Matrix3d B = model.B_u_d;

    // Iterative solution to CARE using the Kleinman algorithm
    const int max_iterations = 1000;
    const double tolerance = 1e-9;
    for (int i = 0; i < max_iterations; ++i) {
        Eigen::Matrix3d K = R.inverse() * B.transpose() * P;
        Eigen::Matrix3d A_cl = A - B * K;
        Eigen::Matrix3d P_next = A_cl.transpose() * P * A_cl + Q + K.transpose() * R * K;

        if ((P_next - P).norm() < tolerance) {
            break;
        }
        P = P_next;
    }

    // Compute the optimal gain matrix K
    Eigen::Matrix3d K_optimal = R.inverse() * B.transpose() * P;
    return K_optimal;
};

Eigen::Vector3d lqr_control(
    const LinearModel& model,
    const Eigen::Vector3d& current_state,
    const Eigen::Matrix3d& K_optimal
)
{
    // Compute the control input
    Eigen::Vector3d control_input = -K_optimal * current_state;

    return control_input;
};

int main()
{
    const PhysicalParameters parameters;
    const double time_step = 0.1;
    const int number_of_steps = 300;
    const bool use_nonlinear_model = true;
    const LinearModel linear_model = build_linear_model(parameters, time_step);

    const Eigen::Vector3d initial_state = Eigen::Vector3d::Zero();
    const std::function<Eigen::Vector3d(double)> control_deviation =
        [](double) { return Eigen::Vector3d::Zero(); };
    const std::function<double(double)> disturbance =
        [](double time) { return time >= 5.0 ? 50.0 : 0.0; };

    const std::filesystem::path csv_path =
        std::filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    std::filesystem::create_directories(csv_path.parent_path());
    std::ofstream csv_file(csv_path);
    if (!csv_file) {
        throw std::runtime_error("Could not create CSV file: " + csv_path.string());
    }

    csv_file << "time,T_cold,T_hot,T_b\n";
    Eigen::Vector3d state = initial_state;

    for (int step = 0; step <= number_of_steps; ++step) {
        const double time = step * time_step;
        csv_file << std::fixed << std::setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        if (use_nonlinear_model) {
            state = nonlinear_simulate(
                parameters, state, control_deviation(time), disturbance(time), time_step);
        } else {
            state = linear_simulate(
                linear_model, state, control_deviation(time), disturbance(time));
        }
    }

    std::cout << "Initial state: " << initial_state.transpose() << '\n';
    std::cout << "Final state:   " << state.transpose() << '\n';
    std::cout << "Simulation data written to " << csv_path.string() << '\n';
    return 0;
}
