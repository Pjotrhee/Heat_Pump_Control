#include "heat_pump_simulator.h"

#include <Eigen/Dense>
#include <OsqpEigen/OsqpEigen.h>
#include <unsupported/Eigen/MatrixFunctions>
#include <osqp.h>
#include <casadi/casadi.hpp>

#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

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
    const casadi::Function dynamics = nonlinear_dynamics(parameters, time_step);
    const casadi::DM state_dm(
        std::vector<double>{current_state[0], current_state[1], current_state[2]});
    const casadi::DM control_dm(std::vector<double>{
        control_deviation[0], control_deviation[1], control_deviation[2]});
    const casadi::DM disturbance_dm(disturbance);

    const casadi::DMVector result =
        dynamics(casadi::DMVector{state_dm, control_dm, disturbance_dm});
    const std::vector<double> next_state = result.at(0).nonzeros();

    Eigen::Vector3d next_state_eigen;
    next_state_eigen << next_state[0], next_state[1], next_state[2];
    return next_state_eigen;
}

CostMatrices cost_matrices_builder(
    const LinearModel& model,
    int horizon_N,
    const Weights& weights)
{
    if (horizon_N <= 0) {
        throw std::invalid_argument("Prediction horizon must be positive");
    }

    const PredictionMatrices prediction_matrices =
        prediction_matrices_builder(model, horizon_N);

    const Eigen::MatrixXd R_tilde =
        kron(Eigen::MatrixXd::Identity(horizon_N, horizon_N), weights.R);
    const Eigen::MatrixXd Q_tilde =
        kron(Eigen::MatrixXd::Identity(horizon_N, horizon_N), weights.Q);

    CostMatrices cost_matrices;
    const Eigen::Index state_dimension = model.A_d.rows();
    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index horizon_rows = state_dimension * horizon_N;
    const Eigen::Index horizon_columns = input_dimension * horizon_N;
    cost_matrices.H =
        prediction_matrices.S.bottomRows(horizon_rows).transpose()
        * Q_tilde
        * prediction_matrices.S.bottomRows(horizon_rows) + R_tilde;
    cost_matrices.h_pre =
        prediction_matrices.S.bottomRows(horizon_rows).transpose()
        * Q_tilde
        * prediction_matrices.T.bottomRows(horizon_rows);

    if (cost_matrices.H.rows() != horizon_columns
        || cost_matrices.H.cols() != horizon_columns
        || cost_matrices.h_pre.rows() != horizon_columns
        || cost_matrices.h_pre.cols() != state_dimension) {
        throw std::invalid_argument(
            "MPC weights have inconsistent dimensions");
    }
    return cost_matrices;
}

Eigen::MatrixXd kron(
    const Eigen::MatrixXd& A,
    const Eigen::MatrixXd& B)
{
    Eigen::MatrixXd result(A.rows() * B.rows(), A.cols() * B.cols());
    for (Eigen::Index i = 0; i < A.rows(); ++i) {
        for (Eigen::Index j = 0; j < A.cols(); ++j) {
            result.block(
                i * B.rows(), j * B.cols(), B.rows(), B.cols()) =
                A(i, j) * B;
        }
    }
    return result;
}

PredictionMatrices prediction_matrices_builder(
    const LinearModel& model,
    int horizon_N)
{
    if (horizon_N < 0) {
        throw std::invalid_argument("Prediction horizon must not be negative");
    }

    const Eigen::Index state_dimension = model.A_d.rows();
    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index horizon = static_cast<Eigen::Index>(horizon_N);

    PredictionMatrices matrices;
    matrices.T = Eigen::MatrixXd::Zero(
        state_dimension * (horizon + 1), state_dimension);
    matrices.S = Eigen::MatrixXd::Zero(
        state_dimension * (horizon + 1), input_dimension * horizon);

    std::vector<Eigen::MatrixXd> powers(
        static_cast<std::size_t>(horizon + 1));
    powers[0] = Eigen::MatrixXd::Identity(state_dimension, state_dimension);
    for (Eigen::Index power = 1; power <= horizon; ++power) {
        powers[static_cast<std::size_t>(power)] =
            powers[static_cast<std::size_t>(power - 1)] * model.A_d;
    }

    Eigen::MatrixXd A_power =
        Eigen::MatrixXd::Identity(state_dimension, state_dimension);
    for (Eigen::Index step = 0; step <= horizon; ++step) {
        matrices.T.block(
            step * state_dimension, 0, state_dimension, state_dimension) =
            A_power;

        if (step > 0) {
            for (Eigen::Index input_step = 0; input_step < step; ++input_step) {
                matrices.S.block(
                    step * state_dimension,
                    input_step * input_dimension,
                    state_dimension,
                    input_dimension) =
                    powers[static_cast<std::size_t>(
                        step - input_step - 1)]
                    * model.B_u_d;
            }
        }

        A_power *= model.A_d;
    }

    return matrices;
}

Eigen::Vector3d linear_mpc_step(
    const LinearModel& model,
    const Eigen::Vector3d& current_state,
    const CostMatrices& cost_matrices,
    int horizon_N)
{

    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index variable_count = input_dimension * horizon_N;

    Eigen::Matrix<c_float, Eigen::Dynamic, 1> gradient =
        cost_matrices.h_pre * current_state;
    const Eigen::SparseMatrix<double> hessian =
        cost_matrices.H.sparseView();

    OsqpEigen::Solver solver;
    solver.settings()->setVerbosity(false);
    solver.data()->setNumberOfVariables(variable_count);
    solver.data()->setNumberOfConstraints(0);
    solver.data()->setHessianMatrix(hessian);
    solver.data()->setGradient(gradient);

    if (!solver.initSolver()) {
        throw std::runtime_error("Could not initialize OSQP");
    }

    const OsqpEigen::ErrorExitFlag solve_result = solver.solveProblem();
    if (solve_result != OsqpEigen::ErrorExitFlag::NoError
        || solver.getStatus() != OsqpEigen::Status::Solved) {
        throw std::runtime_error("OSQP did not solve the MPC problem");
    }

    return solver.getSolution().head<3>();
}

Eigen::Matrix3d lqr_gain(
    const LinearModel& model,
    const Weights& weights)
{
    Eigen::Matrix3d P = Eigen::Matrix3d::Zero();
    const Eigen::Matrix3d A = model.A_d;
    const Eigen::Matrix3d B = model.B_u_d;

    const int max_iterations = 1000;
    const double tolerance = 1e-9;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const Eigen::Matrix3d K = weights.R.inverse() * B.transpose() * P;
        const Eigen::Matrix3d A_cl = A - B * K;
        const Eigen::Matrix3d P_next =
            A_cl.transpose() * P * A_cl + weights.Q + K.transpose() * weights.R * K;

        if ((P_next - P).norm() < tolerance) {
            break;
        }
        P = P_next;
    }

    return weights.R.inverse() * B.transpose() * P;
}


casadi::Function nonlinear_dynamics(
    const PhysicalParameters& parameters,
    double dt)
{
    // Symbolic state and control variables
    casadi::SX x = casadi::SX::sym("x", 3);
    casadi::SX u = casadi::SX::sym("u", 3);

    casadi::SX d = casadi::SX::sym("d");

    // Absolute temperatures
    casadi::SX t_cold = x(0) + parameters.t_cold_reference;
    casadi::SX t_hot = x(1) + parameters.t_hot_reference;
    casadi::SX t_b = x(2) + parameters.t_b_reference;

    // Absolute control inputs
    casadi::SX u1 = u(0) + parameters.u1_reference;
    casadi::SX u2 = u(1) + parameters.u2_reference;
    casadi::SX u3 = u(2) + parameters.u3_reference;

    // Heat flows and electrical power
    casadi::SX q_exp = u3 * parameters.c4 * (t_hot - t_cold);
    casadi::SX q_s = u3 * parameters.c5;

    casadi::SX p_el = u3 * (
        parameters.b0 +
        parameters.b1 * (t_hot - parameters.t_ambient)
    );

    // Next temperatures
    casadi::SX next_t_cold = t_cold + dt *
        (parameters.c1 * u1 * (parameters.t_ambient - t_cold)
        + q_exp - q_s) / parameters.c_cold;

    casadi::SX next_t_hot = t_hot + dt *
        (parameters.c2 * u2 * (t_b - t_hot)
        + q_s + p_el - q_exp) / parameters.c_hot;

    casadi::SX next_t_b = t_b + dt *
        (parameters.c2 * u2 * (t_hot - t_b)
        + parameters.c3 * (parameters.t_ambient - t_b) - d)
        / parameters.c_building;

        // Return state deviations
    casadi::SX x_next = casadi::SX::vertcat({
        next_t_cold - parameters.t_cold_reference,
        next_t_hot - parameters.t_hot_reference,
        next_t_b - parameters.t_b_reference
    });

    return casadi::Function(
        "dynamics",
        {x, u, d},
        {x_next}
    );
}

Eigen::Vector3d nonlinear_mpc_step(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const CostMatrices& cost_matrices,
    int horizon_N)
    {

    };

int main()
{
    const PhysicalParameters parameters;
    const double time_step = 0.1;
    const int number_of_steps = 30000;
    const bool use_nonlinear_model = true;
    const bool use_mpc_controller = true;
    const int prediction_horizon = 20;
    const LinearModel linear_model = build_linear_model(parameters, time_step);

    const Eigen::Vector3d initial_state = Eigen::Vector3d::Zero();

    const std::function<double(double)> disturbance =
        [](double time) { return time >= 50.0 ? 200.0 : 0.0; };

    const std::filesystem::path csv_path =
        std::filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    std::filesystem::create_directories(csv_path.parent_path());
    std::ofstream csv_file(csv_path);
    if (!csv_file) {
        throw std::runtime_error("Could not create CSV file: " + csv_path.string());
    }

    csv_file << "time,T_cold,T_hot,T_b\n";
    Eigen::Vector3d state = initial_state;

    const Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    const Weights weights{Q, R};

    const Eigen::Matrix3d K_optimal = lqr_gain(linear_model, weights);

    const CostMatrices mpc_cost_matrices =
        cost_matrices_builder(linear_model, prediction_horizon, weights);

    for (int step = 0; step <= number_of_steps; ++step) {
        const double time = step * time_step;
        csv_file << std::fixed << std::setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        const Eigen::Vector3d control_input =
            use_mpc_controller
                ? linear_mpc_step(
                    linear_model,
                    state,
                    mpc_cost_matrices,
                    prediction_horizon)
                : -K_optimal * state;

        if (use_nonlinear_model) {
            state = nonlinear_simulate(
                parameters, state, control_input, disturbance(time), time_step);
        } else {
            state = linear_simulate(
                linear_model, state, control_input, disturbance(time));
        }
    }

    std::cout << "Initial state: " << initial_state.transpose() << '\n';
    std::cout << "Final state:   " << state.transpose() << '\n';
    std::cout << "Simulation data written to " << csv_path.string() << '\n';
    return 0;
}
