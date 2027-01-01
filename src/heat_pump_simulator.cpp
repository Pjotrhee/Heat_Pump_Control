#include "heat_pump_simulator.h"

#include <Eigen/Dense>
#include <OsqpEigen/OsqpEigen.h>
#include <unsupported/Eigen/MatrixFunctions>
#include <osqp.h>

#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>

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
    
    // Descretize the continuous-time system using matrix exponential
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

Eigen::Vector3d nonlinear_simulate(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance,
    double time_step)
{   
    // Adjust for the reference/equilibrium values
    const double t_cold = current_state[0] + parameters.t_cold_reference;
    const double t_hot = current_state[1] + parameters.t_hot_reference;
    const double t_b = current_state[2] + parameters.t_b_reference;

    const double u1 = control_deviation[0] + parameters.u1_reference;
    const double u2 = control_deviation[1] + parameters.u2_reference;
    const double u3 = control_deviation[2] + parameters.u3_reference;

    // Compute the heat flows and power consumption
    const double q_exp = u3 * parameters.c4 * (t_hot - t_cold);
    const double q_s = u3 * parameters.c5;
    const double p_el =
        u3 * (parameters.b0 + parameters.b1 * (t_hot - parameters.t_ambient));

    // Update the state using the nonlinear dynamics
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

    // Return the next state adjusted for the reference/equilibrium values
    return {
        next_t_cold - parameters.t_cold_reference,
        next_t_hot - parameters.t_hot_reference,
        next_t_b - parameters.t_b_reference
    };
}

Eigen::Matrix3d dare(
    const LinearModel& model,
    const Weights& weights)
{
    const Eigen::Matrix3d A = model.A_d;
    const Eigen::Matrix3d B = model.B_u_d;
    const Eigen::Matrix3d Q = weights.Q;
    const Eigen::Matrix3d R = weights.R;

    Eigen::Matrix3d P = Q;

    const int max_iterations = 1000;
    const double tolerance = 1e-9;

    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const Eigen::Matrix3d S = R + B.transpose() * P * B;

        const Eigen::Matrix3d P_next =
            Q + A.transpose() * P * A
            - A.transpose() * P * B
                * S.ldlt().solve(B.transpose() * P * A);

        if ((P_next - P).norm() < tolerance) {
            P = P_next;
            break;
        }

        P = P_next;
    }

    const Eigen::Matrix3d S = R + B.transpose() * P * B;

    return S.ldlt().solve(B.transpose() * P * A);
}

Eigen::MatrixXd kronecker_product(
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

PredictionMatrices build_prediction_matrices(
    const LinearModel& model,
    int prediction_horizon)
{
    const Eigen::Index state_dimension = model.A_d.rows();
    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index horizon = static_cast<Eigen::Index>(prediction_horizon);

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

CostMatrices prepare_mpc(
    const LinearModel& model,
    int prediction_horizon,
    const Weights& weights)
{
    const PredictionMatrices prediction_matrices =
        build_prediction_matrices(model, prediction_horizon);

    const Eigen::MatrixXd R_tilde = kronecker_product(Eigen::MatrixXd::Identity(prediction_horizon, prediction_horizon), weights.R);
    const Eigen::MatrixXd Q_tilde = kronecker_product(Eigen::MatrixXd::Identity(prediction_horizon, prediction_horizon), weights.Q);

    CostMatrices cost_matrices;
    const Eigen::Index state_dimension = model.A_d.rows();
    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index horizon_rows = state_dimension * prediction_horizon;
    const Eigen::Index horizon_columns = input_dimension * prediction_horizon;
    cost_matrices.H =
        prediction_matrices.S.bottomRows(horizon_rows).transpose()
        * Q_tilde
        * prediction_matrices.S.bottomRows(horizon_rows) + R_tilde;
    cost_matrices.h_pre =
        prediction_matrices.S.bottomRows(horizon_rows).transpose()
        * Q_tilde
        * prediction_matrices.T.bottomRows(horizon_rows);
    
    return cost_matrices;
}

Eigen::Vector3d linear_mpc_step(
    const LinearModel& model,
    const Eigen::Vector3d& current_state,
    const CostMatrices& cost_matrices,
    int prediction_horizon)
{

    const Eigen::Index input_dimension = model.B_u_d.cols();
    const Eigen::Index variable_count = input_dimension * prediction_horizon;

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

double calculate_cost(
    const PhysicalParameters& parameters,
    const Weights& weights,
    Eigen::VectorXd control_horizon,
    Eigen::Vector3d current_state,
    int prediction_horizon,
    double disturbance,
    double time_step
)
{
    int control_dimension = weights.R.cols();
    Eigen::Vector3d state = current_state;
    double cost = 0.0;

    for (int i = 0; i < prediction_horizon; i++) {
        Eigen::Vector3d control_input = control_horizon.segment(i * control_dimension, control_dimension);
        state = nonlinear_simulate(parameters, state, control_input, disturbance, time_step);
        cost += state.dot(weights.Q * state);
        cost += control_input.dot(weights.R * control_input);
    }
    
    return cost;
}

Eigen::VectorXd calculate_gradient(
    const PhysicalParameters& parameters,
    const Weights& weights,
    const Eigen::VectorXd& control_horizon,
    const Eigen::Vector3d& current_state,
    int prediction_horizon,
    double disturbance,
    double time_step
)
{
    double epsilon = 1e-6;

    Eigen::VectorXd gradient(control_horizon.size());

    for (int i = 0; i < control_horizon.size(); i++) {

        Eigen::VectorXd U_plus = control_horizon;
        Eigen::VectorXd U_minus = control_horizon;
        U_plus(i) += epsilon;
        U_minus(i) -= epsilon;
        double cost_plus = calculate_cost(parameters, weights, U_plus, current_state, prediction_horizon, disturbance, time_step);
        double cost_minus = calculate_cost(parameters, weights, U_minus, current_state, prediction_horizon, disturbance, time_step);

        gradient(i) = (cost_plus - cost_minus) / (2.0 * epsilon);
    }

    return gradient;
}


Eigen::Vector3d nonlinear_mpc_step(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const Weights& weights,
    int prediction_horizon,
    double disturbance,
    double time_step)
{   
    int control_dimension = weights.R.cols();
    int control_size = prediction_horizon * control_dimension;
    Eigen::VectorXd control_horizon = Eigen::VectorXd::Zero(prediction_horizon * control_dimension);

    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(control_size, control_size);

    double cost = calculate_cost(parameters, weights, control_horizon, current_state, prediction_horizon, disturbance, time_step);
    Eigen::VectorXd gradient = calculate_gradient(parameters, weights, control_horizon, current_state, prediction_horizon, disturbance, time_step );

    // BFGS optimization loop
    for (int iteration = 0; iteration < 50; iteration++)
    {
        if (gradient.norm() < 1e-6)
            break;

        Eigen::VectorXd direction = -H * gradient;
        if (gradient.dot(direction) >= 0.0)
        {
            H.setIdentity();
            direction = -gradient;
        }

        double alpha = 1.0;
        double c = 1e-4;

        Eigen::VectorXd U_new;
        double new_cost = cost;
        bool accepted = false;

        // While loop to adjust step size alpha and update the control horizon
        while (alpha >= 1e-8)
        {
            U_new = control_horizon + alpha * direction;
            new_cost = calculate_cost(parameters, weights, U_new, current_state, prediction_horizon, disturbance, time_step);
            if (new_cost <= cost + c * alpha * gradient.dot(direction))
            {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted)
            break;

        // Updating the Hessian
        Eigen::VectorXd new_gradient = calculate_gradient(parameters, weights, U_new, current_state, prediction_horizon, disturbance, time_step);
        Eigen::VectorXd s = U_new - control_horizon;
        Eigen::VectorXd y = new_gradient - gradient;
        double ys = y.dot(s);
        if (ys > 1e-10)
        {
            double rho = 1.0 / ys;
            Eigen::MatrixXd I =
                Eigen::MatrixXd::Identity(control_size, control_size);
            H = (I - rho * s * y.transpose())
                * H *
                (I - rho * y * s.transpose())
                + rho * s * s.transpose();
        }

        control_horizon = U_new;
        gradient = new_gradient;
        cost = new_cost;
    }

    return control_horizon.segment<3>(0);
};


Reference target_selector(
    const LinearModel& model,
    const double& disturbance_estimate)
{
    const Eigen::MatrixXd A = model.A_d;
    const Eigen::MatrixXd B = model.B_u_d;
    const Eigen::MatrixXd C = model.C;
    const Eigen::MatrixXd Bd = model.B_d_d;
    const Eigen::MatrixXd Dd = model.D;

    const int n = A.rows();
    const int m = B.cols();
    const int k = C.rows();

    const int nz = n + m;
    const int nc = n + k;

    // Hessian matrix defining the quadratic cost function:
    // min 0.5 * z' * P * z + q' * z, where z = [x; u].
    // Only the input variables are penalised, giving the cost u' * u.
    Eigen::SparseMatrix<double> P(nz, nz);
    P.reserve(m);

    for (int i = 0; i < m; ++i)
        P.insert(n + i, n + i) = 2.0;

    // Linear cost term (zero for this optimisation problem).
    Eigen::VectorXd q = Eigen::VectorXd::Zero(nz);

    // Equality constraints:
    // (I - A) * x - B * u = Bd * disturbance_estimate
    // C * x = -Dd * disturbance_estimate
    Eigen::MatrixXd A_qp = Eigen::MatrixXd::Zero(nc, nz);

    A_qp.block(0, 0, n, n) =
        Eigen::MatrixXd::Identity(n, n) - A;

    A_qp.block(0, n, n, m) = -B;
    A_qp.block(n, 0, k, n) = C;

    Eigen::VectorXd rhs(nc);

    rhs.head(n) = Bd.col(0) * disturbance_estimate;
    rhs.tail(k) = -Dd.col(0) * disturbance_estimate;

    // Convert constraint matrix to sparse format for OSQP.
    Eigen::SparseMatrix<double> A_sparse = A_qp.sparseView();

    // Initialise and configure OSQP solver.
    OsqpEigen::Solver solver;

    solver.settings()->setVerbosity(false);

    solver.data()->setNumberOfVariables(nz);
    solver.data()->setNumberOfConstraints(nc);

    solver.data()->setHessianMatrix(P);
    solver.data()->setGradient(q);
    solver.data()->setLinearConstraintsMatrix(A_sparse);
    solver.data()->setLowerBound(rhs);
    solver.data()->setUpperBound(rhs);

    solver.initSolver();

    // Solve the quadratic optimisation problem.
    solver.solveProblem();

    // Extract optimal state and input.
    const Eigen::VectorXd solution = solver.getSolution();

    Reference result;
    result.state = solution.head(n);
    result.input = solution.tail(m);

    return result;
}



int main()
{
    const PhysicalParameters parameters;
    const int controller_choice = 0;
    const double time_step = 0.1;
    const int number_of_steps = 36000; // 1 hour of simulation at 0.1s time step
    const double disturbance_estimate = 0.0; // Temporary 

    const Eigen::Vector3d initial_state = Eigen::Vector3d::Zero();

    const std::function<double(double)> disturbance =
        [](double time) { return time >= 23.0 ? 200.0 : 0.0; };

    const std::filesystem::path csv_path =
        std::filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    std::filesystem::create_directories(csv_path.parent_path());
    std::ofstream csv_file(csv_path);
    if (!csv_file) {
        throw std::runtime_error("Could not create CSV file: " + csv_path.string());
    }

    csv_file << "time,T_cold,T_hot,T_b\n";
    Eigen::Vector3d state = initial_state;

    const Weights weights;
    
    Eigen::Matrix3d K_optimal;
    LinearModel linear_model;
    int prediction_horizon;
    CostMatrices mpc_cost_matrices;
    if (controller_choice == 0)
    {
        linear_model = build_linear_model(parameters, time_step);
        K_optimal = dare(linear_model, weights);
    }
    else if (controller_choice == 1)
    {
        prediction_horizon = 30;
        linear_model = build_linear_model(parameters, time_step);
        mpc_cost_matrices = prepare_mpc(linear_model, prediction_horizon, weights);
    }
    else if (controller_choice == 2)
    {
        prediction_horizon = 10;
    }
    
    Eigen::Vector3d u_reference(
        parameters.u1_reference,
        parameters.u2_reference,
        parameters.u3_reference
    );
    double clip_factor = 0.11;
    Eigen::Vector3d u_min = Eigen::Vector3d::Zero();
    Eigen::Vector3d u_max = Eigen::Vector3d::Ones();
    Eigen::Vector3d deviation_min = u_min - u_reference;
    Eigen::Vector3d deviation_max = u_max - u_reference;

    for (int step = 0; step <= number_of_steps; ++step) {
        std::cout << "Step: " <<  step << '\n';
        const double time = step * time_step;
        csv_file << std::fixed << std::setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        Eigen::Vector3d control_input;
        if (controller_choice == 0)
        {
            control_input = -K_optimal * state;
            control_input = control_input.cwiseMax(clip_factor * deviation_min).cwiseMin(clip_factor * deviation_max);

        }
        else if (controller_choice == 1)
        {
            control_input = linear_mpc_step(linear_model, state, mpc_cost_matrices, prediction_horizon);
        }
        else if (controller_choice == 2)
        {
            control_input = nonlinear_mpc_step(parameters, state, weights, 10, disturbance_estimate, time_step);
        }     

        state = nonlinear_simulate(parameters, state, control_input, disturbance(time), time_step);

    }

    std::cout << "Initial state: " << initial_state.transpose() << '\n';
    std::cout << "Final state:   " << state.transpose() << '\n';
    std::cout << "Simulation data written to " << csv_path.string() << '\n';
    return 0;
}
