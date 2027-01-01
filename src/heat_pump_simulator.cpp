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
#include <random>
#include <stdexcept>
#include <algorithm>


LinearModel build_linear_model(
    const PhysicalParameters& parameters,
    double time_step)
{
    Eigen::Matrix3d A;
    A << -(parameters.c1 * parameters.u1_equilibrium
           + parameters.c4 * parameters.u3_equilibrium) / parameters.c_cold,
        parameters.c4 * parameters.u3_equilibrium / parameters.c_cold, 0.0,
        parameters.c4 * parameters.u3_equilibrium / parameters.c_hot,
        (-parameters.c2 * parameters.u2_equilibrium
         - parameters.c4 * parameters.u3_equilibrium
         + parameters.b1 * parameters.u3_equilibrium) / parameters.c_hot,
        parameters.c2 * parameters.u2_equilibrium / parameters.c_hot,
        0.0,
        parameters.c2 * parameters.u2_equilibrium / parameters.c_building,
        (-parameters.c2 * parameters.u2_equilibrium - parameters.c3)
            / parameters.c_building;

    Eigen::Matrix3d B_u;
    B_u << parameters.c1
                * (parameters.t_ambient - parameters.t_cold_equilibrium)
                / parameters.c_cold,
        0.0,
        (parameters.c4
             * (parameters.t_hot_equilibrium - parameters.t_cold_equilibrium)
         - parameters.c5) / parameters.c_cold,
        0.0,
        parameters.c2
            * (parameters.t_b_equilibrium - parameters.t_hot_equilibrium)
            / parameters.c_hot,
        (-parameters.c4
             * (parameters.t_hot_equilibrium - parameters.t_cold_equilibrium)
         + parameters.c5 + parameters.b0
         + parameters.b1 * (parameters.t_hot_equilibrium - parameters.t_ambient))
            / parameters.c_hot,
        0.0,
        parameters.c2
            * (parameters.t_hot_equilibrium - parameters.t_b_equilibrium)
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
    // Adjust for the equilibrium values
    const double t_cold = current_state[0] + parameters.t_cold_equilibrium;
    const double t_hot = current_state[1] + parameters.t_hot_equilibrium;
    const double t_b = current_state[2] + parameters.t_b_equilibrium;

    const double u1 = control_deviation[0] + parameters.u1_equilibrium;
    const double u2 = control_deviation[1] + parameters.u2_equilibrium;
    const double u3 = control_deviation[2] + parameters.u3_equilibrium;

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

    // Return the next state adjusted for the equilibrium values
    return {
        next_t_cold - parameters.t_cold_equilibrium,
        next_t_hot - parameters.t_hot_equilibrium,
        next_t_b - parameters.t_b_equilibrium
    };
}

// Generic DARE gain; used directly for LQR and through the dual problem for observers.
Eigen::MatrixXd dare_gain(
    const Eigen::MatrixXd& A,
    const Eigen::MatrixXd& B,
    const Eigen::MatrixXd& Q,
    const Eigen::MatrixXd& R)
{
    if (A.rows() != A.cols()
        || B.rows() != A.rows()
        || Q.rows() != A.rows()
        || Q.cols() != A.rows()
        || R.rows() != B.cols()
        || R.cols() != B.cols()) {
        throw std::invalid_argument("DARE matrices have inconsistent dimensions");
    }

    Eigen::MatrixXd P = Q;

    const int max_iterations = 1000;
    const double tolerance = 1e-9;

    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        const Eigen::MatrixXd S = R + B.transpose() * P * B;

        const Eigen::MatrixXd P_next =
            Q + A.transpose() * P * A
            - A.transpose() * P * B
                * S.ldlt().solve(B.transpose() * P * A);

        if ((P_next - P).norm() < tolerance) {
            P = P_next;
            break;
        }

        P = P_next;
    }

    const Eigen::MatrixXd S = R + B.transpose() * P * B;

    return S.ldlt().solve(B.transpose() * P * A);
}

// Adds a constant disturbance estimate as a fourth extended state.
ObserverModel build_observer_model(
    const LinearModel& model,
    const Eigen::Matrix4d& observer_Q,
    const Eigen::Matrix3d& observer_R)
{
    ObserverModel observer;
    // Extended system: [x; d] where d is the disturbance estimate.
    observer.A.setZero();
    observer.A.block<3, 3>(0, 0) = model.A_d;
    observer.A.block<3, 1>(0, 3) = model.B_d_d;
    observer.A(3, 3) = 1.0;

    observer.B.setZero();
    observer.B.block<3, 3>(0, 0) = model.B_u_d;

    observer.C.setZero();
    observer.C.block<3, 3>(0, 0) = model.C;

    // Dual DARE: A_ext^T and C_ext^T produce the observer gain after transpose.
    const Eigen::MatrixXd dual_gain =
        dare_gain(
            observer.A.transpose(),
            observer.C.transpose(),
            observer_Q,
            observer_R);
    observer.L = dual_gain.transpose();
    return observer;
}

// Prediction-correction step for the extended disturbance observer.
Eigen::Vector4d observer_update(
    const ObserverModel& observer,
    const Eigen::Vector4d& observer_state,
    const Eigen::Vector3d& control_input,
    const Eigen::Vector3d& measured_state)
{
    const Eigen::Vector4d prediction =
        observer.A * observer_state + observer.B * control_input;
    const Eigen::Vector3d innovation =
        measured_state - observer.C * prediction;
    return prediction + observer.L * innovation;
}

Reference target_selector(
    const LinearModel& model,
    const double& disturbance_estimate)
{
    return target_selector(
        model,
        disturbance_estimate,
        Eigen::Vector3d::Zero());
}

Reference target_selector(
    const LinearModel& model,
    const double& disturbance_estimate,
    const Eigen::Vector3d& requested_state)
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
    // C * x = requested_state - Dd * disturbance_estimate
    Eigen::MatrixXd A_qp = Eigen::MatrixXd::Zero(nc, nz);

    A_qp.block(0, 0, n, n) =
        Eigen::MatrixXd::Identity(n, n) - A;

    A_qp.block(0, n, n, m) = -B;
    A_qp.block(n, 0, k, n) = C;

    Eigen::VectorXd rhs(nc);

    rhs.head(n) = Bd.col(0) * disturbance_estimate;
    rhs.tail(k) =
        requested_state - Dd.col(0) * disturbance_estimate;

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

HeatPumpSimulation build_heat_pump_simulation(
    const PhysicalParameters& parameters,
    double time_step)
{
    HeatPumpSimulation simulation;
    simulation.parameters = parameters;
    simulation.time_step = time_step;
    simulation.linear_model =
        build_linear_model(parameters, time_step);

    const Weights weights;
    simulation.K_optimal = dare_gain(
        simulation.linear_model.A_d,
        simulation.linear_model.B_u_d,
        weights.Q,
        weights.R);

    Eigen::Matrix4d observer_Q = Eigen::Matrix4d::Identity();
    observer_Q(2, 2) = 20.0;
    observer_Q(3, 3) = 1e12;
    const Eigen::Matrix3d observer_R = Eigen::Matrix3d::Identity();
    simulation.observer = build_observer_model(
        simulation.linear_model,
        observer_Q,
        observer_R);

    return simulation;
}

HeatPumpStepResult simulate_heat_pump_step(
    HeatPumpSimulation& simulation,
    const HeatPumpStepInput& input)
{
    const double disturbance_estimate = simulation.observer_state(3);
    const Reference reference = target_selector(
        simulation.linear_model,
        disturbance_estimate,
        input.requested_state);

    const Eigen::Vector3d estimated_state =
        simulation.observer_state.head<3>();
    Eigen::Vector3d control_input =
        reference.input
        - simulation.K_optimal
            * (estimated_state - reference.state);

    const Eigen::Vector3d u_equilibrium(
        simulation.parameters.u1_equilibrium,
        simulation.parameters.u2_equilibrium,
        simulation.parameters.u3_equilibrium);
    const Eigen::Vector3d deviation_min =
        Eigen::Vector3d::Zero() - u_equilibrium;
    const Eigen::Vector3d deviation_max =
        Eigen::Vector3d::Ones() - u_equilibrium;
    control_input =
        control_input.cwiseMax(deviation_min).cwiseMin(deviation_max);

    const Eigen::Vector3d next_state = nonlinear_simulate(
        simulation.parameters,
        input.state,
        control_input,
        input.disturbance,
        simulation.time_step);

    const Eigen::Vector4d next_observer_state = observer_update(
        simulation.observer,
        simulation.observer_state,
        control_input,
        next_state);
    simulation.observer_state = next_observer_state;

    HeatPumpStepResult result;
    result.next_state = next_state;
    result.estimated_state = next_observer_state.head<3>();
    result.disturbance_estimate = next_observer_state(3);
    result.control_input = control_input;
    result.reference = reference;
    return result;
}



int main()
{
    const PhysicalParameters parameters;
    const double time_step = 0.1;
    const int number_of_steps = 36000; // 1 hour of simulation at 0.1s time step
    const Eigen::Vector3d initial_state = Eigen::Vector3d::Zero();

    // Random disturbance generator
    std::mt19937 random_generator(42);
    std::normal_distribution<double> disturbance_noise(0.0, 100.0);
    double disturbance_value = 0.0;
    double disturbance_slope = 0.0;
    int disturbance_slope_counter = 0;
    // Change the slope every 10 minutes; otherwise continue linearly.
    const std::function<double(double)> disturbance =
        [&](double) {
            if (disturbance_slope_counter == 0) {
                disturbance_slope =
                    disturbance_noise(random_generator) / 600.0;
            }
            disturbance_value += disturbance_slope * time_step;
            disturbance_slope_counter =
                (disturbance_slope_counter + 1) % 6000;
            return disturbance_value;
        };

    const std::filesystem::path csv_path = std::filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "simulation.csv";
    std::filesystem::create_directories(csv_path.parent_path());
    std::ofstream csv_file(csv_path);
    if (!csv_file) {
        throw std::runtime_error("Could not create CSV file: " + csv_path.string());
    }

    csv_file << "time,T_cold,T_hot,T_b\n";
    Eigen::Vector3d state = initial_state;

    HeatPumpSimulation simulation =
        build_heat_pump_simulation(parameters, time_step);

    for (int step = 0; step <= number_of_steps; ++step) {
        std::cout << "Step: " <<  step << '\n';
        const double time = step * time_step;
        csv_file << std::fixed << std::setprecision(10)
                 << time << ','
                 << state[0] << ','
                 << state[1] << ','
                 << state[2] << '\n';

        HeatPumpStepInput input;
        input.state = state;
        input.requested_state = Eigen::Vector3d::Zero();
        input.disturbance = disturbance(time);

        const HeatPumpStepResult result =
            simulate_heat_pump_step(simulation, input);
        state = result.next_state;

    }

    std::cout << "Initial state: " << initial_state.transpose() << '\n';
    std::cout << "Final state:   " << state.transpose() << '\n';
    std::cout << "Simulation data written to " << csv_path.string() << '\n';
    return 0;
}
