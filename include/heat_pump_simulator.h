#ifndef HEAT_PUMP_SIMULATOR_H
#define HEAT_PUMP_SIMULATOR_H

#include <Eigen/Dense>


/**
 * @brief Physical parameters of the heat pump system.
 */
struct PhysicalParameters {
    double c1 = 600.0;
    double c2 = 160.0;
    double c3 = 100.0;
    double c4 = 35.0;
    double c5 = 4750.0;
    double b0 = 500.0;
    double b1 = 12.0;

    double c_building = 250000.0;
    double c_cold = 5000.0;
    double c_hot = 4000.0;

    double t_cold_equilibrium = 2.0;
    double t_hot_equilibrium = 40.0;
    double t_b_equilibrium = 20.0;
    double t_ambient = 5.0;

    double u1_equilibrium = 285.0 / 434.0;
    double u2_equilibrium = 15.0 / 32.0;
    double u3_equilibrium = 75.0 / 217.0;
};

/**
 * @brief Linear model of the heat pump system.
 */
struct LinearModel {
    Eigen::Matrix3d A_d;
    Eigen::Matrix3d B_u_d;
    Eigen::Vector3d B_d_d;
    Eigen::Matrix3d C;
    Eigen::Matrix<double, 3, 4> D;
};

/**
 * @brief Weights for the LQR controller.
 */
struct Weights {
    Eigen::MatrixXd Q = Eigen::Vector3d(0.5, 0.5, 10.0).asDiagonal();
    Eigen::MatrixXd R = Eigen::Vector3d(10.0, 10.0, 10.0).asDiagonal();
};

struct ObserverModel {
    Eigen::Matrix4d A;
    Eigen::Matrix<double, 4, 3> B;
    Eigen::Matrix<double, 3, 4> C;
    Eigen::Matrix<double, 4, 3> L;
};

struct Reference {
    Eigen::Vector3d state;
    Eigen::Vector3d input;
};

struct HeatPumpSimulation {
    PhysicalParameters parameters;
    LinearModel linear_model;
    Eigen::Matrix3d K_optimal;
    ObserverModel observer;
    Eigen::Vector4d observer_state = Eigen::Vector4d::Zero();
    double time_step = 0.1;
};

struct HeatPumpStepInput {
    Eigen::Vector3d state = Eigen::Vector3d::Zero();
    Eigen::Vector3d requested_state = Eigen::Vector3d::Zero();
    double disturbance = 0.0;
};

struct HeatPumpStepResult {
    Eigen::Vector3d next_state;
    Eigen::Vector3d estimated_state;
    double disturbance_estimate = 0.0;
    Eigen::Vector3d control_input;
    Reference reference;
};

/**
 * @brief Builds the linear model of the heat pump system.
 *
 * @param parameters Physical parameters of the heat pump system.
 * @param time_step Time step for discretization.
 * @return LinearModel The linear model of the heat pump system.
 */
LinearModel build_linear_model(
    const PhysicalParameters& parameters,
    double time_step);

/**
 * @brief Simulates the nonlinear heat pump system for one time step.
 *
 * @param parameters Physical parameters of the heat pump system.
 * @param current_state Current state of the system.
 * @param control_deviation Control input deviation from the equilibrium.
 * @param disturbance Disturbance affecting the system.
 * @param time_step Time step for simulation.
 * @return Eigen::Vector3d Next state of the system after simulation.
 */
Eigen::Vector3d nonlinear_simulate(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance,
    double time_step);

/**
 * @brief Computes the DARE feedback gain for arbitrary A, B, Q and R matrices.
 *
 * @param A State transition matrix.
 * @param B Input matrix.
 * @param Q State cost matrix.
 * @param R Input cost matrix.
 * @return Eigen::MatrixXd DARE feedback gain matrix.
 */
Eigen::MatrixXd dare_gain(
    const Eigen::MatrixXd& A,
    const Eigen::MatrixXd& B,
    const Eigen::MatrixXd& Q,
    const Eigen::MatrixXd& R
);

ObserverModel build_observer_model(
    const LinearModel& model,
    const Eigen::Matrix4d& observer_Q,
    const Eigen::Matrix3d& observer_R);

Eigen::Vector4d observer_update(
    const ObserverModel& observer,
    const Eigen::Vector4d& observer_state,
    const Eigen::Vector3d& control_input,
    const Eigen::Vector3d& measured_state);

/**
 * @brief Computes the control and state references
 *
 * @param model Linear model of the heat pump system.
 * @param disturbance_estimate Last disturbance estimate.
 * @return Eigen::Vector3d Control input for the current step.
 */
Reference target_selector(
    const LinearModel& model,
    const double& disturbance_estimate);

Reference target_selector(
    const LinearModel& model,
    const double& disturbance_estimate,
    const Eigen::Vector3d& requested_state);

HeatPumpSimulation build_heat_pump_simulation(
    const PhysicalParameters& parameters,
    double time_step);

HeatPumpStepResult simulate_heat_pump_step(
    HeatPumpSimulation& simulation,
    const HeatPumpStepInput& input);

#endif
