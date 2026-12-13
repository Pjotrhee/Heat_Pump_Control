#ifndef HEAT_PUMP_SIMULATOR_H
#define HEAT_PUMP_SIMULATOR_H

#include <Eigen/Dense>

struct PhysicalParameters {
    double c1 = 600.0;
    double c2 = 160.0;
    double c3 = 100.0;
    double c4 = 35.0;
    double c5 = 4750.0;
    double b0 = 500.0;
    double b1 = 12.0;

    double c_building = 5000000.0;
    double c_cold = 5000.0;
    double c_hot = 4000.0;

    double t_cold_reference = 2.0;
    double t_hot_reference = 40.0;
    double t_b_reference = 20.0;
    double t_ambient = 5.0;

    double u1_reference = 285.0 / 434.0;
    double u2_reference = 15.0 / 32.0;
    double u3_reference = 75.0 / 217.0;
};

struct LinearModel {
    Eigen::Matrix3d A_d;
    Eigen::Matrix3d B_u_d;
    Eigen::Vector3d B_d_d;
    Eigen::Matrix3d C;
    Eigen::Matrix<double, 3, 4> D;
};

LinearModel build_linear_model(
    const PhysicalParameters& parameters,
    double time_step);

Eigen::Vector3d linear_simulate(
    const LinearModel& model,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance);

Eigen::Vector3d nonlinear_simulate(
    const PhysicalParameters& parameters,
    const Eigen::Vector3d& current_state,
    const Eigen::Vector3d& control_deviation,
    double disturbance,
    double time_step);

Eigen::Matrix3d lqr_gain(
    const LinearModel& model,
    const Eigen::Matrix3d& Q,
    const Eigen::Matrix3d& R
);

Eigen::Vector3d lqr_control(
    const LinearModel& model,
    const Eigen::Vector3d& current_state
);

#endif
