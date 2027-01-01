#include "heat_pump_simulator.h"

#include <gtest/gtest.h>

TEST(LinearModelTest, MatrixDimensionsAreConsistent) {
    const PhysicalParameters parameters;
    const LinearModel model = build_linear_model(parameters, 0.1);

    EXPECT_EQ(model.A_d.rows(), model.A_d.cols());
    EXPECT_EQ(model.B_u_d.rows(), model.A_d.rows());
    EXPECT_EQ(model.B_d_d.size(), model.A_d.rows());
    EXPECT_EQ(model.C.cols(), model.A_d.cols());
    EXPECT_EQ(model.D.rows(), model.C.rows());
}
TEST(LQRGainTest, GainDimensionsTest) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);

    const Weights weights;
    const Eigen::Matrix3d K_optimal =
        dare_gain(linear_model.A_d, linear_model.B_u_d, weights.Q, weights.R);

    EXPECT_EQ(linear_model.A_d.cols(), K_optimal.cols());
    EXPECT_EQ(linear_model.B_u_d.cols(), K_optimal.rows());

}

TEST(LQRGainTest, StabilizesTheSystem) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);

    const Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    const Weights weights{Q, R};
    const Eigen::Matrix3d K_optimal =
        dare_gain(linear_model.A_d, linear_model.B_u_d, weights.Q, weights.R);
    const Eigen::Matrix3d closed_loop =
        linear_model.A_d - linear_model.B_u_d * K_optimal;

    const Eigen::EigenSolver<Eigen::Matrix3d> solver(closed_loop);
    ASSERT_EQ(solver.eigenvalues().size(), 3);
    for (Eigen::Index index = 0; index < solver.eigenvalues().size(); ++index) {
        EXPECT_LT(std::abs(solver.eigenvalues()[index]), 1.0);
    }
}

TEST(ObserverGainTest, ExtendedObserverGainDimensions) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);

    Eigen::Matrix4d observer_Q = Eigen::Matrix4d::Identity();
    observer_Q(3, 3) = 1e12;
    const Eigen::Matrix3d observer_R = Eigen::Matrix3d::Identity();
    const ObserverModel observer =
        build_observer_model(linear_model, observer_Q, observer_R);

    EXPECT_EQ(observer.A.rows(), 4);
    EXPECT_EQ(observer.A.cols(), 4);
    EXPECT_EQ(observer.B.rows(), 4);
    EXPECT_EQ(observer.B.cols(), 3);
    EXPECT_EQ(observer.C.rows(), 3);
    EXPECT_EQ(observer.C.cols(), 4);
    EXPECT_EQ(observer.L.rows(), 4);
    EXPECT_EQ(observer.L.cols(), 3);

    const Eigen::EigenSolver<Eigen::Matrix4d> observer_error_solver(
        observer.A - observer.L * observer.C);
    for (Eigen::Index index = 0;
         index < observer_error_solver.eigenvalues().size();
         ++index) {
        EXPECT_LT(
            std::abs(observer_error_solver.eigenvalues()[index]),
            1.0);
    }
}

TEST(WeightsTest, WeightsDimensionsAreConsistent) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);

    const Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    const Weights weights{Q, R};

    EXPECT_EQ(weights.Q.rows(), linear_model.A_d.rows());
    EXPECT_EQ(weights.Q.cols(), linear_model.A_d.cols());
    EXPECT_EQ(weights.R.rows(), linear_model.B_u_d.cols());
    EXPECT_EQ(weights.R.cols(), linear_model.B_u_d.cols());
}

TEST(TargetSelectorTest, RequestedStateIsUsedAsReference) {
    const PhysicalParameters parameters;
    const LinearModel linear_model =
        build_linear_model(parameters, 0.1);
    const Eigen::Vector3d requested_state(1.0, 2.0, 3.0);

    const Reference reference =
        target_selector(linear_model, 0.0, requested_state);

    EXPECT_TRUE(reference.state.isApprox(requested_state, 1e-3));
}

TEST(HeatPumpStepTest, StepReturnsConsistentResults) {
    const PhysicalParameters parameters;
    HeatPumpSimulation simulation =
        build_heat_pump_simulation(parameters, 0.1);
    HeatPumpStepInput input;
    input.disturbance = 10.0;

    const HeatPumpStepResult result =
        simulate_heat_pump_step(simulation, input);

    EXPECT_TRUE(result.next_state.allFinite());
    EXPECT_TRUE(result.estimated_state.allFinite());
    EXPECT_TRUE(result.control_input.allFinite());
    EXPECT_TRUE(result.reference.state.allFinite());
    EXPECT_TRUE(result.reference.input.allFinite());
    EXPECT_GE(result.control_input.minCoeff(), -parameters.u1_equilibrium);
    EXPECT_LE(result.control_input.maxCoeff(), 1.0);
}

