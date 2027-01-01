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

