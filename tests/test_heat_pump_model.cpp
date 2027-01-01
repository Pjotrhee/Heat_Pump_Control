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

TEST(WeightsTest, LQRWeightsAreLessAggressive) {
    const Weights weights;
    EXPECT_DOUBLE_EQ(weights.Q(0, 0), 0.5);
    EXPECT_DOUBLE_EQ(weights.Q(1, 1), 0.5);
    EXPECT_DOUBLE_EQ(weights.Q(2, 2), 10.0);
    EXPECT_DOUBLE_EQ(weights.R(0, 0), 10.0);
    EXPECT_DOUBLE_EQ(weights.R(1, 1), 10.0);
    EXPECT_DOUBLE_EQ(weights.R(2, 2), 10.0);
}

TEST(KroneckerTest, KroneckerProductTest) {
    const Eigen::MatrixXd A = Eigen::MatrixXd::Identity(2, 2);
    const Eigen::MatrixXd B = Eigen::MatrixXd::Random(3, 3);

    const Eigen::MatrixXd kron_result = kronecker_product(A, B);
    EXPECT_EQ(kron_result.rows(), A.rows() * B.rows());
    EXPECT_EQ(kron_result.cols(), A.cols() * B.cols());

    EXPECT_TRUE(kron_result.block(0, 0, 3, 3).isApprox(B));
    EXPECT_TRUE(kron_result.block(3, 3, 3, 3).isApprox(B));

}

TEST(PredictionMatricesTest, PredictionMatricesDimensionsTest) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);
    const int horizon_N = 5;

    const PredictionMatrices prediction_matrices =
        build_prediction_matrices(linear_model, horizon_N);

    EXPECT_EQ(prediction_matrices.T.rows(), linear_model.A_d.rows() * (horizon_N + 1));
    EXPECT_EQ(prediction_matrices.T.cols(), linear_model.A_d.cols());
    EXPECT_EQ(prediction_matrices.S.rows(), linear_model.A_d.rows() * (horizon_N + 1));
    EXPECT_EQ(prediction_matrices.S.cols(), linear_model.B_u_d.cols() * horizon_N);
}

TEST(CostMatricesTest, CostMatricesDimensionsTest) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);
    const int horizon_N = 5;

    const Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    const Weights weights{Q, R};

    const CostMatrices cost_matrices =
        prepare_mpc(linear_model, horizon_N, weights);

    const Eigen::Index state_dimension = linear_model.A_d.rows();
    const Eigen::Index input_dimension = linear_model.B_u_d.cols();
    const Eigen::Index horizon_columns = input_dimension * horizon_N;

    EXPECT_EQ(cost_matrices.H.rows(), horizon_columns);
    EXPECT_EQ(cost_matrices.H.cols(), horizon_columns);
    EXPECT_EQ(cost_matrices.h_pre.rows(), horizon_columns);
    EXPECT_EQ(cost_matrices.h_pre.cols(), state_dimension);
    
}

TEST(MPCStepTest, MPCStepDimensionsTest) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);
    const int horizon_N = 5;

    const Eigen::Matrix3d Q = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    const Weights weights{Q, R};

    const CostMatrices cost_matrices =
        prepare_mpc(linear_model, horizon_N, weights);

    const Eigen::Vector3d current_state = Eigen::Vector3d::Random();

    const Reference reference{
        Eigen::Vector3d::Zero(),
        Eigen::Vector3d::Zero()
    };
    const Eigen::Vector3d control_input =
        linear_mpc_step(
            linear_model,
            current_state,
            cost_matrices,
            horizon_N,
            reference);

    EXPECT_EQ(control_input.size(), linear_model.B_u_d.cols());
}

TEST(MPCStepTest, TargetAwareLinearMPCReturnsFiniteControl) {
    const PhysicalParameters parameters;
    const LinearModel linear_model = build_linear_model(parameters, 0.1);
    const int horizon_N = 5;
    const Weights weights;
    const CostMatrices cost_matrices =
        prepare_mpc(linear_model, horizon_N, weights);
    const Reference reference{
        Eigen::Vector3d(0.1, -0.2, 0.3),
        Eigen::Vector3d(0.01, -0.01, 0.02)
    };

    const Eigen::Vector3d control_input =
        linear_mpc_step(
            linear_model,
            Eigen::Vector3d::Zero(),
            cost_matrices,
            horizon_N,
            reference);

    EXPECT_TRUE(control_input.allFinite());
    EXPECT_EQ(control_input.size(), linear_model.B_u_d.cols());
}

TEST(MPCStepTest, TargetAwareNonlinearMPCReturnsFiniteControl) {
    const PhysicalParameters parameters;
    const Weights weights;
    const Reference reference{
        Eigen::Vector3d(0.1, -0.2, 0.3),
        Eigen::Vector3d(0.01, -0.01, 0.02)
    };

    const Eigen::Vector3d control_input =
        nonlinear_mpc_step(
            parameters,
            Eigen::Vector3d::Zero(),
            weights,
            2,
            0.0,
            0.1,
            reference);

    EXPECT_TRUE(control_input.allFinite());
    EXPECT_EQ(control_input.size(), 3);
}