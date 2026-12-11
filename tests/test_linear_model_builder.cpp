#include <gtest/gtest.h>
#include <Eigen/Dense>
#include "linear_model_builder.cpp"

TEST(LinearModelBuilderTest, MatrixDimensionsTest) {
    
    auto [A, B_u, B_d, C, D] = build_model();

    // Check dimensions of matrices
    EXPECT_EQ(A.rows(), A.cols());

    EXPECT_EQ(B_u.rows(), A.rows());
    EXPECT_EQ(B_d.rows(), A.rows());

    EXPECT_EQ(C.cols(), A.cols());
    EXPECT_EQ(D.rows(), C.rows());

}