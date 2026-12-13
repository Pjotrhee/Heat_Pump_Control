#include "linear_model_builder.h"

#include <gtest/gtest.h>
#include <Eigen/Dense>
#include <filesystem>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>

TEST(LinearModelBuilderTest, MatrixDimensionsTest) {
    
    auto [A, B_u, B_d, C, D] = build_model();

    // Check dimensions of matrices
    EXPECT_EQ(A.rows(), A.cols());

    EXPECT_EQ(B_u.rows(), A.rows());
    EXPECT_EQ(B_d.rows(), A.rows());

    EXPECT_EQ(C.cols(), A.cols());
    EXPECT_EQ(D.rows(), C.rows());

}

TEST(LinearModelBuilderTest, BuildsDiscreteMatrices) {
    auto [A_d, B_u_d, B_d_d, C, D] = build_model();

    EXPECT_NEAR(A_d(0, 0), 0.98738060788988247, 1e-12);
    EXPECT_NEAR(B_u_d(0, 0), 0.035772368322787705, 1e-12);
    EXPECT_NEAR(B_d_d[2], -1.9999948042707938e-8, 1e-15);
}

TEST(LinearModelBuilderTest, ModelFileTest) {

    const std::filesystem::path model_path =
        std::filesystem::path(HEAT_PUMP_PROJECT_ROOT) / "data" / "linear_model.csv";

    std::ifstream file(model_path);

    ASSERT_TRUE(file.is_open()) << "Failed to open linear model file.";

    std::string line;
    std::vector<std::string> matrix_names;

    while (std::getline(file, line)) {
        matrix_names.push_back(line.substr(0, line.find(','))); // Store only the matrix names
    }

    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "time_step"), matrix_names.end());
    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "A_d"), matrix_names.end());
    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "B_u_d"), matrix_names.end());
    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "B_d_d"), matrix_names.end());
    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "C"), matrix_names.end());
    EXPECT_NE(std::find(matrix_names.begin(), matrix_names.end(), "D"), matrix_names.end());
}
