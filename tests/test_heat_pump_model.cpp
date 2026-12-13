#include "heat_pump_simulator.h"

#include <gtest/gtest.h>

TEST(HeatPumpModelTest, MatrixDimensionsAreConsistent) {
    const PhysicalParameters parameters;
    const LinearModel model = build_linear_model(parameters, 0.1);

    EXPECT_EQ(model.A_d.rows(), model.A_d.cols());
    EXPECT_EQ(model.B_u_d.rows(), model.A_d.rows());
    EXPECT_EQ(model.B_d_d.size(), model.A_d.rows());
    EXPECT_EQ(model.C.cols(), model.A_d.cols());
    EXPECT_EQ(model.D.rows(), model.C.rows());
}
