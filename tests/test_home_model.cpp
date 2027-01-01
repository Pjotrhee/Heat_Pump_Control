#include "home_simulator.h"

#include <gtest/gtest.h>

TEST(HomeSimulationTest, UsesResistanceForEachRoomConnection) {
    HomeParams parameters;
    parameters.room_thermal_capacitance =
        Eigen::VectorXd::Ones(parameters.num_rooms);
    parameters.room_connection_thermal_resistance <<
        0.0, 0.1, 0.0,
        0.1, 0.0, 0.5,
        0.0, 0.5, 0.0;
    const Eigen::VectorXd current_state =
        (Eigen::VectorXd(3) << 10.0, 20.0, 30.0).finished();

    const Eigen::VectorXd next_state =
        nonlinear_simulate(parameters, current_state, 1.0);

    EXPECT_NEAR(next_state(0), 110.0, 1e-9);
    EXPECT_NEAR(next_state(1), -60.0, 1e-9);
    EXPECT_NEAR(next_state(2), 10.0, 1e-9);
}
