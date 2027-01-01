#ifndef HOME_SIMULATOR_H
#define HOME_SIMULATOR_H

#include <Eigen/Dense>

struct HomeParams {
    int num_rooms = 3;
    Eigen::MatrixXd room_connection_thermal_resistance;
    Eigen::VectorXd room_thermal_capacitance;

    HomeParams()
        : room_connection_thermal_resistance(num_rooms, num_rooms),
          room_thermal_capacitance(num_rooms)
    {
        room_connection_thermal_resistance << 0, 0.1, 0,
                                               0.1, 0, 0.15,
                                               0, 0.15, 0;
        room_thermal_capacitance << 50000.0, 30000.0, 40000.0;
    }
};

struct HomeSimulation {
};

struct HomeStepInput {
};

struct HomeStepResult {
};

Eigen::VectorXd nonlinear_simulate(
    const HomeParams& parameters,
    const Eigen::VectorXd& current_state,
    double time_step);

HomeSimulation build_home_simulation();

HomeStepResult simulate_home_step(
    HomeSimulation& simulation,
    const HomeStepInput& input);

#endif
