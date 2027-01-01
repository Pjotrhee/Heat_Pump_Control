#ifndef HOME_SIMULATOR_H
#define HOME_SIMULATOR_H

#include <Eigen/Dense>

struct HomeParams {
    int num_rooms = 3;
    Eigen::MatrixXd room_connections; // Adjacency matrix representing room connections
    room_connections.resize(num_rooms, num_rooms);
    room_connections << 0, 1, 0,
                        1, 0, 1,
                        0, 1, 0;
    Eigen::VectorXd room_thermal_capacitance; // Thermal capacitance of each room
    room_thermal_capacitance.resize(num_rooms);
    room_thermal_capacitance << 50000.0, 30000.0, 40000.0;
    Eigen::VectorXd room_thermal_resistance; // Thermal resistance of each room
    room_thermal_resistance.resize(num_rooms);
    room_thermal_resistance << 0.1, 0.15, 0.2;
};
struct HomeSimulation {
};

struct HomeStepInput {
};

struct HomeStepResult {
};

HomeSimulation build_home_simulation();

HomeStepResult simulate_home_step(
    HomeSimulation& simulation,
    const HomeStepInput& input);

#endif
