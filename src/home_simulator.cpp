#include "home_simulator.h"

#include <Eigen/Dense>

Eigen::VectorXd nonlinear_simulate(
    const HomeParams& parameters,
    const Eigen::VectorXd& current_state,
    double time_step)
{
    Eigen::VectorXd next_state = current_state;

    for (int room = 0; room < parameters.num_rooms; ++room) {
        double temperature_change = 0.0;

        for (int connected_room = 0;
             connected_room < parameters.num_rooms;
             ++connected_room) {
            const double connection_resistance =
                parameters.room_connection_thermal_resistance(
                    room, connected_room);
            if (connection_resistance == 0.0)
                continue;

            const double temperature_difference =
                current_state(connected_room) - current_state(room);
            temperature_change +=
                temperature_difference
                / connection_resistance
                * parameters.room_thermal_capacitance(room);
        }

        next_state(room) =
            current_state(room) + time_step * temperature_change;
    }

    return next_state;
}