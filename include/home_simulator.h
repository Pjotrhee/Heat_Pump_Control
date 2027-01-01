#ifndef HOME_SIMULATOR_H
#define HOME_SIMULATOR_H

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
