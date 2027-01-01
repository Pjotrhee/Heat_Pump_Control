# Heat_Pump_Control
Simulation and control (LQR, linear MPC or nonlinear MPC) of a simple heat pump model in C++

# Development Status
This independent project is still under active development. Further improvements to the controllers, testing and documentation are planned.

## Model
- The simulator defines the physical parameters and operating point once.
- It builds the discretized linear model from those parameters.
- The nonlinear model uses the same parameter set and operating point.

## Control
- `heat_pump_simulator` uses either LQR, linear MPC or nonlinear MPC.
- The controllers use an extended disturbance observer and target selector for offset-free disturbance rejection.
- The observer estimates the disturbance acting on `T_b`.

## Simulation
- `heat_pump_simulator` runs the nonlinear model as simulation model.
- Simulation results are written to `data/simulation.csv`.

## Plotting
Visualize the simulation using Python with `plot_states.py`. The Python plotter reads that CSV with Pandas and plots `T_cold`, `T_hot`, and `T_b` against time.