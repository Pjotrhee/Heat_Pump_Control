# Heat_Pump_Control

Simulation and control (LQR and linear MPC) of a simple heat pump model in C++

## Model
- The simulator defines the physical parameters and operating point once.
- It builds the discretized linear model in memory from those parameters.
- The nonlinear model uses the same parameter set and operating point.

## Control
- `heat_pump_simulator` uses either LQR or linear MPC control, which are based on the linear model as prediction model.
- MPC control is selected by default.


## Simulation
- `heat_pump_simulator` runs either the linear or nonlinear model as simulation model.
- The nonlinear model is selected by default.
- Simulation results are written to `data/simulation.csv`.

## Plotting
Visualize the simulation using Python with `plot_states.py`. The Python plotter reads that CSV with Pandas and plots `T_cold`, `T_hot`, and `T_b` against time.