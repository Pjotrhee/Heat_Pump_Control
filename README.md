# Heat_Pump_Control
Simulation and offset-free LQR control of a simple heat pump model in C++

# Development Status
This independent project is still under active development. Further improvements to the controllers, testing and documentation are planned.

## Model
- The simulator defines the physical parameters and operating point once.
- It builds the discretized linear model from those parameters.
- The nonlinear model uses the same parameter set and operating point.

## Control
- `heat_pump_simulator` currently uses offset-free LQR.
- The LQR uses an extended disturbance observer and target selector.
- The observer estimates the disturbance acting on `T_b`.
- Linear/nonlinear MPC code is removed from the current control layer for future higher-layer MPC work.

## Simulation
- `heat_pump_simulator` runs the nonlinear model as simulation model.
- Simulation results are written to `data/simulation.csv`.

## Plotting
Visualize the simulation using Python with `plot_states.py`. The Python plotter reads that CSV with Pandas and plots `T_cold`, `T_hot`, and `T_b` against time.