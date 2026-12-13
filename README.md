# Heat_Pump_Control

Simulation of a simple heat pump model in C++

## Model
- A separate builder creates the linear state-space model with Eigen.
- Linearized around a nonzero operating point.
- The builder stores `A`, `B_u`, `B_d`, `C`, and `D` in
  `data/linear_model.csv`.

## Simulation
- The simulator, `heat_pump_simulator`, runs the simulation.
- It can simulate the linear model (or a nonlinear model, will be added).
- Simulation results are written to `data/simulation.csv`.

## Plotting
Visualize the simulation using Python with `plot_states.py`. The Python plotter reads that CSV with Pandas and plots `T_cold`, `T_hot`, and `T_b` against time.