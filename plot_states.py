from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def main():
    simulation_path = Path(__file__).resolve().parent / "data" / "simulation.csv"
    simulation = pd.read_csv(simulation_path)
    _, axis = plt.subplots()
    for state_name in ("T_cold", "T_hot", "T_b"):
        axis.plot(simulation["time"]/60, simulation[state_name], label=state_name)

    axis.set(
        title="Heat pump state response",
        xlabel="Time [min]",
        ylabel="Temperature deviation",
    )
    axis.grid()
    axis.legend()
    plt.show(block=True)


if __name__ == "__main__":
    main()
