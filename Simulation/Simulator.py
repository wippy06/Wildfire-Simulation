from Constants import FIRE_DATA_FILE, FUEL_MODEL_DATA_FILE
from Simulation.Grid import Grid
import time
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import base64
import os

class Simulator:
    def __init__(self):
        self.data_file = FIRE_DATA_FILE
        self.cell_model_data_file = FUEL_MODEL_DATA_FILE

        self.load_data()

        self.grid_rows = int(self.cells["row"].max()) + 1
        self.grid_cols = int(self.cells["column"].max()) + 1

        self.grid_size = (self.grid_rows, self.grid_cols)
        self.step_index = 0

        self.grid = Grid(self.cells, self.weather[self.weather["time_utc"] == self.weather_times.iloc[self.step_index]])

        self.running_IoU = []
        self.running_observed_area = []
        self.running_modelled_area = []

        print(self.ignition.iloc[0]["row"], self.ignition.iloc[0]["column"])
        self.grid.ignite(self.ignition.iloc[0]["row"], self.ignition.iloc[0]["column"])
        self.grid.ignite(self.ignition.iloc[0]["row"]+1, self.ignition.iloc[0]["column"])
        self.grid.ignite(self.ignition.iloc[0]["row"]-1, self.ignition.iloc[0]["column"])
        self.grid.ignite(self.ignition.iloc[0]["row"], self.ignition.iloc[0]["column"]+1)
        self.grid.ignite(self.ignition.iloc[0]["row"], self.ignition.iloc[0]["column"]-1)
        self.grid.set_probability_grid()

    def load_data(self):
        data_table = pd.read_csv(self.data_file)

        self.cells = data_table[data_table.record_type == "cell"].copy()
        self.weather = data_table[data_table.record_type == "weather"].copy()
        self.ignition = data_table[data_table.record_type == "ignition"].copy()

        cell_columns = [
            "row",
            "column",
            "longitude",
            "latitude",
            "weather_id",
            "slope_east",
            "slope_north",
            "fuel_class"
        ]

        self.cells = self.cells[cell_columns].reset_index(drop = True).copy()

        self.cells["slope_east"] = self.cells["slope_east"].fillna(0)
        self.cells["slope_north"] = self.cells["slope_north"].fillna(0)
        self.cells["fuel_class"] = self.cells["fuel_class"].fillna("NB1")

        weather_columns = [
            "time_utc",
            "weather_id",
            "wind_east_mps",
            "wind_north_mps"
        ]

        self.weather = self.weather[weather_columns].reset_index(drop = True).copy()
        self.weather["time_utc"] = pd.to_datetime(self.weather["time_utc"], utc=True)

        ignition_columns = [
            "row",
            "column",
            "ignition_time_utc",
        ]

        self.ignition = self.ignition[ignition_columns].reset_index(drop = True).copy()

        ignition_time = pd.to_datetime(self.ignition.iloc[0]["ignition_time_utc"],utc=True)

        self.weather_times = self.weather["time_utc"].loc[lambda t: t >= ignition_time].drop_duplicates().sort_values().reset_index(drop = True)

        self.weather = self.weather[self.weather["time_utc"].isin(self.weather_times)].reset_index(drop = True).copy()


        cell_code_table = pd.read_csv(self.cell_model_data_file)

        cell_code_columns = [
            "Fuel model code",
            "Fuel load 1-hr (t/ac)",
            "SAV ratio dead 1-hr (1/ft)",
            "Fuel bed depth (ft)",
            "Dead fuel extinction moisture (percent)",
            "Heat content (BTU/lb)"
        ]

        cell_code_table = cell_code_table[cell_code_columns].reset_index(drop = True).copy()

        self.cells = pd.merge(
            self.cells,
            cell_code_table,
            left_on = "fuel_class",
            right_on = "Fuel model code",
            how = "left"
        )

        self.observations = data_table[
            data_table.record_type == "observation"
        ].copy()

        self.observations["observation_time"] = pd.to_datetime(
            self.observations["observation_time"],
            utc=True
        )

        self.observations = (
            self.observations
            .sort_values("observation_time")
            .reset_index(drop=True)
        )

    def get_observation_grid(self, observation):
        """
        Decode a Base64-encoded observation mask into a 2D grid.
        """

        mask = np.frombuffer(
            base64.b64decode(observation["mask_bits"]),
            dtype=np.uint8
        )

        mask = np.unpackbits(mask, bitorder="little")

        return mask[:np.prod(self.grid_size)].reshape(
            self.grid_size
        )

    
    
    def draw(self):
        """
        Display modelled and observed fire spread.

        0 = Unburnt
        1 = Non-burnable
        2 = Modelled burnt only
        3 = Currently burning only
        4 = Observed only
        5 = Observed and modelled overlap
        """

        # Construct modelled state grid.
        state_grid = np.zeros(self.grid_size, dtype=np.uint8)

        for i, row in enumerate(self.grid.grid):
            for j, cell in enumerate(row):
                if cell.get_non_burnable():
                    state_grid[i, j] = 1
                elif cell.get_ablaze():
                    state_grid[i, j] = 3
                elif cell.get_burnt():
                    state_grid[i, j] = 2

        # Find latest observation at or before current simulation time.
        current_time = self.weather_times.iloc[self.step_index]

        available = self.observations[
            self.observations["observation_time"] <= current_time
        ]

        # Combine modelled and observed grids.
        combined_grid = state_grid.copy()

        if not available.empty:

            observation = available.iloc[-1]

            observed_bits = np.unpackbits(
                np.frombuffer(
                    base64.b64decode(observation["mask_bits"]),
                    dtype=np.uint8
                ),
                bitorder="little"
            )

            observed_grid = observed_bits[
                :self.grid_rows * self.grid_cols
            ].reshape(self.grid_size).astype(bool)

            modelled_grid = np.isin(state_grid, [2, 3])

            # Observed but not modelled.
            observed_only = observed_grid & ~modelled_grid

            # Both observed and modelled.
            overlap = observed_grid & modelled_grid

            # Apply observation overlay.
            combined_grid[observed_only] = 4
            combined_grid[overlap] = 5

            # Non-burnable cells always remain grey.
            combined_grid[state_grid == 1] = 1

            observation_time = observation["observation_time"]

        else:
            observation_time = None

        # Initialise plot.
        if not hasattr(self, "fire_image"):

            plt.ion()

            self.fig, self.ax = plt.subplots(figsize=(10, 9))

            colours = [
                "white",       # Unburnt
                "grey",        # Non-burnable
                "firebrick",   # Modelled burnt only
                "firebrick",      # Currently burning only
                "orange",   # Observed only
                "blue"         # Observed and modelled
            ]

            cmap = ListedColormap(colours)

            norm = BoundaryNorm(
                np.arange(-0.5, 6, 1),
                cmap.N
            )

            self.fire_image = self.ax.imshow(
                combined_grid,
                cmap=cmap,
                norm=norm,
                interpolation="nearest"
            )

            self.ax.set_xlabel("Column")
            self.ax.set_ylabel("Row")

            self.title = self.ax.set_title("")

            self.fig.tight_layout()

        else:
            self.fire_image.set_data(combined_grid)

        union_count = 0
        intersection_count = 0
        modelled_area = 0
        observed_area = 0

        for cell in combined_grid.flatten():
            if cell>1:
                union_count += 1
            if cell==5:
                intersection_count += 1
            if cell ==4:
                observed_area += 1
            if cell == 2 or cell == 3:
                modelled_area += 1
        
        self.running_IoU.append(intersection_count/union_count)
        self.running_modelled_area.append(modelled_area * 0.5 * 0.5) # km^2
        self.running_observed_area.append(observed_area * 0.5 * 0.5) # km^2

        # Update title.
        title = (
            f"Wildfire Simulation - "
            f"Step {self.step_index + 1}/{len(self.weather_times)}"
        )

        if observation_time is not None:
            title += f"\nLatest observation: {observation_time}"

        title += f"\nIntersection over Union: {round(intersection_count/union_count, 3)}"

        print(title)

        self.title.set_text(title)

        self.fig.canvas.draw_idle()
        self.fig.canvas.flush_events()

        plt.pause(0.001)

        # Save screenshot of current timestep.
        os.makedirs("Results", exist_ok=True)

        filename = os.path.join(
            "Results",
            f"{self.step_index + 1}.png"
        )

        self.fig.savefig(filename, dpi=300, bbox_inches="tight")

    def save_results(self):
        """Save simulation metrics to a CSV file."""

        os.makedirs("Results", exist_ok=True)

        results = pd.DataFrame({
            "Timestep": range(1, len(self.running_IoU) + 1),
            "IoU": self.running_IoU,
            "Modelled Area (km^2)": self.running_modelled_area,
            "Observed Area (km^2)": self.running_observed_area
        })

        results.to_csv("Results/simulation_metrics.csv", index=False)

        print("Simulation results saved to Results/simulation_metrics.csv")

    def run(self):
        for step in range(len(self.weather_times)):
            self.step_index = step

            self.grid.step_time(self.weather[self.weather["time_utc"] == self.weather_times.iloc[self.step_index]])

            self.draw()

            #time.sleep(0.05)
        self.save_results()
