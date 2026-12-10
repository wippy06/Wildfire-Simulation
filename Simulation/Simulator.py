from Constants import MAX_HOURS, FIRE_DATA_FILE, FUEL_MODEL_DATA_FILE
from Simulation.Grid import Grid
import time
import pandas as pd
import numpy as np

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

        self.grid.ignite(self.ignition.iloc[0]["row"], self.ignition.iloc[0]["column"])

        print(self.grid.calc_probability_grid()[75:85, 75:85])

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
        self.cells["slope_north"] = self.cells["slope_north"].fillna(91)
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

        ignition_time = pd.to_datetime("2019-10-24T04:00:00Z", utc=True)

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

    def draw(self):
        pass

    def run(self):
        pass
