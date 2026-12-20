from Constants import RANDOM_SEED
from Simulation.Cell import Cell
import numpy as np

class Grid:
    def __init__(self, cell_data, weather_start):
        """
        cell data
        """

        self.cells = cell_data

        self.grid_rows = int(self.cells["row"].max()) + 1
        self.grid_cols = int(self.cells["column"].max()) + 1

        self.grid_size = (self.grid_rows, self.grid_cols)

        self.grid = [
            [None for _ in range(self.grid_cols)]
            for _ in range(self.grid_rows)
        ]
        self.initialise_grid()

        self.set_weather(weather_start)

        self.rng = np.random.default_rng(RANDOM_SEED)

    def initialise_grid(self):
        # creates grid  
        self.cells = self.cells.set_index(["row", "column"], drop = False).sort_index()

        for i in range(self.grid_rows):
            for j in range(self.grid_cols):
                cell_data = self.cells.loc[(i, j)]
                self.grid[i][j] = Cell(cell_data)

    def set_weather(self, weather):
        weather_by_id = weather.set_index("weather_id")

        for i in range(int(self.grid_size[0])):
            for j in range(int(self.grid_size[1])):
                if self.grid[i][j].get_burnt():
                    continue

                weather_id = self.grid[i][j].get_weather_id()
                self.grid[i][j].set_weather(
                    weather_by_id.at[weather_id, "wind_north_mps"],
                    weather_by_id.at[weather_id, "wind_east_mps"],
                )
    
    def step_time(self, weather):
        # set weather
        self.set_weather(weather)

        # get probability grid
        self.probability_grid = self.calc_probability_grid()

        # list of tutples of coordinates
        ignite = []

        for i in range(self.grid_rows):
            for j in range(self.grid_cols):
                cell = self.grid[i][j]

                if cell.get_burnt() or cell.get_ablaze() or cell.get_non_burnable():
                    continue

                probability = self.probability_grid[i, j]

                if self.rng.random() < probability:
                    ignite.append((i, j))

        # advance burning age
        for i in range(self.grid_rows):
            for j in range(self.grid_cols):
                self.grid[i][j].advance_burning()

        # ignite new cells
        for i, j in ignite:
            self.ignite(i, j)

    def ignite(self, row, column):
        self.grid[int(row)][int(column)].set_ablaze()

    def burnt_out(self, row, column):
        self.grid[int(row)][int(column)].set_burnt()

    def get_cell(self, location):
        return self.grid[location[0]][location[1]]

    
    def calc_probability_grid(self):
        # grid
        probability_grid = np.zeros(self.grid_size,dtype=np.float64)

        # burning cells
        burning = []
        for i in range(self.grid_rows):
            for j in range(self.grid_cols):
                if self.grid[i][j].get_ablaze():
                    burning.append((i, j, self.grid[i][j]))

        # Store the probability that a cell remains unignited.
        survival_grid = np.ones(self.grid_size,dtype=np.float64)

        for i, j, cell in burning:

            probability_subgrid = cell.calc_probability_subgrid()

            sub_rows, sub_cols = probability_subgrid.shape

            half_rows = sub_rows // 2
            half_cols = sub_cols // 2

            # Determine the corresponding grid boundaries.
            row_start = max(0, i - half_rows)
            row_end = min(self.grid_rows, i + half_rows + 1)

            col_start = max(0, j - half_cols)
            col_end = min(self.grid_cols, j + half_cols + 1)

            # Determine the corresponding kernel boundaries.
            sub_row_start = row_start - (i - half_rows)
            sub_row_end = sub_row_start + (row_end - row_start)

            sub_col_start = col_start - (j - half_cols)
            sub_col_end = sub_col_start + (col_end - col_start)

            probability_region = probability_subgrid[
                sub_row_start:sub_row_end,
                sub_col_start:sub_col_end
            ]

            # Ensure probabilities are valid.
            probability_region = np.clip(
                probability_region,
                0.0,
                1.0
            )

            # Combine independent ignition probabilities.
            survival_grid[
                row_start:row_end,
                col_start:col_end
            ] *= (1.0 - probability_region)

        # Convert probability of no ignition into probability of ignition.
        probability_grid = 1.0 - survival_grid

        # Already burning or burnt cells cannot ignite again.
        for i, j, cell in burning:
            probability_grid[i, j] = 0.0

        return probability_grid


    def set_probability_grid(self):
        self.probability_grid = self.calc_probability_grid()