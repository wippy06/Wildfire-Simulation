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

        self.grid = []
        self.initialise_grid()

        self.set_weather(weather_start)

    def initialise_grid(self):
        # creates grid  
        for i in range(int(self.grid_size[0])):
            self.grid.append([])

            # grid
            for j in range(int(self.grid_size[1])):
                self.grid[i].append(Cell(self.cells[(self.cells["row"] == i) & (self.cells["column"] == j)].iloc[0]))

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

        # update cell states
        for i in range(int(self.grid_size[0])):
            for j in range(int(self.grid_size[1])):
                if not self.grid[i][j].get_ablaze():
                    continue

        pass

    def ignite(self, row, column):
        self.grid[int(row)][int(column)].set_ablaze()

    def get_cell(self, location):
        return self.grid[location[0]][location[1]]

    def calc_probability_grid(self):

        probability_grid = np.zeros((self.grid_rows, self.grid_cols))

        for i in range(self.grid_rows):
            for j in range(self.grid_cols):

                cell = self.grid[i][j]

                if not cell.get_ablaze():
                    continue

                probability_subgrid = cell.calc_probability_subgrid()

                print(probability_subgrid)

                sub_rows, sub_cols = probability_subgrid.shape

                half_rows = sub_rows // 2
                half_cols = sub_cols // 2

                # Calculate destination boundaries
                row_start = max(0, i - half_rows)
                row_end = min(self.grid_rows, i + half_rows + 1)

                col_start = max(0, j - half_cols)
                col_end = min(self.grid_cols, j + half_cols + 1)

                # Calculate corresponding subgrid boundaries
                sub_row_start = row_start - (i - half_rows)
                sub_row_end = sub_row_start + (row_end - row_start)

                sub_col_start = col_start - (j - half_cols)
                sub_col_end = sub_col_start + (col_end - col_start)

                # Extract the relevant part of the probability kernel
                probability_region = probability_subgrid[
                    sub_row_start:sub_row_end,
                    sub_col_start:sub_col_end
                ]

                # Combine overlapping probabilities
                probability_grid[row_start:row_end, col_start:col_end] = np.maximum(
                    probability_grid[row_start:row_end, col_start:col_end],
                    probability_region
                )

        return probability_grid