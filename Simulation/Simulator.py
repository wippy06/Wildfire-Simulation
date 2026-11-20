from Constants import MAX_HOURS
from Simulation.Grid import Grid
import time

class Simulator:
    def __init__(self):
        """
        altidude_file_name
        biomass_density_file_name
        temperature_file_name
        wind_file_name
        rain_file_name

        Simulation runs per hour
        """

        self.grid_size = (3,3)

        self.hours = MAX_HOURS
        self.grid = Grid(self.grid_size)

    def draw(self):
        pass

    def run(self):
        for _ in range(self.hours):
            self.grid.step_time()
            self.draw()
            time.sleep(0.5)
