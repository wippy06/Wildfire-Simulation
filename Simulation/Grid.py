from Simulation.Cell import Cell
from Simulation.One_Cell import One_Cell
from Constants import PADDING

class Grid:
    def __init__(self, grid_size):
        """
        grid_size (x,y)
        altidude_data
        biomass_density_data
        temperature_data
        wind_data (vectors)
        rain_data

        one padding on grid, multiplications to find fire probability
        """

        self.grid_size = grid_size

        self.padding = PADDING

        self.grid = []
        self.initialise_grid()

    def initialise_grid(self):
        for i in range(self.padding):
            self.grid.append([])
            for j in range(self.grid_size[1]+self.padding*2):
                self.grid[i].append(One_Cell((i+self.padding,j)))
        
        for i in range(self.grid_size[0]):
            self.grid.append([])

            for j in range(self.padding):
                self.grid[i+self.padding].append(One_Cell((i+self.padding,j)))

            for j in range(self.grid_size[1]):
                self.grid[i+self.padding].append(Cell((i+self.padding,j+self.padding)))
                self.grid[i+self.padding][j+self.padding].set_attributes()

            for j in range(self.padding):
                self.grid[i+self.padding].append(One_Cell((i+self.padding,j+self.padding+self.grid_size[1])))

        for i in range(self.padding):
            self.grid.append([])
            for j in range(self.grid_size[1]+self.padding*2):
                self.grid[i+self.padding+self.grid_size[0]].append(One_Cell((i+self.padding+self.grid_size[0],j)))

    def step_time(self):
        pass

    def calc_probs(self):
        for i in range(self.grid_size[0]):
            for j in range(self.grid_size[1]):
                self.grid[i][j].calc_prob(self.get_cell)

    def get_cell(self, location):
        return self.grid[location[0]][location[1]]