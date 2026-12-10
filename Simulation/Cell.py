from Constants import CELL_SIZE
import math
import numpy as np

class Cell:
    def __init__(self, cell_data):
        """
        individual cell data
        """
        self.ablaze = False
        self.burnt = False
        self.cell_size = CELL_SIZE

        self.row = cell_data["row"]
        self.column = cell_data["column"]
        self.longitude = cell_data["longitude"]
        self.latitude = cell_data["latitude"]
        self.weather_id = cell_data["weather_id"]
        self.slope_east = cell_data["slope_east"]
        self.slope_north = cell_data["slope_north"]
        self.fuel_class = cell_data["fuel_class"]

        # weather
        self.wind_east_mps = None
        self.wind_north_mps = None

        # fuel class coefficients in freedom units *Puke Emoji*
        self.fuel_loading = cell_data["Fuel load 1-hr (t/ac)"]
        self.depth = cell_data["Fuel bed depth (ft)"]
        self.SAV_ratio = cell_data["SAV ratio dead 1-hr (1/ft)"]
        self.heat_content = cell_data["Heat content (BTU/lb)"]
        self.density = 32
        self.moisture_content = 0.1
        self.total_mineral_content = 0.0555
        self.effective_mineral_content = 0.1
        self.dead_moisture_content = cell_data["Dead fuel extinction moisture (percent)"]/100

        if "NB" in cell_data["fuel_class"]:
            self.set_burnt()

    def get_weather_id(self):
        return self.weather_id

    def set_weather(self, wind_north, wind_east):
        self.wind_north_mps = wind_north
        self.wind_east_mps = wind_east

    def get_burnt(self):
        return self.burnt

    def get_ablaze(self):
        return self.ablaze

    def set_ablaze(self):
        if not self.burnt:
            self.ablaze = True

    def set_burnt(self):
        self.ablaze = False
        self.burnt = True

    def calc_spread_directions(self):
        # convert to freedom
        imperial_wind_east = 196.850394*self.wind_east_mps
        imperial_wind_north = 196.850394*self.wind_north_mps

        # calculate in nesw
        north = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, imperial_wind_north, self.slope_north, self.dead_moisture_content)
        east = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, imperial_wind_east, self.slope_east, self.dead_moisture_content)
        south = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, -imperial_wind_north, -self.slope_north, self.dead_moisture_content)
        west = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, -imperial_wind_east, -self.slope_east, self.dead_moisture_content)

        # convert to the normality of SI units m/h
        north = north * 18.288
        east = east * 18.288
        south = south * 18.288
        west = west * 18.288

        # convert to grids per time step
        north = north / self.cell_size
        east = east / self.cell_size
        south = south / self.cell_size
        west = west / self.cell_size

        return north, east, south, west

    def calc_rate_of_spread(self, w_o, delta, sig, h, rho_p, M_f, S_T, S_e, U, tan_Phi, M_X):
        rho_b = w_o/delta
        beta = rho_b/rho_p
        Q_ig = 250 + 1116*M_f
        eps = math.exp(-138/sig)
        beta_op = 3.348*sig**-0.8189
        Phi_s = 5.275*beta**-0.3*(tan_Phi)**2
        w_n = w_o/(1+S_T)
        E = 0.715*math.exp((-3.59*10**-4)*sig)
        B = 0.02526*sig**0.54
        C = 7.47*math.exp(-0.133*sig**0.55)
        Phi_w = C*max(U, 0)**B*(beta/beta_op)**-E
        xi = (192+0.2595*sig)**-1 * math.exp((0.792 + 0.681*sig**0.5)*(beta + 0.1))
        eta_s = 0.174*S_e**-0.19
        eta_M = 1 - 2.59 * M_f / M_X + 5.11*(M_f/M_X)**2 - 3.52*(M_f/M_X)**3
        A = 1/(4.774*sig**0.1-7.27)
        L_app_max = sig**1.5*(495+.0594*sig**1.5)**-1
        L_app = L_app_max * (beta/beta_op) ** A * math.exp(A*(1-beta/beta_op))
        I_R = L_app * w_n * h * eta_M * eta_s
        R = (I_R * xi * (1 + Phi_w + Phi_s))/(rho_b * eps * Q_ig)

        return R

    def calc_probability_subgrid(self):
        # get grid distance travelled
        north, east, south, west = self.calc_spread_directions()

        # get subgrid size
        dims = math.ceil(max(north, east, south, west))

        rows = np.arange(-dims, dims+1)
        cols = np.arange(-dims, dims+1)

        row_grid, col_grid = np.meshgrid(rows, cols)


        # Calculate vertical weighted distance
        vertical = np.zeros_like(row_grid, dtype=float)

        north_mask = row_grid < 0
        south_mask = row_grid > 0

        if north > 0:
            vertical[north_mask] = np.abs(row_grid[north_mask]) / north
        else:
            vertical[north_mask] = np.inf

        if south > 0:
            vertical[south_mask] = row_grid[south_mask] / south
        else:
            vertical[south_mask] = np.inf

        # Calculate horizontal weighted distance
        horizontal = np.zeros_like(col_grid, dtype=float)

        east_mask = col_grid > 0
        west_mask = col_grid < 0

        if east > 0:
            horizontal[east_mask] = col_grid[east_mask] / east
        else:
            horizontal[east_mask] = np.inf

        if west > 0:
            horizontal[west_mask] = np.abs(col_grid[west_mask]) / west
        else:
            horizontal[west_mask] = np.inf

        # Weighted Manhattan distance
        distance = vertical + horizontal

        # Convert distance into probabilities
        probabilities = np.clip(2 - distance, 0, 1)

        return probabilities





    def __repr__(self):
        # -1 for burnt/non-burnable, 1 for ablaze, 0 for burnable not ablaze 
        return str(int(self.ablaze) - int(self.burnt))