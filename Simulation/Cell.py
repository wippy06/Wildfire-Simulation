from Constants import CELL_SIZE, MAX_BURN_TIME, WIND_DIVIDOR, SLOPE_FACTOR, SPEED_FACTOR
import math
import numpy as np

class Cell:
    def __init__(self, cell_data):
        """
        individual cell data
        """
        self.ablaze = False
        self.burnt = False
        self.non_burnable = False
        self.cell_size = CELL_SIZE

        self.burning_time = 0
        self.max_burn_time = MAX_BURN_TIME

        self.row = cell_data["row"]
        self.column = cell_data["column"]
        self.longitude = cell_data["longitude"]
        self.latitude = cell_data["latitude"]
        self.weather_id = cell_data["weather_id"]
        self.slope_east = cell_data["slope_east"]*SLOPE_FACTOR
        self.slope_north = cell_data["slope_north"]*SLOPE_FACTOR
        self.fuel_class = cell_data["fuel_class"]

        # weather
        self.wind_east_mps = None
        self.wind_north_mps = None

        # fuel class coefficients in freedom units *Puke Emoji*
        self.fuel_loading = cell_data["Fuel load 1-hr (t/ac)"] * 2000 / 43560
        self.depth = cell_data["Fuel bed depth (ft)"]
        self.SAV_ratio = cell_data["SAV ratio dead 1-hr (1/ft)"]
        self.heat_content = cell_data["Heat content (BTU/lb)"]
        self.density = 32
        self.moisture_content = 0.01
        self.total_mineral_content = 0
        self.effective_mineral_content = 1
        self.dead_moisture_content = cell_data["Dead fuel extinction moisture (percent)"]/100

        if "NB" in cell_data["fuel_class"]:
            self.set_non_burnable()

    def get_weather_id(self):
        return self.weather_id

    def set_weather(self, wind_north, wind_east):
        self.wind_north_mps = wind_north
        self.wind_east_mps = wind_east

    def get_burnt(self):
        return self.burnt

    def get_ablaze(self):
        return self.ablaze

    def get_non_burnable(self):
        return self.non_burnable

    def set_ablaze(self):
        if not self.burnt and not self.non_burnable and not self.ablaze:
            self.ablaze = True
            self.burning_age = 0

    def set_burnt(self):
        self.ablaze = False
        self.burnt = True

    def set_non_burnable(self):
        self.ablaze = False
        self.burnt = False
        self.non_burnable = True

    def advance_burning(self):
        if not self.ablaze:
            return

        self.burning_time += 1

        if self.burning_time >= self.max_burn_time:
            self.set_burnt()

    def calc_spread_directions(self):
        # convert to freedom
        imperial_wind_east = 196.850394*self.wind_east_mps/WIND_DIVIDOR
        imperial_wind_north = 196.850394*self.wind_north_mps/WIND_DIVIDOR

        # calculate in nesw
        north = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, imperial_wind_north, self.slope_north, self.dead_moisture_content)
        east = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, imperial_wind_east, self.slope_east, self.dead_moisture_content)
        south = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, -imperial_wind_north, -self.slope_north, self.dead_moisture_content)
        west = self.calc_rate_of_spread(self.fuel_loading, self.depth, self.SAV_ratio, self.heat_content, self.density, self.moisture_content, self.total_mineral_content, self.effective_mineral_content, -imperial_wind_east, -self.slope_east, self.dead_moisture_content)

        # convert to the normality of SI units m/h
        north = north * 18.288 *SPEED_FACTOR
        east = east * 18.288 *SPEED_FACTOR
        south = south * 18.288 *SPEED_FACTOR
        west = west * 18.288 *SPEED_FACTOR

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
        Phi_s = 5.275*beta**-0.3*max(tan_Phi*abs(tan_Phi),0)
        w_n = w_o/(1+S_T)
        E = 0.715*math.exp((-3.59*10**-4)*sig)
        B = 0.02526*sig**0.54
        C = 7.47*math.exp(-0.133*sig**0.55)
        Phi_w = C*max(U, -U*0.05)**B*(beta/beta_op)**-E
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
        north, east, south, west = self.calc_spread_directions()

        # no negative directions
        north = max(north, 0)
        east = max(east, 0)
        south = max(south, 0)
        west = max(west, 0)

        # size of subgrid
        max_radius = max(north, east, south, west)
        size = int(math.ceil(max_radius))

        row_idx = np.arange(-size, size + 1)
        col_idx = np.arange(-size, size + 1)

        rows, cols = np.meshgrid(row_idx, col_idx, indexing="ij")

        probabilities = np.zeros(rows.shape, dtype=float)

        # north and south
        north_mask = (cols == 0) & (rows < 0)
        south_mask = (cols == 0) & (rows > 0)
        probabilities[north_mask] = np.clip(1 - np.abs(rows[north_mask]) / north, 0, 1)
        probabilities[south_mask] = np.clip(1 - np.abs(rows[south_mask]) / south, 0, 1)

        # east and west
        east_mask = (rows == 0) & (cols > 0)
        west_mask = (rows == 0) & (cols < 0)
        probabilities[east_mask] = np.clip(1 - np.abs(cols[east_mask]) / east, 0, 1)
        probabilities[west_mask] = np.clip(1 - np.abs(cols[west_mask]) / west, 0, 1)

        return probabilities

    def __repr__(self):
        # -1 for burnt/non-burnable, 1 for ablaze, 0 for burnable not ablaze 
        return str(int(self.ablaze) - int(self.burnt))