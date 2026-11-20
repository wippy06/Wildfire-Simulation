class Cell:
    def __init__(self, location):
        """
        ablaze
        altitude
        biomass_density
        dryness

        rules:
            higher, increase
            denser, increase
            dryness, increase
        """
        self.ablaze = False

        self.x = location[0]
        self.y = location[1]

        self.altitude = 0
        self.biomass_density = 0
        self.dryness = 0

    def set_ablaze(self):
        self.ablaze = True

    def set_attributes(self):
        pass

    def calc_fire_factor(self):
        # chance of setting others alight, only when alight itself
        if self.ablaze:
            pass
        return 0

    def __repr__(self):
        return "0"