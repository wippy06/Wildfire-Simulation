from Simulation.Cell import Cell

class Block_Cell(Cell):
    # Cell that never catches on fire, has no effect on calculations 
    def calc_fire_factor(self):
        return 0

    def __repr__(self):
            return "1"