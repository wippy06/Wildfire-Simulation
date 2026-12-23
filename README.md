# Wildfire Simulation
Python grid-based wildfire spread simulation, using Rothermel model. 

## Requirements
- Python 3 or later
- NumPy
- pandas
- Matplotlib

## Run the simulation
From the project root, run:
```bash
python main.py
```
The program loads the scenario configured in `Constants.py`, currently `Kincade`, runs the simulation through the timesteps, and saves output under `Results/`.

## Choose a scenario
Edit `FIRE_DATA_FILE` in `Constants.py` to select one of the included input files. Available scenarios include Kincade, Caldor, Dixie, Creek and North Complex, and small test grids under `Data/Test/`.

## How it works
- `main.py` creates a `Simulator` and starts its run loop.
- `Simulation/Simulator.py` loads cell, weather, ignition, and observation records; advances the grid; draws the simulation; and records metrics.
- `Simulation/Grid.py` manages cells and computes ignition probabilities from neighbouring burning cells.
- `Simulation/Cell.py` stores each cell’s fuel, terrain, weather, and fire state, and calculates spread probabilities.
- `Constants.py` contains the grid size, burn duration, spread factors, random seed, and selected input paths.
The simulation starts at the ignition location recorded in the scenario file.

## Plot colours
The map uses these colours (defined in `Simulation/Simulator.py`):
| Colour | Meaning |
| --- | --- |
| White | Unburnt |
| Grey | Non-burnable |
| Firebrick | Modelled burnt |
| Orange | Currently burning or observed only |
| Blue | Both observed and modelled |

## Output
Each timestep is saved as a PNG in `Results/`. At the end, `Results/simulation_metrics.csv` contains:
- `Timestep`
- `IoU`
- `Modelled Area (km^2)`
- `Observed Area (km^2)`

Running the simulation overwrites files with the same name in `Results/`, so have to rename the final result after tuning.

## Input data
Scenario CSV files contain records for grid cells, weather, ignition and observation (where available). `Data/fuel_model_parameters.csv` provides fuel coefficients joined to each cell by fuel model code. Scenario data is included in the repository under `Data/`.
