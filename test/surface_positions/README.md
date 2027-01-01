# Sources and receivers on and near a topographic surface

This test checks where sources and receivers can lie when the top of the medium is a topographic surface. The velocity is zero in the air above the surface. Sources and receivers can lie between grid points, but all grid points of their cell must be in the medium:

- A source whose cell touches the air stops LATTE with the message "Shot ... is in air (zero velocity)".
- A receiver whose cell touches the air gets a traveltime of zero, and the inversion does not use its picks.

Such a cell can also hold points slightly below the surface, because the grid follows the surface in steps. Moving a source or receiver down to the first row with all grid points of its cell in the medium solves this.

## Model and positions

The grid has 151 × 51 points (x, z) with a spacing of 10 m. The surface has steep slopes, and the velocity increases with depth below it, with anomalies near the surface. The 15 sources are about 100 m apart, and the 74 receivers about 20 m. The test uses five kinds of positions:

- nodes: on the first grid point of the medium in a column.
- row: between two columns, on the first row with both columns in the medium.
- column: on a column, between the first two rows of the medium.
- cell: between columns and rows, in the first cell of the medium.
- surface: between two columns, exactly on the surface. These cells touch the air.

## Checks

1. `x_eikonal2` runs for single sources around a slope and a flat part of the surface. It must run when the cell is in the medium, and stop with the message otherwise.
2. The traveltimes for all combinations of positions are compared with those on a grid that is 5 times finer. Positions between grid points must be as accurate as positions on grid points, and receivers whose cells touch the air must get zero.
3. `x_fatt2` inverts the traveltimes of the finer grid with the energy preconditioning (`yn_precond = y`), from a model without the anomalies. The misfit and the model error must decrease for all kinds of positions. In a last pair of runs, every fourth receiver touches the air. Wrong picks at these receivers must give the same model as missing picks.

## Running the test

Run `python surface_positions.py`, or `bindir=<bin> np=<ranks> python surface_positions.py` for another build. The test needs `mpirun`, `numpy` and `matplotlib`. It prints PASS or FAIL for each check, plots `surface_positions.png`, and returns 1 on failure.

<p align="center">
  <img src="surface_positions.png" alt="" width="720"><br>
</p>
<p align="center"><strong>(a) True model. (b) Model from FATT with all sources and receivers between grid points. (c), (d) Source positions of the first check on a slope and on a flat part of the surface. LATTE stops for the invalid ones.</strong></p>
