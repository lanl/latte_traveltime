# 2D eikonal: strong contrasts, air and later source points close to the source

This example computes first-arrival traveltimes with `x_eikonal2` for four sources. Close to these sources, the velocity changes strongly, there is air, or a wave from another source point arrives first. The example compares the traveltimes with acoustic wavefields.

## Models and sources

All grids have a spacing of 10 m, and z is the depth.

**Rupturing fault.** The grid has 801 × 401 points (x, z), and the velocity is 1800 + 0.7 z m/s, where z is in meters. The source holds 270 points along a fault from x = 3 km, z = 3 km to x = 5 km, z = 1.2 km. The rupture starts at the deep end and moves up at 2500 m/s. The receivers lie at the surface.

**Two source points.** The grid has 121 × 81 points. The velocity is 3000 m/s for x < 605 m and 1500 m/s for larger x. The first point lies at x = 400 m, z = 400 m and starts at 0 s. The second one lies at x = 900 m, z = 400 m in the slower medium and starts at 0.35 s, after the wave from the first point has passed it. The receivers lie along the vertical line x = 1150 m.

**Air gap.** The grid has 121 × 61 points. The velocity is 2000 m/s below an air layer with a thickness of 95 m. An air-filled gap between x = 615 m and x = 635 m reaches down to z = 305 m. The velocity of the air is zero. The source lies at x = 600 m, z = 200 m, 15 m from the gap. The receivers lie at z = 150 m on both sides of the gap.

**Source below a slower layer.** The grid has 61 × 31 points. The velocity is 2000 m/s for z < 205 m and 4000 m/s below. The source lies at x = 300 m, z = 210 m, 5 m below the interface. The receivers lie at the surface.

## Running the example

`python corner_cases.py` builds the models and the geometry, computes the traveltimes with LATTE and the wavefields with [OWL](https://github.com/lanl/owl), and plots `validation.png`. It needs the LATTE executables in `../../bin`, `mpirun` and the OWL executable `owl_modeling2_cuda` or `owl_modeling2` on the `PATH`, and `numpy` and `matplotlib`.

## Validation

The gray images are snapshots of the pressure and seismograms, and the red lines are the LATTE traveltimes. The wavefields come from acoustic finite-difference modeling of the same sources on finer grids. All times count from the onset of the first source, so the red lines mark the wavefronts in the snapshots and the onsets of the first arrivals in the seismograms. The gray scale saturates at a small amplitude, which makes the weak onsets visible. The later waves have no line, because LATTE computes the first arrivals. Behind the air gap, the traveltimes are slightly late, because the wave bends sharply around the lower end of the gap. This error decreases with the grid spacing.

<p align="center">
  <img src="validation.png" alt="" width="720"><br>
</p>
<p align="center"><strong>Left: snapshots. Right: seismograms at the receivers. (a), (b) Rupturing fault. (c), (d) Two source points with their start times. (e), (f) Air gap. (g), (h) Source below a slower layer. The stars mark the source points and the start of the rupture.</strong></p>
