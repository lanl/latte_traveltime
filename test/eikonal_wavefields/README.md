# 2D eikonal: traveltimes and wavefields

This test compares first-arrival traveltimes of `x_eikonal2` with wavefields, in the models of three examples. Two of them have a topographic surface.

## Models and shots

All models have a grid spacing of 10 m. The model programs and the geometries come from the examples. Every shot starts at 0 s.

- [relocation_2d](../../example/relocation_2d): an elastic model with layers, faults and topography, 301 × 301 grid points (x, z). Shot 3 lies inside the model, and the receivers lie on the surface. The test computes P- and S-wave traveltimes.
- [tloc_fracture](../../example/tloc_fracture): an acoustic model with thin layers and fractures, 501 × 301 grid points. Shot 7 lies inside the model, and the test uses the receivers at the top.
- [topo_2d](../../example/topo_2d): an acoustic model with layers, faults and topography, 301 × 101 grid points. Shot 10 and the receivers lie on the surface.

## Running the test

`run.sh` builds and runs the model programs, computes the traveltimes with LATTE and the wavefields with [OWL](https://github.com/lanl/owl), and plots `validation.png`. The model programs need FLIT and RGM. `wavefields.py` needs the LATTE executables in `../../bin`, `mpirun` and the OWL executable `owl_modeling2_cuda` or `owl_modeling2` on the `PATH`, and `numpy` and `matplotlib`. All runs go to `run`.

## Validation

The gray images are snapshots and seismograms, and the red lines are the LATTE traveltimes. The wavefields come from finite-difference modeling on a grid of 2.5 m. They show the pressure in the acoustic models, and the divergence (P) or the curl (S) of the particle velocity in the elastic one. All times count from the start of the source wavelet, so the red lines mark the wavefronts in the snapshots and the onsets of the first arrivals in the seismograms. The gray scale saturates at a small amplitude, which makes the weak onsets visible. The weak waves ahead of the S wave travel partly as P waves, and LATTE does not compute them.

<p align="center">
  <img src="validation.png" alt="" width="720"><br>
</p>
<p align="center"><strong>(a), (c) P waves in relocation_2d. (b), (d) S waves in relocation_2d. (e), (f) tloc_fracture. (g), (h) topo_2d. The stars mark the sources.</strong></p>
