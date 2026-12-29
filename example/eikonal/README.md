# 2D eikonal: first arrivals and reflections

This example computes first-arrival and reflection traveltimes with `x_eikonal2`, in an acoustic and in an elastic model with two reflectors. Figures A1-A4 of [the LATTE paper](https://doi.org/10.1093/gji/ggaf079) show its results.

**The current version of LATTE gives different reflection traveltimes than the paper, mostly at far offsets. The first arrivals are the same.** The section [Differences from the paper](#differences-from-the-paper) describes the change.

## Model and geometry

`create_model_and_geometry.f90` builds a grid of 401 × 201 points (x, z) at 10 m. The P-wave velocity is 1000 + z m/s, where z is the depth in meters, with three Gaussian anomalies of +200, -400 and +500 m/s. The S-wave velocity is the P-wave velocity divided by √3. Reflector 1 lies between 0.69 and 0.88 km depth, and reflector 2 between 1.39 and 1.56 km. Twenty sources, 200 m apart, and 401 receivers, 10 m apart, lie on the surface.

## Running the example

Set `bindir` in `run.sh` to the directory of the LATTE executables. `run.sh` compiles `create_model_and_geometry.f90` with [FLIT](https://github.com/lanl/flit), creates the models and the geometry, and runs `x_eikonal2` with five parameter files. `param_acoustic.rb` and `param_elastic.rb` compute the first arrivals. `param_acoustic_reflection.rb` adds the reflections in the acoustic model, and `param_elastic_reflection_p.rb` and `param_elastic_reflection_s.rb` add them in the elastic model, for a P source and for an S source. `plot.rb` plots the results with [pymplot](https://github.com/lanl/pymplot).

## Results

The figures compare the traveltimes of the source at x = 0.3 km with elastic wavefields and with the data that these wavefields give at the surface. The first letter of a label is the wave that leaves the source, the second letter is the wave that leaves the reflector, and the number is the reflector. For example, PS1 is the S wave that a P wave generates at reflector 1.

### Wavefields

The gray images are snapshots of the wavefield, the colored lines mark where the LATTE traveltime equals the time of the snapshot, and the black lines are the reflectors.

<p align="center">
  <img src="wavefield_p_source.png" alt="" width="720"><br>
</p>
<p align="center"><strong>P source. Left: the P wavefield with P, PP1 and PP2. Right: the S wavefield with PS1 and PS2.</strong></p>

<p align="center">
  <img src="wavefield_s_source.png" alt="" width="720"><br>
</p>
<p align="center"><strong>S source. Left: the S wavefield with S, SS1 and SS2. Right: the P wavefield with SP1 and SP2.</strong></p>

### Data

The gray images are the seismograms at the surface, and the colored lines are the LATTE traveltimes at the receivers. An automatic gain balances the amplitudes along each trace.

<p align="center">
  <img src="data_p_source.png" alt="" width="720"><br>
</p>
<p align="center"><strong>P source. Left: the P wavefield at the surface with P, PP1 and PP2. Right: the S wavefield at the surface with PS1 and PS2.</strong></p>

<p align="center">
  <img src="data_s_source.png" alt="" width="720"><br>
</p>
<p align="center"><strong>S source. Left: the S wavefield at the surface with S, SS1 and SS2. Right: the P wavefield at the surface with SP1 and SP2.</strong></p>

The lines follow the waves in all snapshots and seismograms. At far offsets, some reflections are too weak to see. Other events, such as the direct waves in the right panels and multiple reflections, have no line.

### Finite-difference modeling

The wavefields and the data come from finite-difference modeling with the velocities of this example and absorbing boundaries on all sides. The velocities have no jump at the reflectors, so the modeling uses densities of 1, 2 and 4 g/cm³ above, between and below the reflectors to generate the reflections. The P wavefield is the divergence of the particle velocity, and the S wavefield is its curl.

## Differences from the paper

The reflected wave now leaves each point of a reflector when the incident wave arrives there. In the paper, it leaves some points earlier. The traveltimes of PP1, SS1 and SP1 change the most: at far offsets, they are now later. [doc/parameters.md](../../doc/parameters.md#forward-modeling) describes the reflection traveltimes that LATTE computes.
