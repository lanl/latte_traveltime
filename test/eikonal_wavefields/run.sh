#!/bin/bash

set -e

# Create the models and the geometries; the programs need FLIT and RGM
make

# Compute the traveltimes and the wavefields, and plot both
python3 wavefields.py
