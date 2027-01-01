#!/usr/bin/env python
"""First-arrival traveltimes of four 2D sources close to a strong velocity
contrast, to air, or to a source point that starts earlier:

  fault  a fault that ruptures up-dip from its deep end
  two    two source points, the second one later and in a slower medium
  gap    a source next to an air-filled gap
  layer  a source right below a slower layer

For each case, the script builds the model and the geometry, computes the
traveltimes with x_eikonal2 and the acoustic wavefield with OWL
(https://github.com/lanl/owl), and plots both in validation.png. The runs
go to run/<case>/.

Needs the LATTE binaries in <repository>/bin, mpirun and the OWL program
owl_modeling2_cuda or owl_modeling2 on the PATH, and numpy and matplotlib.

Usage: python corner_cases.py
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")

HERE = Path(__file__).resolve().parent
RUNS = HERE / "run"
LATTE = shutil.which(HERE.parents[1] / "bin" / "x_eikonal2")
OWL = shutil.which("owl_modeling2_cuda") or shutil.which("owl_modeling2")
MPIRUN = shutil.which("mpirun")

D = 10.0                              # grid spacing of LATTE in m

# Arial, or a metric-compatible substitute
STYLE = {"font.family": "sans-serif",
         "font.sans-serif": ["Arial", "Liberation Sans", "Arimo",
                             "Helvetica", "Nimbus Sans", "DejaVu Sans"],
         "font.size": 7.5, "axes.labelsize": 8.5, "legend.fontsize": 8,
         "axes.linewidth": 0.6}
GREEN = "#00d000"
BOX = {"fc": "w", "ec": "none", "pad": 1.2}


def fault_points() -> np.ndarray:
    """270 points along the fault: x, z and the rupture time of each one
    for a rupture velocity of 2500 m/s."""
    deep, shallow = np.array([3000.0, 3000.0]), np.array([5000.0, 1200.0])
    length = np.hypot(*(shallow - deep))
    s = np.linspace(0.0, length, 270)
    return np.column_stack([deep + (shallow - deep) * s[:, None] / length,
                            s / 2500.0])


def air_gap(x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """2000 m/s below 95 m of air, and an air-filled gap down to 305 m."""
    air = (z < 95) | ((x > 615) & (x < 635) & (z < 305))
    return np.where(air, 0.0, 2000.0)


def line(x, z) -> np.ndarray:
    """Receivers along a line: x and z."""
    x, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(z, float))
    return np.column_stack([x, z])


# size:      model size in x and z in m
# velocity:  velocity in m/s as a function of x and z in m
# source:    x, z and start time of each source point
# receivers: x and z of each receiver
# owl:       grid spacing, time step and Ricker frequency of the wavefield
# time:      time of the snapshot and time range of the seismograms in s
# depth:     depth range of the snapshot in km
# clip:      gray range of the snapshot, relative to its largest amplitude
CASES = {
    "fault": dict(
        size=(8000, 4000), velocity=lambda x, z: 1800 + 0.7 * z,
        source=fault_points(), receivers=line(np.arange(0, 8001, 40), 0),
        owl=(5.0, 4e-4, 15.0), time=(1.0, 0.9, 2.4), depth=(0.0, 4.0),
        clip=0.008),
    "two": dict(
        size=(1200, 800),
        velocity=lambda x, z: np.where(x < 605, 3000.0, 1500.0),
        source=np.array([[400.0, 400.0, 0.0], [900.0, 400.0, 0.35]]),
        receivers=line(1150, np.arange(0, 801, 5)),
        owl=(2.0, 2e-4, 40.0), time=(0.25, 0.25, 0.7), depth=(0.1, 0.7),
        clip=0.008),
    "gap": dict(
        size=(1200, 600), velocity=air_gap,
        source=np.array([[600.0, 200.0, 0.0]]),
        receivers=line([x for x in range(0, 1201, 5)
                        if not 610 < x < 640], 150),
        owl=(1.0, 2e-4, 30.0), time=(0.15, 0.0, 0.45), depth=(0.0, 0.6),
        clip=0.004),
    "layer": dict(
        size=(600, 300),
        velocity=lambda x, z: np.where(z < 205, 2000.0, 4000.0),
        source=np.array([[300.0, 210.0, 0.0]]),
        receivers=line(np.arange(0, 601, 5), 0),
        owl=(1.0, 1e-4, 60.0), time=(0.09, 0.08, 0.2), depth=(0.0, 0.3),
        clip=0.008),
}


def run(name: str, program: str, h: float, source: list,
        parameters: list) -> tuple:
    """Write the input of LATTE or OWL for a grid with the spacing h, and
    run the program. Returns its folder, and x, z and the velocity."""
    folder = RUNS / name / Path(program).name
    shutil.rmtree(folder, ignore_errors=True)
    (folder / "model").mkdir(parents=True)
    (folder / "geometry").mkdir()

    x, z = (np.arange(0, size + h / 2, h) for size in CASES[name]["size"])
    vp = CASES[name]["velocity"](*np.meshgrid(x, z))
    for file, values in (("vp", vp), ("rho", np.full(vp.shape, 1000.0))):
        values.T.astype(np.float32).tofile(
            folder / "model" / f"{file}.bin")           # z fastest

    receivers = CASES[name]["receivers"]
    lines = ["1", "", str(len(source)), *source, "", str(len(receivers))]
    lines += [f"{a:.4f} 0 {b:.4f} 1" for a, b in receivers]
    (folder / "geometry" / "shot_1_geometry.txt").write_text(
        "\n".join(lines) + "\n")
    (folder / "geometry" / "geometry.txt").write_text("shot_1_geometry.txt\n")
    (folder / "param.rb").write_text("\n".join([
        f"nx = {x.size}", f"nz = {z.size}", f"dx = {h:g}", f"dz = {h:g}",
        "ns = 1", "file_geometry = geometry/geometry.txt",
        "which_medium = acoustic-iso", "file_vp = model/vp.bin",
        "dir_synthetic = data", "dir_snapshot = snapshot",
        *parameters]) + "\n")

    with open(folder / "run.log", "w") as log:
        code = subprocess.run([MPIRUN, "-np", "1", program, "param.rb"],
                              cwd=folder, stdin=subprocess.DEVNULL,
                              stdout=log, stderr=subprocess.STDOUT).returncode
    if code != 0:
        sys.exit(f"{name}: {program} failed, see {folder / 'run.log'}")
    return folder, x, z, vp


def traveltimes(name: str) -> dict:
    """LATTE: the traveltime field and the traveltimes at the receivers."""
    source = [f"{x:.4f} 0 {z:.4f} {t:.7f}"
              for x, z, t in CASES[name]["source"]]
    folder, x, z, vp = run(name, LATTE, D, source,
                           ["model_name = vp", "snaps = 0, 1, 1"])
    file = "shot_1_traveltime_p.bin"
    field = np.fromfile(folder / "snapshot" / file, np.float32)
    field = field.reshape(x.size, z.size).T
    return {"x": x, "z": z, "field": np.ma.masked_where(vp == 0, field),
            "arrivals": np.fromfile(folder / "data" / file, np.float32)}


def wavefield(name: str) -> dict:
    """OWL: a snapshot of the pressure, and the seismograms.

    All times count from the onset of the Ricker wavelet, 1/f0 before its
    peak. OWL starts the wavelet earlier by delay, where it is still zero."""
    h, dt, f0 = CASES[name]["owl"]
    snapshot, _, end = CASES[name]["time"]
    delay = 0.5 / f0
    source = [f"{x:.4f} 0 {z:.4f}\nexplosion\n"
              f"ricker {f0:g} 1.0e6 {t:.7f}\n0 0\n"
              for x, z, t in CASES[name]["source"]]
    folder, x, z, _ = run(name, OWL, h, source, [
        "model_name = vp, rho", "file_rho = model/rho.bin", "npml = 40",
        "f0_factor = 1.5", f"dt = {dt:g}", f"data_dt = {5 * dt:g}",
        f"tmax = {end + delay + 3 / f0:g}",
        f"snaps = {snapshot + delay:g}, 1, {snapshot + delay:g}"])

    pressure = np.fromfile(
        folder / "snapshot" / "shot_1_forward_wavefield_p_1.bin", np.float32)
    traces = np.fromfile(folder / "data" / "shot_1_seismogram_p.su",
                         np.float32)
    traces = traces.reshape(len(CASES[name]["receivers"]), -1)[:, 60:]
    return {"snapshot": pressure.reshape(x.size, z.size).T,
            "traces": traces / np.abs(traces).max(axis=1, keepdims=True),
            "time": np.arange(traces.shape[1]) * 5 * dt - delay}


def plot(results: dict) -> None:
    """Snapshots and seismograms of OWL with the traveltimes of LATTE."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(STYLE)
    width, height, step = 2.71, 1.355, 1.795
    size = (6.5, 4 * step + 0.27)
    figure = plt.figure(figsize=size)

    def panel(k: int, xlabel: str, ylabel: str):
        x0 = 0.45 + (k % 2) * 3.26
        y0 = size[1] - (k // 2) * step - 0.37 - height
        axes = figure.add_axes([x0 / size[0], y0 / size[1],
                                width / size[0], height / size[1]])
        axes.xaxis.tick_top()
        axes.xaxis.set_label_position("top")
        axes.tick_params(length=2.5, width=0.6, pad=2)
        axes.set_xlabel(xlabel, labelpad=3)
        axes.set_ylabel(ylabel, labelpad=2)
        axes.text(0.014, 0.965, f"({'abcdefgh'[k]})", fontsize=8.5,
                  va="top", transform=axes.transAxes, bbox=BOX, zorder=9)
        return axes

    def image(axes, values, x, y, clip, interpolation="bilinear"):
        dx, dy = (x[1] - x[0]) / 2, (y[1] - y[0]) / 2
        axes.imshow(values, cmap="gray", vmin=-clip, vmax=clip, aspect="auto",
                    extent=[x[0] - dx, x[-1] + dx, y[-1] + dy, y[0] - dy],
                    interpolation=interpolation)

    for row, (name, (latte, owl)) in enumerate(results.items()):
        case = CASES[name]
        source, receivers = case["source"] / 1000, case["receivers"] / 1000
        (x1, z1), h = np.array(case["size"]) / 1000, case["owl"][0] / 1000
        (top, bottom), (snapshot, start, end) = case["depth"], case["time"]

        # Snapshot, and the contour traveltime = time of the snapshot
        axes = panel(2 * row, "Horizontal position (km)", "Depth (km)")
        image(axes, owl["snapshot"], np.arange(0, x1 + h / 2, h),
              np.arange(0, z1 + h / 2, h),
              case["clip"] * np.abs(owl["snapshot"]).max())
        axes.contour(latte["x"] / 1000, latte["z"] / 1000, latte["field"],
                     [snapshot], colors="r", linewidths=1.2, zorder=5)
        axes.set_xlim(0, x1)
        axes.set_ylim(bottom, top)
        axes.text(0.985, 0.04, f"{snapshot:.2f} s", ha="right", bbox=BOX,
                  transform=axes.transAxes, zorder=7)

        # Interfaces, air and sources
        center = dict(ha="center", va="center", bbox=BOX, zorder=7)
        if name == "fault":
            for color, lw in (("k", 2.6), ("yellow", 1.3)):
                axes.plot(source[:, 0], source[:, 1], color, lw=lw, zorder=6)
            source = source[:1]
        elif name == "two":
            axes.axvline(0.605, color="k", lw=0.8)
            axes.text(0.3, 0.135, "3,000 m/s", **center)
            axes.text(0.715, 0.135, "1,500 m/s", **center)
            axes.text(0.465, 0.4, "0 s", **center)
            axes.text(0.995, 0.4, "0.35 s", **center)
        elif name == "gap":
            axes.fill([0, 1.2, 1.2, 0.635, 0.635, 0.615, 0.615, 0],
                      [0, 0, 0.095, 0.095, 0.305, 0.305, 0.095, 0.095],
                      fc="w", ec="k", lw=0.7, zorder=4)
            axes.text(0.8, 0.047, "Air", **center)
        else:
            axes.axhline(0.205, color="k", lw=0.8)
            axes.text(0.075, 0.182, "2,000 m/s", **center)
            axes.text(0.075, 0.23, "4,000 m/s", **center)
        axes.plot(source[:, 0], source[:, 1], "*", ms=8.5, color="yellow",
                  mec="k", mew=0.6, zorder=8)

        # Receivers at regular positions, NaN where the line has a gap
        along = receivers[:, 1 if name == "two" else 0]
        spacing = np.diff(along).min()
        index = np.rint((along - along[0]) / spacing).astype(int)
        position = along[0] + spacing * np.arange(index[-1] + 1)
        regular = np.full((position.size, 3), np.nan)
        regular[index] = np.column_stack([receivers, latte["arrivals"]])
        shown = (regular[:, 1] >= top) & (regular[:, 1] <= bottom)
        axes.plot(regular[:, 0], np.where(shown, regular[:, 1], np.nan),
                  color=GREEN, lw=1.6, clip_on=False, zorder=5.5,
                  solid_capstyle="butt")

        # Seismograms, and the traveltimes at the receivers
        axes = panel(2 * row + 1, "Depth (km)" if name == "two"
                     else "Horizontal position (km)", "Time (s)")
        traces = np.full((owl["time"].size, position.size), np.nan)
        traces[:, index] = owl["traces"].T
        image(axes, traces, position, owl["time"], 0.02,
              "nearest" if name == "gap" else "bilinear")
        axes.plot(position, regular[:, 2], "r", lw=1.2)
        axes.set_xlim(position[0], position[-1])
        axes.set_ylim(end, start)

    figure.legend([Line2D([], [], color="r", lw=1.4),
                   Line2D([], [], ls="", marker="*", ms=8.5, color="yellow",
                          mec="k", mew=0.6),
                   Line2D([], [], color=GREEN, lw=1.6)],
                  ["LATTE traveltime", "Source", "Receivers"], ncol=3,
                  loc="lower center", frameon=False, handlelength=2.2,
                  columnspacing=1.8, borderpad=0, borderaxespad=0.3)
    figure.savefig(HERE / "validation.png", dpi=220)


def main() -> None:
    for program, text in (
            (LATTE, "the LATTE binaries in <repository>/bin"),
            (OWL, "owl_modeling2_cuda or owl_modeling2 on the PATH"),
            (MPIRUN, "mpirun on the PATH")):
        if program is None:
            sys.exit(f"corner_cases.py needs {text}")
    plot({name: (traveltimes(name), wavefield(name)) for name in CASES})


if __name__ == "__main__":
    main()
