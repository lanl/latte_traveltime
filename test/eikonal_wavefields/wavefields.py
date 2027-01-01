#!/usr/bin/env python
"""First-arrival traveltimes of one shot in the models of three examples,
compared with wavefields:

  relocation_2d  P and S waves in an elastic model with topography
  tloc_fracture  P waves in an acoustic model with fractures
  topo_2d        P waves of a source on the surface of an acoustic model
                 with topography

The script reads the models and geometries that make writes to
run/<example>/, computes the traveltimes with x_eikonal2 and the wavefields
with OWL (https://github.com/lanl/owl), and plots both in validation.png.

Needs the LATTE binaries in <repository>/bin, mpirun and the OWL program
owl_modeling2_cuda or owl_modeling2 on the PATH, and numpy and matplotlib.

Usage: python wavefields.py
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
H, DT, DATA_DT = 2.5, 2e-4, 1e-3      # grid spacing and time steps of OWL

# Arial, or a metric-compatible substitute
STYLE = {"font.family": "sans-serif",
         "font.sans-serif": ["Arial", "Liberation Sans", "Arimo",
                             "Helvetica", "Nimbus Sans", "DejaVu Sans"],
         "font.size": 7.5, "axes.labelsize": 8.5, "legend.fontsize": 8,
         "axes.linewidth": 0.6}
BOX = {"fc": "w", "ec": "none", "pad": 1.2}

# example:   folder of the model
# size:      number of grid points in x and z
# shot:      shot number in the geometry of the example
# receivers: number of receivers in use; they lie at or near the surface
# wave:      p or s
# f0:        frequency of the Ricker wavelet in Hz
# time:      time of the snapshot and time range of the seismograms in s
# clip:      gray range, relative to the largest amplitude
CASES = [
    dict(example="relocation_2d", size=(301, 301), shot=3, receivers=101,
         wave="p", f0=30.0, time=(0.35, 0.45, 1.0), clip=0.01),
    dict(example="relocation_2d", size=(301, 301), shot=3, receivers=101,
         wave="s", f0=25.0, time=(0.55, 0.65, 1.4), clip=0.1),
    dict(example="tloc_fracture", size=(501, 301), shot=7, receivers=50,
         wave="p", f0=15.0, time=(0.85, 1.4, 2.3), clip=0.01),
    dict(example="topo_2d", size=(301, 101), shot=10, receivers=301,
         wave="p", f0=25.0, time=(0.3, 0.0, 0.8), clip=0.01),
]


def read_input(case: dict) -> None:
    """Velocities, source and receivers of the shot, from the example."""
    folder, (nx, nz) = RUNS / case["example"], case["size"]
    names = ["vp", "vs"] if case["example"] == "relocation_2d" else ["vp"]
    case["model"] = {
        name: np.fromfile(folder / "model" / f"{name}.bin", np.float32)
        .reshape(nx, nz).T for name in names}

    text = folder / "geometry" / f"shot_{case['shot']}_geometry.txt"
    values = np.array(text.read_text().split(), float)
    case["source"] = values[[2, 4]]
    case["receiver"] = values[7:].reshape(-1, 4)[:case["receivers"], [0, 2]]


def run(case: dict, program: str, h: float, model: dict, source: list,
        receivers: np.ndarray, parameters: list) -> Path:
    """Write the input of LATTE or OWL, run the program, return its folder."""
    folder = RUNS / case["example"] / f"{Path(program).name}_{case['wave']}"
    shutil.rmtree(folder, ignore_errors=True)
    (folder / "model").mkdir(parents=True)
    (folder / "geometry").mkdir()

    for name, values in model.items():
        values.T.astype(np.float32).tofile(
            folder / "model" / f"{name}.bin")           # z fastest
    nz, nx = model["vp"].shape

    lines = ["1", "", str(len(source)), *source, "", str(len(receivers))]
    lines += [f"{a:.4f} 0 {b:.4f} 1" for a, b in receivers]
    (folder / "geometry" / "shot_1_geometry.txt").write_text(
        "\n".join(lines) + "\n")
    (folder / "geometry" / "geometry.txt").write_text("shot_1_geometry.txt\n")
    (folder / "param.rb").write_text("\n".join([
        f"nx = {nx}", f"nz = {nz}", f"dx = {h:g}", f"dz = {h:g}",
        "ns = 1", "file_geometry = geometry/geometry.txt",
        f"which_medium = {'elastic' if 'vs' in model else 'acoustic'}-iso",
        f"model_name = {', '.join(model)}",
        *(f"file_{name} = model/{name}.bin" for name in model),
        "dir_synthetic = data", "dir_snapshot = snapshot",
        *parameters]) + "\n")

    with open(folder / "run.log", "w") as log:
        code = subprocess.run([MPIRUN, "-np", "1", program, "param.rb"],
                              cwd=folder, stdin=subprocess.DEVNULL,
                              stdout=log, stderr=subprocess.STDOUT).returncode
    if code != 0:
        sys.exit(f"{case['example']}: {program} failed, see "
                 f"{folder / 'run.log'}")
    return folder


def traveltimes(case: dict) -> tuple:
    """LATTE: the traveltime field and the traveltimes at the receivers.
    The source starts at 0 s."""
    x, z = case["source"]
    folder = run(case, LATTE, D, case["model"], [f"{x:.4f} 0 {z:.4f} 0"],
                 case["receiver"], ["snaps = 0, 1, 1"])
    file = f"shot_1_traveltime_{case['wave']}.bin"
    field = np.fromfile(folder / "snapshot" / file, np.float32)
    field = field.reshape(case["size"]).T
    return (np.ma.masked_where(case["model"]["vp"] == 0, field),
            np.fromfile(folder / "data" / file, np.float32))


def wavefield(case: dict) -> tuple:
    """OWL: a snapshot and the seismograms. In the acoustic models, both
    show the pressure. In the elastic model, they show the divergence (P) or
    the curl (S) of the particle velocity.

    All times count from the start of the Ricker wavelet."""
    elastic, f0 = "vs" in case["model"], case["f0"]
    snapshot, _, end = case["time"]

    # Each grid point of LATTE becomes a block of grid points of OWL
    nx, nz = (round((n - 1) * D / H) + 1 for n in case["size"])
    i, j = (np.floor(np.arange(n) * H / D + 0.5).astype(int) for n in (nz, nx))
    model = {name: v[np.ix_(i, j)] for name, v in case["model"].items()}
    model["rho"] = np.full((nz, nx), 1000.0)

    # Explosion, or four forces that form a torque and radiate S waves
    x, z = case["source"]
    points = [(x, z, "explosion")]
    if case["wave"] == "s":
        points = [(x, z - H, "force 90 0"), (x, z + H, "force -90 0"),
                  (x - H, z, "force 180 0"), (x + H, z, "force 0 0")]
    source = [f"{a:.4f} 0 {b:.4f}\n{kind}\nricker {f0:g} 1.0e6 0\n0 0\n"
              for a, b, kind in points]

    # Four receivers around each position give the spatial derivatives
    receivers = case["receiver"]
    if elastic:
        around = np.array([[H, 0], [-H, 0], [0, H], [0, -H]])
        receivers = (receivers[:, None] + around).reshape(-1, 2)

    folder = run(case, OWL, H, model, source, receivers, [
        "npml = 40", f"dt = {DT:g}", f"data_dt = {DATA_DT:g}",
        f"tmax = {end + 3 / f0:g}", f"snaps = {snapshot:g}, 1, {snapshot:g}"])

    def image(name):
        file = f"shot_1_forward_wavefield_{name}_1.bin"
        return np.fromfile(folder / "snapshot" / file,
                           np.float32).reshape(nx, nz).T

    def traces(name):
        file = folder / "data" / f"shot_1_seismogram_{name}.su"
        values = np.fromfile(file, np.float32).reshape(len(receivers), -1)
        return values[:, 60:]                           # without the headers

    if not elastic:
        field, data = image("p"), traces("p")
    else:
        (vz_z, vz_x), (vx_z, vx_x) = (np.gradient(image(c)) for c in "zx")
        right, left, below, above = range(4)
        vx, vz = (traces(c).reshape(len(case["receiver"]), 4, -1)
                  for c in "xz")
        if case["wave"] == "p":
            field = vx_x + vz_z
            data = (vx[:, right] - vx[:, left] + vz[:, below] - vz[:, above])
        else:
            field = vx_z - vz_x
            data = (vx[:, below] - vx[:, above] - vz[:, right] + vz[:, left])
    data = data / np.abs(data).max(axis=1, keepdims=True)
    return field, data, np.arange(data.shape[1]) * DATA_DT


def plot(results: list) -> None:
    """Snapshots and seismograms of OWL with the traveltimes of LATTE."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(STYLE)
    width, heights = 2.71, (2.71, 1.25, 1.63, 1.25)
    size = (6.5, sum(heights) + 4 * 0.44 + 0.27)
    figure = plt.figure(figsize=size)
    # Row and column of the snapshot and of the seismograms of each case
    places = [((0, 0), (1, 0)), ((0, 1), (1, 1)), ((2, 0), (2, 1)),
              ((3, 0), (3, 1))]

    def panel(place: tuple, ylabel: str):
        row, column = place
        x0 = 0.45 + column * 3.26
        y0 = size[1] - sum(heights[:row + 1]) - row * 0.44 - 0.37
        axes = figure.add_axes([x0 / size[0], y0 / size[1],
                                width / size[0], heights[row] / size[1]])
        axes.xaxis.tick_top()
        axes.xaxis.set_label_position("top")
        axes.tick_params(length=2.5, width=0.6, pad=2)
        axes.set_xlabel("Horizontal position (km)", labelpad=3)
        axes.set_ylabel(ylabel, labelpad=2)
        axes.text(0.04 / width, 1 - 0.05 / heights[row],
                  f"({'abcdefgh'[2 * row + column]})", fontsize=8.5, va="top",
                  transform=axes.transAxes, bbox=BOX, zorder=9)
        return axes

    for case, (upper, lower), (field, arrivals, snapshot, data, time) in zip(
            CASES, places, results):
        x1, z1 = (np.array(case["size"]) - 1) * D / 1000
        x, z = (np.arange(n) * D / 1000 for n in case["size"])
        half, (now, start, end) = H / 2000, case["time"]

        # Snapshot, and the contour traveltime = time of the snapshot
        axes = panel(upper, "Depth (km)")
        clip = case["clip"] * np.abs(snapshot).max()
        axes.imshow(snapshot, cmap="gray", vmin=-clip, vmax=clip,
                    aspect="auto", interpolation="bilinear",
                    extent=[-half, x1 + half, z1 + half, -half])
        axes.contour(x, z, field, [now], colors="r", linewidths=1.2, zorder=5)
        air = case["model"]["vp"] == 0
        if air.any():
            surface = (air.sum(axis=0) - 0.5) * D / 1000
            axes.fill_between(x, 0, surface, step="mid", fc="w", ec="k",
                              lw=0.7, zorder=4)
        axes.plot(*case["source"] / 1000, "*", ms=8.5, color="yellow",
                  mec="k", mew=0.6, zorder=8)
        axes.text(0.985, 0.04, f"{now:.2f} s", ha="right", bbox=BOX,
                  transform=axes.transAxes, zorder=7)
        axes.set_xlim(0, x1)
        axes.set_ylim(z1, 0)

        # Seismograms, and the traveltimes at the receivers
        axes = panel(lower, "Time (s)")
        position = case["receiver"][:, 0] / 1000
        half = (position[1] - position[0]) / 2
        axes.imshow(data.T, cmap="gray", vmin=-case["clip"],
                    vmax=case["clip"], aspect="auto",
                    interpolation="bilinear",
                    extent=[position[0] - half, position[-1] + half,
                            time[-1] + DATA_DT / 2, time[0] - DATA_DT / 2])
        axes.plot(position, arrivals, "r", lw=1.2)
        axes.set_xlim(0, x1)
        axes.set_ylim(end, start)

    figure.legend([Line2D([], [], color="r", lw=1.4),
                   Line2D([], [], ls="", marker="*", ms=8.5, color="yellow",
                          mec="k", mew=0.6)],
                  ["LATTE traveltime", "Source"], ncol=2, loc="lower center",
                  frameon=False, handlelength=2.2, columnspacing=1.8,
                  borderpad=0, borderaxespad=0.3)
    figure.savefig(HERE / "validation.png", dpi=220)


def main() -> None:
    for program, text in (
            (LATTE, "the LATTE binaries in <repository>/bin"),
            (OWL, "owl_modeling2_cuda or owl_modeling2 on the PATH"),
            (MPIRUN, "mpirun on the PATH")):
        if program is None:
            sys.exit(f"wavefields.py needs {text}")
    for case in CASES:
        read_input(case)
    plot([traveltimes(case) + wavefield(case) for case in CASES])


if __name__ == "__main__":
    main()
