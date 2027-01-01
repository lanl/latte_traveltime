#!/usr/bin/env python
"""Sources and receivers on and near a topographic surface, on grid points and
between them, in 2D.

  1. A source runs when all grid points of its cell are in the medium.
     Otherwise, x_eikonal2 stops with a message.
  2. The traveltimes between grid points are as accurate as those on grid
     points, compared with a grid that is 5 times finer. A receiver whose cell
     touches the air gets zero.
  3. FATT with the energy preconditioning converges for all kinds of
     positions, and it does not use the picks of receivers that touch the air.

Prints PASS or FAIL for each check, and plots surface_positions.png. The exit
status is 1 on failure.

Needs the LATTE binaries in <repository>/bin, or in the folder bindir, mpirun
on the PATH, and numpy and matplotlib.

Usage: [bindir=<bin>] [np=<ranks>] python surface_positions.py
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
BIN = Path(os.environ.get("bindir", HERE.parents[1] / "bin")).resolve()
RANKS = os.environ.get("np", "4")

D, NX, NZ = 10.0, 151, 51             # grid spacing in m, and grid points
FINE = 5                              # refinement of the reference grid
ITERATIONS = 20
KINDS = ("nodes", "row", "column", "cell")


def surface(x):
    """Depth of the topographic surface in m."""
    return (100 + 45 * np.sin(2 * np.pi * x / 900 + 1)
            + 20 * np.sin(2 * np.pi * x / 310))


def velocity(d: float, anomaly: bool = True) -> np.ndarray:
    """Velocity in m/s on a grid with the spacing d, zero in the air: a
    gradient below the surface, and anomalies in the true model."""
    x = np.arange(round((NX - 1) * D / d) + 1) * d
    z = np.arange(round((NZ - 1) * D / d) + 1)[:, None] * d
    depth = z - surface(x)
    v = 2000 + 3 * depth
    if anomaly:
        v = v + 300 * np.sin(2 * np.pi * x / 500) * np.exp(-depth / 150)
    return np.where(depth >= 0, v, 0.0)


TRUE = velocity(D)


def corners(x: float, z: float) -> tuple:
    """Rows and columns of the grid points around a position."""
    i, j = np.round(z / D, 6), np.round(x / D, 6)
    return np.ix_([int(np.floor(i)), int(np.ceil(i))],
                  [int(np.floor(j)), int(np.ceil(j))])


def in_medium(x: float, z: float) -> bool:
    return bool((TRUE[corners(x, z)] > 0).all())


def position(kind: str, x: float, random) -> tuple:
    """A position near x:

    nodes    on a grid point, the first one of the medium in its column
    row      between two columns, on the first row with both in the medium
    column   on a column, between the first two rows of the medium
    cell     between columns and rows, in the first cell of the medium
    surface  between two columns, exactly on the surface"""
    column = round(x / D)
    a, b = random.choice([0.2, 0.4, 0.6, 0.8], 2)
    if kind in ("row", "cell", "surface"):
        x = (column + a) * D
    else:
        x = column * D
    if kind == "surface":
        return x, float(surface(x))
    row = (TRUE[:, corners(x, 0)[1][0]] > 0).all(axis=1).argmax()
    return x, (row + (b if kind in ("column", "cell") else 0)) * D


def run(name: str, program: str, v: np.ndarray, d: float, sources, receivers,
        parameters: list, observed=None, ranks: str = RANKS) -> tuple:
    """Write the input and run x_eikonal2 or x_fatt2. Returns the folder,
    the exit status and the output."""
    folder = RUNS / name
    shutil.rmtree(folder, ignore_errors=True)
    for sub in ("model", "geometry", "observed"):
        (folder / sub).mkdir(parents=True)
    v.T.astype(np.float32).tofile(folder / "model" / "vp.bin")
    (v > 0).T.astype(np.float32).tofile(folder / "model" / "mask.bin")

    tail = ["", str(len(receivers)), *(f"{x:.4f} 0 {z:.4f} 1"
                                       for x, z in receivers)]
    for i, (x, z) in enumerate(sources, 1):
        (folder / "geometry" / f"shot_{i}.txt").write_text("\n".join(
            [str(i), "", "1", f"{x:.4f} 0 {z:.4f} 0", *tail]) + "\n")
        if observed is not None:
            observed[i - 1].astype(np.float32).tofile(
                folder / "observed" / f"shot_{i}_traveltime_p.bin")
    (folder / "geometry" / "geometry.txt").write_text(
        "".join(f"shot_{i + 1}.txt\n" for i in range(len(sources))))
    (folder / "param.rb").write_text("\n".join([
        f"nx = {v.shape[1]}", f"nz = {v.shape[0]}", f"dx = {d:g}",
        f"dz = {d:g}", f"ns = {len(sources)}",
        "file_geometry = geometry/geometry.txt",
        "which_medium = acoustic-iso", "file_vp = model/vp.bin",
        *parameters]) + "\n")
    result = subprocess.run(
        ["mpirun", "-np", ranks, str(BIN / program), "param.rb"], cwd=folder,
        env={**os.environ, "OMP_NUM_THREADS": "1"}, text=True,
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT)
    (folder / "run.log").write_text(result.stdout)
    return folder, result.returncode, result.stdout


def traveltimes(name: str, v: np.ndarray, d: float, sources,
                receivers) -> np.ndarray:
    """Traveltimes of x_eikonal2 in s: one row per source."""
    folder, status, _ = run(name, "x_eikonal2", v, d, sources, receivers,
                            ["model_name = vp", "dir_synthetic = data"])
    if status != 0:
        sys.exit(f"x_eikonal2 failed, see {folder / 'run.log'}")
    return np.array([np.fromfile(
        folder / "data" / f"shot_{i + 1}_traveltime_p.bin", np.float32)
        for i in range(len(sources))], float)


def report(passed: bool, text: str) -> bool:
    print(f"{'PASS' if passed else 'FAIL'}  {text}", flush=True)
    return passed


def check_sources() -> tuple:
    """Check 1, for sources around three parts of the surface."""
    slope = np.gradient(surface(np.arange(NX) * D), D)
    inside = slice(20, NX - 20)
    parts = [20 + int(k) for k in (slope[inside].argmin(),
                                   slope[inside].argmax(),
                                   np.abs(slope[inside]).argmin())]
    points, runs, passed = [], [], True
    for column in parts:
        for fraction in (0, 0.4, 0.8):
            x = (column + fraction) * D
            for below in (0, 3, 6, 9, 12, 15, 18):
                z = float(surface(x)) + below
                _, status, output = run(
                    "source", "x_eikonal2", TRUE, D, [(x, z)], [(x, 400.0)],
                    ["model_name = vp", "dir_synthetic = data"], ranks="1")
                points.append((x, z))
                runs.append(status == 0)
                passed &= (runs[-1] if in_medium(x, z) else
                           status != 0 and "is in air" in output)
    report(passed, f"1. {len(runs)} source positions: {sum(runs)} in the "
           f"medium run, {len(runs) - sum(runs)} that touch the air stop")
    return passed, parts, np.array(points), np.array(runs)


def check_traveltimes(sources: dict, receivers: dict) -> tuple:
    """Check 2. Returns the traveltimes of the fine grid for check 3."""
    passed, observed = True, {}
    every = [p for kind in KINDS for p in receivers[kind]]
    n = len(receivers["nodes"])
    for kind in KINDS:
        # The receivers that touch the air are only on the coarse grid
        coarse = traveltimes(f"times_{kind}", TRUE, D, sources[kind],
                             every + receivers["surface"])
        fine = traveltimes(f"times_{kind}_fine", velocity(D / FINE),
                           D / FINE, sources[kind], every)
        observed[kind] = {k: fine[:, i * n:(i + 1) * n]
                          for i, k in enumerate(KINDS)}
        offset = np.array([[np.hypot(x - a, z - b) for a, b in every]
                           for x, z in sources[kind]])
        times, air = coarse[:, :len(every)], coarse[:, len(every):]
        # RMS error for each kind of receivers
        rms = np.sqrt(((times - fine) ** 2).reshape(
            len(sources[kind]), len(KINDS), n).mean(axis=(0, 2)))
        if kind == "nodes":
            limit = 1.1 * rms[0]
        good = (rms.max() < limit and (times[offset > 0.1] > 0).all()
                and (air == 0).all())
        passed &= report(good, f"2. traveltimes, sources: {kind}")
    return passed, observed


def check_fatt(sources: dict, receivers: dict, observed: dict) -> tuple:
    """Check 3. Returns the last inverted model."""
    start, medium = velocity(D, anomaly=False), TRUE > 0
    top = medium & (np.arange(NZ)[:, None] * D - surface(np.arange(NX) * D)
                    < 100)
    error = lambda v: np.sqrt(np.mean((v - TRUE)[top] ** 2))

    def invert(name: str, kind: str, points: list, data: np.ndarray):
        folder, status, _ = run(name, "x_fatt2", start, D, sources[kind],
                                points, [
            "model_update = vp", "dir_record = observed", "dir_working = out",
            f"niter_max = {ITERATIONS}", "misfit_type = absolute-difference",
            "yn_precond = y", "process_grad = mask, smooth, mask",
            "grad_mask = model/mask.bin", "grad_smoothx = 40",
            "grad_smoothz = 30", "step_max_vp = 100", "min_vp = 1000",
            "max_vp = 5000"], data)
        if status != 0:
            sys.exit(f"x_fatt2 failed, see {folder / 'run.log'}")
        misfit = np.loadtxt(folder / "out" / "data_misfit.txt")[:, 1]
        file = (folder / "out" / f"iteration_{ITERATIONS}" / "model"
                / "updated_vp.bin")
        return (np.fromfile(file, np.float32).reshape(NX, NZ).T,
                misfit[-1] / misfit[0])

    passed = True
    for kind in KINDS:
        model, ratio = invert(f"fatt_{kind}", kind, receivers[kind],
                              observed[kind][kind])
        passed &= report(
            ratio < 0.05 and error(model) < 0.6 * error(start)
            and (model[~medium] == 0).all(),
            f"3. FATT, sources and receivers: {kind}")

    # Every fourth receiver touches the air, and its picks are wrong
    points, data = list(receivers["cell"]), observed["cell"]["cell"].copy()
    points[::4], data[:, ::4] = receivers["surface"][::4], 1.0
    wrong, _ = invert("fatt_air", "cell", points, data)
    data[:, ::4] = -1.0                                 # no picks
    missing, _ = invert("fatt_air_missing", "cell", points, data)
    passed &= report(np.array_equal(wrong, missing),
                     "3. FATT, receivers that touch the air are not used")
    return passed, model


def plot(sources: list, parts: list, points: np.ndarray, runs: np.ndarray,
         model: np.ndarray) -> None:
    """Models, and the source positions of check 1."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Arimo", "Helvetica",
                            "Nimbus Sans", "DejaVu Sans"],
        "font.size": 7.5, "axes.labelsize": 8.5, "legend.fontsize": 8,
        "axes.linewidth": 0.6})
    size = (6.5, 4.25)
    figure = plt.figure(figsize=size)

    def panel(k: int, x0: float, top: float, width: float, height: float,
              unit: str):
        axes = figure.add_axes([x0 / size[0], 1 - (top + height) / size[1],
                                width / size[0], height / size[1]])
        axes.xaxis.tick_top()
        axes.xaxis.set_label_position("top")
        axes.tick_params(length=2.5, width=0.6, pad=2)
        axes.set_xlabel(f"Horizontal position ({unit})", labelpad=3)
        axes.set_ylabel(f"Depth ({unit})", labelpad=2)
        axes.text(0.04 / width, 1 - 0.05 / height, f"({'abcd'[k]})",
                  fontsize=8.5, va="top", transform=axes.transAxes, zorder=9,
                  bbox={"fc": "w", "ec": "none", "pad": 1.2})
        return axes

    # True and inverted model
    h = D / 2000
    for k, v in enumerate((TRUE, model)):
        axes = panel(k, 0.47 + 3.25 * k, 0.37, 2.7, 0.9, "km")
        image = axes.imshow(
            np.ma.masked_equal(v, 0) / 1000, cmap="jet", vmin=1.7, vmax=3.2,
            aspect="auto", interpolation="nearest",
            extent=[-h, (NX - 1) * D / 1000 + h, (NZ - 1) * D / 1000 + h, -h])
        x, z = np.array(sources).T / 1000
        axes.plot(x, z, "*", ms=6.5, color="yellow", mec="k", mew=0.5,
                  clip_on=False)
    bar = figure.add_axes([0.47 / size[0], 1 - 1.43 / size[1],
                           2.7 / size[0], 0.08 / size[1]])
    figure.colorbar(image, cax=bar, orientation="horizontal",
                    ticks=[2, 2.5, 3]).set_label("P-wave velocity (km/s)",
                                                 labelpad=1)
    bar.tick_params(length=2, pad=1.5)

    # Grid points and source positions on a slope and on a flat part
    row, column = np.indices(TRUE.shape)
    for k, part in enumerate((parts[0], parts[2])):
        axes = panel(2 + k, 0.47 + 3.25 * k, 2.15, 2.7, 1.75, "m")
        middle = np.floor(surface((part + 0.5) * D) / D) * D
        x = np.linspace((part - 1.5) * D, (part + 2.5) * D, 200)
        axes.fill_between(x, surface(x), middle + 35, color="#ffff80", lw=0)
        axes.plot(x, surface(x), "k", lw=1.2)
        for near, fill in ((TRUE > 0, "k"), (TRUE == 0, "w")):
            axes.plot(column[near] * D, row[near] * D, "o", ms=5, mfc=fill,
                      mec="k", mew=0.8, zorder=5)
        for good, style in ((runs, dict(marker="*", color="b", mec="none",
                                        ms=7.5)),
                            (~runs, dict(marker="x", color="r", ms=6,
                                         mew=1.6))):
            axes.plot(*points[good].T, ls="", zorder=6, **style)
        axes.set_xticks(np.arange(part - 1, part + 3) * D)
        axes.set_yticks(np.arange(middle - 20, middle + 31, 10))
        axes.grid(color="k", lw=0.3)
        axes.set_xlim(x[0], x[-1])
        axes.set_ylim(middle + 35, middle - 25)

    line = lambda **style: Line2D([], [], **style)
    figure.legend(
        [line(ls="", marker="o", color="k", ms=5),
         line(ls="", marker="o", mfc="w", mec="k", mew=0.8, ms=5),
         line(color="k", lw=1.2),
         line(ls="", marker="*", color="b", mec="none", ms=8),
         line(ls="", marker="x", color="r", ms=6, mew=1.6)],
        ["Grid point, medium", "Grid point, air", "Surface", "Valid source",
         "Invalid source"], ncol=5, loc="lower center", frameon=False,
        handlelength=1.3, handletextpad=0.5, columnspacing=1.4, borderpad=0,
        borderaxespad=0.5)
    figure.savefig(HERE / "surface_positions.png", dpi=220)


def main() -> None:
    random = np.random.default_rng(1)
    sources = {kind: [position(kind, x, random)
                      for x in np.arange(50, 1500, 100)] for kind in KINDS}
    receivers = {kind: [position(kind, x, random)
                        for x in np.arange(20, 1481, 20)]
                 for kind in (*KINDS, "surface")}
    # Positions on the surface whose cells touch the air
    receivers["surface"] = [p if not in_medium(*p) else (p[0], p[1] - 5)
                            for p in receivers["surface"]]

    first, parts, points, runs = check_sources()
    second, observed = check_traveltimes(sources, receivers)
    third, model = check_fatt(sources, receivers, observed)
    plot(sources["cell"], parts, points, runs, model)
    sys.exit(0 if first and second and third else 1)


if __name__ == "__main__":
    main()
