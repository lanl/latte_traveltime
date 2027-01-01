#!/usr/bin/env python
"""Examples for misc/check_input.py, which checks the input of a LATTE run.

Writes the input of small examples to run/<example>, seven in 2D and four in
3D, and runs the check in each folder. One example in 2D and one in 3D are
correct, and the others have typical errors. For the examples surface and
rounding, the script then moves the sources and receivers to the usable depths
in check_input.txt and checks the input again.

Prints the output of each check, and PASS if it has the expected marks or FAIL
otherwise. Plots check_script.png and check_script_3d.png. The exit status is
1 on failure.

Needs numpy and matplotlib. It does not run LATTE.

Usage: python check_script.py
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")

HERE = Path(__file__).resolve().parent
RUNS = HERE / "run"
CHECK = HERE.parents[1] / "misc" / "check_input.py"

D = 10.0                              # grid spacing in m
NX, NY, NZ = 101, 31, 41              # grid points, with NY for 3D
PLOTTED = 22                          # receiver in the 3D figure


def surface(x, y=0):
    """Depth of the topographic surface in m. In 2D, y is zero."""
    return (80 + 40 * np.sin(2 * np.pi * x / 700 + 1)
            + 20 * np.sin(2 * np.pi * y / 400))


def on_nodes(x, y):
    """Positions x, y, z on the first grid point of the medium below the
    surface, for all combinations of x and y."""
    x, y = (a.ravel() for a in np.meshgrid(x, y))
    return np.column_stack([x, y, np.ceil(surface(x, y) / D) * D])


def correct_input(ny: int = 1, program: str = "fatt") -> SimpleNamespace:
    """A correct input, with the sources and receivers on the surface."""
    x, y, z = np.ix_(*(np.arange(n) * D for n in (NX, ny, NZ)))
    depth = z - surface(x, y)
    vp = np.where(depth >= 0, 2000 + 3 * depth, 0)
    receivers = on_nodes(np.arange(50, 951, 20.0),
                         [0.0] if ny == 1 else np.arange(20, 281, 20.0))
    sources = on_nodes(np.arange(80, 881, 200.0),
                       [0.0] if ny == 1 else [70.0, 220.0])
    parameters = {"nx": NX, "nz": NZ, "dx": D, "dz": D}
    if ny > 1:
        parameters |= {"ny": ny, "dy": D}
    parameters |= {
        "ns": len(sources),
        "file_geometry": "geometry/geometry.txt", "dir_record": "data",
        "file_vp": "model/vp.bin", "niter_max": 20}
    if program == "fatt":
        parameters |= {
            "model_update": "vp", "min_vp": 1000, "max_vp": 5000,
            "process_grad": "smooth", "grad_smoothx": 40, "grad_smoothz": 30}
    else:
        sources[:, 2] = 300
        parameters |= {
            "which_medium": "elastic-iso", "model_update": "sx, sz",
            "model_aux": "vp, vs", "file_vs": "model/vs.bin",
            "file_sx": "model/sx.bin", "file_sz": "model/sz.bin"}
    offset = np.linalg.norm(receivers - sources[:, None], axis=2)
    return SimpleNamespace(
        program=program, parameters=parameters, sources=sources,
        receivers=receivers, picks={"p": offset / 2100, "s": offset / 1200},
        models={"vp": vp, "vs": vp / 1.75, "sx": sources[:, 0] + 20,
                "sz": sources[:, 2] - 20})


# ----------------------------------------------------------------------------
# The examples. Each returns an input, and a part of each expected mark

def correct(ny):
    """All parameters, models, positions and picks are right."""
    return correct_input(ny), []


def parameters(ny):
    """A misspelled name, a comment after a value, and a wrong choice."""
    case = correct_input(ny)
    case.parameters["grad_smothx"] = case.parameters.pop("grad_smoothx")
    case.parameters["niter_max"] = "20   # iterations"
    case.parameters["step_size_method"] = "linesearch"
    return case, ["! grad_smothx is not a parameter of LATTE",
                  "! niter_max: remove the comment",
                  "! step_size_method = linesearch is not valid"]


def units(ny):
    """The model is in m and m/s, but the geometry is in km."""
    case = correct_input(ny)
    for points in (case.sources, case.receivers):
        points /= 1000
        points[:, 2] += 150       # Below the surface, so all points are valid
    return case, ["? All points are within", "? This does not fit vp"]


def surface_points(ny):
    """Sources and receivers exactly on the surface, where their cells touch
    the air."""
    case = correct_input(ny)
    for points in (case.sources, case.receivers):
        points[:, :2 if ny > 1 else 1] += 4
        points[:, 2] = surface(points[:, 0], points[:, 1])
    return case, ["! Sources in the air", "! Receivers in the air",
                  "! Shots without a usable source", "? P picks that LATTE",
                  "! LATTE has no P pick"]


def rounding(ny):
    """The correct input with all lengths in km. Some positions on grid points
    fail because of the rounding of single-precision numbers."""
    case = correct_input(ny)
    for name in {"dx", "dy", "dz"} & set(case.parameters):
        case.parameters[name] = D / 1000
    case.parameters |= {"min_vp": 1, "max_vp": 5, "grad_smoothx": 0.04,
                        "grad_smoothz": 0.03}
    case.sources /= 1000
    case.receivers /= 1000
    case.models["vp"] /= 1000
    return case, ["! Sources on a grid point, but rejected",
                  "! Receivers on a grid point, but rejected",
                  "! Shots without a usable source", "? P picks that LATTE"]


def picks(ny):
    """Zero instead of a negative value for a missing pick, NaN, and a file
    with too few picks."""
    case = correct_input(ny)
    p = case.picks["p"]
    p[0, -5:], p[1, 3] = 0, np.nan
    case.picks["p"] = [*p[:4], p[4, :-1]]
    return case, ["! P picks that are zero: 5", "! P picks that are NaN: 1",
                  "! Files of P picks with a wrong size: 1 (shot ID 5)"]


def location(ny):
    """TLOC with exchanged P and S picks, an event outside the model, and a
    receiver in the air."""
    case = correct_input(ny, "tloc")
    case.picks = {"p": case.picks["s"], "s": case.picks["p"]}
    case.sources[2, 0] = 5000
    case.receivers[10, 2] = 20
    return case, ["! Events outside the model in the geometry files: 1",
                  "! file_sx has 5 values", "! file_sz has 5 values",
                  "! Receivers in the air", "! LATTE stops here",
                  "? P picks that LATTE", "? S picks that LATTE",
                  "! S picks earlier than the P pick"]


def exchanged(ny):
    """The columns x and y of the receivers are exchanged."""
    case = correct_input(ny)
    case.receivers = case.receivers[:, [1, 0, 2]]
    return case, ["! Receivers outside the model", "! Receivers in the air",
                  "? P picks that LATTE", "? P picks faster than"]


EXAMPLES = {"correct": correct, "parameters": parameters, "units": units,
            "surface": surface_points, "rounding": rounding, "picks": picks,
            "location": location}
EXAMPLES_3D = {"correct_3d": correct, "surface_3d": surface_points,
               "rounding_3d": rounding, "exchanged_3d": exchanged}


# ----------------------------------------------------------------------------

def write(name: str, case: SimpleNamespace) -> Path:
    folder = RUNS / name
    shutil.rmtree(folder, ignore_errors=True)
    for sub in ("model", "geometry", "data"):
        (folder / sub).mkdir(parents=True)
    save = lambda v, file: np.asarray(v, np.float32).tofile(folder / file)

    for key, value in case.models.items():
        if f"file_{key}" in case.parameters:
            save(value, f"model/{key}.bin")
    row = lambda p, last: " ".join(f"{a:.7g}" for a in (*p, last))
    for i, source in enumerate(case.sources, 1):
        lines = [str(i), "1", row(source, 0), str(len(case.receivers)),
                 *(row(receiver, 1) for receiver in case.receivers)]
        (folder / f"geometry/shot_{i}.txt").write_text("\n".join(lines) + "\n")
        for wave in "p" if case.program == "fatt" else "ps":
            save(case.picks[wave][i - 1],
                 f"data/shot_{i}_traveltime_{wave}.bin")
    (folder / "geometry/geometry.txt").write_text(
        "".join(f"shot_{i + 1}.txt\n" for i in range(len(case.sources))))
    (folder / "param.rb").write_text(
        "".join(f"{k} = {v}\n" for k, v in case.parameters.items()))
    return folder


def check(name: str, case: SimpleNamespace, expected: list) -> bool:
    """Run the check, and compare its marks with the expected ones."""
    folder = write(name, case)
    result = subprocess.run(
        [sys.executable, str(CHECK), case.program, "param.rb"], cwd=folder,
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    marks = [line.strip() for line in result.stdout.splitlines()
             if line.startswith(("  ! ", "  ? "))]
    passed = (len(marks) == len(expected)
              and all(any(m.startswith(e) for m in marks) for e in expected)
              and result.returncode == any(e[0] == "!" for e in expected))
    print(result.stdout)
    print(f"{'PASS' if passed else 'FAIL'}  {name}", flush=True)
    return passed


def correct_depths(name: str, case: SimpleNamespace) -> None:
    """Move the points in check_input.txt to their usable depths."""
    lines = (RUNS / name / "check_input.txt").read_text().splitlines()[1:]
    for line in lines:
        kind, _, _, *position, usable = line.split()[:7]
        points = case.sources if kind == "Source" else case.receivers
        same = np.isclose(points, np.array(position, float),
                          rtol=1e-5).all(axis=1)
        points[same, 2] = float(usable)


def set_style():
    """Returns pyplot and a function for the symbols in a legend."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Arimo", "Helvetica",
                            "Nimbus Sans", "DejaVu Sans"],
        "font.size": 7.5, "axes.labelsize": 8.5, "legend.fontsize": 8,
        "axes.linewidth": 0.6})
    return plt, lambda **style: Line2D([], [], ls="", mec=style.pop(
        "mec", "none"), **style)


def plot(before: SimpleNamespace, after: SimpleNamespace) -> None:
    """Positions of the example surface before and after the correction."""
    plt, line = set_style()
    size = (6.5, 2.55)
    figure = plt.figure(figsize=size)
    vp = before.models["vp"][:, 0].T
    row, column = np.indices(vp.shape)
    x = np.linspace(0, (NX - 1) * D, 1001)
    for k, (left, right, top, bottom) in enumerate(
            ((0, 1000, 0, 200), (462, 538, 42, 98))):
        axes = figure.add_axes([(0.47 + 3.25 * k) / size[0], 0.36 / size[1],
                                2.7 / size[0], 1.8 / size[1]])
        axes.xaxis.tick_top()
        axes.xaxis.set_label_position("top")
        axes.tick_params(length=2.5, width=0.6, pad=2)
        axes.set_xlabel("Horizontal position (m)", labelpad=3)
        axes.set_ylabel("Depth (m)", labelpad=2)
        axes.fill_between(x, surface(x), bottom, color="#ffff80", lw=0)
        axes.plot(x, surface(x), "k", lw=1.2)
        for points, moved, marker, ms in (
                (before.receivers, after.receivers, "v", 5),
                (before.sources, after.sources, "*", 8)):
            scale = 1 if k else 0.7
            if k:
                for (a, _, b), (_, _, c) in zip(points, moved):
                    axes.plot([a, a], [b, c], "b", lw=0.8, zorder=5)
            axes.plot(*points.T[::2], marker, color="r", mec="none",
                      ms=ms * scale, zorder=6)
            axes.plot(*moved.T[::2], marker, color="b", mec="none",
                      ms=ms * scale, zorder=7)
        if k:
            for near, fill in ((vp > 0, "k"), (vp == 0, "w")):
                axes.plot(column[near] * D, row[near] * D, "o", ms=4.5,
                          mfc=fill, mec="k", mew=0.8, zorder=4)
            axes.set_xticks(np.arange(470, 531, 20))
            axes.set_yticks(np.arange(50, 91, 10))
        axes.set_xlim(left, right)
        axes.set_ylim(bottom, top)
        axes.text(0.015, 0.97, f"({'ab'[k]})", fontsize=8.5, va="top",
                  transform=axes.transAxes, zorder=9,
                  bbox={"fc": "w", "ec": "none", "pad": 1.2})

    figure.legend(
        [line(marker="o", color="k", ms=4.5),
         line(marker="o", mfc="w", mec="k", mew=0.8, ms=4.5),
         line(marker="*", color="r", ms=8), line(marker="v", color="r", ms=5),
         line(marker="*", color="b", ms=8), line(marker="v", color="b", ms=5)],
        ["Grid point, medium", "Grid point, air", "Source", "Receiver",
         "Corrected source", "Corrected receiver"], ncol=6,
        loc="lower center", frameon=False, handlelength=1, handletextpad=0.3,
        columnspacing=1.1, borderpad=0, borderaxespad=0.5)
    figure.savefig(HERE / "check_script.png", dpi=220)


def plot_3d(before: SimpleNamespace, after: SimpleNamespace) -> None:
    """Geometry of the example surface_3d, and one receiver in its cell before
    and after the correction."""
    plt, line = set_style()
    size = (6.5, 2.75)
    figure = plt.figure(figsize=size)
    place = lambda x, y, width, height: [x / size[0], y / size[1],
                                         width / size[0], height / size[1]]

    axes = figure.add_axes(place(0.47, 1.16, 3.7, 1.11))
    axes.xaxis.tick_top()
    axes.xaxis.set_label_position("top")
    axes.tick_params(length=2.5, width=0.6, pad=2)
    x, y = np.arange(0, 1001, 5), np.arange(0, 301, 5)
    image = axes.pcolormesh(x, y, surface(*np.meshgrid(x, y)), cmap="jet",
                            shading="gouraud", rasterized=True)
    axes.plot(*after.receivers[:, :2].T, "v", color="k", mec="none", ms=2)
    axes.plot(*after.sources[:, :2].T, "*", color="yellow", mec="k", mew=0.5,
              ms=8)
    axes.set_xlabel("x (m)", labelpad=3)
    axes.set_ylabel("y (m)", labelpad=2)
    axes.set_yticks([0, 100, 200, 300])
    bar = figure.add_axes(place(0.47, 0.94, 3.7, 0.08))
    figure.colorbar(image, cax=bar, orientation="horizontal").set_label(
        "Depth of the surface (m)", labelpad=1)
    bar.tick_params(length=2, pad=1.5)

    # The receiver, and the grid points from its cell down to the usable one
    point, usable = before.receivers[PLOTTED], after.receivers[PLOTTED]
    low = np.floor([*point[:2], min(point[2], usable[2])] / np.array(D))
    low = low.astype(int)
    rows = int(usable[2] // D) - low[2] + 2
    axes = figure.add_axes(place(4.25, 0.26, 2.2, 2.55), projection="3d",
                           computed_zorder=False, facecolor="none")
    x, y = (np.linspace(low[k], low[k] + 1, 11) * D for k in (0, 1))
    x, y = np.meshgrid(x, y)
    axes.plot_surface(x, y, surface(x, y), color="yellow", lw=0,
                      antialiased=False, shade=False, zorder=1)
    i, j, k = (a.ravel() for a in np.indices((2, 2, rows)))
    for axis in range(3):                               # edges of the cells
        for corner in np.column_stack([i, j, k]):
            end = corner + np.eye(3, dtype=int)[axis]
            if (end < [2, 2, rows]).all():
                axes.plot(*((low + [corner, end]) * D).T, "k", lw=0.5,
                          zorder=2)
    medium = before.models["vp"][tuple((low + np.column_stack(
        [i, j, k])).T)] > 0
    for near, fill in ((medium, "k"), (~medium, "w")):
        axes.plot((low[0] + i[near]) * D, (low[1] + j[near]) * D,
                  (low[2] + k[near]) * D, "o", ms=5, mfc=fill, mec="k",
                  mew=0.8, zorder=3)
    axes.plot(*np.array([point, usable]).T, "b", lw=1, zorder=4)
    for p, color in ((point, "r"), (usable, "b")):
        axes.plot(*p[:, None], "v", color=color, mec="none", ms=7, zorder=5)
    for row in range(rows):
        axes.text(low[0] * D - 1, low[1] * D, (low[2] + row) * D,
                  f"{(low[2] + row) * D:g} m", ha="right", va="center")
    bottom = (low[2] + rows - 1) * D + 2.5
    axes.text((low[0] + 0.5) * D, low[1] * D, bottom, "x", fontsize=8.5)
    axes.text((low[0] + 1) * D + 1, (low[1] + 0.5) * D, bottom, "y",
              fontsize=8.5)
    axes.set_axis_off()
    axes.invert_zaxis()
    axes.set_box_aspect((1, 1, 0.75 * (rows - 1)), zoom=1.02)
    axes.view_init(18, -62)

    for x, text in ((0.05, "(a)"), (4.4, "(b)")):
        figure.text(x / size[0], 1 - 0.06 / size[1], text, fontsize=8.5,
                    va="top")
    figure.legend(
        [line(marker="*", color="yellow", mec="k", mew=0.5, ms=8),
         line(marker="v", color="k", ms=4),
         line(marker="o", color="k", ms=5),
         line(marker="o", mfc="w", mec="k", mew=0.8, ms=5),
         line(marker="v", color="r", ms=6), line(marker="v", color="b", ms=6)],
        ["Source", "Receiver", "Grid point, medium", "Grid point, air",
         "Receiver in (b)", "Corrected receiver"], ncol=6,
        loc="lower center", frameon=False, handlelength=1, handletextpad=0.3,
        columnspacing=1.1, borderpad=0, borderaxespad=0.5)
    figure.savefig(HERE / "check_script_3d.png", dpi=220)


def main() -> None:
    passed = True
    for name, example in (EXAMPLES | EXAMPLES_3D).items():
        ny = NY if name in EXAMPLES_3D else 1
        case, expected = example(ny)
        print(f"\n{'-' * 78}\n{name}: {' '.join(example.__doc__.split())}\n")
        passed &= check(name, case, expected)
        if example in (surface_points, rounding):
            print(f"\n{name}, with the usable depths in check_input.txt:\n")
            correct_depths(name, case)
            passed &= check(f"{name}_corrected", case, [])
            if name == "surface":
                plot(example(ny)[0], case)
            if name == "surface_3d":
                plot_3d(example(ny)[0], case)
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
