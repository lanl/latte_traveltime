#
# © 2024-2027. Triad National Security, LLC. All rights reserved.
#
# This program was produced under U.S. Government contract 89233218CNA000001
# for Los Alamos National Laboratory (LANL), which is operated by
# Triad National Security, LLC for the U.S. Department of Energy/National Nuclear
# Security Administration. All rights in the program are reserved by
# Triad National Security, LLC, and the U.S. Department of Energy/National
# Nuclear Security Administration. The Government is granted for itself and
# others acting on its behalf a nonexclusive, paid-up, irrevocable worldwide
# license in this material to reproduce, prepare. derivative works,
# distribute copies to the public, perform publicly and display publicly,
# and to permit others to do so.
#

"""Check the input of a LATTE run before running it.

Usage: python check_input.py <program> <parameter file>

<program> is eikonal, fatt, trtt or tloc. Run the script in the folder where
LATTE runs. It needs numpy, reads the input files, and changes none of them.

It checks the parameters, the models, the geometry and the picks, and whether
they agree with each other. In the output,

  !  marks a problem. Correct it before running LATTE.
  ?  marks something unusual. Make sure that it is what you want.

LATTE can use a source or a receiver if the point is inside the model and if
all grid points of its cell have a nonzero velocity. The script does the same
test with the same single-precision numbers as LATTE, so it also finds points
that fail because of rounding. check_input.txt lists all points that fail,
and the smallest depth at the same x and y where LATTE can use the point. With
yn_adpx, yn_adpy or yn_adpz, the rounding can differ for single points.

The exit status is 1 if there is a problem, and 0 otherwise.
"""

import re
import sys
from difflib import get_close_matches
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import numpy as np

SOURCE_CODE = Path(__file__).resolve().parents[1]/"src"
LOGICAL = "y yes t true .true. 1 n no f false .false. 0".split()
CHOICES = {
    "which_medium": ["acoustic-iso", "elastic-iso"],
    "misfit_type": ["ad", "absolute-difference", "dd", "double-difference"],
    "step_size_method": ["linear", "quadratic", "line-search"],
    "search_method": ["SD", "sd", "steepest-descent", "CG", "cg",
                      "conjugate-gradient", "L-BFGS", "l-bfgs", "l-BFGS"],
    "incident_wave": ["p", "s"],
}
EVENT = ["sx", "sy", "sz", "st0"]
OUTSIDE, AIR, ROUNDING = 1, 2, 3
REASON = {OUTSIDE: "outside the model", AIR: "in the air (zero velocity)",
          ROUNDING: "on a grid point, but rejected because of rounding"}
marks = {"!": 0, "?": 0}


# ----------------------------------------------------------------------------
# Output

def report(mark, text):
    marks[mark] += 1
    print(f"  {mark} {text}")


def stop(text):
    report("!", text + ". The check stops here")
    sys.exit(1)


def some(values):
    values = [str(v) for v in values]
    return ", ".join(values[:8]) + (", ..." if len(values) > 8 else "")


def extent(points, axes):
    return ", ".join(f"{'xyz'[k]} {points[:, k].min():g} to "
                     f"{points[:, k].max():g}" for k in axes)


# ----------------------------------------------------------------------------
# Parameters

class Parameters(dict):
    """Parameters as text. As in LATTE, the last value of a parameter counts,
    and the line "exit" ends the file."""

    def __init__(self, file):
        for line in Path(file).read_text().splitlines():
            if line.strip() == "exit":
                break
            key, _, value = (s.strip() for s in line.partition("="))
            key = key.lower()
            if value and re.fullmatch(r"\w+", key):
                if self.get(key, value) != value:
                    report("?", f"{key} is given more than once. LATTE uses "
                           f"the last value, {value}")
                self[key] = value

    def number(self, key, default=None):
        value = self.get(key, default)
        if value is None:
            stop(f"{key} is required")
        try:
            return float(str(value).lower().replace("d", "e"))
        except ValueError:
            stop(f"{key} = {value} is not a number")

    def items_of(self, key, default=""):
        return [s.strip() for s in self.get(key, default).split(",")
                if s.strip()]


def check_parameters(par):
    """Names and types of the parameters, compared with the source code."""
    used = [*par.items_of("model_name"), *par.items_of("model_update"),
            *par.items_of("model_aux")]
    models = "|".join(["vp", "vs", "refl", *EVENT, *used])
    variable = rf"(?:(?:grad|srch)(?:_(?:{models}))?|{models}|\d+)"
    known = {}
    for file in SOURCE_CODE.rglob("*.f90"):
        for kind, name in re.findall(r"call readpar_(\w+)\(file_parameter, "
                                     r"(.+?), ", file.read_text()):
            # 'min_'//tidy(name) fits min_vp, min_vs, ...
            name = "".join(part.strip("'") if part.startswith("'") else variable
                           for part in re.split(r"//(?=[\w'])", name))
            known[name] = kind
    if not known:
        report("?", f"The names of the parameters are not checked, because "
               f"{SOURCE_CODE} is not found")
    plain = [name.replace(variable, m) for name in known
             for m in [*used, "grad", "1"]]
    for key, value in par.items():
        kind = known.get(key) or next(
            (k for name, k in known.items() if re.fullmatch(name, key)), None)
        if known and not kind:
            close = get_close_matches(key, plain, 1, 0.8)
            report("!", f"{key} is not a parameter of LATTE, so LATTE ignores "
                   "it" + (f". Is it {close[0]}?" if close else ""))
            continue
        if re.search(r"\s[#!]", value):
            report("!", f"{key}: remove the comment after the value, because "
                   "LATTE reads it as part of the value")
            continue
        # Values may depend on the iteration, e.g., 1:50, 20:20
        for v in re.split(r"\s*,\s*", value) if kind else []:
            v = v.split(":")[-1].strip().lower()
            pattern = {"int": r"[-+]?\d+", "float":
                       r"[-+]?(\d+\.?\d*|\.\d+)([ed][-+]?\d+)?"}.get(
                           re.sub("^[nx]", "", kind))
            if (pattern and not re.fullmatch(pattern, v)
                    or kind.endswith("logical") and v not in LOGICAL):
                report("!", f"{key} = {value} does not have the right type "
                       f"({re.sub('^[nx]', '', kind)})")
                break
    for key, choices in CHOICES.items():
        for name in par:
            if (name == key or name.startswith(key + "_")) \
                    and par[name] not in choices:
                report("!", f"{name} = {par[name]} is not valid. Use one of "
                       + ", ".join(choices))


# ----------------------------------------------------------------------------
# Grid and models

def read_grid(par):
    """Grid of the model files (n0, d0, o0) and grid of the computation (n, d,
    o), in single precision as in LATTE."""
    g = SimpleNamespace(n0=[], d0=[], o0=[], n=[], d=[], o=[])
    for a in "xyz":
        need = None if a != "y" else "1"
        n = int(par.number("n" + a, need))
        d = np.float32(par.number("d" + a, need))
        o = np.float32(par.number("o" + a, "0"))
        for s, v in zip((g.n0, g.d0, g.o0), (n, d, o)):
            s.append(v)
        n = int(par.number("nn" + a, n))
        d = np.float32(par.number("dd" + a, d))
        o = np.float32(par.number("oo" + a, o))
        first = np.float32(par.number(a + "min", o))
        last = np.float32(par.number(a + "max", o + np.float32(n - 1)*d))
        g.n.append(int(np.rint((last - first)/d)) + 1)
        g.d.append(d)
        g.o.append(first)
    g.axes = [0, 1, 2] if g.n[1] > 1 else [0, 2]
    for name, values in vars(g).items():
        if name != "axes":
            setattr(g, name, np.array([values[k] for k in g.axes]).astype(
                int if name[0] == "n" else float))
    g.last = g.o + (g.n - 1)*g.d
    print(f"    Grid {' x '.join(map(str, g.n))}, " + ", ".join(
        f"{'xyz'[k]} {a:g} to {b:g}" for k, a, b in zip(g.axes, g.o, g.last)))
    last0 = g.o0 + (g.n0 - 1)*g.d0
    if np.any(g.o < g.o0 - 1e-3*g.d0) or np.any(g.last > last0 + 1e-3*g.d0):
        report("!", "The computational grid is larger than the model files")
    return g


def read_floats(par, name, size, what):
    """A file of single-precision numbers with the given size, or None."""
    file = Path(par.get(name, ""))
    if name not in par or not file.is_file():
        report("!", f"{name} = {file} does not exist" if name in par
               else f"{name} is missing")
        return None
    v = np.fromfile(file, np.float32)
    if v.size != size:
        report("!", f"{name} has {v.size} values, but {what} {size}")
        return None
    if not np.isfinite(v).all():
        report("!", f"Values of {name} that are NaN or infinite: "
               f"{np.sum(~np.isfinite(v))}")
    return v


def check_bounds(par, name, values):
    """Starting values outside the bounds of the inversion."""
    low = par.number("min_" + name, "-inf")
    high = par.number("max_" + name, "inf")
    beyond = np.sum((values < low) | (values > high))
    if beyond:
        report("?", f"Values of {name} outside min_{name} = {low:g} to max_"
               f"{name} = {high:g}: {beyond}. LATTE changes them in the first "
               "update")


def check_models(par, grid, names, updated):
    """Returns the models, and True for the grid points of the computational
    grid with zero velocity."""
    elastic = par.get("which_medium", "").startswith("elastic")
    models = {}
    for name in ["vp", "vs"] if elastic else ["vp"]:
        if name not in names:
            report("!", f"{name} is needed, but it is not in "
                   + ("model_update or model_aux" if updated else "model_name"))
    for name in names:
        if name in EVENT:
            continue
        v = read_floats(par, "file_" + name, np.prod(grid.n0), "the grid needs")
        if v is None:
            continue
        models[name] = v = v.reshape(grid.n0)
        if name not in ("vp", "vs"):
            continue
        medium = v[(v != 0) & np.isfinite(v)]
        if not medium.size or medium.min() < 0:
            report("!", f"{name} must be positive, or zero in the air")
            continue
        print(f"    {name} {medium.min():g} to {medium.max():g}"
              + (f", zero (air) at {np.mean(v == 0):.1%} of the grid points"
                 if medium.size < v.size else ""))
        if name in updated:
            check_bounds(par, name, medium)

    if "vp" in models and "vs" in models and elastic:
        vp, vs = models["vp"], models["vs"]
        if np.any((vp == 0) != (vs == 0)):
            report("!", "Grid points where only one of vp and vs is zero: "
                   f"{np.sum((vp == 0) != (vs == 0))}. Both must be zero in "
                   "the air, and nonzero in the medium")
        both = (vp > 0) & (vs > 0)
        ratio = vp[both]/vs[both]
        print(f"    vp/vs {ratio.min():g} to {ratio.max():g}")
        low = par.number("min_vpvsratio", "1.1")
        high = par.number("max_vpvsratio", "9")
        beyond = np.sum((ratio < low) | (ratio > high))
        if {"vp", "vs"} & set(updated) and beyond:
            report("?", f"Grid points with vp/vs outside min_vpvsratio = "
                   f"{low:g} to max_vpvsratio = {high:g}: {beyond}. LATTE "
                   "changes them in the first update")

    for key in par:
        if key.startswith("file_") and key[5:] not in names + [
                "geometry", "data_misfit", "shot_misfit"]:
            report("?", f"{key} is given, but LATTE does not use it, because "
                   f"{key[5:]} is not in the list of models")
        if key.endswith("_mask") and not key.startswith("dir_") \
                and ":" not in par[key]:
            read_floats(par, key, np.prod(grid.n0), "the grid needs")

    air = np.zeros(grid.n0, bool)
    for name in ("vp", "vs") if elastic else ("vp",):
        air |= models.get(name, 1) == 0
    if air.any() and any(np.any(a != b) for a, b in (
            (grid.n, grid.n0), (grid.d, grid.d0), (grid.o, grid.o0))):
        report("?", "LATTE interpolates the model to the computational grid. "
               "Next to the air, this can give wrong velocities. It is safer "
               "to make the model files on the computational grid")
    # A point of the computational grid is zero if the grid points of the
    # model around it are zero
    q = [(o + np.arange(n)*d - o0)/d0 for n, d, o, d0, o0
         in zip(grid.n, grid.d, grid.o, grid.d0, grid.o0)]
    q = [np.where(np.abs(a - np.rint(a)) < 1e-3, np.rint(a), a).clip(0, n - 1)
         for a, n in zip(q, grid.n0)]
    grid.air = np.logical_and.reduce([
        air[np.ix_(*(f(a).astype(int) for f, a in zip(side, q)))]
        for side in product((np.floor, np.ceil), repeat=len(q))])
    return models


def check_reflectors(par, grid, refl, nrefl):
    """Returns the number of reflectors."""
    label = np.floor(refl + 0.5).astype(int)
    if nrefl is None:
        nrefl = label.max()
    if label.min() < 0 or label.max() > nrefl:
        report("!", f"file_refl has the labels {label.min()} to {label.max()},"
               f" but the reflectors are 1 to nrefl = {nrefl}")
    for k in range(1, nrefl + 1):
        number = np.sum(label == k, axis=-1)
        print(f"    Reflector {k}: in {np.mean(number > 0):.0%} of the columns")
        if number.max() > 1:
            report("!", f"Columns where reflector {k} has more than one grid "
                   f"point: {np.sum(number > 1)}. It must have one")
    return nrefl


# ----------------------------------------------------------------------------
# Geometry

def read_geometry(par):
    """Shots with ID, sources (x, y, z, t0) and receivers (x, y, z, weight)."""
    if "file_geometry" not in par:
        stop("file_geometry is required")
    index = Path(par["file_geometry"])
    if not index.is_file():
        stop(f"file_geometry = {index} does not exist")
    names = index.read_text().split()
    ns = int(par.number("ns", "1"))
    if ns > len(names):
        stop(f"ns = {ns}, but {index} has only {len(names)} shots")
    if ns < len(names):
        report("?", f"ns = {ns}, so LATTE uses only the first {ns} of the "
               f"{len(names)} shots in {index}")

    shots = []
    for name in names[:ns]:
        file = index.parent/name
        if not file.is_file():
            stop(f"{file} does not exist")
        lines = [line.replace(",", " ").split()
                 for line in file.read_text().splitlines() if line.strip()]
        try:
            n = int(lines[1][0])
            m = int(lines[n + 2][0])
            points = [np.array([line[:4] for line in part], float).astype(
                np.float32).reshape(-1, 4)
                for part in (lines[2:n + 2], lines[n + 3:n + m + 3])]
            if [len(p) for p in points] != [n, m]:
                raise ValueError
            shots.append(SimpleNamespace(id=int(lines[0][0]), source=points[0],
                                         receiver=points[1]))
        except (ValueError, IndexError):
            stop(f"{file} does not have the format: ID; number of "
                     "sources; x y z t0 of each source; number of receivers; "
                     "x y z weight of each receiver")
    return shots


def select(par, grid, shots):
    """Apply the parameters that select shots and receivers. Returns the
    selected shots, with use = True for the selected receivers."""
    index = lambda key, n: [int(v) for v in par.items_of(key, f"1,1,{n}")]
    integers = lambda key: {int(v) for v in par.items_of(key)} - {0}
    first, step, last = index("src_index", len(shots))
    chosen = set(range(max(first, 1), last + 1, max(step, 1)))
    chosen = integers("src_select") or chosen
    if integers("sid_select"):
        chosen = {i for i, s in enumerate(shots, 1)
                  if s.id in integers("sid_select")}
    chosen -= integers("src_exclude")

    def in_range(p, name):
        return np.all([(p[:, k] >= par.number(name + "xyz"[k] + "min", "-inf"))
                       & (p[:, k] <= par.number(name + "xyz"[k] + "max", "inf"))
                       for k in grid.axes], axis=0)

    selected = []
    for i, s in enumerate(shots, 1):
        number = np.arange(1, len(s.receiver) + 1)
        first, step, last = index("rec_index", len(number))
        difference = (s.receiver - s.source.mean(0))[:, grid.axes]
        s.offset = np.linalg.norm(difference, axis=1)
        s.use = (in_range(s.receiver, "r") & (s.receiver[:, 3] != 0)
                 & (s.offset >= par.number("offset_min", "0"))
                 & (s.offset <= par.number("offset_max", "inf"))
                 & (number >= first) & (number <= last)
                 & ((number - max(first, 1)) % max(step, 1) == 0)
                 & ~np.isin(number, list(integers("rec_exclude"))))
        s.source = s.source[in_range(s.source, "s")]
        if (i in chosen and s.id not in integers("sid_exclude")
                and par.number("sid_min", "0") <= s.id
                <= par.number("sid_max", "inf")
                and len(s.source) and s.use.any()):
            selected.append(s)
    return selected


def find_rejected(q, air):
    """Points q, in grid spacings from the origin, that LATTE cannot use."""
    last = np.array(air.shape) - 1
    outside = ((q < 0) | (q > last)).any(axis=1)
    q = np.clip(q, 0, last)
    touch = np.zeros(len(q), bool)
    for side in product((np.floor, np.ceil), repeat=len(last)):
        touch |= air[tuple(f(a).astype(int) for f, a in zip(side, q.T))]
    return np.where(outside, OUTSIDE, np.where(touch, AIR, 0))


def check_points(points, grid):
    """Zero for the points that LATTE can use, otherwise a key of REASON."""
    p = points[:, grid.axes].astype(np.float32).astype(float) - grid.o
    q = p/grid.d
    status = find_rejected(q, grid.air)
    status[(p > (grid.n - 1)*grid.d).any(axis=1)] = OUTSIDE
    # Same test, with the points close to a grid line exactly on the grid line
    near = np.abs(q - np.rint(q)) < 1e-3
    exact = find_rejected(np.where(near, np.rint(q), q), grid.air)
    return np.where((status > 0) & (exact == 0), ROUNDING, status)


def smallest_depth(points, grid):
    """Smallest depth in or below the cell of each point that LATTE can use,
    1% of the grid spacing below a row of grid points."""
    depth = np.full(len(points), np.nan)
    row = np.floor((points[:, 2] - grid.o[-1])/grid.d[-1]).clip(0)
    for k in range(grid.n[-1]):
        trial = points.copy()
        trial[:, 2] = grid.o[-1] + (row + k + 0.01)*grid.d[-1]
        new = np.isnan(depth) & (check_points(trial, grid) == 0)
        depth[new] = trial[new, 2]
    return depth


def check_geometry(par, grid, shots, program, names, output):
    """Set usable = True for the receivers, and alive = True for the shots,
    that LATTE can use."""
    exchange = program == "tloc" or par.get("yn_exchange_sr", "n").lower() in \
        LOGICAL[:6]
    ids = [s.id for s in shots]
    if len(set(ids)) < len(ids):
        report("!", "LATTE stops, because shots have the same ID: "
               + some(sorted({i for i in ids if ids.count(i) > 1})))

    # TLOC skips events outside the model in the geometry files, and starts
    # from the positions in the files of sx, sy, sz and st0
    gone = [s for s in shots if program == "tloc"
            and (check_points(s.source, grid) == OUTSIDE).all()]
    if gone:
        report("!", "Events outside the model in the geometry files: "
               f"{len(gone)} (shot ID {some(s.id for s in gone)}). LATTE skips "
               "them, whatever their starting positions are")
        shots[:] = [s for s in shots if s not in gone]
        if not shots:
            stop("No event is left")
        ids = [s.id for s in shots]
    source = [s.source[:1] if exchange else s.source for s in shots]
    for k, name in enumerate(EVENT):
        if program != "tloc" or name not in names:
            continue
        v = np.zeros(len(shots))
        if "file_" + name in par:
            v = read_floats(par, "file_" + name, len(shots),
                            "the selected shots need")
        else:
            report("?", f"file_{name} is not given, so {name} starts from zero")
        if v is not None:
            for s, value in zip(source, v):
                s[:, k] = value
            if name in par.items_of("model_update"):
                check_bounds(par, name, v)

    number = [len(s) for s in source]
    source = np.vstack(source)
    receiver = np.vstack([s.receiver for s in shots])
    use = np.hstack([s.use for s in shots])
    good = []
    for name, points, shot in (
            ("Source", source, np.repeat(ids, number)),
            ("Receiver", receiver, np.repeat(ids, [len(s.use) for s in shots]))):
        status = check_points(points, grid)
        good.append(status == 0)
        if name == "Receiver" and not exchange:
            status[~use] = 0    # LATTE does not use these receivers
        unique, first, count = np.unique(points[:, :3], axis=0,
                                         return_index=True, return_counts=True)
        print(f"    {len(points)} {name.lower()}s at {len(unique)} positions: "
              + extent(points, grid.axes))
        for key, text in REASON.items():
            if np.any(status == key):
                report("!", f"{name}s {text}: {np.sum(status == key)}")
        bad = status[first] > 0
        depth = smallest_depth(unique[bad], grid)
        output += [f"{name:8s} {shot[i]:10d} {c:7d} "
                   + " ".join(f"{a:13.7g}" for a in xyz)
                   + (f" {z:13.7g}" if np.isfinite(z) else f" {'none':>13s}")
                   + f"  {REASON[status[i]]}" for xyz, i, c, z
                   in zip(unique[bad], first[bad], count[bad], depth)]

    for s, a, b in zip(shots, np.split(good[0], np.cumsum(number)[:-1]),
                       np.split(good[1], np.cumsum([len(s.use) for s in shots])
                                [:-1])):
        s.alive, s.usable = a.any(), b & s.use
    dead = [s.id for s in shots if not s.alive]
    if exchange and not good[1].all():
        report("!", "LATTE stops here, because it exchanges sources and "
               "receivers, and then needs every receiver in the medium")
    if dead and program == "tloc":
        report("!", f"Events that do not start in the medium: {len(dead)} (shot "
               f"ID {some(dead)})")
    elif dead and not exchange:
        report("!", f"Shots without a usable source: {len(dead)} (shot ID "
               f"{some(dead)}). LATTE skips a shot if its source is "
               "outside the model, and stops at the others")

    # Positions in km in a model in m, for example
    points = np.vstack([source, receiver])
    for k, n, d in zip(grid.axes[:-1], grid.n, grid.d):
        if np.ptp(points[:, k]) < 0.02*(n - 1)*d:
            report("?", f"All points are within {np.ptp(points[:, k]):g} in "
                   f"{'xyz'[k]}, and the model has {(n - 1)*d:g}. Do the "
                   "geometry and the grid have the same unit?")
    ranks = len(np.unique(receiver[:, :3], axis=0)) if exchange else len(shots)
    print(f"    LATTE can use at most {ranks} MPI ranks")


# ----------------------------------------------------------------------------
# Picks

def check_picks(par, shots, models, waves, nrefl, program):
    folder = Path(par.get("dir_record", "./data"))
    offset = np.hstack([s.offset for s in shots])
    usable = np.hstack([s.usable & s.alive for s in shots])
    single = np.hstack([np.full(len(s.use), s.source[0, 3] if len(s.source) == 1
                                else np.nan) for s in shots])
    picks = {}
    for wave in waves:
        missing, wrong, t = [], [], []
        for s in shots:
            shape = nrefl + 1, len(s.use)
            file = folder/f"shot_{s.id}_traveltime_{wave}.bin"
            data = np.fromfile(file, np.float32) if file.is_file() else None
            if data is None or data.size != np.prod(shape):
                (missing if data is None else wrong).append(s.id)
                data = np.full(shape, -1, np.float32)
            t.append(data.reshape(shape))
        picks[wave] = t = np.hstack(t)
        name = wave.upper()
        if missing:
            report("!", f"Missing files {folder}/shot_<ID>_traveltime_{wave}"
                   f".bin: {len(missing)} (shot ID {some(missing)})")
        if wrong:
            report("!", f"Files of {name} picks with a wrong size: "
                   f"{len(wrong)} (shot ID {some(wrong)}). A file needs "
                   f"{nrefl + 1} x number of receivers values")
        valid = t >= 0
        print(f"    {name}: {np.sum(valid)} picks, {np.sum(t < 0)} missing "
              "(negative)" + (f", time {t[valid].min():g} to "
                              f"{t[valid].max():g}" if valid.any() else ""))
        if np.isnan(t).any():
            report("!", f"{name} picks that are NaN: {np.sum(np.isnan(t))}. "
                   "Use a negative value for a missing pick")
        zero = (t == 0) & (offset > 0)
        if zero.any():
            report("!", f"{name} picks that are zero: {np.sum(zero)}. LATTE "
                   "uses them. Use a negative value for a missing pick")
        if np.any(valid & ~usable):
            report("?", f"{name} picks that LATTE does not use, because of "
                   "their source, their receiver or the selection: "
                   f"{np.sum(valid & ~usable)}")
        if not np.any(valid & usable):
            report("!", f"LATTE has no {name} pick to use")

        # Offset over time of the first arrivals
        early = valid[0] & (t[0] < single)
        if program != "tloc" and early.any():
            report("!", f"{name} picks earlier than the time t0 of their "
                   f"source: {np.sum(early)}")
        first = valid[0] & (t[0] > single) & (offset > 0)
        model = models.get("v" + wave)
        if program != "tloc" and first.any() and model is not None:
            speed = offset[first]/(t[0] - single)[first]
            low, high = model[model > 0].min(), model[model > 0].max()
            print(f"       Offset/time of the first arrivals {speed.min():g} "
                  f"to {speed.max():g}")
            if not low/3 < np.median(speed) < high*3:
                report("?", f"This does not fit v{wave}, {low:g} to {high:g}. "
                       "Do the picks, the grid and the model have the same "
                       "units?")
            elif np.any(speed > 1.001*high):
                report("?", f"{name} picks faster than the largest v{wave}, "
                       f"{high:g}: {np.sum(speed > 1.001*high)}. This can be "
                       "right if the starting model is too slow")
    if len(picks) == 2:
        p, s = picks["p"], picks["s"]
        wrong = (p >= 0) & (s >= 0) & (s < p)
        if wrong.any():
            report("!", "S picks earlier than the P pick of the same source "
                   f"and receiver: {np.sum(wrong)}")


# ----------------------------------------------------------------------------

def main(program, file):
    if not Path(file).is_file():
        sys.exit(f"{file} does not exist")
    print("Parameters")
    par = Parameters(file)
    check_parameters(par)
    if program == "eikonal" and "model_name" not in par:
        stop("model_name is required. This may be the parameter file of fatt, "
             "trtt or tloc")
    if program != "eikonal" and "model_name" in par:
        report("?", "model_name is a parameter of eikonal. Is this the "
               f"parameter file of {program}?")
    updated = par.items_of("model_update", "vp") if program != "eikonal" else []
    names = (updated + par.items_of("model_aux") if updated
             else par.items_of("model_name"))

    print("Model")
    grid = read_grid(par)
    models = check_models(par, grid, names, updated)
    nrefl = int(par.number("nrefl", "1")) if program == "trtt" else 0
    if "refl" in models:
        check_reflectors(par, grid, models["refl"],
                         nrefl if program == "trtt" else None)

    print("Geometry")
    shots = read_geometry(par)
    selected = select(par, grid, shots)
    print(f"    {len(selected)} of {len(shots)} shots and "
          f"{sum(s.use.sum() for s in selected)} of "
          f"{sum(len(s.use) for s in shots)} receivers are selected")
    if not selected:
        stop("No shot is selected")
    output = []
    check_geometry(par, grid, selected, program, names, output)
    if output:
        header = (f"{'Type':8s} {'First shot':>10s} {'Number':>7s} " + " ".join(
            f"{a:>13s}" for a in ("x", "y", "z", "Usable z")) + "  Reason")
        Path("check_input.txt").write_text("\n".join([header, *output, ""]))
        print("    check_input.txt lists these points, with a usable z for each")

    if program != "eikonal":
        print("Picks")
        elastic = par.get("which_medium", "").startswith("elastic")
        check_picks(par, selected, models, "ps" if elastic else "p", nrefl,
                    program)

    print(f"\nProblems (!): {marks['!']}, things to look at (?): {marks['?']}")
    sys.exit(marks["!"] > 0)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("eikonal", "fatt", "trtt",
                                                 "tloc"):
        sys.exit(__doc__)
    main(*sys.argv[1:])
