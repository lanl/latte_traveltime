# Examples for the input check

[misc/check_input.py](../../misc/check_input.py) checks the input of a LATTE run before the run. These small examples in 2D and 3D show what it reports for a correct input and for typical errors:

| Example | Input |
|---|---|
| `correct` | FATT with 5 sources and 46 receivers on a topographic surface. Everything is right |
| `parameters` | A misspelled parameter, a comment after a value, and a wrong choice |
| `units` | The model is in m, but the geometry is in km |
| `surface` | Sources and receivers between grid points exactly on the surface, where their cells touch the air |
| `rounding` | The correct input in km. Some positions on grid points fail because of the rounding of single-precision numbers |
| `picks` | Zero instead of a negative value for missing picks, NaN, and a file with too few picks |
| `location` | TLOC with exchanged P and S picks, an event outside the model, and a receiver in the air |
| `correct_3d` | FATT in 3D with 10 sources and 644 receivers on a topographic surface. Everything is right |
| `surface_3d`, `rounding_3d` | As `surface` and `rounding`, in 3D |
| `exchanged_3d` | The columns x and y of the receivers are exchanged in the geometry files |

## Running the examples

Run `python check_script.py`. It needs `numpy` and `matplotlib`, but not the LATTE executables. It writes each example to `run/<example>`, prints the output of the check, and prints PASS if the check reports the expected problems, or FAIL otherwise. It plots `check_script.png` and `check_script_3d.png`, and returns 1 on failure.

To check one example by hand, for example `rounding`:
```
cd run/rounding
python ../../../../misc/check_input.py fatt param.rb
```
The output marks each problem with `!`, and each unusual thing with `?`:
```
Geometry
    5 of 5 shots and 230 of 230 receivers are selected
    5 sources at 5 positions: x 0.08 to 0.88, z 0.05 to 0.12
  ! Sources on a grid point, but rejected because of rounding: 1
    230 receivers at 46 positions: x 0.05 to 0.95, z 0.05 to 0.12
  ! Receivers on a grid point, but rejected because of rounding: 10
  ! Shots without a usable source: 1 (shot ID 4). LATTE skips a shot if its source is outside the model, and stops at the others
    LATTE can use at most 5 MPI ranks
    check_input.txt lists these points, with a usable z for each
```

## Correcting the positions

`check_input.txt` lists each position that LATTE cannot use, with the smallest depth below it that LATTE can use. For `surface` and `rounding`, in 2D and 3D, `check_script.py` moves the sources and receivers to these depths and checks the input again. The corrected inputs in `run/<example>_corrected` have no problem.

<p align="center">
  <img src="check_script.png" alt="" width="720"><br>
</p>
<p align="center"><strong>(a) Sources and receivers of the example surface, before and after the correction. (b) Part of the model with the grid points. After the correction, all grid points around each position are in the medium.</strong></p>

<p align="center">
  <img src="check_script_3d.png" alt="" width="720"><br>
</p>
<p align="center"><strong>(a) Depth of the surface of the example surface_3d, with the sources and receivers. (b) One receiver in its grid cell before and after the correction, with the surface in yellow. In 3D, all eight grid points of the cell must be in the medium.</strong></p>
