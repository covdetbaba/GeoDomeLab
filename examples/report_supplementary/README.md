# Supplementary computations for the final report (Chapter 6)

These five scripts reproduce the supplementary values quoted in Chapter 6 of
the GeoDomeLab 2.0 final report. Each script uses the `geodome` package of
this repository. It writes its results to a JavaScript Object Notation (JSON)
file in the folder that contains the script, or to the path given as the first
argument. The JSON files are git-ignored.

| Script | Computed quantities |
|---|---|
| `b42_wall.py` | Effect of the B4.2 design wall thickness (0.93 t) of AISC 360-16 (American Institute of Steel Construction) on the sized 6V case study, both with the same sections and after re-sizing |
| `freq_imperfection.py` | Perfect and imperfect limit loads of the auto-sized 4V, 6V and 8V hemispheres (R = 15 m, LC2) for span-based and hub-scale (10 mm) imperfection amplitudes, and the member-strength load factor of each |
| `hub_tolerance.py` | Imperfection sensitivity of the sized 6V dome at hub-scale amplitudes, for a mode-affine imperfection (3 to 20 mm) and for an imperfection of the crown hub alone, displaced downward and upward (5 to 60 mm) |
| `mode_shapes.py` | Location of the first LC2 buckling mode of the sized 4V, 6V and 8V domes, and the part of the crown rise that each amplitude removes |
| `ring_and_rise.py` | Rise of the crown above its five neighbouring nodes for the 2V, 4V, 6V and 8V hemispheres (R = 15 m), compared with span/1000. Base-ring force of the sized 6V case study under a temperature change of +30 °C as a function of the horizontal support stiffness, from rigid supports down to 1e5 N/m |

Each script is run from the repository root, for example:

```bash
python examples/report_supplementary/hub_tolerance.py
```
