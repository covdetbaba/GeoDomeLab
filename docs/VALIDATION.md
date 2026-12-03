# Verification and validation of GeoDomeLab

GeoDomeLab is checked by five methods:

1. **Built-in checks.** GeoDomeLab contains a verification suite of 75
   checks. In addition, each solution reports equilibrium and energy checks on
   its own result. Part of the suite compares results with closed-form
   solutions and published values. The remaining checks are identities
   (equilibrium, energy, symmetry), which test consistency but not accuracy.
2. **Unit and graphical user interface (GUI) tests.** The test suite comprises
   332 tests in 17 files, and 1 further test that is skipped unless both
   OpenSees execution modes are available.
3. **Hand calculations.** Two small domes are solved by hand (80
   comparisons). Ten further cases, F1 to F10 (422 comparisons), come from a
   hand-calculation file that does not import the program.
4. **Published benchmarks.** The benchmarks are the 24-member star dome, the
   von Mises two-bar truss and the published geodesic chord factors.
5. **OpenSees.** The same models are solved again by an independent finite
   element program (1069 comparisons).

Every number on this page is taken from the output files in
`validation/output/` and from runs of `python run_all_checks.py` on
16 November 2026 and on 2 December 2026 (Windows, Python 3.13, PyQt6 6.9,
OpenSees 3.8.0 through a separate interpreter). The run of 2 December 2026
used the code of the v2.0.0 release, which contains ten more GUI tests than
the code of the run of 16 November 2026. The test counts and the run table
below are those of 2 December 2026. The six GUI test files also pass with
PyQt5 5.15 (Python 3.11) and with PySide6 6.9 (Python 3.13) in local runs on
16 November 2026. Under PySide6, one memory check is skipped, because PySide
does not release a closed main window until the process ends. Two earlier
runs on 16 November 2026 used an older state of the code (286 tests at that
time, before cases F9 and F10 were added):

- Windows, Python 3.10 with PyQt5 5.15: all 286 tests of that version pass,
  and the verification and hand-calculation steps pass.
- Linux, Python 3.12 with PyQt6 6.12, OpenSees in-process: every
  verification and validation step passes, and 283 of the 286 tests pass.
  Two GUI tests that time the mode animation (`test_animation_frame_time`,
  `test_animation_runs_and_stops_cleanly`) failed on that slower machine. A
  third timed test passed when it was run alone.

## Running all checks

```bash
python run_all_checks.py
```

The script runs each step of the table below in a separate process, with Qt
in offscreen mode, and prints a single summary table. It exits with code 0
when every step passes or is skipped, and with code 1 otherwise. When
OpenSees is not found, the cross-check step is reported as skipped, and the
tests in `tests/test_opensees.py` that require OpenSees are counted as
skipped tests. Neither is counted as a failure. The OpenSees step runs the
quick set and writes its report to a temporary folder, so the full report in
`validation/output` remains unchanged. GitHub Actions runs the same command
on every push (`.github/workflows/ci.yml`).

The script accepts the following options. `--jobs N` runs the test files N
at a time. `--only TEXT` runs only the steps that match TEXT.
`--skip-opensees` omits the OpenSees step. `--opensees-full` runs the full
OpenSees matrix and rewrites its report. `--verbose` prints the output of
every step.

The run on 2 December 2026 gave the following results. The full OpenSees
set is not part of this run. Its result is taken from the report in
`validation/output`:

| Step | Command | Result |
|---|---|---|
| Unit and GUI tests | `python tests/test_*.py` (each file) | 332 of 332 pass, 1 skipped |
| Built-in verification | `python run_geodome.py --verify` | 75 of 75 pass |
| Models A and B | `python validation/run_validation.py` | 80 of 80 pass |
| Hand-calculation file F1 to F10, internal checks | `python validation/hand_calc_ext.py` | 120 of 120 pass, 290 reference values |
| Program versus F1 to F10 | `python validation/run_validation_ext.py` | 422 of 422 pass, all 290 reference values used |
| OpenSees, quick set | `python validation/opensees_crosscheck.py --quick` | 486 of 486 pass |
| OpenSees, full set | `python validation/opensees_crosscheck.py` | 1069 of 1069 pass (report in `validation/output`, generated on 16 November 2026) |

The skipped test compares the in-process and subprocess modes of running
OpenSees, and it requires both modes on the same computer.

## 1. Built-in checks

### 1.1 Verification suite (75 checks)

The suite is run with `python run_geodome.py --verify`, with the Verify
button (F11), or from Validation > Run verification suite. It is implemented
in `geodome/verification.py`.

| Group | Checks | Quantities compared | Largest difference |
|---|---|---|---|
| Closed-form truss solutions | 8 | Single bar, tripod and two-bar node: displacements, bar forces and reactions | 2.4e-16 (relative) |
| Geodesic geometry | 33 | 2V and 4V chord factors versus the published tables. Vertex and strut counts of the 1V, 2V, 3V, 4V and 6V spheres, and Euler's formula V − E + F = 2. Maxwell's count m − (3n − 6) = 0 for closed spheres. Absence of zero-energy modes in the supported structure. Surface area and crown height of 4V and 8V hemispheres | Chord factors 1.8e-5 relative, 4.6e-6 absolute (tolerance 2e-5 relative). Faceted surface area 1.9 % below that of the sphere (tolerance 3 %) |
| Section and code checks | 6 | Area, moment of inertia and radius of gyration of a circular hollow section (CHS). Elastic and inelastic branches of AISC (American Institute of Steel Construction) Section E3 and the Euler load, with E, Fy, D and t entered directly (not taken from the program's material or section data) | 0 |
| Global behaviour | 28 | Equilibrium residual, strain-energy identity and load/reaction balance for every combination. Five-fold symmetry. Free bodies cut at three heights (method of sections). Membrane theory n_φ = pR/2 at three heights. Sign of the hoop force along the meridian. Stiffening with increasing geodesic frequency. Scaling of the buckling eigenvalue | Equilibrium residual 6.4e-15, energy identity 1.1e-15, symmetry 6.9e-15, load/reaction balance 3.5e-10 (tolerance 1e-6). Membrane theory 2.6 % (tolerance 5 %, because the faceted truss is not a smooth shell) |

### 1.2 Checks within each solution

Each static solution evaluates three checks of its own result:

- The equilibrium residual ‖K u − F‖ / ‖F‖ at the free degrees of freedom
  (DOFs).
- The balance of applied loads and reactions, Σ F + Σ R = 0.
- The strain-energy identity ½ F^T u = Σ N² L / (2EA), extended to initial
  strains, settlements and springs (see THEORY.md).

The Summary tab shows the largest equilibrium residual and the largest energy
mismatch over all combinations. The HyperText Markup Language (HTML) report
contains a Solution verification section. Each nonlinear step stores its
residual. Each modal result stores ‖Φ^T M Φ − I‖, ‖Φ^T K Φ − Ω²‖ and the
eigenproblem residual.

## 2. Unit and GUI tests

Each file runs as a standalone script (`python tests/test_x.py`, pytest not
required) and also under pytest. The GUI tests open the application window
offscreen and exercise it through simulated clicks. They also capture any
exception raised inside a Qt slot.

| File | Tests | Coverage |
|---|---|---|
| `test_geodome.py` | 30 | Geometry, sections, loads, solver, AISC checks, buckling |
| `test_foundation.py` | 44 | Temperature, settlement, springs, custom supports, custom geometry, model files in JavaScript Object Notation (JSON) format version 2, mechanism detection, default combinations, messages for unused loads and for aluminium, wind direction, unbalanced snow, snow on deep domes, lowest buckling factor over the strength combinations |
| `test_nonlinear.py` | 24 | Tangent versus finite differences, von Mises closed-form solution, star dome, 6V limit point, imperfections (including a crown snap close to zero load, a buckling-mode sign that is identical on every platform, and the local rise that remains at the hub), and the double bifurcation of a three-bar tent |
| `test_modal.py` | 25 | Closed-form frequencies, M-orthonormality, effective mass sum rule |
| `test_fabrication.py` | 20 | Chord factors from 2V to 8V, valences, angles, dihedral angles, panel areas, cut lists |
| `test_study.py` | 20 | Parameter studies, comma-separated values (CSV) round trip, auto-sizing with the B4.2 design wall thickness and with the deflection lower bounds |
| `test_benchmarks.py` | 21 | Every example model and its reference results, and the pass criterion of run_validation.py |
| `test_opensees.py` | 20 + 1 skipped | OpenSees bridge, strain measure, thermal sign convention, statics, modes, nonlinear paths |
| `test_validation_ext.py` | 15 | The F1 to F10 comparison |
| `test_cad.py` | 11 | Drawing Exchange Format (DXF) export, read back and checked for entity counts and coordinates |
| `test_report_extras.py` | 14 | HTML report sections for nonlinear, modal, fabrication and study results. Absence of not-a-number (NaN) text for a custom truss |
| `test_gui_generate.py` | 2 | Generate dome from 1V to 10V, with increasing and decreasing frequency steps |
| `test_gui_inputs.py` | 27 | Examples, custom models, supports, loads, CSV import, save and open, mechanism and file-check messages, file actions while busy, small screen size, and a check that the mouse wheel never edits an unfocused input box |
| `test_gui_analysis.py` | 25 | The integrated window: menus and tabs, examples, 6V analysis, nonlinear analysis, modal analysis, fabrication, parameter study, validation without OpenSees, the script export menu entry, clearing of results after input changes, HTML and DXF export, save and open. The interactive 3D viewer: the legend column, picking of members and nodes and its link with the Members and Nodes tables, wheel zoom and pan, keyboard control, the view bar and the Find box, retention of the camera on redraw, and the Modes and Nonlinear views |
| `test_gui_nonlinear.py` | 7 | Nonlinear view, path scrubbing, imperfection study, display of failed imperfection signs |
| `test_gui_modal_fab.py` | 16 | Modes view and animation, Fabrication tab, DXF menu |
| `test_gui_study_validation.py` | 11 | Study view, Validation menu with and without OpenSees |
| **Total** | **332 + 1 skipped** | |

## 3. Hand calculations

### 3.1 Models A and B (80 comparisons)

`validation/hand_calc.py` solves two small domes by hand calculation, without
using the program. `validation/run_validation.py` builds the same models with
the program's own generator and compares the results.

- **Model A** is the 1V pentagonal cap of a 5 m sphere, with 6 nodes, 10
  struts and 3 free DOFs. It is solved by the direct stiffness method, with
  every matrix written out. Case A1 is a crown load (+20 kN in x, −60 kN in
  z). Case A2 is the load combination 1.2D + 1.6S (dead load D, snow load S).
- **Model B** is a 1V dome supported on its lower ring, with 11 nodes, 25
  struts and 18 free DOFs. It is solved by the principle of virtual work with
  five-fold symmetry (3 unknowns). Case B1 is a 50 kN crown load. Case B2 is
  the load combination 1.2D + 1.6S. Model B extends below the equator of the
  sphere. As a result, 5 of its 10 band panels face downward and carry no
  snow (snow acts on the 5 top panels and on the 5 upward-facing band
  panels).

The comparison covers geometry, nodal loads, stiffness matrix terms,
displacements, member forces, reactions, AISC capacities and utilisation, and
λ_cr. A row passes when |program − hand| / |hand| ≤ 1e-12 (1e-10 %),
or when |program| ≤ 1e-9 in the unit of the row where the hand result is 0.

Result: 80 of 80 rows pass. The largest relative difference is 1.2e-13 % (67
rows). Where the hand result is zero (13 rows), the largest program value is
1.0e-11 kN/m. The full table is in `validation/output/comparison.md` and
`.csv`.

The following representative values also appear in the Examples menu. For
Model A under case A1, the crown displacements are ux = +0.2724 mm and
uz = −1.0697 mm, and the spoke force is −32.23 kN. For Model A under case A2,
the utilisation is 0.2726 and λ_cr = 5506.1. For Model B under case B1, the
crown displacement is uz = −1.6451 mm.

### 3.2 Cases F1 to F10 (422 comparisons)

`validation/hand_calc_ext.py` writes step-by-step hand calculations to
`validation/output/hand_calc_ext.md`. It produces 290 reference values and
performs 120 internal checks (120 of 120 within tolerance). It never imports
the program, and the comparison script verifies that the reference values are
computed before the program is loaded.

| Case | Structure | Quantities checked |
|---|---|---|
| F1 | Heated fixed-fixed bars | N = −EAαΔT, reactions, a stepped bar, and the ΔT at which the Euler load is reached |
| F2 | Model A under a temperature change | Free expansion of the crown, stress-free spokes and reactions. A single heated spoke |
| F3 | Model A with a support movement | A 3 x 3 stiffness solution for a settling support and for a spreading support |
| F4 | Planar three-bar truss | The force (flexibility) method for a load, a heated bar and a settlement, independent of the stiffness method |
| F5 | Bar and elastic spring | Springs in series and in parallel, and a heated bar on a spring |
| F6 | von Mises two-bar truss | The exact path P(w), both limit points, the snap-through target, the linearised λ_cr and the sway root |
| F7 | Model A natural frequencies | Crown frequencies and effective masses, with and without the dead load included as mass |
| F8 | 2V geodesic geometry | Chord factors, axial, bevel, dihedral and face angles, areas and counts. Chord factors are also compared with the printed values of the Domerama chord-factor chart |
| F9 | Wind on Model B | qz = 0.613 Kz Kzt Kd V², Cp of every node at the angle θ between its normal and the upwind horizontal direction, and the nodal forces −qz G Cp A n and their resultant, with the default wind data. This case checks the implementation of the wind field. The 7-point Cp table itself is an illustrative simplification, not Fig. 27.3-2 of ASCE 7-16 (American Society of Civil Engineers) |
| F10 | AISC 360-16 strength of round hollow structural sections (HSS) | The inelastic E3 branch (CHS 88.9 x 4.0, L = 2 m: φPn = 239.578 kN), the B4.2 design wall thickness 0.93 t applied through a model (223.996 kN, tension 309.095 kN), the E7 effective area of a slender wall (D 323.9 x 4.0, L = 3 m: Ae/Ag = 0.93871, φPn = 1112.935 kN) and the 0.45 E/Fy scope limit (φPn = 0) |

`validation/run_validation_ext.py` runs each case through the standard
application programming interface (API) of the program and writes
`validation/output/comparison_ext.md` and `.csv`.

Comparison criterion: d = |program − hand| / |hand| for a non-zero reference
value. Where the exact result is zero, d = |program| / s, where s is the
largest hand value with the same unit in the same case. The tolerances are as
follows:

| Quantity type | Tolerance |
|---|---|
| Linear statics, buckling and geometry | 1e-9 |
| Modal | 1e-9 |
| Nonlinear path | 1e-6 |
| Counts | Exact |
| Published chord factors (5 decimals) | 5e-6 (absolute) |
| Program identities | 1e-10 |

| Case | Rows | Pass | Largest d (linear) | Largest d (modal) | Largest d (nonlinear) | Largest identity error |
|---|---|---|---|---|---|---|
| F1 | 21 | 21 | 1.6e-15 | - | - | 7.4e-17 |
| F2 | 52 | 52 | 6.6e-16 | - | - | 2.2e-16 |
| F3 | 66 | 66 | 1.2e-15 | - | - | 1.6e-16 |
| F4 | 78 | 78 | 7.2e-16 | - | - | 3.0e-16 |
| F5 | 21 | 21 | 2.2e-16 | - | - | 1.7e-16 |
| F6 | 32 | 32 | 1.2e-13 | - | 4.9e-10 | 0.0e+00 |
| F7 | 34 | 34 | - | 7.0e-16 | - | 4.4e-16 |
| F8 | 52 | 52 | 3.2e-15 | - | - | - |
| F9 | 52 | 52 | 2.6e-15 | - | - | 2.8e-16 |
| F10 | 14 | 14 | 0 | - | - | - |
| **All** | **422** | **422** | | | | |

The two printed chord factors (0.54653 and 0.61803) differ from the program
values by 3.1e-6 and 4.0e-6. These differences correspond to the rounding of
the published values to 5 decimals.

Some F quantities have no direct counterpart among the program outputs, for
example a single heated bar (the program input heats every strut). These
quantities are computed by a short script step that operates on the program's
own objects. The `source` column of the CSV file identifies which quantities
are computed in this way.

## 4. Published benchmarks

### 4.1 The 24-member star dome

The shallow star dome of Hangai and Kawamata is a classical snap-through
benchmark. GeoDomeLab uses the geometry given by Greco & Venturini (2006,
Sec. 5.3) and Iu & Bradford (2012, Sec. 5.5). The crown lies 8.216 cm above
the supports, the inner ring has a radius of 25 cm at a height of 6.216 cm,
and six pinned supports lie at a radius of 50 cm. The outer nodes use the
exact hexagon value 43.30127 cm. The papers print 43.3, a value that changes
the first limit load by 2.5e-6. Results are expressed as P/EA and are
therefore independent of the section. The preset applies a crown load of
1e-4 EA, so that the load factor equals 10⁴ P/EA. The original 1972 curves of
Hangai and Kawamata were not used, because Iu & Bradford report that these
curves disagree with later solutions.

| Quantity | Published | GeoDomeLab |
|---|---|---|
| Crown displacement at the first limit point | "near 0.75 cm" (Greco & Venturini 2006) | 0.76844 cm |
| First limit load | Approximately 3 kN for EA = 10 796 kN, read from a figure (Greco & Venturini 2006) | P/EA = 3.15655e-4, corresponding to 3.41 kN for EA = 10 796 kN |
| First zero-load state | Crown approximately 19 mm, node 2 approximately −1.16 mm (Iu & Bradford 2012) | Crown 1.8838 cm, node 2 displaced upward by 0.1162 cm |
| Exact mirror states (closed form, N = 0) | Crown at 2 x 2.000 cm and dome at 2 x 8.216 cm | P = 0 and N = 0 within 1e-12 |
| Linear buckling | | λ_cr P/EA = 1.52097e-3, hence λ_limit/λ_cr = 0.2075 |

The published values are rounded or read from figures, and GeoDomeLab matches
them within that precision. The 5- and 6-digit values in the right-hand
column are not published numbers. They are computed in this work (see
4.1.1). The first limit point, the zero-load state and the load minimum
(−2.76000e-4 EA at 3.0278 cm) are also obtained by an independent Newton
solver implemented in `tests/test_benchmarks.py`. `tests/test_nonlinear.py`
checks the limit point under both arc-length and displacement control, and it
also checks the second maximum (8.8654e-3 EA near 10.54 cm). OpenSees follows
the same path (case N-star-dome, in which the refined limit λ differs by
2.8e-14).

The linear buckling factor is 4.8 times the true first limit load. This
discrepancy is the reason GeoDomeLab includes a geometrically nonlinear
analysis.

#### 4.1.1 Star dome reference values (computed in this work)

The precise star dome values used by the program's checks
(`geodome/benchmarks.py`, `tests/test_benchmarks.py`,
`tests/test_nonlinear.py`, the OpenSees cross-check) were computed in this
work for an engineering-strain corotational truss under crown displacement
control. They are reproduced by the independent Newton solver implemented in
`tests/test_benchmarks.py`, which does not use the program's solver. They
agree with Greco & Venturini (2006, Sec. 5.3 and Fig. 8) and Iu & Bradford
(2012, Sec. 5.5) to the precision printed in those papers. EA may take any
value. Loads are given as P/EA, and displacements are given in cm (the unit
used in the papers).

| Quantity | Value |
|---|---|
| Initial crown stiffness | 0.090430 EA per m (9.04299e-4 EA per cm) |
| Linearised buckling load | λ_cr P/EA = 1.52097e-3 |
| First limit point | P/EA = 3.15655e-4 at a crown deflection of 0.76844 cm (node 2 −0.0491 cm) |
| First zero-load state | Crown 1.8838 cm, node 2 displaced upward by 0.1162 cm |
| Load minimum | P/EA = −2.76000e-4 at 3.0278 cm |
| Exact mirror state (every bar at its original length) | Crown 4.0000 cm, node 2 at 0 |
| Second load maximum | P/EA = 8.8654e-3 at about 10.54 cm |

A grid sample of the flat first maximum gives 0.7685 cm. Refinement by
golden-section search along the path gives 0.76844 cm, which is the value
used.

### 4.2 The von Mises two-bar truss

Two bars with half span b = 2.5 m and rise h = 0.125 m meet at a loaded apex
(CHS 88.9 x 4.0, P_ref = 10 kN). With engineering strain, the exact
equilibrium path is known in closed form (the problem studied by Pecknold,
Ghaboussi & Healey 1985):

- The load-deflection relation is P(w) = 2EA y (1/l − 1/L), with y = h − w,
  l = √(b² + y²) and L = √(b² + h²).
- The limit point lies at l* = (b²L)^(1/3).
- The linearised critical load is λ_cr = 2EA h³ / (L b² P_ref).

GeoDomeLab traces the complete path with the arc-length method, through the
limit point, along the unstable branch and onto the inverted stable branch.
Every traced point is compared with P(w). Over the 63 traced points, the
largest difference is 2.8e-15 relative to P*. Case F6 comprises 32 rows, and
its largest difference, 4.9e-10, is that of the apex deflection at the
refined limit point. The limit load is P* = 10.24 kN at
w* = 52.86 mm, and λ_cr = 5.33. The linear buckling factor therefore
overestimates the snap-through load by a factor of 5.2. The OpenSees
`corotTruss` element gives the same path (difference from the closed form
9.6e-14) and the same limit load (difference 1.3e-14). For the deep variant
(h = 1 m, strains up to 33 %), the two differences are 2.3e-13 and 5.0e-12.

### 4.3 Geodesic chord factors

The chord factor is the ratio of strut length to sphere radius (Kenner 1976
describes the Class I breakdown).
The printed reference values are taken from the Domerama chord-factor chart
(<https://domerama.com/calculators/chord-charts>, "method 1" icosahedral,
accessed on 16 November 2026), which gives five decimal places.

- 2V: the closed-form values 2 sin(18°) = 0.618034 and
  2 sin(arccos(1/√5)/4) = 0.546533 agree with the program to within 1e-13.
  The chart values 0.54653 and 0.61803 agree to the 5 printed decimals.
- 2V and 4V: the verification suite checks 8 chord factors against the chart
  values (for 2V, 0.54653 and 0.61803, and for 4V, 0.25318, 0.29453, 0.29524,
  0.29859, 0.31287 and 0.32492), all within the rounding of the fifth
  decimal.
- 3V to 8V: `tests/test_fabrication.py` checks every chord factor and strut
  count against the Domerama chord-factor chart. The values for 2V to 6V
  agree within the printed decimals. The chart for 7V and 8V rounds or merges
  some lengths. For these frequencies, each distinct strut length is assigned
  to the nearest printed value and lies within 6e-5 of it (maximum 4.7e-5).
  The most numerous length of each printed row lies within 1e-5 of the
  printed value (maximum 8.5e-6), and the strut counts assigned to each
  printed row add up to the printed count.
- Full spheres have 10ν² + 2 nodes, 30ν² struts and 20ν² faces, with 12 hubs
  of 5 struts and all remaining hubs of 6 struts.

Kenner's book itself was not consulted for this project, and the Domerama page
does not name its source. The printed values were therefore checked only
against the closed forms and the Domerama chart. (The 2V chord B =
2 sin 18° = 1/φ is the edge of the icosidodecahedron formed by the edge
midpoints of the icosahedron. It is not the icosahedron edge, whose chord
factor is 1.05146, the 1V value.)

## 5. OpenSees cross-check (1069 comparisons)

`validation/opensees_crosscheck.py` solves each structure in GeoDomeLab and
in OpenSees 3.8.0 (McKenna, Scott & Fenves 2010), accessed through OpenSeesPy
(Zhu, McKenna & Scott 2018), and compares the results.

**Shared inputs.** The two programs share only the input data written by
`opensees_bridge.to_opensees_spec`: node coordinates, connectivity, E and A,
supports, the factored nodal load vector of the combination, the thermal
strain T·α·ΔT, the settlements T·δ and, for modal analysis, the masses.

**Built by OpenSees itself.** The OpenSees model uses `Truss` and
`corotTruss` elements with an `Elastic` material, `InitStrainMaterial(−αΔT)`
for temperature, `sp` constraints for settlement and `zeroLength` springs to
fixed ground nodes. Mass is defined as element mass `-rho` (lumped, or
consistent with `-cMass 1`) plus nodal `mass`. The analyses use `eigen`, and
Newton iteration with `DisplacementControl` for the nonlinear path.

**Preliminary formulation probes.** The strain measure and the thermal sign
convention of OpenSees were determined numerically, not assumed. A rotated
and stretched bar shows that `corotTruss` uses engineering strain referred to
the original length, as GeoDomeLab does (difference 1.5e-15). Green-Lagrange
and logarithmic strain would differ by 6.6e-2 and 6.9e-2. A heated bar between
two walls shows that `InitStrainMaterial` requires −αΔT. A third probe
increases E by 1 part per million (ppm) in OpenSees only and detects a 1.0e-6
difference. The agreement reported below is therefore a genuine agreement,
not a comparison of a program with itself. Mode shapes are compared through
the modal assurance criterion (MAC).

| Section | Cases | Comparisons | Largest difference | Target |
|---|---|---|---|---|
| Formulation probes | 3 | 6 | 1.5e-15 | 1e-9 |
| Linear statics: 1V to 8V domes on pinned, roller and elastic supports, every default combination, temperature and settlement, a custom mixture of support types, other dome fractions, Models A and B, the three-bar truss and the 6V case study | 34 | 914 | u 2.19e-13, N 1.72e-13, R 6.14e-14 | 1e-8 |
| Modal: the same domes, all modes of 1V to 3V, lumped and consistent mass, Model A, star dome, three-bar truss | 35 | 97 | f 2.72e-13, 1 − MAC 3.3e-15, repeated pairs 4.0e-15 | 1e-6 |
| Nonlinear paths: von Mises truss (shallow and deep), star dome, 2V, 3V, 4V and 6V domes, 3V dome on springs | 8 | 47 | λ at matched states 4.14e-11, displacements 3.86e-11 | 1e-5 |
| Exported OpenSeesPy scripts: static, modal, nonlinear | 3 | 5 | 6.3e-15 (static), 9.9e-13 (nonlinear residual) | 1e-8 |
| **Total** | **83** | **1069** | | |

Static differences are normwise relative differences (the largest
error divided by the largest value). For member forces, the scale is at
least the fully restrained thermal force, and for reactions it is at least
the largest applied load. Natural frequencies are compared pointwise,
as |f_GDL − f_OS| / f_GDL. Repeated-frequency mode pairs are
compared as subspaces, because any rotation of a repeated pair is an equally
valid pair. For the nonlinear paths, OpenSees is driven to every GeoDomeLab
state by displacement control. Where the path snaps back, control switches to
another DOF. OpenSees then determines λ and every displacement independently.
The ArcLength integrator of OpenSees reversed direction at the limit points of
both snap-through benchmarks, so it serves only as an additional check of
equilibrium.

**Scope not covered by OpenSees.** Load generation and non-structural masses
are shared inputs, so an error in them would not appear in this comparison.
The following items are checked by hand elsewhere: the dead and snow
tributary loads and the crown load on Models A and B, the wind field on
Model B (F9), and E, α and ρ through the constants entered directly in the
hand-calculation files. The following items are not checked by a hand
calculation: the unbalanced snow pattern and the default combination factors
(unit tests only), and the Cp table itself (an illustrative simplification).
The AISC member checks (checked by hand in Model A and F10), the linear
buckling eigenvalue (OpenSees has no built-in linear buckling analysis) and the
fabrication geometry are not covered by OpenSees.

**Execution.** OpenSees runs in-process when `import openseespy.opensees`
succeeds in the current Python interpreter. Otherwise, a separate Python
interpreter named in the environment variable `GEODOME_OPENSEES_PYTHON`, or a
conda environment called `opensees`, is used through a subprocess. If neither
is available, the cross-check is skipped.

```bash
python validation/opensees_crosscheck.py --quick   # 486 comparisons, a few seconds
python validation/opensees_crosscheck.py           # 1069 comparisons, rewrites the report
```

The report is written to `validation/output/opensees_crosscheck.md` and
`.csv`.

## 6. Reproducing each check

| Check | Command | Output |
|---|---|---|
| All checks | `python run_all_checks.py` | Summary table on screen |
| Verification suite | `python run_geodome.py --verify` | On screen, and also in the Validation menu and the HTML report |
| One test file | `python tests/test_geodome.py` (or `pytest`) | On screen |
| Hand calculation, Models A and B | `python validation/hand_calc.py` | Derivation on screen |
| Program versus Models A and B | `python validation/run_validation.py` | `validation/output/comparison.md`, `.csv`, sketches, model files |
| Hand calculation F1 to F10 | `python validation/hand_calc_ext.py` | `validation/output/hand_calc_ext.md` |
| Program versus F1 to F10 | `python validation/run_validation_ext.py` | `validation/output/comparison_ext.md`, `.csv` |
| OpenSees | `python validation/opensees_crosscheck.py [--quick] [--out DIR]` | `validation/output/opensees_crosscheck.md`, `.csv` |
| A validation model opened in the window | `python validation/open_validation_in_gui.py B1` | The GUI |
| Example self-checks | `python -m geodome.benchmarks` | On screen |

In the GUI window, the command Validation > Run hand-calculation validation
displays the comparisons of `validation/run_validation.py` and
`validation/run_validation_ext.py` in the Validation tab without rewriting
the files. The command Run OpenSees cross-check runs only the quick set
(486 comparisons) and displays it in the same tab, also without rewriting
the files.

## 7. Limitations of the validation

- No published linear analysis of a complete geodesic dome with reproducible
  numerical results was found. The assessment of linear statics for domes
  therefore rests on the hand calculations (Models A and B, F2, F3, F7), the
  built-in identities and the OpenSees cross-check.
- The wind pressure coefficient is taken from a simplified 7-point curve,
  which follows the trend of the ASCE 7 domed-roof chart. It is not the full code
  procedure, and F9 checks only that the program applies it as documented.
  For a hemisphere, the lumping of the wind pressure along vertex normals
  gives a resultant 5.1 % lower than the exact resultant at 2V, 1.4 % lower
  at 4V and 0.6 % lower at 6V.
- The unbalanced snow pattern (1.5 p on x ≥ 0, 0.5 p on x < 0) is a simple
  test pattern, not the curved-roof provision of ASCE 7-16.
- The member checks follow AISC 360 (steel). They do not apply to aluminium,
  and the program states this in every run.
- The nonlinear analysis is elastic and uses pin-ended bars. It reports when a
  strut reaches its Euler load or design strength, but it does not reduce the
  stiffness of that strut. Joint stiffness, strut buckling and yielding along
  the path are not modelled.
- Only the first load maximum is refined. Subsequent peaks are reported at
  the sampled path points.
- The self-straining load T is not included in the nonlinear path.
- Published benchmark values read from figures or rounded in the text are
  matched only to their printed precision.

## References

- Greco, M., Venturini, W. S. (2006). Stability analysis of three-dimensional
  trusses. *Latin American Journal of Solids and Structures* 3(3), 325-344.
- Iu, C. K., Bradford, M. A. (2012). Higher-order non-linear analysis of steel
  structures. Part I: Elastic second-order formulation. *Advanced Steel
  Construction* 8(2), 168-182. doi:10.18057/IJASC.2012.8.2.5.
- Kenner, H. (1976). *Geodesic Math and How to Use It*. University of
  California Press, Berkeley.
- McKenna, F., Scott, M. H., Fenves, G. L. (2010). Nonlinear finite-element
  analysis software architecture using object composition. *Journal of
  Computing in Civil Engineering* 24(1), 95-107.
  doi:10.1061/(ASCE)CP.1943-5487.0000002.
- Pecknold, D. A., Ghaboussi, J., Healey, T. J. (1985). Snap-through and
  bifurcation in a simple structure. *Journal of Engineering Mechanics*
  111(7), 909-922. doi:10.1061/(ASCE)0733-9399(1985)111:7(909).
- Zhu, M., McKenna, F., Scott, M. H. (2018). OpenSeesPy: Python library for
  the OpenSees finite element framework. *SoftwareX* 7, 6-11.
  doi:10.1016/j.softx.2017.10.009.
- Domerama (n.d.). Geodesic dome chord-factor charts.
  https://domerama.com/calculators/chord-charts (accessed November 2026).

Further references for the methods are listed in [THEORY.md](THEORY.md).
