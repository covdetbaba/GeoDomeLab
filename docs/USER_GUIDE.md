# GeoDomeLab 2.0 user guide

This guide describes every menu, panel and tab of the GeoDomeLab window, the
two input file formats and the available analyses. The methods that produce
the results are described in [THEORY.md](THEORY.md). The checks applied to
the program are documented in [VALIDATION.md](VALIDATION.md).

Contents

1. [Installation and start-up](#1-install-and-start)
2. [Units](#2-units)
3. [Main window](#3-the-window)
4. [Worked example of a first analysis](#4-your-first-analysis-step-by-step)
5. [Input tabs](#5-input-tabs)
6. [View tabs](#6-view-tabs)
7. [Result tabs](#7-result-tabs)
8. [Menus and toolbar](#8-menus-and-toolbar)
9. [Nonlinear analysis and the imperfection study](#9-nonlinear-analysis-and-the-imperfection-study)
10. [Modal analysis](#10-modal-analysis)
11. [Fabrication schedules](#11-fabrication-schedules)
12. [Parameter study](#12-parameter-study)
13. [Validation menu](#13-validation-menu)
14. [Export: report, CSV, figures, CAD and OpenSees](#14-export-report-csv-figures-cad-and-opensees)
15. [Model files: JSON format version 2](#15-model-files-json-format-version-2)
16. [Importing a truss from CSV files](#16-importing-a-truss-from-csv-files)
17. [Command-line and Python interfaces](#17-running-without-the-window)
18. [Troubleshooting](#18-troubleshooting)

---

## <a id="1-install-and-start"></a>1. Installation and start-up

GeoDomeLab requires Python 3.10 or newer.

```bash
git clone https://github.com/covdetbaba/GeoDomeLab.git
cd GeoDomeLab
pip install -r requirements.txt
python run_geodome.py
```

The program can also be started in the following ways:

| Method | Command |
|---|---|
| Installed command | `pip install -e .` once, then `geodomelab` |
| As a module | `python -m geodome` |
| Conda | `conda env create -f environment.yml`, `conda activate geodomelab`, then `python run_geodome.py` |
| Spyder | Open `run_geodome.py` and press F5 |

In Spyder, if the window stops responding, set Tools > Preferences > IPython
console > Graphics > Backend to Qt (or Automatic) and restart the kernel.
With the Inline backend the program still works, but Spyder waits until the
window is closed.

At start-up the window shows a 4V geodesic dome with a radius of 12 m. This
dome is already generated, so an analysis can be run immediately.

The OpenSees cross-check is optional. It requires openseespy in the current
Python environment (`pip install openseespy`) or a separate Python interpreter
with openseespy. The program first tries the interpreter named in the
environment variable `GEODOME_OPENSEES_PYTHON` and then the interpreter of a
conda environment named `opensees` (under the conda installation in use or
under `~/anaconda3`, `~/miniconda3` or `~/miniforge3`).

## 2. Units

The window uses engineering units. Inside the program, in model files and in
the Python application programming interface (API), all quantities are in SI
units.

| Quantity | In the window | In model files and the API |
|---|---|---|
| Length, coordinates | m | m |
| Displacement | mm | m |
| Settlement | mm | m |
| Force, point and nodal loads | kN | N |
| Pressure (dead, snow, live) | kPa | Pa |
| Spring stiffness | kN/m | N/m |
| Stress, E, Fy | MPa (results), GPa (E) | Pa |
| Temperature change | °C | °C |
| Wind speed | m/s | m/s |
| Mass | kg | kg |
| Frequency, period | Hz, s | Hz, s |

Tension is positive. The z axis points upward. Nodes are numbered from 0. The
degree of freedom (DOF) numbers of node n are 3n (x), 3n + 1 (y) and 3n + 2
(z).

The comma-separated values (CSV) import uses m, kN and kN/m.

## <a id="3-the-window"></a>3. Main window

```
+------------------+----------------------------------------------------+
| Input tabs       | View tabs                                          |
|                  | Model, Loads, Deflected shape, Axial force,        |
|  Geometry        | Utilisation, Buckling mode, Charts, Nonlinear,     |
|  Sections        | Modes, Study                                       |
|  Loads           +----------------------------------------------------+
|  Design          | Result tabs                                        |
|                  | Summary, Members, Nodes, Reactions, Auto-sizing,   |
|                  | Verification, Nonlinear, Imperfection, Modes,      |
|                  | Fabrication, Study, Validation, Log                |
+------------------+----------------------------------------------------+
| status bar: messages, progress bar, Stop / Cancel during long runs    |
+-----------------------------------------------------------------------+
```

The menu bar contains the menus File, Examples, Analysis, View, Validation and
Help. The toolbar contains Generate dome, Run analysis, Auto-size, Verify,
Export report, Nonlinear and Modes. In the window, the following menu entries
end with an ellipsis (three dots): every entry of the File menu except New
model and Exit, the Analysis entries Modal analysis, Nonlinear analysis,
Imperfection study and Parameter study, Save current view as PNG in the View
menu, and Export OpenSeesPy script in the Validation menu. The buttons Export
cut list (CSV), Export path (CSV), Export table (CSV), Export CSV and New
study in the result tabs also end with an ellipsis. This guide omits that
ellipsis when it names an entry or a button.

The splitters can be dragged to give the plots or the tables more room. The
three-dimensional (3D) views are interactive: a drag rotates the view, the
mouse wheel zooms at the cursor, a right-button drag pans, and a click on a
member or a node shows its details. A view bar above each 3D view contains
the preset views, zoom, fit and the display switches. Section 6.1 lists every
mouse and keyboard control. Every plot retains the matplotlib toolbar below
it, which saves the figure.

Long runs (analysis, auto-sizing, nonlinear, modal, study, validation) are
executed in the background. The window remains responsive, and the inputs
and the File actions New, Open, Save and Import are locked until the run
ends.

Results always correspond to the inputs that produced them. A change of
section, material or supports, or an auto-size run, clears the results,
including the modal and nonlinear results. The analysis must then be run
again with F9. A change in the Loads or Design tab takes effect at the next
run. When results are shown, the status bar states this after an edit of the
dead, snow or live pressure, the crown point load, the wind speed or
direction, the temperature change, the self-weight, unbalanced-snow or wind
check box, or the settlement or nodal-load table. An edit of Kz, Kzt, Kd or
G, of the combination table or of the Design tab produces no such message.
When the supports cannot hold the structure (a mechanism), the analysis
stops with a message. The message names a node and a direction when the
supports stop every rigid-body motion but that node has no stiffness in that
direction. Otherwise it states the number of rigid-body motions that the
supports do not stop, that the stiffness matrix is singular, or that the
loads cannot be carried.

The window can be reduced to about 1090 x 640 pixels, so it fits a
1366 x 768 screen. The Geometry, Loads and Design tabs and the Nonlinear view
scroll when they need more room. In the Sections tab, only the table of strut
families scrolls. In a narrow window, the buttons of the 3D view bar that do
not fit are moved into its >> menu.

## <a id="4-your-first-analysis-step-by-step"></a>4. Worked example of a first analysis

This example analyses a 6V hemisphere of 15 m radius (30 m span).

1. **Geometry tab.** Set Frequency to 6V, Sphere radius to 15 m and Dome
   fraction to 0.50. Keep Supports at "Pinned base ring". Press
   **Generate dome** (F5). The table below it lists the 9 strut families
   with their lengths, chord factors and counts.
2. **Sections tab.** Keep the grade ASTM A500 Gr. C (round). Choose
   CHS 114.3 x 5.0 (CHS denotes a circular hollow section) in the
   "Apply to all" box and press **Apply to all**. The structural mass
   shown at the bottom updates immediately.
3. **Loads tab.** Set Superimposed dead to 0.35 kPa and Snow to 0.60 kPa.
   Keep wind enabled, set the basic wind speed to 58 m/s and Exposure Kz to
   0.95. Keep the default combinations (LC1 to LC6 and the serviceability
   limit state combination SLS).
4. **Design tab.** Keep K = 1.0, span/240, φ = 0.90 and the buckling
   analysis enabled.
5. Press **Run analysis** (F9). The status bar shows the progress. When the
   run ends, the Summary tab reports the governing member, the governing
   combination, the largest utilisation, the deflection check and the
   buckling load factor λ_cr.
6. Inspect the **Axial force** view (meridians in compression, lower hoops in
   tension), the **Utilisation** view and the **Buckling mode** view.
7. Press **Auto-size** (F10) to determine lighter sections. The Auto-sizing
   tab shows each iteration and the corresponding mass.
8. Press **Export report** (Ctrl+R) to write a single HyperText Markup
   Language (HTML) file. It contains the calculation summary and the standard
   figures. Of the member and reaction tables, it lists the twenty most highly
   utilised struts and at most 40 support reactions of the governing
   combination.

The entry Examples > Case study - 6V dome, 30 m span loads the same model in
a single step. This example uses its own combination list (LC1 to LC4 and
SLS, the list used in the report). Its trial utilisation is therefore 0.094,
whereas the default list, which includes 1.2D + 1.6S + 0.5W, gives 0.103.

## 5. Input tabs

### 5.1 Geometry

| Input | Meaning |
|---|---|
| Frequency | Class I icosahedral frequency ν, from 1V to 10V. A full sphere has 10ν² + 2 nodes and 30ν² struts, so the size of the model grows rapidly with ν. 2V is a size suitable for hand checks, 4V corresponds to a small dome and 6V to 8V to a large one. |
| Sphere radius | Radius of the sphere on which the nodes lie, 1 to 200 m. |
| Dome fraction | Fraction of the sphere's diameter that is retained, measured downward from the crown. A value of 0.50 gives a hemisphere. Range 0.25 to 0.95. |
| Supports | Boundary conditions at the base (see below). |
| Generate dome | Builds the geodesic dome from these inputs (F5). |

The requested cut is snapped to the nearest ring of actual nodes, so the base
ring is always a closed polygon. A level base ring is taken instead when it
lies no more than 0.06 R farther from the requested cut, where R is the
sphere radius. Even frequencies have an equator ring. Odd
frequencies have none, and a cut near 0.50 is therefore shifted noticeably.
The Generated geometry box shows the fraction that was used. When this
fraction differs from the requested value by more than 0.02, the Log also
reports both values.

The support types are the following:

| Support | Meaning |
|---|---|
| Pinned base ring | ux, uy and uz are fixed at every base node. |
| Vertical rollers + three lateral restraints | uz is fixed at every base node, and three nodes about 120° apart restrain the dome laterally. The dome can spread, as membrane theory assumes. |
| Elastic springs | A spring kx, ky, kz [kN/m] at every base node. A value of 0 leaves that direction free. The kx, ky, kz boxes appear only for this option. |
| Custom per-node supports | A fixed, free or spring condition in each direction of each listed node. These supports come from a model file or a CSV import and are shown read-only. |

The **Generated geometry** box lists the size of the model: frequency,
radius, fraction, base diameter, crown height, nodes, struts, panels, strut
families, supported nodes, material, and surface and plan areas. The table
below it lists each strut family with its length, chord factor and count.

**Custom trusses.** A model that is not a geodesic dome (an example, a model
file or a CSV import) is treated as a custom truss. A note at the top shows
its name and size. The geodesic inputs are greyed out. In the strut family
table, chord factors are shown as "n/a" when the nodes do not lie on a
sphere. Generate dome or
File > New returns to a geodesic dome.

### 5.2 Sections

| Input | Meaning |
|---|---|
| Grade | Material: ASTM A500 Gr. B or C (round hollow structural section, HSS), ASTM A53 Gr. B pipe, EN S235, EN S355 or aluminium 6061-T6. The line below shows E, Fy, density and the coefficient of thermal expansion α. The member checks follow AISC 360, the steel specification of the American Institute of Steel Construction (AISC). For aluminium they do not apply, and the window and every run state this. |
| Apply to all | Assigns the chosen section to every strut family. |
| Section per strut family | One circular hollow section (CHS) per family. The catalogue ranges from CHS 26.9 x 2.3 to CHS 323.9 x 12.5. |

The structural mass and the mass per m² of plan area update whenever a
section is changed. Sections are assigned per family, not per member, because
domes are built in this way. This choice also limits auto-sizing to a small
number of design variables.

### 5.3 Loads

| Group | Inputs |
|---|---|
| Gravity loads | Include strut self weight (half of the weight of each strut is applied to each end node). Superimposed dead [kPa] acts on the faceted surface area. Snow [kPa] acts on the horizontally projected area of the upward-facing panels, with an optional unbalanced split (1.5 on the half x ≥ 0 and 0.5 on the other half). This split is a simple test pattern, not the curved-roof provision of ASCE 7, the load standard of the American Society of Civil Engineers (ASCE). Live [kPa] acts on the projected area, and only in combinations with an L factor (LC6 in the default list). Crown point load [kN] acts downward at the crown node, in load case L. |
| Wind | Basic wind speed V [m/s] (3-second gust), exposure Kz, topographic Kzt, directionality Kd, gust factor G and the wind direction [°]. The wind direction is the direction towards which the wind blows, measured from +x (0 = wind from −x). The line below shows qz and qz·G. Clear the check box of the group title to switch wind off. |
| Temperature and settlement (load T) | Temperature change ΔT [°C] of every strut, positive (+) for heating. A settlement table lists node, ux, uy, uz [mm], with the buttons Add and Remove. Only supported nodes can move, and only in their supported directions. |
| Nodal loads | Node, Fx, Fy, Fz [kN] along the global axes (z up) and the load case D, S, L or W to which the load belongs. |
| Load combinations | Name and the factors on D, S, L, W and T. Tick Service to assign a row to the deflection check instead of the strength envelope. The deflection check uses the first row so marked, or the first row of the table when none is marked. At least one row must remain a strength row. The buttons are Add, Remove and Reset to ASCE 7. Reset to ASCE 7 restores LC1 1.4D, LC2 1.2D + 1.6S, LC3 1.2D + 1.0W + 0.5S, LC4 0.9D + 1.0W, LC5 1.2D + 1.6S + 0.5W, LC6 1.2D + 1.6L + 0.5S and SLS 1.0D + 1.0S, from ASCE 7-16 Sec. 2.3.1. With a live load, ASCE 7 also adds 1.0L to combinations 3 and 4, and these rows must be added by the user. The Log names any load case that no strength combination uses. |

Temperature and settlement together form the self-straining load T. They act
only through the T factor of a combination. A factor of at least 1.0 on T
should be used (ASCE 7-16 Sec. 2.3.4).

A model without panels (for example, a CSV import without faces.csv) has no
area, so the dead, snow, live and wind pressures produce no load. A note
states this. For such a model, self weight and nodal loads should be used.

Press Node # in the view bar of the Model view (or the N key) to display the
node numbers. Find in the same bar selects a node by its number. At the start
of a run, the program checks every node number, every settlement direction
and every combination name. An invalid entry produces a message that names
the table and the row, and no analysis is run.

### 5.4 Design

| Group | Inputs |
|---|---|
| Design parameters (AISC 360 LRFD) | Parameters of the load and resistance factor design (LRFD) checks. Effective length factor K (1.0 is appropriate for pin-ended struts). Deflection limit, as span/n (default span/240). Resistance factors φ for compression and tension (0.90). Design wall thickness factor, 1.00 by default. AISC 360-16 B4.2 uses 0.93 for electric-resistance-welded (ERW) HSS such as ASTM A500. This factor affects the strength checks only. |
| Stability analysis | Option to run the linear buckling eigenanalysis, and the number of modes to extract (1 to 20). |
| Auto-sizing (fully stressed design) | Target utilisation (0.95), maximum number of iterations (12), slenderness limit KL/r ≤ 200, and an option to enforce the deflection limit as well. |
| Buttons | Run analysis (F9), Auto-size the strut families (F10), Run verification suite (F11). |

## 6. View tabs

| View | Content |
|---|---|
| Model | The struts coloured by strut family, the nodes and the supports (black triangles). The strut-family legend occupies a column on the left, outside the drawing. Tick Cladding panels or Nodes to display them. The view bar shows the member and node numbers. |
| Loads | The nodal load arrows of the selected combination. In a wind case the arrows near the crown point outward. These arrows represent suction and are correct. |
| Deflected shape | The magnified displaced shape over the undeformed shape, coloured by displacement. Choose the case and the magnification, or press Auto scale. |
| Axial force | Blue denotes compression and red denotes tension. The line width can be scaled with the magnitude of the force (check box Line width by force). The case is selectable. |
| Utilisation | Demand-to-capacity ratio of every strut, enveloped over the strength combinations. Struts above 1.0 are drawn thick and in dark red. |
| Buckling mode | The buckling mode shape. The modes can be stepped through, and the drawn amplitude can be set. Pairs of nearly equal λ arise from the symmetry of the dome. |
| Charts | The strut schedule bar chart and the utilisation histogram. |
| Nonlinear | The load path and the deformed shape at any step (Section 9). The view has the sub-tabs Load path and Imperfection study. |
| Modes | The mode shapes and their animation (Section 10). |
| Study | Four charts of a parameter study (Section 12). |

View > Save current view as PNG saves the figure of the current view tab in
Portable Network Graphics (PNG) format.

### 6.1 3D view controls

The six 3D views of the analysis (Model, Loads, Deflected shape, Axial force,
Utilisation, Buckling mode) are interactive. The drawing must first be
clicked so that it receives keyboard input. The Modes view and the 3D shape
of the Nonlinear view use the same mouse and keyboard controls, except for
the selection.

| Mouse | Action |
|---|---|
| Left drag | Rotates (orbits) the view. |
| Mouse wheel | Zooms in or out. The point under the cursor remains fixed, and the 1:1:1 scale is preserved. |
| Right drag, middle drag, Shift + left drag | Pans the view. |
| Click | Selects the member under the cursor, or the node when the click falls on or next to a node. |
| Ctrl + click | Adds to or removes from the selection. |
| Click on empty space | Clears the selection. |
| Double-click | Zooms to the member or node. |
| Hover | Highlights the member or node and shows a brief tooltip (number, family, one value). Hover is disabled for a model of more than 50,000 members, and the view bar indicates this. |

| Key | Action |
|---|---|
| Arrow keys | Orbits the camera by 5 degrees (Shift: 15 degrees). |
| Ctrl + arrow keys | Pans the view. |
| Q and E | Rolls the view by 5 degrees (Shift: 15 degrees). |
| + or =, Page Up | Zooms in. |
| -, Page Down | Zooms out. |
| Home or R | Resets the view. |
| F | Fits the selection, or the entire drawing when nothing is selected. |
| 1 to 6 | Iso, top, front, back, left and right views. |
| Esc | Clears the selection. |
| L | Shows or hides the legend. |
| M | Shows or hides the member numbers. |
| N | Shows or hides the node numbers. |
| A | Shows or hides the axes and the grid. |
| O or P | Switches between orthographic and perspective projection. |
| H | Hides the selected members. |
| Shift + H | Shows every member again. |
| I | Isolates the selection (hides the other members). |
| Ctrl + C | Copies the details of the selection. |

The window shortcuts (F5, F9, F10, F11, Ctrl+O, Ctrl+S and the menus) remain
active while a 3D view has keyboard focus.

The view bar above each 3D view contains the following controls:

| Control | Action |
|---|---|
| Iso, Top, Front, Side | Preset views. Front looks along +y, and Side looks along -x. |
| + and - | Zoom in and out at the centre of the view. |
| Fit | Fits the selection, or the entire drawing. |
| Reset | Returns to the initial view of the drawing. |
| Ortho | Orthographic projection when pressed, perspective projection when released. |
| Axes, Legend | Show or hide the axes and grid, and the legend. Legend is greyed out in a view without a legend. |
| Mem #, Node # | Member and node numbers. At most 200 labels are drawn at once, those nearest to the centre first and without overlap. Zooming in reveals the others. The Modes view has no numbers, since its struts move. |
| Info | Opens or closes the details panel. |
| m / n and Find | Type m 12 or n 5 (or a plain number, interpreted as m or n according to the box on the left) and press Enter. The member or node is selected and framed. |
| ? | Displays the list of mouse and keyboard controls. |

The **details panel** on the right of the view shows the member or node
selected last. For a member, it shows the number, end nodes, family, length,
chord factor, section, material, area and mass. After an analysis it also
shows KL/r, the utilisation with its governing combination, the design
strengths and the axial force in every combination. For a node, it shows the
coordinates, the ring, the number of members that meet at the node and the
support type.
After an analysis it also shows the displacement and, at a support, the
reaction. Each view lists its own quantity first: the displacement in
Deflected shape, N of the displayed case in Axial force, the utilisation in
Utilisation and the mode amplitude in Buckling mode. Copy places the details
on the clipboard. The x button closes the panel, and Info opens it again.

The selection is shared by the six views and the result tables. A member
selected in 3D is also selected in the Members table (the result tab does not
change). Rows selected in the Members or Nodes table are highlighted in the
3D views. A new model clears the selection. An edit of the sections, material
or supports clears the results but retains the selection. The details panels
then show no results until the next analysis.

The camera state (angles, zoom, projection) is retained when a view is
redrawn for the same model, for example after a change of case,
magnification or check box. A zoom or pan made with the matplotlib toolbar
is also retained. A new model starts again from the initial view. The pan
and zoom modes of the matplotlib toolbar remain available. While one of them
is active, the viewer passes the mouse input to that mode. The Home button of
that toolbar returns to the initial view of the drawing.

When a custom truss has more strut families than the legend column can hold,
the legend shows the families that fit and ends with a "+ N more" row. The
Geometry tab and the CSV export list every family.

## 7. Result tabs

| Tab | Content |
|---|---|
| Summary | The calculation narrative: geometry, load totals, one row per combination, the governing member and combination, the deflection check, λ_cr and any warnings. |
| Members | Every strut with its nodes, family, section, length, KL/r, envelope maximum and minimum axial force over the strength combinations (N max and N min, where a strut that is always in compression shows two negative values), both design strengths, utilisation and the status OK or OVER. Rows above 1.0 are shaded red. |
| Nodes | Coordinates, ring number and the three displacement components. |
| Reactions | Support forces per node (spring forces included), with a total row. |
| Auto-sizing | One row per iteration of the fully stressed design, with the sections and the mass. |
| Verification | The 75 built-in checks, each with the computed value, reference, relative error, tolerance and PASS or FAIL. |
| Nonlinear | One row per converged step of the load path, and a text summary. The tab has the button Export path (CSV). |
| Imperfection | One row per imperfection amplitude. The first row is the perfect structure. The tab has the button Export table (CSV). |
| Modes | Mode, f, T, effective mass in x, y and z, and the running sums. Double-click a mode to display it. The tab has the button Export CSV. |
| Fabrication | Hub offset, Refresh, Export cut list (CSV), and the sub-tabs Summary, Struts, Hubs, Panels and Dihedrals (Section 11). |
| Study | The parameter study table, with the buttons Export CSV, Open selected row as model and New study. |
| Validation | Sub-tabs Hand calculations and OpenSees (Section 13). |
| Log | Every message of the session, with the details of any error. |

## 8. Menus and toolbar

### File

| Entry | Shortcut | Action |
|---|---|---|
| New model | Ctrl+N | Returns to the default 4V dome of 12 m radius. |
| Open model | Ctrl+O | Opens a GeoDomeLab model file (.json, Section 15). |
| Save model | Ctrl+S | Saves every input as a .json model file. |
| Import truss from CSV | | Reads a truss from CSV files (Section 16). |
| Export results to CSV | | Writes the members, nodes, reactions, strut schedule, forces per case and the summary. |
| Export figures (PNG) | | Writes the standard figures at 160 dpi: eight figures, or seven when the results contain no buckling mode. |
| Export HTML report | Ctrl+R | Writes one self-contained HTML calculation report. |
| Export everything to a folder | | Writes the CSV files, the PNG figures, the HTML report and the model file. |
| Export geometry to CAD (DXF) | | Writes the struts, panels and hubs for computer-aided design (CAD) software as an ASCII Drawing Exchange Format (DXF) file in metres. |
| Exit | Ctrl+Q | Closes the program. |

### Examples

Each entry loads a prepared model with known results. Hovering over an entry
displays a description of what it checks.

| Example | Description |
|---|---|
| Validation Model A - 1V pentagonal cap | 6 nodes, 10 struts, 3 free DOFs. Solved by hand in `validation/hand_calc.py`. |
| Validation Model B - 1V dome on its lower ring | 11 nodes, 25 struts, 18 free DOFs. Solved by hand using five-fold symmetry. |
| von Mises two-bar truss (snap-through) | Half span 2.5 m, rise 0.125 m. The nonlinear analysis shows the snap-through. |
| 24-member shallow star dome (snap-through) | The classical star-dome benchmark of Hangai & Kawamata (1972), with the geometry given by Greco & Venturini (2006) and Iu & Bradford (2012). The load factor is expressed as 10⁴ P/EA. |
| Planar three-bar truss - temperature and settlement | A statically indeterminate truss with ΔT = +30 °C and a 5 mm settlement, checked by the force method. |
| Case study - 6V dome, 30 m span | The worked example: 6V hemisphere, R = 15 m, snow and wind. |

Loading an example replaces the model, refreshes every panel and view, and
shows the model name in the window title.

### Analysis

| Entry | Shortcut | Action |
|---|---|---|
| Generate dome | F5 | Builds a geodesic dome from the inputs of the Geometry tab. |
| Run analysis | F9 | Solves every combination, checks every strut and runs the buckling analysis. |
| Auto-size strut families | F10 | Performs the fully stressed design, followed by a new analysis. |
| Modal analysis | | Computes the natural frequencies and mode shapes (Section 10). |
| Nonlinear analysis | | Traces the large-displacement load path through the limit point (Section 9). |
| Imperfection study | | Computes the limit loads of domes with an imperfection in the shape of a buckling mode (Section 9). |
| Parameter study | | Analyses a set of domes and compares them (Section 12). |

### View

The View menu contains one entry per view tab, and Save current view as PNG.

### Validation

| Entry | Shortcut | Action |
|---|---|---|
| Run verification suite (75 checks) | F11 | Runs the closed-form, published and identity checks. The results appear in the result tab Verification. |
| Run hand-calculation validation | | Compares Models A and B and cases F1 to F10 with the hand calculations. |
| Run OpenSees cross-check | | Solves a set of models again in OpenSees and compares the results. The entry is greyed out when OpenSees is not found or the `validation/` folder is missing. |
| Export OpenSeesPy script | | Writes a standalone OpenSeesPy script of the current model. |
| Open validation report (Markdown) folder | | Opens `validation/output`. |

### Help

| Entry | Content |
|---|---|
| Theory and method | A concise page on the methods, equations and references. |
| CSV import format | The CSV format of Section 16. |
| About | Version, author, repository and license. |

### Toolbar

The toolbar contains Generate dome (F5), Run analysis (F9), Auto-size (F10),
Verify (F11), Export report (Ctrl+R), Nonlinear and Modes. While a nonlinear
run, a study or a validation run is in progress, a Stop or Cancel button
appears in the status bar.

## 9. Nonlinear analysis and the imperfection study

**Analysis > Nonlinear analysis** (or the Nonlinear button) traces the
equilibrium path for the load factor λ times one combination through the
limit point.
The bar elements are corotational: displacements can be large, whereas
strains remain small and the material remains elastic. Temperature and
settlement (T) are excluded from this analysis.

The dialog has the following inputs:

| Input | Meaning |
|---|---|
| Combination | λ multiplies the D, S, L and W loads of this combination. The default is the strength combination with the largest vertical load. |
| Method | Arc-length passes limit points and snap-through. Displacement control passes load maxima but stops at a snap-back. Load control stops at the first limit point. |
| Maximum steps | The run stops after this number of steps (default 300). |
| Steps past the limit | Number of steps traced after the first limit point (default 15). A larger number follows the snap-through further. |
| Stop at λ | The value of λ at which the run stops. Auto uses 2 λ_cr. |
| First increment Δλ | Auto uses λ_cr / 40. The step size then adapts to the number of iterations. |
| Control DOF | The node and direction against which the path is plotted (crown uz by default). Displacement control also increments this DOF. It must be a free DOF. |
| Initial imperfection | Optional. Displaces the nodes by a buckling mode shape scaled to the amplitude [mm]. A negative amplitude reverses the mode. For reference, the dialog shows span/1000 and span/300. |

The **Nonlinear** view tab, sub-tab **Load path**, shows the following:

- The corotational path (blue), the P-Delta path (dashed) and the linear path
  (dotted), plotted as λ against the control displacement.
- The value λ_cr as a dashed horizontal line, when it lies within the plot.
- The first limit point, marked and labelled with λ_limit and λ_limit/λ_cr.
- The deformed shape at the selected step, coloured by displacement or axial
  force.

Drag the **Step** slider to move along the path. **Limit point** jumps to the
step before the first load maximum. **Play** advances along the path.
**Magnification**, **Auto scale** and **True scale** set the scale of the
drawn displacement. The line below the plots lists λ_limit, λ_cr, their
ratio, the number of steps and the reason the run stopped. The **Nonlinear**
result tab lists every step (λ, control displacement, iterations, residual,
sign of det K_T, number of negative eigenvalues, smallest eigenvalue,
stiffness parameter, strain energy).

**Analysis > Imperfection study** displaces the nodes by a buckling mode
shape and runs the nonlinear analysis for each amplitude. Both signs are run,
and the lower limit load is retained.

| Input | Meaning |
|---|---|
| Combination | As above. |
| Buckling mode | The linear buckling mode used as the imperfection shape (1 to 6). |
| Amplitudes | A comma-separated list. `span/n` denotes the span divided by n. A plain number is in mm. Default span/1000, span/500, span/300, span/200. |
| Method, Maximum steps, Steps past the limit | As above (default 5 steps past each limit). |

The sub-tab **Imperfection study** plots λ_limit/λ_cr against
amplitude/span. The **Imperfection** result tab lists each amplitude, both
signs, the first critical λ and the local rise that remains at the hub where
the mode is largest (usually the crown). A positive amplitude points in the
direction in which the load acts, because each mode is oriented so that it
does positive work with the reference load. A mode that is orthogonal to the
load keeps the sign of the linear buckling analysis, in which the component
of largest magnitude is +1. When an amplitude removes more than
half of the rise of that hub above its neighbours, the Log reports this. In
that case the limit load measures a local snap of that hub. The amplitude
should then be judged against the rise of the hub or the strut length rather
than the span. In the 6V case study, for example, the crown stands 0.198 m
above its neighbours, and span/300 = 100 mm removes 66 % of this rise.

For Examples > 24-member shallow star dome, the arc-length method finds the
limit point at 10⁴ P/EA = 3.157, which is only 0.21 of λ_cr.

## 10. Modal analysis

**Analysis > Modal analysis** (or the Modes button) solves the eigenvalue
problem K φ = ω² M φ for the lowest modes.

| Input | Meaning |
|---|---|
| Number of modes | Number of lowest modes to compute (default 12). |
| Include dead load mass | Adds the cladding dead load and the downward D nodal loads as mass (load / g). The strut mass is always included. |
| Snow mass fraction | Fraction of the balanced snow load taken as mass, 0 to 1. |
| Strut mass | Lumped (half of each strut at each end, the usual choice) or consistent (bar mass matrix, slightly higher frequencies). |

The **Modes** view shows the selected mode on the undeformed structure, with
f, T and ω. **Animate** plays the mode as a motion. The animation stops when
the tab or the model changes. The **Modes** result tab lists f, T and the
effective modal mass in x, y and z with the running sums. The line above the
table states how many modes are needed to reach 90 % of the mass.
Double-click a row to display that mode.

## 11. Fabrication schedules

The **Fabrication** result tab is filled for every model and updates after
each change and each analysis.

| Sub-tab | Content |
|---|---|
| Summary | The counts of struts, cut lengths, hubs and panels, the tube mass, and notes. |
| Struts | The cut list: family, colour code, count, section, length, cut length, chord factor, axial angle, tangent angle, and mass per strut and in total. |
| Hubs | Hub types by location (interior, edge, base), number of struts, strut mix (for example 2A+4B), the order of the families around the hub, count, the angular gaps and an example node. |
| Panels | Triangle types by the families of their sides, the three sides and angles, area, total area, and handedness for scalene types. |
| Dihedrals | The fold angle between the two panels on each strut family, and the bend angle. |

**Hub offset** [mm] is the distance from the hub centre to the end of the
tube. Cut length = strut length − 2 × hub offset. **Export cut list (CSV)**
writes every table as a CSV file into a folder. The mass of hubs and
connectors is not included in the tube mass.

## 12. Parameter study

**Analysis > Parameter study** rebuilds the dome for every combination of the
specified values and runs the full analysis on each dome. It uses the current
material, supports, loads and design settings.

| Input | Meaning |
|---|---|
| Frequencies [V] | Integers, for example `2, 4, 6, 8`. |
| Radius values [m] | A single value keeps the radius fixed. Several values define a sweep. |
| Dome fraction values | One value or several values, as above. A value of 0.5 gives a hemisphere. |
| Auto-size the strut families of every dome | Fully stressed design for each dome, with the settings of the Design tab. This option is slower, but it compares economical designs. |
| Compute the buckling factor λ_cr | Linear buckling analysis of every dome, with one eigenvalue analysis per strength combination. The lowest load factor is reported as λ_cr. |

Without auto-sizing, every family of a dome is assigned a single section,
which is the heaviest section of the current model. Settlements and nodal
loads are tied to node numbers, so they are not transferred to a rebuilt
dome. The Log reports this. A model with custom per-node supports cannot be
used for a study. The study does not start, and a message asks for pinned,
roller or elastic supports.

The **Study** view tab draws four charts against the parameter selected in
"x axis": steel mass, largest utilisation, λ_cr and span/deflection. Filled
markers denote designs that pass every check. Hollow markers denote designs
that fail at least one check. The **Study** result tab lists every dome.
**Open selected row as model** loads that dome with its sections. **Cancel
study** in the status bar stops the study after the dome that is currently
running.

## 13. Validation menu

- **Run verification suite (75 checks)** runs the built-in checks
  (`geodome/verification.py`) and fills the Verification tab.
- **Run hand-calculation validation** compares the program with
  `validation/run_validation.py` (Models A and B, 80 comparisons) and
  `validation/run_validation_ext.py` (cases F1 to F10, 422 comparisons). The
  table shows the hand value, the program value, the difference, the
  tolerance and PASS or FAIL. Tick "Show failures only" to filter the table.
  This run does not rewrite the files in `validation/output`.
- **Run OpenSees cross-check** runs the quick set of
  `validation/opensees_crosscheck.py`. It requires openseespy in the current
  Python environment, in the Python interpreter named by
  `GEODOME_OPENSEES_PYTHON` or in a conda environment named `opensees`. The
  OpenSees sub-tab shows one summary row per section on the left and the
  comparisons on the right. Click a section to show only its
  rows. Ctrl+click it to show every row again.
- **Export OpenSeesPy script** writes a standalone script of the current
  model: linear static, modal (12 modes, lumped mass) or the nonlinear path
  of the crown uz. The script runs with any Python installation that has
  openseespy.
- **Open validation report (Markdown) folder** opens `validation/output`,
  which contains the full reports.

The entries Run hand-calculation validation, Run OpenSees cross-check and
Open validation report (Markdown) folder require the `validation/` folder of
the repository. When this folder is missing, these entries are greyed out and
carry a tooltip. Run verification suite and Export OpenSeesPy script do not
require the folder.

## 14. Export: report, CSV, figures, CAD and OpenSees

| Output | Command | Content |
|---|---|---|
| HTML report | File > Export HTML report (Ctrl+R) | One self-contained file: structure, loading, results, figures and solution checks. The auto-sizing history is included when the current results follow an auto-size run. The verification suite is included when it has been run in the session. The report also contains the fabrication schedule whenever the Fabrication tab can build it. When the corresponding analyses have been run, it also contains sections on the nonlinear analysis, the imperfection study, the modal analysis and the parameter study. |
| CSV tables | File > Export results to CSV | `dome_members.csv`, `dome_nodes.csv`, `dome_reactions.csv`, `dome_strut_schedule.csv`, `dome_case_forces.csv`, `dome_summary.txt`. |
| Figures | File > Export figures (PNG) | Model, loads, deflected shape, axial force, utilisation, buckling mode, strut chart, utilisation histogram. |
| Everything | File > Export everything to a folder | All of the above and `dome_model.json`. |
| CAD | File > Export geometry to CAD (DXF) | ASCII DXF (R12) in metres: one LINE per strut on layer `STRUT_<family>`, one 3DFACE per panel on layer `PANELS`, one POINT per node on layer `HUBS`. After an analysis, select the file type "struts coloured by utilisation" in the save dialog to colour the struts by utilisation. |
| Fabrication | Fabrication tab > Export cut list (CSV) | One CSV file per fabrication table. |
| Study, modes, path | Export buttons on those tabs | CSV. |
| OpenSees | Validation > Export OpenSeesPy script | A standalone Python script. |

The HTML report requires no other file, so it can be distributed on its own.

## 15. Model files: JSON format version 2

File > Save model writes a JavaScript Object Notation (JSON) file. File > Open
reads it back exactly. Version 1 files (GeoDomeLab 1.x) can still be opened.
All values are in SI units: m, N, Pa, N/m and °C.

The following example describes a geodesic dome. Only two of the seven
default combinations are shown.

```json
{
  "format": "GeoDomeLab model",
  "version": 2,
  "geometry": {"kind": "geodesic", "frequency": 4, "radius": 12.0,
               "dome_fraction": 0.5},
  "material": "ASTM A500 Gr. C (round)",
  "group_sections": ["CHS 88.9 x 4.0", "CHS 88.9 x 4.0", "CHS 88.9 x 4.0",
                     "CHS 88.9 x 4.0", "CHS 88.9 x 4.0", "CHS 88.9 x 4.0"],
  "support_type": "pinned",
  "spring_stiffness": [50000000.0, 50000000.0, 50000000.0],
  "custom_supports": {},
  "loads": {
    "include_self_weight": true,
    "dead_pressure": 300.0,
    "snow_pressure": 1200.0,
    "snow_unbalanced": false,
    "live_pressure": 0.0,
    "wind_enabled": true,
    "wind_speed": 45.0, "wind_Kz": 0.9, "wind_Kzt": 1.0, "wind_Kd": 0.95,
    "wind_G": 0.85, "wind_azimuth": 0.0,
    "crown_point_load": 0.0,
    "temperature_change": 0.0,
    "settlements": [],
    "nodal_loads": []
  },
  "combinations": [
    {"name": "LC2  1.2D + 1.6S", "D": 1.2, "S": 1.6, "L": 0.0, "W": 0.0,
     "serviceability": false, "T": 0.0},
    {"name": "SLS  1.0D + 1.0S", "D": 1.0, "S": 1.0, "L": 0.0, "W": 0.0,
     "serviceability": true, "T": 0.0}
  ],
  "design": {"K_effective": 1.0, "deflection_limit": 240.0, "phi_c": 0.9,
             "phi_t": 0.9, "design_thickness_factor": 1.0}
}
```

For a custom truss, the `geometry` block is replaced by a block of the
following form:

```json
"geometry": {
  "kind": "custom",
  "title": "Planar three-bar indeterminate truss",
  "nodes": [[-4.0, 0.0, 0.0], [0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 0.0, 3.0]],
  "members": [[0, 3], [1, 3], [2, 3]],
  "faces": [],
  "base_nodes": [0, 1, 2],
  "groups": [0, 1, 2]
}
```

The keys are defined as follows:

| Key | Meaning |
|---|---|
| `geometry.kind` | `"geodesic"` (frequency, radius [m], dome_fraction) or `"custom"`. |
| `nodes` | Coordinates [m], one `[x, y, z]` per node, numbered from 0. |
| `members` | Node pairs `[i, j]`, 0-based. |
| `faces` | Triangles `[i, j, k]` for area loads. The list may be empty. |
| `base_nodes` | Nodes supported by the pinned, roller or elastic support types. |
| `groups` | Strut family of each member (0, 1, 2 and so on). |
| `material` | A grade name from the Sections tab. |
| `group_sections` | One catalogue section per strut family, in family order. |
| `support_type` | `"pinned"`, `"roller3"`, `"elastic"` or `"custom"`. |
| `spring_stiffness` | `[kx, ky, kz]` in N/m, for `"elastic"`. |
| `custom_supports` | For `"custom"`: `{"node": [cx, cy, cz]}` with `true` = fixed, `false` = free, a positive number = spring in N/m. The node keys are strings. |
| `loads` | Pressures in Pa, crown point load in N, wind speed in m/s, azimuth in degrees, ΔT in °C. |
| `settlements` | `[{"node": 2, "ux": 0.0, "uy": 0.0, "uz": -0.005}]` in m. |
| `nodal_loads` | `[{"node": 3, "Fx": 15000.0, "Fy": 0.0, "Fz": -60000.0, "case": "L"}]` in N. |
| `combinations` | Name, factors on D, S, L, W and T, and `serviceability`. |
| `design` | K, deflection limit (span/n), φ_c, φ_t and the design wall thickness factor. |

Prepared example models are provided in `examples/models/`. The Examples menu
builds the same models in code, so it does not require these files. In
Python, `geodome.benchmarks.load_preset_file(key)` reads them from the
`examples/models` folder next to the `geodome` package (in a clone or an
editable install), or from `examples/models` under the current working
directory.

## 16. Importing a truss from CSV files

File > Import truss from CSV reads any pin-jointed space truss from a small
set of tables. Select the nodes file. The other files are read from the same
folder. A common prefix is permitted: selecting `tower_nodes.csv` also reads
`tower_members.csv`, `tower_supports.csv` and the other files with the same
prefix.

The separator may be a comma, a semicolon or a tab. A header row is optional.
Blank lines and lines that start with `#` are skipped. With a semicolon
separator, a decimal comma is also accepted. The units are m, kN and kN/m.

| File | Columns | Notes |
|---|---|---|
| `nodes.csv` (required) | `id, x, y, z` | Any integer ids. Coordinates in m, z up. |
| `members.csv` (required) | `i, j[, group]` | Node ids at the two ends. The optional group is the strut family. It must be given on every row or on none. Without groups, the families are formed by length. |
| `supports.csv` (optional) | `node, cx, cy, cz` | Per direction: 1 = fixed, 0 = free, another positive number = spring in kN/m. The words `fixed` and `free` are also accepted. Without this file the lowest nodes are pinned. |
| `loads.csv` (optional) | `node, Fx, Fy, Fz[, case]` | Force in kN along the global axes. Case D, S, L or W (default L). |
| `faces.csv` (optional) | `i, j, k` | Triangular panels. Required only for area loads. |

The following example describes a pyramid roof (the full set of files is in
`examples/csv_truss/`).

`nodes.csv`
```
id, x, y, z
1, -3.0, -3.0, 0.0
2,  3.0, -3.0, 0.0
3,  3.0,  3.0, 0.0
4, -3.0,  3.0, 0.0
5,  0.0,  0.0, 2.5
```

`members.csv`
```
i, j, group
1, 5, 1
2, 5, 1
3, 5, 1
4, 5, 1
1, 2, 2
2, 3, 2
3, 4, 2
4, 1, 2
```

`supports.csv` (node 4 rests on a 20 000 kN/m spring in z)
```
node, cx, cy, cz
1, 1, 1, 1
2, 0, 1, 1
3, 0, 0, 1
4, 1, 0, 20000
```

`loads.csv`
```
node, Fx, Fy, Fz, case
5, 0, 0, -20, D
5, 0, 0, -30, S
5, 5, 0, 0, W
```

`faces.csv` (the four sloping roof panels, for area loads)
```
i, j, k
1, 2, 5
2, 3, 5
3, 4, 5
4, 1, 5
```

The ids are renumbered consecutively from 0 in id order, because the program
numbers nodes from 0. The Log reports when the ids change. The imported model
starts with self weight enabled, area loads at zero, wind disabled, the
default section on every family and the ASCE 7-16 strength combinations with
live load. Check the Sections and Loads tabs, then run the analysis (F9). A
file error message names the file and the line.

## <a id="17-running-without-the-window"></a>17. Command-line and Python interfaces

```bash
python run_geodome.py --verify               # the verification suite
python run_geodome.py --demo                 # the worked case study
python run_geodome.py --batch 6 15 0.5 out   # frequency, radius, fraction, folder
python run_all_checks.py                     # every test and validation
```

`geodomelab` and `python -m geodome` accept the same options.

The program can also be used from Python (in SI units):

```python
from geodome.model import default_model
from geodome.optimize import auto_size
from geodome.postprocess import run_analysis, summary_text
from geodome import report as rp

model = default_model(6, 15.0, 0.5)        # frequency, radius [m], fraction
model.loads.snow_pressure = 600.0          # Pa
auto_size(model, target_util=0.95)
res = run_analysis(model)
print(summary_text(res))
rp.export_html(res, "report.html")
```

The other modules are used in the same way, for example
`geodome.nonlinear.run_nonlinear(model)`,
`geodome.modal.modal_analysis(model)` and
`geodome.fabrication.fabrication_tables(model)`. Their docstrings document the
options and the equations.

## 18. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| The window opens, then Spyder stops responding | The Inline graphics backend is active. Set the backend to Qt (or Automatic) and restart the kernel. |
| `ModuleNotFoundError: qtpy` or "No Qt bindings could be found" | Run `pip install -r requirements.txt` (it installs qtpy and PyQt6). |
| Windows: pip stops with "No such file or directory" for a file deep inside `PyQt6\Qt6\qml` | The path is longer than 260 characters. Create the environment in a folder with a shorter path, or enable Windows long path support. |
| Linux: "Could not load the Qt platform plugin" | Install the system Qt libraries, for example `sudo apt-get install libegl1 libgl1 libxkbcommon0 libfontconfig1 libdbus-1-3`. On a server without a display, set `QT_QPA_PLATFORM=offscreen`. |
| "Check the inputs" message | A node number, settlement, nodal load or combination is invalid. The message names the table and the row. No analysis was run. |
| "Unstable structure" or a zero-stiffness message | A node or direction has no stiffness, for example in a custom truss with too few supports or at a node connected to a single bar. Add supports or members. |
| Buckling reports that there is no positive load factor | The reference combination is predominantly tensile, for example pure wind uplift. There is no compressive instability to detect. |
| Auto-sizing stops below the target utilisation | The catalogue is discrete, and slender struts are governed by buckling. The Log names the family. |
| Every strut exceeds 1.0 after auto-sizing | The heaviest section is insufficient. A higher frequency gives shorter struts, which buckle at higher loads. |
| The nonlinear run stops before the limit point | Increase Maximum steps or Stop at λ, or use arc-length. Displacement control stops where the control displacement snaps back. |
| Run OpenSees cross-check is greyed out | The program did not find openseespy, or the `validation/` folder is missing. Run `pip install openseespy`, set `GEODOME_OPENSEES_PYTHON` to a Python interpreter that has it, or create a conda environment named `opensees` with openseespy (Section 1). |
| Three Validation entries are greyed out | The `validation/` folder is missing. Run hand-calculation validation, Run OpenSees cross-check and Open validation report (Markdown) folder require it. Run the program from a clone of the repository. |
| `--demo` reports that the worked example was not found | `python -m geodome --demo` requires the `examples/` folder of the clone. Use an editable install (`pip install -e .`). |
| Plots appear cramped | Drag the splitters between the inputs, the views and the tables. Close the details panel (its x button) or hide the legend (L) to give the 3D drawing more width. |
| The 3D view does not respond to the keys | Click the drawing first so that it receives keyboard input. |
