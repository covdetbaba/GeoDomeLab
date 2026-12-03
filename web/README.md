# Browser version of GeoDomeLab

This folder contains a compact Streamlit front end for GeoDomeLab. It imports
the same `geodome` package as the desktop program and therefore produces the
same numerical results. The folder contains no copy of the analysis code and
does not use Qt.

**Access without installation:** <https://covdetbaba.github.io/GeoDomeLab/>

The first visit downloads about 45 MB (Python, NumPy, SciPy, pandas and
Streamlit for Pyodide). On a fast university connection, this download took
10 s. Up to one minute should therefore be allowed on a phone or on a
conference Wi-Fi network. A second visit loads from the browser cache in about
7 s. A run of the 6V example then takes about one second on a laptop, and no
data are sent to a server.

## Capabilities

* **Example: 6V dome, 30 m span.** This is the case study of the report, a
  hemisphere with R = 15 m, 196 nodes and 555 struts. The trial section is
  CHS 114.3 x 5.0, where CHS denotes a circular hollow section. The load
  combinations are LC1 to LC4 of ASCE 7-16 (American Society of Civil
  Engineers) and the serviceability case SLS. A further click auto-sizes the
  struts. The steel mass then decreases from 22,445 kg to 7,504 kg, with a
  utilisation of 0.808 under LC4 and a critical load factor of 20.67 under
  LC2.
* **Verification: Model A against the hand calculation.** The 1V cap of
  `validation/hand_calc.py`, which does not import geodome, is compared with
  the program. The comparison covers the crown displacements, member forces,
  reactions, utilisation and the buckling load factor, and it states the
  error in per cent.
* **Custom dome.** The user sets the frequency (1V to 6V), the radius, the
  dome fraction, the supports, one section for every strut, and the dead,
  snow and wind loads. Auto-sizing is optional.

The outputs are the crown displacement (mm), the largest tension and
compression (kN) with their member numbers, the largest utilisation and its
combination, and the critical load factor. The outputs also include a
three-dimensional (3D) view coloured by axial force, which can be rotated and
zoomed with the mouse or by touch. Member and node tables with units and
downloads in comma-separated values (CSV) format complete the output.

When several struts share the extreme value because of the symmetry of the
dome, the application reports the lowest member number and states how many
struts share the value. The desktop program reports whichever of these
members the round-off error places first.

## Running the application locally

The following commands are run from the repository root:

```
pip install -r web/requirements.txt
streamlit run web/streamlit_app.py
```

The application then opens in the browser at <http://localhost:8501>.

## Deployment on Streamlit Community Cloud (three steps)

1. Sign in at <https://share.streamlit.io> with a personal GitHub account and
   grant Streamlit read access to the repository.
2. Select **Create app**, then **Deploy a public app from GitHub**. Enter the
   repository `covdetbaba/GeoDomeLab`, the branch `main` and the main file
   path `web/streamlit_app.py`. An address such as
   `geodomelab.streamlit.app` can be chosen under **App URL**.
3. Press **Deploy**. The first build takes a few minutes. Community Cloud
   reads `web/requirements.txt`, which is located next to the main file, and
   not the desktop requirements in the root folder.

A Community Cloud application goes into a sleep state after some days without
visitors. It should therefore be opened once shortly before a presentation,
so that the audience does not have to wait for it to resume.

## Rebuilding the GitHub Pages version

The script `build_pages.py` writes a static site that runs the application
with [stlite](https://github.com/whitphx/stlite) (Streamlit on Pyodide). The
site contains the application file `web/streamlit_app.py`,
`validation/hand_calc.py`, the `LICENSE` file and an empty `.nojekyll` file.
Of the geodome package, it contains only `__init__.py`, the modules that the
application imports and the modules that these import in turn. The script
identifies these modules from the import statements. An `index.html` file
mounts the application with a pinned `@stlite/browser` version.

```
python web/build_pages.py --out ../geodomelab-site --check
python -m http.server 8600 --directory ../geodomelab-site
```

The option `--check` runs both examples using only the built folder, so that
a missing module is detected before the site is published. To publish the
site, commit the folder to the `gh-pages` branch. GitHub Pages serves that
branch at <https://covdetbaba.github.io/GeoDomeLab/>.

The page of the demonstration video, <https://covdetbaba.github.io/GeoDomeLab/demo/>,
is added with the options `--video GeoDomeLab_demo.mp4 --poster poster.jpg`.
The video (31 MB) is not stored in the repository. To rebuild the page,
download the video from the
[v2.0.0 release](https://github.com/covdetbaba/GeoDomeLab/releases/tag/v2.0.0).

## Files

| File | Purpose |
| --- | --- |
| `streamlit_app.py` | The application (Streamlit, imports `geodome`) |
| `requirements.txt` | Packages for Streamlit Community Cloud or for local execution |
| `build_pages.py` | Builds the GitHub Pages site that requires no installation (stlite) |
