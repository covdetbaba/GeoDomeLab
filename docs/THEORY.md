# GeoDomeLab theory and method

This document summarises the methods implemented in GeoDomeLab 2.0 and the
equations on which they are based. The module docstrings in `geodome/` state
the same equations alongside the code. A shorter version is shown in the
program window under Help > Theory and method.

Books are cited by chapter. Section and equation numbers are given only where
they have been verified against the source.

## Contents

1. [Conventions](#1-conventions)
2. [Geometry](#2-geometry)
3. [Direct stiffness method](#3-direct-stiffness-method)
4. [Loads and combinations](#4-loads-and-combinations)
5. [Member checks to AISC 360-16](#5-member-checks-to-aisc-360-16)
6. [Linear buckling](#6-linear-buckling)
7. [Geometrically nonlinear analysis](#7-geometrically-nonlinear-analysis)
8. [Imperfection sensitivity](#8-imperfection-sensitivity)
9. [Modal analysis](#9-modal-analysis)
10. [Fabrication geometry](#10-fabrication-geometry)
11. [Auto-sizing and parameter studies](#11-auto-sizing-and-parameter-studies)
12. [Independent check with OpenSees](#12-independent-check-with-opensees)
13. [References](#13-references)

## 1. Conventions

- The program uses SI units internally: m, N, Pa, kg and °C.
- Tension is taken as positive. The z axis points upward.
- Each node has three translational degrees of freedom (DOFs). The DOF
  numbers of node $n$ are $3n$ ($x$), $3n+1$ ($y$) and $3n+2$ ($z$).
- Every strut is modelled as a straight, pin-ended bar that carries axial
  force only.

## 2. Geometry

GeoDomeLab generates Class I icosahedral geodesic domes. Each of the 20 faces
of an icosahedron is subdivided into $\nu^2$ triangles, where $\nu$ is the
frequency. Every new vertex is projected radially onto the sphere of radius
$R$. A full sphere has

$$
V = 10\nu^2 + 2, \qquad E = 30\nu^2, \qquad F = 20\nu^2, \qquad V - E + F = 2 .
$$

Twelve nodes connect 5 struts each, and the remaining nodes connect 6. The
closed sphere is exactly isostatic: $E = 3V - 6$ (Maxwell's count).

The requested dome fraction is snapped to the elevation of a ring of existing
nodes. Every panel that lies entirely above the horizontal plane at that
elevation is retained, and the base is the free edge of the retained mesh. The
base is therefore always a closed polygon of existing nodes. It is level only
when the plane meets the mesh along a complete ring of nodes, as for an even
frequency with a dome fraction of 0.5. Otherwise the base edge is stepped
along the strut lines, and the run reports the height of the step (0.160 m
at 3V with $R$ = 10 m and a requested fraction of 0.5, which is snapped to
0.414). A level base is preferred to the nearest stepped base when its lowest
node lies no more than $0.06R$ farther from the requested base elevation.
Supports are placed on the free edge of the truncated mesh, and any node with
fewer than three struts is added to the support set. Struts of equal length
(within a tolerance) form one strut family. The chord factor of a family is

$$
\mathrm{cf} = \frac{L}{R} .
$$

For 2V the closed forms are $\mathrm{cf} = 2\sin 18^\circ = 0.618034$ and
$\mathrm{cf} = 2\sin\!\left(\tfrac14 \arccos\tfrac{1}{\sqrt5}\right) = 0.546533$
(the Domerama chord-factor chart lists 0.61803 and 0.54653). The value
$2\sin 18^\circ = 1/\varphi$ is the edge length of the icosidodecahedron
formed by the edge midpoints of the icosahedron.

Any other space truss can be imported from a model file or from
comma-separated values (CSV) files. Its nodal coordinates are used as given.
Its "radius" is the radius of the best-fit sphere when the nodes lie on a
sphere, and it is undefined otherwise.

## 3. Direct stiffness method

For a bar from node $i$ to node $j$ with length $L$, cross-sectional area $A$,
elastic modulus $E$ and unit vector $\mathbf c = (\mathbf x_j - \mathbf x_i)/L$,
the element stiffness matrix in global axes is

$$
\mathbf k = \frac{EA}{L}
\begin{bmatrix} \mathbf c\mathbf c^T & -\mathbf c\mathbf c^T \\
-\mathbf c\mathbf c^T & \mathbf c\mathbf c^T \end{bmatrix} .
$$

The element matrices are assembled into the sparse global stiffness matrix
$\mathbf K$. The DOFs are partitioned into free ($f$) and supported ($s$) sets
(McGuire, Gallagher & Ziemian 2000, Ch. 3):

$$
\mathbf K_{ff}\,\mathbf u_f = \mathbf F_f + \mathbf F_{0f} - \mathbf K_{fs}\,\mathbf u_s ,
$$

$$
\mathbf R = \mathbf K_{sf}\,\mathbf u_f + \mathbf K_{ss}\,\mathbf u_s - \mathbf F_s - \mathbf F_{0s} .
$$

- $\mathbf u_s$ contains the prescribed support displacements (settlements).
- An initial (free) strain $\varepsilon_0$, for example $\alpha\,\Delta T$,
  produces the equivalent load
  $\mathbf F_0 = \sum EA\,\varepsilon_0 \,[-\mathbf c;\ +\mathbf c]$.
- The axial force is
  $N = EA\left(\dfrac{e}{L} - \varepsilon_0\right)$, where the elongation is
  $e = \mathbf c^T(\mathbf u_j - \mathbf u_i)$.
- An elastic support is treated as a free DOF, and its spring stiffness $k$
  is added to the diagonal of $\mathbf K_{ff}$. A settlement $\delta$
  prescribed at a spring DOF moves the ground end of the spring. It is not
  part of $\mathbf u_s$ and adds $k\,\delta$ to the right-hand side of the
  first equation. The spring force $-k\,(u - \delta)$ is reported as a
  reaction.

Every solution is verified by the following internal checks:

- the relative equilibrium residual $\lVert \mathbf K_{ff}\mathbf u_f - \mathbf F^{*}_f\rVert / s$,
  where $\mathbf F^{*}_f$ is the right-hand side of the first equation above
  and $s$ is the load scale defined below the list,
- the force balance $\sum \mathbf F + \sum \mathbf R = \mathbf 0$, and
- the strain-energy identity. In the absence of initial strains and
  settlements, it reads
  $\tfrac12 \mathbf F^T \mathbf u = \sum \dfrac{N^2 L}{2EA} + \sum \tfrac12 k u^2$.
  The solver uses a general form that also holds when they are present.

The load scale $s$ is the largest of the norms of the applied load
$\mathbf F$, the initial-strain load $\mathbf F_0$, the settlement term
$\mathbf K\mathbf u_s$ and the spring term $k\,\delta$. Each norm is taken over
all DOFs. A solution whose residual exceeds $10^{-6}$ is rejected as a
mechanism.

## 4. Loads and combinations

**Dead load D.** The dead load consists of the strut self-weight
$\rho A L g$, assigned half to each end node, and a cladding pressure on the
faceted surface area.

**Snow S and live load L.** Both loads are pressures on the horizontally
projected area of the upward-facing panels. A panel with outward normal
$\mathbf n$ receives $p\,A\max(n_z, 0)$, so the panels below the equator of a
deep dome carry no snow or live load. Unbalanced snow applies $1.5p$ to the
half $x \ge 0$ and $0.5p$ to the other half. This is a simple test pattern,
not the curved-roof provision of ASCE 7-16 (Fig. 7.6-2). A point load at the
crown can be added to L.

**Wind W.** The wind load is a pressure $p = q_z\,G\,C_p$ normal to the
surface, with the velocity pressure

$$
q_z = 0.613\,K_z K_{zt} K_d V^2 \quad [\mathrm{Pa},\ V \text{ in m/s}] .
$$

The pressure coefficient $C_p$ is interpolated in the angle $\theta$ between
the outward normal of a node and the upwind horizontal direction. On the
meridian in the wind direction of a hemisphere, $\theta$ runs from $0^\circ$
at the windward base over $90^\circ$ at the crown to $180^\circ$ at the
leeward base:

| $\theta$ | 0° | 30° | 60° | 90° | 120° | 150° | 180° |
|---|---|---|---|---|---|---|---|
| $C_p$ | +0.80 | +0.20 | −0.60 | −1.00 | −0.80 | −0.50 | −0.40 |

The table is not stretched to the base of a shallower dome. At 4V with a
requested dome fraction of 0.3, which is snapped to 0.276, the windward base
lies at $\theta = 31.7^\circ$ and the leeward base at $\theta = 153.4^\circ$.
A node away from the windward and leeward meridian receives the value at its
own $\theta$. The two side points of a hemisphere base, for example, lie at
$\theta = 90^\circ$.

This 7-point curve is an illustrative simplification that follows the trend
of the ASCE 7 domed-roof chart. It is not read from Fig. 27.3-2. The wind
direction is defined as the direction towards which the wind blows, measured
from $+x$ (0 denotes wind from $-x$, so the windward side faces $-x$, and the
windward base of a hemisphere is at $x = -R$).
Each node $i$ receives the load $-p_i A_i \mathbf n_i$, where $A_i$ is its
surface tributary area and $\mathbf n_i$ is its radial normal. Under a
uniform pressure, these nodal loads give a resultant slightly smaller than the
exact resultant of the faceted surface, which equals $p$ times the plan area.
For a hemisphere, the resultant of the nodal loads is 5.1 % smaller at 2V,
1.4 % at 4V, 0.6 % at 6V and 0.35 % at 8V.

**Tributary areas.** Area loads are distributed to the nodes by tributary
area. The tributary area of a node consists of one third of the area of each
triangular panel that meets the node.

**Nodal loads** can be added to any of the load cases D, S, L and W.

**Self-straining load T.** The self-straining load consists of a uniform
temperature change $\Delta T$ and support settlements $\boldsymbol\delta$
(ASCE 7 notation). T is not applied as a nodal load. A combination with the
factor $\gamma_T$ uses

$$
\varepsilon_0 = \gamma_T\,\alpha\,\Delta T, \qquad \mathbf u_s = \gamma_T\,\boldsymbol\delta .
$$

A statically determinate truss develops no member forces under T, whereas a
dome with redundant members does. ASCE 7-16 Sec. 2.3.4 covers combinations
that include T and requires a load factor of at least 1.0 on T. The
coefficients of thermal expansion are $11.7\times10^{-6}$/°C for ASTM steels
(the value conventionally used for structural steel at ambient temperature),
$12\times10^{-6}$/°C for EN steels (EN 1993-1-1, 3.2.6) and
$23\times10^{-6}$/°C for aluminium (EN 1999-1-1, 3.2.5).

**Combinations.** The default strength combinations follow ASCE 7-16,
Sec. 2.3.1, where S stands for roof live load, snow or rain:

| Name | Combination | ASCE 7-16 Sec. 2.3.1 |
|---|---|---|
| LC1 | 1.4D | 1 |
| LC2 | 1.2D + 1.6S | 3 |
| LC3 | 1.2D + 1.0W + 0.5S | 4 |
| LC4 | 0.9D + 1.0W | 5 |
| LC5 | 1.2D + 1.6S + 0.5W | 3, with 0.5W |
| LC6 | 1.2D + 1.6L + 0.5S | 2 |
| SLS | 1.0D + 1.0S (serviceability, for the deflection check) | |

When the live load L is not zero, ASCE 7 also adds 1.0L to combinations 3
and 4. For a generated dome, these rows must be added manually. A truss
imported from CSV files starts instead with a set that already contains them:
LC1 1.4D, LC2 1.2D + 1.6L + 0.5S, LC3 1.2D + 1.6S + 1.0L,
LC4 1.2D + 1.0W + 1.0L + 0.5S, LC5 0.9D + 1.0W, LC6 1.2D + 1.6S + 0.5W and
the serviceability combination SLS 1.0D + 1.0L + 1.0S. Each run reports any
load case (D, S, L or W) that is defined but not used by any strength
combination. Every combination is solved. The member checks use the envelope
of the strength combinations. The deflection check compares the span with
the largest nodal displacement magnitude under the first combination marked
as serviceability. When no combination is so marked, the first combination
is used.

## 5. Member checks to AISC 360-16

Each strut is a round hollow structural section (HSS), also designated a
circular hollow section (CHS), with gross area $A_g$, radius of gyration $r$,
effective length $KL$ and load and resistance factor design (LRFD) resistance
factors $\phi_t = \phi_c = 0.90$ (AISC 2016).

Tensile yielding (D2):

$$
\phi_t P_n = \phi_t F_y A_g .
$$

Flexural buckling in compression (E3):

$$
F_e = \frac{\pi^2 E}{(KL/r)^2}, \qquad
F_{cr} = \begin{cases}
0.658^{F_y/F_e}\,F_y & KL/r \le 4.71\sqrt{E/F_y} \\
0.877\,F_e & \text{otherwise}
\end{cases}
$$

Slender round HSS (E7), with the effective area $A_e$:

$$
A_e = \begin{cases}
A_g & D/t \le 0.11\,E/F_y \\
\left[\dfrac{0.038\,E}{F_y\,(D/t)} + \dfrac23\right] A_g & 0.11\,E/F_y < D/t < 0.45\,E/F_y
\end{cases}
\qquad \phi_c P_n = \phi_c F_{cr} A_e .
$$

Above $D/t = 0.45\,E/F_y$ the specification does not apply, and the program
sets the capacity to zero. The utilisation of a strut is

$$
U = \max\left(\frac{N_t}{\phi_t P_{n,t}},\ \frac{|N_c|}{\phi_c P_{n,c}}\right)
$$

taken over the strength envelope. The design wall thickness factor of
Sec. B4.2 scales $t$ in the strength checks only and not in the stiffness.
Its default value is 1.0, which uses the nominal wall thickness. AISC 360-16
specifies 0.93 for electric-resistance-welded (ERW) HSS such as ASTM A500,
and the user can set this value. Tensile rupture at the
connection is not checked, because the hub detail is not modelled. AISC 360
is a steel specification. For aluminium, the program still reports forces and
displacements, and every run states that the member checks do not apply.

## 6. Linear buckling

The geometric stiffness matrix of a bar with axial force $N$ is

$$
\mathbf k_g = \frac{N}{L}
\begin{bmatrix} \mathbf I - \mathbf c\mathbf c^T & -(\mathbf I - \mathbf c\mathbf c^T) \\
-(\mathbf I - \mathbf c\mathbf c^T) & \mathbf I - \mathbf c\mathbf c^T \end{bmatrix} .
$$

The eigenvalue problem is solved for every strength combination, or for every
combination when none is a strength combination. For each of them,
$\mathbf K_g$ is assembled from the member forces $N_{\mathrm{ref}}$ of that
combination, and the load factor $\lambda$ satisfies

$$
\left[\mathbf K + \lambda\,\mathbf K_g(N_{\mathrm{ref}})\right]\boldsymbol\phi = \mathbf 0
$$

(McGuire et al. 2000, Ch. 9). It is solved as the symmetric generalised
eigenvalue problem
$(-\mathbf K_g)\boldsymbol\phi = \mu\,\mathbf K\boldsymbol\phi$ with
$\lambda = 1/\mu$. The largest $\mu$ gives the smallest positive
$\lambda$. Problems with up to 2400 free DOFs use a dense solver. Larger
problems use the Lanczos solver of ARPACK in regular generalised mode without
a shift, which computes the algebraically largest values of $\mu$ directly.
Spring stiffnesses are included in $\mathbf K$.

The reported critical load factor $\lambda_{cr}$ is the lowest of the
smallest positive load factors of these combinations. The combination that
gives it need not govern the member checks, and the run reports when the two
differ. The nonlinear analysis of Section 7 computes $\lambda_{cr}$
separately for its own reference load.

The factor $\lambda_{cr}$ is the bifurcation load factor of the perfect
structure. A shallow dome can snap through at a load well below this value,
so GeoDomeLab also traces the nonlinear equilibrium path.

## 7. Geometrically nonlinear analysis

**Corotational bar.** Displacements may be large, whereas strains remain
small and the material remains elastic. With the current bar vector
$\mathbf d = \mathbf d_0 + \mathbf u_j - \mathbf u_i$, the current length
$l = \lVert\mathbf d\rVert$ and the unit vector $\mathbf c = \mathbf d/l$
(Crisfield 1991, Ch. 3), the strain, axial force, internal force vector and
tangent stiffness matrix are

$$
\varepsilon = \frac{l - L}{L}, \qquad N = EA\,\varepsilon, \qquad
\mathbf f = N\,[-\mathbf c;\ +\mathbf c] ,
$$

$$
\mathbf k_T = \begin{bmatrix} \mathbf k_3 & -\mathbf k_3 \\ -\mathbf k_3 & \mathbf k_3 \end{bmatrix},
\qquad
\mathbf k_3 = \frac{EA}{L}\,\mathbf c\mathbf c^T + \frac{N}{l}\left(\mathbf I - \mathbf c\mathbf c^T\right) .
$$

The strain measure is the engineering strain referred to the original
length. This strain measure and its tangent are the same as those of the
OpenSees `corotTruss` element. The test suite verifies the tangent against
finite differences.

**Equilibrium.** The applied load is $\lambda\,\mathbf F_{\mathrm{ref}}$,
where $\mathbf F_{\mathrm{ref}}$ is the D, S, L and W part of one
combination. The self-straining load T is excluded. Each iteration recomputes
the tangent stiffness matrix (full Newton-Raphson) and solves

$$
\mathbf r = \lambda\,\mathbf F_{\mathrm{ref}} - \mathbf f(\mathbf u), \qquad
\mathbf K_T\,\mathbf v_r = \mathbf r, \qquad
\mathbf K_T\,\mathbf v_t = \mathbf F_{\mathrm{ref}}
$$

(McGuire et al. 2000, Ch. 12). Convergence requires
$\lVert\mathbf r\rVert \le 10^{-8}\max\left(\lVert\lambda\mathbf F_{\mathrm{ref}}\rVert,\ \lambda_{\mathrm{ref}}\lVert\mathbf F_{\mathrm{ref}}\rVert,\ \lVert\mathbf f_{\mathrm{full}}\rVert\right)$.
Here the load norms are taken over the free DOFs, $\lambda_{\mathrm{ref}}$ is
the largest $|\lambda|$ reached so far, and $\mathbf f_{\mathrm{full}}$ is the
internal force vector including the support DOFs. The norm of the last
displacement correction must also not exceed $10^{-6}$ times the norm of the
displacement increment of the step.

**Load control** prescribes $\lambda$ in each step. It cannot pass a load
maximum.

**Displacement control** prescribes one DOF $c$ in each step and sets
$\delta\lambda = -v_{r,c}/v_{t,c}$. It can pass a load maximum but fails
where the control displacement snaps back.

**Arc-length method** (Riks 1979; Crisfield 1981; Crisfield 1991, Ch. 9).
Each step enforces the cylindrical constraint
$\Delta\mathbf u^T\Delta\mathbf u = \Delta l^2$. With
$\delta\mathbf u = \mathbf v_r + \delta\lambda\,\mathbf v_t$, the corrector
solves

$$
a\,\delta\lambda^2 + b\,\delta\lambda + c = 0, \qquad
a = \mathbf v_t\cdot\mathbf v_t, \quad
b = 2\,\mathbf v_t\cdot(\Delta\mathbf u + \mathbf v_r), \quad
c = \lVert\Delta\mathbf u + \mathbf v_r\rVert^2 - \Delta l^2 ,
$$

and keeps the root whose updated increment is closest in direction to the
increment accumulated so far in the step. The predictor takes the sign of the
previous increment. The arc length is adapted to the number of iterations,
and the size of a failed step is reduced. The method thus follows the path
through load maxima and snap-backs.

**Stability along the path.** The program tracks the sign of
$\det\mathbf K_T$ and the number of negative eigenvalues of $\mathbf K_T$
(up to 600 free DOFs). It also tracks the current stiffness parameter

$$
S_p = \frac{\mathbf F^T\mathbf K_0^{-1}\mathbf F}{\mathbf F^T\mathbf K_T^{-1}\mathbf F} .
$$

The first load maximum $\lambda_{\mathrm{limit}}$ is refined and classified
as a limit point or a bifurcation according to the load projection of the
critical mode. Above 600 free DOFs, only the sign of $\det\mathbf K_T$ is
available. A pair of equal eigenvalues that cross zero together (a double
bifurcation, which is common in symmetric domes) leaves this sign unchanged
and can therefore be missed. The run reports this possibility, and
$\lambda_{\mathrm{limit}}$ should then be compared with $\lambda_{cr}$. A
bracketed bifurcation is accurate to about $10^{-9}$ in relative terms. A
first arc-length step that would lead to a negative load is shortened, and a
path whose load falls below zero before its first maximum is not reported as
a limit point.

**Comparison paths.** The plot also shows the linear path and the linearised
second-order (P-Delta type) path

$$
\mathbf u = \lambda\,\mathbf K^{-1}\mathbf F_{\mathrm{ref}}, \qquad
\mathbf u = \lambda\left(\mathbf K + \lambda\,\mathbf K_{g,\mathrm{ref}}\right)^{-1}\mathbf F_{\mathrm{ref}} ,
$$

and reports $\lambda_{\mathrm{limit}}/\lambda_{cr}$. The program also reports
the value of $\lambda$ at which the first strut reaches its Euler load and the
value at which the first strut reaches its design strength. The path itself
does not account for strut buckling or yielding.

**Closed-form verification.** For the von Mises two-bar truss with half span
$b$, rise $h$, $L = \sqrt{b^2 + h^2}$, apex deflection $w$, $y = h - w$ and
$l = \sqrt{b^2 + y^2}$, the exact equilibrium path for engineering strain is

$$
P(w) = 2EA\,y\left(\frac1l - \frac1L\right),
$$

with the limit point at $l^{*} = (b^2 L)^{1/3}$ and the linearised critical
load $P_{cr} = 2EA\,h^3/(L\,b^2)$. These closed forms are derived here for
engineering strain. The problem itself is the one studied by Pecknold,
Ghaboussi & Healey (1985).

## 8. Imperfection sensitivity

Single-layer domes are sensitive to imperfections (Gioncu 1995). The
imperfection study displaces the nodes to the positions

$$
\mathbf X = \mathbf X_0 + a\,\boldsymbol\phi ,
$$

where $\boldsymbol\phi$ is a linear buckling mode scaled so that its largest
component is 1, and $a$ is the amplitude. Both signs of $a$ are analysed, and
the lower limit load is retained. The result is presented as
$\lambda_{\mathrm{limit}}/\lambda_{cr}$ versus $a/\text{span}$. Bruno,
Sassone & Venuti (2016) report amplitudes in practical use from about
span/10 000 to span/300. They note that the Chinese code JGJ 61-2003 limits
construction imperfections to span/300, and that there is no agreed rule for
combining modes into the decisive imperfection shape (see also Bulenda &
Knippers 2001). The default amplitudes in the dialog are span/1000,
span/500, span/300 and span/200.

**Local modes and the first step.** The first buckling mode of a geodesic
dome is often a dimple at a single five-valent hub, such as the crown. In that
case, the relevant measure of $a$ is the local rise of that hub above its
neighbours, not the span. In the 6V, $R$ = 15 m case study, the crown stands
0.198 m above its five neighbours, so imperfections of span/300 (100 mm) and
span/200 (150 mm) flatten most of this rise. The crown then snaps through at
a very low load, in the manner of a shallow von Mises truss. Such a
snap-through can occur within a millimetre of the start of the path. An
analysis with an imperfect geometry therefore starts with a first arc length
of $2\times10^{-5}$ times the length scale (0.3 mm for $R$ = 15 m), after
which the step grows to its usual size. A nominal first step (about 0.3 m in
this case) passes over the snap-through and finds the later load maximum of
the inverted crown instead.

## 9. Modal analysis

The modal analysis solves the undamped free-vibration problem (Chopra 2023,
Ch. 10 and 13):

$$
\mathbf K\boldsymbol\phi_n = \omega_n^2\,\mathbf M\boldsymbol\phi_n, \qquad
f_n = \frac{\omega_n}{2\pi}, \qquad T_n = \frac{1}{f_n}, \qquad
\boldsymbol\phi_n^T\mathbf M\boldsymbol\phi_n = 1 .
$$

**Mass.** The mass is lumped by default. Half of the mass $\rho A L$ of each
strut is placed at each end node. The cladding dead load $/g$, the downward
dead nodal loads $/g$, an optional share of the snow load and any added
masses are included as well. The same mass acts in $x$, $y$ and $z$. A
consistent bar mass matrix is available as an option:

$$
\mathbf m = \frac{\rho A L}{6}\begin{bmatrix} 2\mathbf I & \mathbf I \\ \mathbf I & 2\mathbf I\end{bmatrix} .
$$

**Participation.** With $\boldsymbol\iota_d$ equal to 1 at every free DOF in
direction $d$ and 0 elsewhere, the participation factors and effective modal
masses are

$$
\Gamma_{nd} = \boldsymbol\phi_n^T\mathbf M\boldsymbol\iota_d, \qquad
M^{*}_{nd} = \Gamma_{nd}^2, \qquad
\sum_{n} M^{*}_{nd} = \text{free mass in direction } d .
$$

The cumulative sum shows how many modes are required to reach 90 % of the
mass. With a pre-stress, the problem becomes
$(\mathbf K + \mathbf K_g)\boldsymbol\phi = \omega^2\mathbf M\boldsymbol\phi$.
Compression lowers the frequencies, and the first frequency reaches zero at
$\lambda_{cr}$. Each result is verified by checking
$\boldsymbol\Phi^T\mathbf M\boldsymbol\Phi = \mathbf I$,
$\boldsymbol\Phi^T\mathbf K\boldsymbol\Phi = \mathrm{diag}(\omega^2)$ and the
residual of the eigenvalue equation.

## 10. Fabrication geometry

$$
\mathrm{cf} = \frac{L}{R}, \qquad
\alpha_{\mathrm{axial}} = \arccos\frac{L}{2R}, \qquad
\tau = 90^\circ - \alpha_{\mathrm{axial}} = \arcsin\frac{L}{2R}, \qquad
L_{\mathrm{cut}} = L - 2o .
$$

- The axial angle is the angle between a strut and the radius to its hub
  (Clinton 1971). The program computes it from the mesh vectors at both ends
  and verifies it against the closed form. For 2V, the axial angles are
  72.000° and 74.141°.
- $o$ is the hub offset, that is, the distance from the hub centre to the
  tube end.
- For a convex fold, the dihedral angle between two panels is
  $\delta = 180^\circ - \theta$, where $\theta$ is the angle between their
  outward normals. For a re-entrant fold, $\delta = 180^\circ + \theta$.
- Hub types classify the nodes by location (interior, edge, base) and by the
  sequence of strut families around the hub. Panel types classify the
  triangles by the strut families of their sides.

## 11. Auto-sizing and parameter studies

**Auto-sizing** performs a fully stressed design over the strut families:

1. The current design is analysed, and the envelope of the strength
   combinations is formed.
2. Each family is assigned the lightest catalogue section that carries its
   envelope tension and compression at the target utilisation, with
   $KL/r \le 200$. The design wall thickness (B4.2 factor) is used exactly
   as in the final check.
3. If the selection of step 2 leaves every section unchanged but the
   deflection limit is not met, every family is moved up by one section
   size, and that size becomes the lowest permitted choice for the family
   from then on.
4. The procedure is repeated until no section changes and the deflection
   limit is met. It also stops when every family already has the largest
   catalogue section and the deflection limit is still not met, and after
   the iteration limit (12 by default). A final analysis follows. The run
   counts as converged only when the loop ended without a section change and
   the final design meets the target utilisation and the deflection limit.
   The deflection limit can be excluded from steps 3 and 4 and from this
   test.

The force distribution in a triangulated dome depends only weakly on the
member sizes, so the loop converges within a few iterations. The result is a
good design, not a proven optimum.

**A parameter study** regenerates the dome for every combination of
frequency, radius and dome fraction and runs the full analysis on each
(optionally with auto-sizing). It reports the steel mass, the mass per plan
area, the largest utilisation, $\lambda_{cr}$ and the ratio span/deflection.

## 12. Independent check with OpenSees

The module `geodome/opensees_bridge.py` exports the model as plain data:
nodes, members, E, A, supports, the factored load vector, thermal strains,
settlements and masses. It then solves the model a second time in OpenSees
(McKenna, Scott & Fenves 2010) through OpenSeesPy (Zhu, McKenna & Scott
2018). The OpenSees model uses `Truss` and `corotTruss` elements,
`InitStrainMaterial` for temperature, `sp` constraints for settlement,
`zeroLength` springs, `eigen` for the modes and piecewise displacement control
(`DisplacementControl`) for the nonlinear path, which passes through the
states of the GeoDomeLab path. For the von Mises truss and the star dome, the
cross-check also traces an independent path with the OpenSees `ArcLength`
integrator.
OpenSees itself performs all remaining assembly and solution steps. The
results and the limitations of this check are reported in
[VALIDATION.md](VALIDATION.md).

## 13. References

- AISC (2016). *Specification for Structural Steel Buildings*
  (ANSI/AISC 360-16). American Institute of Steel Construction, Chicago, IL.
- ASCE (2017). *Minimum Design Loads and Associated Criteria for Buildings and
  Other Structures* (ASCE/SEI 7-16). American Society of Civil Engineers,
  Reston, VA. doi:10.1061/9780784414248.
- Bruno, L., Sassone, M., Venuti, F. (2016). Effects of the equivalent
  geometric nodal imperfections on the stability of single layer grid shells.
  *Engineering Structures* 112, 184-199. doi:10.1016/j.engstruct.2016.01.017.
- Bulenda, T., Knippers, J. (2001). Stability of grid shells. *Computers &
  Structures* 79(12), 1161-1174. doi:10.1016/S0045-7949(01)00011-6.
- CEN (2005). EN 1993-1-1, *Eurocode 3: Design of steel structures, Part 1-1:
  General rules and rules for buildings*. Clause 3.2.6.
- CEN (2007). EN 1999-1-1, *Eurocode 9: Design of aluminium structures,
  Part 1-1: General structural rules*. Clause 3.2.5.
- Chopra, A. K. (2023). *Dynamics of Structures: Theory and Applications to
  Earthquake Engineering*, 6th ed. Pearson, Hoboken, NJ.
- Clinton, J. D. (1971). *Advanced Structural Geometry Studies, Part I:
  Polyhedral Subdivision Concepts for Structural Applications*. NASA CR-1734.
- Crisfield, M. A. (1981). A fast incremental/iterative solution procedure
  that handles "snap-through". *Computers & Structures* 13(1-3), 55-62.
  doi:10.1016/0045-7949(81)90108-5.
- Crisfield, M. A. (1991). *Non-linear Finite Element Analysis of Solids and
  Structures, Volume 1: Essentials*. Wiley, Chichester.
- Domerama (n.d.). *Chord factor charts*.
  https://domerama.com/calculators/chord-charts (accessed 16 November 2026).
- Gioncu, V. (1995). Buckling of reticulated shells: state-of-the-art.
  *International Journal of Space Structures* 10(1), 1-46.
  doi:10.1177/026635119501000101.
- Greco, M., Venturini, W. S. (2006). Stability analysis of three-dimensional
  trusses. *Latin American Journal of Solids and Structures* 3(3), 325-344.
- Iu, C. K., Bradford, M. A. (2012). Higher-order non-linear analysis of steel
  structures. Part I: Elastic second-order formulation. *Advanced Steel
  Construction* 8(2), 168-182. doi:10.18057/IJASC.2012.8.2.5.
- Kenner, H. (1976). *Geodesic Math and How to Use It*. University of
  California Press, Berkeley.
- McGuire, W., Gallagher, R. H., Ziemian, R. D. (2000). *Matrix Structural
  Analysis*, 2nd ed. Wiley, New York.
- McKenna, F., Scott, M. H., Fenves, G. L. (2010). Nonlinear finite-element
  analysis software architecture using object composition. *Journal of
  Computing in Civil Engineering* 24(1), 95-107.
  doi:10.1061/(ASCE)CP.1943-5487.0000002.
- Pecknold, D. A., Ghaboussi, J., Healey, T. J. (1985). Snap-through and
  bifurcation in a simple structure. *Journal of Engineering Mechanics*
  111(7), 909-922. doi:10.1061/(ASCE)0733-9399(1985)111:7(909).
- Riks, E. (1979). An incremental approach to the solution of snapping and
  buckling problems. *International Journal of Solids and Structures* 15(7),
  529-551. doi:10.1016/0020-7683(79)90081-7.
- Zhu, M., McKenna, F., Scott, M. H. (2018). OpenSeesPy: Python library for
  the OpenSees finite element framework. *SoftwareX* 7, 6-11.
  doi:10.1016/j.softx.2017.10.009.
