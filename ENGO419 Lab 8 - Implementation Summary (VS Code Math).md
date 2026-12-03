# ENGO419 Lab 8 — Implementation Summary (for Rust port)

Dec 2, 2026 · @Josh

## Overview

The lab is a **pre-analysis (simulation) of a 2D horizontal survey network**: no real measurements are adjusted. For each candidate design it builds the least-squares design matrix A from approximate coordinates, computes the parameter covariance $C_x = (A^T P A)^{-1}$, and judges the design by error ellipses, redundancy numbers and internal reliability (MDB shifts). The goal is to meet the accuracy spec for new points P1 and P2 while adding as few new stations as possible.

The current implementation is C++17 (Eigen 5.0.0 for linear algebra, Boost.Math for distribution quantiles, Boost.Geometry for line-of-sight tests), built with CMake via FetchContent. A separate Python script (pandas + matplotlib) plots the CSVs the C++ program writes.

Program flow, executed once per design iteration in `main.cpp`:

1. Define fixed control points A, B and new points P1, P2 (always stations 0–3, in that order).
2. Build the building polygon and the tank circle (the two obstacles).
3. For each design: assemble the station list (`makeStations`), then call `analyze(title, stations, measurementSets, …)`.
4. `analyze` generates every visible distance and angle observation, builds A and P, computes Cx, ellipses, redundancy and MDB shifts, and prints a report.
5. `saveResults` writes four CSVs per chosen design; `PlotNetwork.py` turns them into a PNG per design.

The datum is defined by holding A and B fixed (zero variance) rather than inner constraints, so only the new points are unknowns and $N = A^T P A$ is non-singular.

## Input data and constants

All inputs are hard-coded in `main.cpp` and `functions.cpp`/`functions.h`; nothing is read from disk. Coordinates are a local plane grid in metres, X east, Y north.

| Item | Value | Notes |
| --- | --- | --- |
| A (control, fixed) | (800.0, 600.0) | station index 0 |
| B (control, fixed) | (1200.0, 500.0) | station index 1 |
| P1 (new) | (1220.0, 1100.0) | index 2, spec applies |
| P2 (new) | (820.0, 880.0) | index 3, spec applies |
| P3 (candidate) | (1600.0, 1100.0) |  |
| P4 (candidate) | (1700.0, 600.0) |  |
| P5 (candidate) | (1300.0, 600.0) |  |
| Tank centre / radius | (1050.0, 750.0) / 120.0 m | circular obstacle |
| Building corners | (1300,980), (1300,740), (1630,740), (1630,820), (1500,820), (1500,980) | L-shaped polygon, this order in C++ |
| σ distance | 0.002 m | `SIGMA_DIST` |
| σ angle | $2^{\prime\prime} = 2\pi/648000\ \mathrm{rad}$ | `SIGMA_ANGLE` |
| P1 absolute spec | 95% major semi-axis < 3.0 mm | `P1_MAXIMUM_VALUE` |
| P1–P2 relative spec | 95% major semi-axis < 5.0 mm | `RELATIVE_MAXIMUM_VALUE` |
| χ scale (k) | $\sqrt{\chi^2_{2,0.95}} = \sqrt{5.991465} = 2.447747$ | `chi95` |
| $\delta_0$ | $z_{0.975}+z_{0.80}=1.959964+0.841621=2.801585$ | `delta0`, $\alpha=5\%$ two-sided, power 80% |

The building corners double as the "corners seen" targets (6 points). `TOLERANCE = 1e-89` is declared but never used.

Station order is load-bearing: the code assumes indices 0 and 1 are the fixed points and that P1, P2 sit at 2 and 3. The `fixed` flag is only used for validation and the CSV, never to decide which columns exist in A.

## Math and algorithm

There is no iteration to convergence: each design is a single linear pre-analysis. "Iterations" in the lab are just different candidate designs run back to back.

### Unknowns

$x=[x_2,y_2,x_3,y_3,\ldots,x_{n-1},y_{n-1}]$ for stations 2..n-1, so $u=2(n-2)$. Station $k\ge 2$ owns columns $2(k-2)$ and $2(k-2)+1$. P1 is always columns 0–1 and P2 columns 2–3.

### Visibility

Two points a, b are intervisible when both hold:

- the shortest distance from the tank centre to segment ab is $\ge 120\ \mathrm{m}$ (tangent counts as visible), and
- segment ab does not *cross* the building polygon (Boost `bg::crosses(linestring, polygon)`: the segment's interior meets both the polygon interior and its exterior). A segment that only touches the boundary, such as one ending at a corner or running along an edge, is visible.

### Observation generation

**Distances**: for every pair $i<j$ with $j\ge 2$ (this skips only A–B, which is fixed-to-fixed), add one distance if visible. Row: with $v=P_j-P_i$ and $s=\lVert v\rVert$, the unit vector $d=v/s$ is subtracted at i's columns and added at j's columns (fixed stations have no columns, so they are skipped).

$$
\frac{\partial s_{ij}}{\partial x_j} = \frac{\Delta x}{s},\quad \frac{\partial s_{ij}}{\partial y_j} = \frac{\Delta y}{s},\quad \frac{\partial s_{ij}}{\partial (x_i, y_i)} = -\frac{\partial s_{ij}}{\partial (x_j, y_j)}
$$

**Azimuth row** (helper, never an observation itself): azimuth from north clockwise, $\alpha=\operatorname{atan2}(\Delta x,\Delta y)$, so $d=(\Delta y,-\Delta x)/s^2$, again −d at i and +d at j.

$$
\frac{\partial \alpha_{ij}}{\partial x_j} = \frac{\Delta y}{s^2},\quad \frac{\partial \alpha_{ij}}{\partial y_j} = -\frac{\Delta x}{s^2}
$$

**Angles**: for every occupied station i and every unordered pair $j<k$ of other stations ($j\ne i,\ k\ne i$) where i sees both j and k, add angle $\theta=\alpha_{ik}-\alpha_{ij}$ with $\mathrm{row}=\operatorname{azRow}(i,k)-\operatorname{azRow}(i,j)$. All pairs are used, not just adjacent directions, and every angle is treated as independent (no correlation between angles sharing a direction). Angles are measured at fixed stations too.

Counts check: the preliminary network gives 3 distances + 4 angles = 7 rows; iteration 8 (A, B, P1, P2, P3) gives 5 + 9 = 14.

### Weights and covariance

Each row's σ is scaled by the number of measurement sets m (rounds), which is the only effect of m:

$$
\sigma_i = \frac{\sigma_{0,i}}{\sqrt{m}},\qquad P = \mathrm{diag}\left(\frac{1}{\sigma_i^2}\right),\qquad C_x = (A^T P A)^{-1}
$$

Readings reported = rows × m. Units: $C_x$ in m²; angle rows are in rad/m, so σ angle must be in radians.

### Relative covariance P1–P2

With $C_{11}=C_x[0..2,0..2],\ C_{22}=C_x[2..4,2..4],\ C_{12}=C_x[0..2,2..4]$:

$$
C_{rel} = C_{11} + C_{22} - C_{12} - C_{12}^T
$$

### Error ellipse (95%)

From a 2×2 covariance with $\sigma_x^2=C(0,0),\ \sigma_y^2=C(1,1),\ \sigma_{xy}=C(0,1)$:

$$
\lambda_{1,2} = \tfrac12\left(\sigma_x^2 + \sigma_y^2 \pm \sqrt{(\sigma_x^2 - \sigma_y^2)^2 + 4\sigma_{xy}^2}\right)
$$

$$
a_{95} = 1000\,k\sqrt{\lambda_1}\ \text{mm},\quad b_{95} = 1000\,k\sqrt{\lambda_2}\ \text{mm},\quad \theta = \tfrac12\,\mathrm{atan2}(2\sigma_{xy},\ \sigma_x^2 - \sigma_y^2)\ \text{deg}
$$

$k=2.447747$. The axes are semi-axes. $\theta$ is measured counter-clockwise from +X (maths convention, matching matplotlib's `Ellipse(angle=…)`), not a bearing from north.

### Redundancy and internal reliability

For each row i (row vector $a_i$, weight $p_i=1/\sigma_i^2$):

$$
r_i = 1 - p_i\, a_i C_x a_i^T,\qquad \nabla_i = \frac{\delta_0\, \sigma_i}{\sqrt{r_i}},\qquad \Delta x_i = C_x a_i^T p_i \nabla_i
$$

Reported: min $r_i$ over all rows (initialised to 1) and max over rows of $\lVert\Delta x_i[0..2]\rVert$ (the P1 displacement norm) in metres, printed ×1000 as mm. Note $\sigma_i$ here is the already-scaled $\sigma_0/\sqrt{m}$. A row with $r_i=0$ (uncontrolled observation) would give ∞/NaN; the code does not guard it.

### Corners seen

A building corner counts as seen when at least one station (fixed or new) is visible to it. Not used in the adjustment, only reported.

### Spec test

meets\_p1\_spec = P1 $a_{95}<3.0\ \mathrm{mm}$; meets\_rel\_spec = P1–P2 relative $a_{95}<5.0\ \mathrm{mm}$. Both strict less-than.

## Module-by-module implementation

### Types (`functions.h`)

| C++ type | Fields | Used? |
| --- | --- | --- |
| `Station` | `name: string`, `position: Vector2d`, `fixed: bool` | yes |
| `Ellipse` | `majorAxis`, `minorAxis` (mm, 95% semi-axes), `orientation` (deg) | yes |
| `designResult` | `title`, `stations: Vec<Station>`, `measurementSets`, `observations` (rows of A), `unknowns` (cols of A), `cornersSeen`, `minRedundancy`, `maxP1Shift` (m), `Cx: MatrixXd`, `Crel: Matrix2d` | yes |
| `Observation`, `ObservationKind {Distance, Angle}` | label, kind, designRow, sigma | declared, never used; drop or use it in Rust |
| `GeoPoint` / `GeoLine` / `GeoPolygon` | Boost.Geometry point\_xy, linestring, polygon | yes, visibility only |

Globals: `tankCenter = (1050, 750)`, `tankRadius = 120`, `chi95`, `delta0` (computed once at static init from Boost quantiles).

### `makeStations` (two overloads, templates in the header)

- `makeStations(initial)`: copies the 4 base stations \[A, B, P1, P2\] into a vector.
- `makeStations(added, initial)`: copies the base 4, then appends each added station. Throws `invalid_argument` if an added station is `fixed` or its name duplicates one already in the list.
- The template exists only to take a C-array of `const Station*`; in Rust take `&[Station]`.

### `visible(a, b, building) -> bool`

Builds a 2-point linestring a→b. Returns `distance(tankCentre, segment) >= 120 && !crosses(segment, building)`. Called for observation generation, corner coverage and the sightlines CSV.

### `designRow(stations, i, j, isAzimuth) -> RowVector`

Zero row of length $2(n-2)$. d = unit vector (distance) or $(\Delta y,-\Delta x)/s^2$ (azimuth). If $i\ge 2$ subtract d at $2(i-2)$; if $j\ge 2$ add d at $2(j-2)$.

### `analyze(title, stations, m, buildingPoints, building) -> designResult`

1. Loop distances: `for i in 0..n, for j in max(i+1, 2)..n` → if visible push `designRow(i,j,false)`, $\sigma=0.002$.
2. Loop angles: `for i in 0..n, for j in 0..n, for k in j+1..n`, skip j==i or k==i, require visible(i,j) and visible(i,k) → push `designRow(i,k,true) − designRow(i,j,true)`, $\sigma=2^{\prime\prime}$ in rad.
3. Stack rows into A (rows × $2(n-2)$); $\sigma_i\mathrel{/=}\sqrt{m}$.
4. weights = $1/\sigma^2$; $C_x=(A^T\operatorname{diag}(w)A)^{-1}$ via Eigen `.inverse()` (no singularity check).
5. Slice C11, C22, C12 and form Crel.
6. Per row: r, MDB, shift; track min r and max $\lVert\mathrm{shift}[0..2]\rVert$.
7. Count corners seen.
8. Print the report (below), return the struct.

Row order matters only for reproducing printouts: all distances first (i-major, then j), then angles (i, then j, then k).

Console report format, `std::fixed` with 8 decimals:

```
<title>
Observations: <rows>, unknowns: <cols>, readings: <rows*m>
Corners Visible: <seen> of 6
Minimum redundancy: <minR>
Maximum P1 shift from an MDB [mm]: <1000*maxShift>
Cx [m^2]:
<matrix>
95% P1 Ellipse major/minor (mm): <a> / <b>, orientation (deg): <θ>
95% P1-P2 relative ellipse major/minor (mm): <a> / <b>, orientation (deg): <θ>
```

### `printEllipse` / `computeEllipse`

Identical maths; one prints, one returns an `Ellipse`. Merge into one function in Rust and format separately.

### `openCSV(path)` and `saveResults(result, building, name)`

`openCSV` opens a file, throws on failure, sets fixed 8-decimal output. `saveResults` writes four files (schemas in Outputs). The `added_stations` field joins names of stations index $\ge 4$ with spaces, or `none`. The P1-P2 relative ellipse row is centred at the midpoint of P1 and P2. Sightlines are recomputed with `visible` for every pair $i<j$, including A–B.

### `main.cpp` design runs

| Run | Stations | m (sets) | Saved as |
| --- | --- | --- | --- |
| Preliminary | A B P1 P2 | 1 | `preliminary` |
| Iteration 1 | + P3 | 1 |  |
| Iteration 2 | + P3 | 3 |  |
| Iteration 3 | + P3 P4 | 1 | `iter3` |
| Iteration 4 | + P3 P4 | 2 | `iter4` |
| Iteration 5 | + P3 | 4 |  |
| Iteration 6 | + P3 P4 P5 | 1 |  |
| Iteration 7 | + P3 P4 P5 | 2 |  |
| Iteration 8 (final) | + P3 | 7 | `iter8` |
| Iteration 9 | + P3 P4 P5 | 3 | `iter9` |
| Iteration 10 | + P3 P5 | 4 | `iter10` |

`addedStations` accumulates (P3, then P4, then P5), so titles like "P4 added" mean P3 + P4. The README discusses iterations 1–8 only; 9 and 10 exist in code.

### `PlotNetwork.py`

Prompts for a name (e.g. `iter8`), reads the three CSVs, and for each design draws: building polygon (black), tank circle r = 120 (red), grey sightlines, error ellipses (blue absolute, red relative), fixed points as black triangles, new points as blue circles, labels offset (5, 5) pt. Ellipse width/height = axis\_mm × SCALE / 500 with SCALE = 10 000 (semi-axis mm → m × scale × 2 for a full diameter). Axes x 750–1800, y 300–1200, equal aspect, grid, saved as `<name>_design_<i>.png` at 300 dpi.

## Outputs and reference values

Each `saveResults(result, name)` call writes four CSVs into the working directory, all numbers fixed with 8 decimals. The `design` column is the title wrapped in double quotes (titles contain commas).

| File | Columns | Rows |
| --- | --- | --- |
| `<name>_summary.csv` | design, added\_stations, measurement\_sets, observations, unknowns, readings, corners\_seen, min\_redundancy, max\_p1\_shift\_mm, p1\_major\_mm, p1\_minor\_mm, p1\_orientation\_deg, rel\_major\_mm, rel\_minor\_mm, rel\_orientation\_deg, meets\_p1\_spec, meets\_rel\_spec | 1 |
| `<name>_ellipses.csv` | design, name, center\_x, center\_y, major\_mm, minor\_mm, orientation\_deg | one per new station + one `P1-P2` |
| `<name>_stations.csv` | design, name, x, y, fixed (yes/no) | one per station |
| `<name>_sightlines.csv` | design, station\_a, station\_b | one per visible pair $i<j$ |

Use the current outputs as regression tests for the Rust port. Values below come from the CSVs in the repo (mm unless noted).

| Design | Obs | Unk | Readings | Min r | Max P1 shift | P1 a / b / $\theta$° | Rel a / b / $\theta$° | Specs met |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Preliminary | 7 | 4 | 7 | 0.16750150 | 13.26158019 | 8.08070694 / 4.10429302 / −16.57613353 | 6.68116015 / 4.25229161 / −46.31270209 | no / no |
| Iter 3 (P3 P4, m=1) | 26 | 8 | 26 | 0.22601691 | 5.39128189 | 6.22416773 / 3.57474012 / −14.07012769 | 5.23097867 / 3.57789800 / −50.86465159 | no / no |
| Iter 4 (P3 P4, m=2) | 26 | 8 | 52 | 0.22601691 | 3.81221198 | 4.40115121 / 2.52772298 / −14.07012769 | 3.69886049 / 2.52995594 / −50.86465159 | no / yes |
| Iter 8 (P3, m=7), final | 14 | 6 | 98 | 0.19104731 | 4.68889102 | 2.94527529 / 1.48647979 / −19.02523117 | 2.37379123 / 1.38305881 / −51.87999720 | yes / yes |
| Iter 9 (P3 P4 P5, m=3) | 48 | 10 | 144 | 0.33469801 | 1.82658291 | 2.85442069 / 1.72292085 / −12.19075894 | 2.61473248 / 1.93917559 / −53.83734910 | yes / yes |
| Iter 10 (P3 P5, m=4) | 27 | 8 | 108 | 0.29090316 | 2.11109202 | 2.91141501 / 1.61085172 / −15.62599191 | 2.56677660 / 1.72636082 / −52.40526443 | yes / yes |

All designs see 6 of 6 corners except the preliminary (4 of 6).

Extra fixtures:

- Preliminary sightlines: A–B, A–P2, B–P1, P1–P2. P2 ellipse: 5.05897114 / 3.92841315 / 37.67342272.
- Iteration 8 sightlines: the four above plus P1–P3, P2–P3. P2 ellipse 1.88764059 / 1.34245199 / 43.69804083; P3 ellipse 4.32189692 / 1.87588644 / −54.94879731; relative ellipse centre (1020, 990).
- m only scales Cx by $1/m$, so ellipse axes scale by $1/\sqrt m$ and min r and $\theta$ stay the same (compare iterations 3 and 4).

## Rust porting notes

A direct port needs three crates for the maths and one optional one for plotting.

| C++ dependency | Rust replacement | Notes |
| --- | --- | --- |
| Eigen `MatrixXd`, `Vector2d`, `Matrix2d` | `nalgebra` (`DMatrix<f64>`, `DVector`, `Vector2`, `Matrix2`) | `try_inverse()` returns `Option`; or use `.cholesky()` since N is symmetric positive definite |
| Boost.Math chi-squared / normal quantiles | `statrs` (`ChiSquared::new(2.0).inverse_cdf(0.95)`, `Normal::standard().inverse_cdf(p)`) | Or hard-code: $k^2=5.991464547,\ \delta_0=2.801585218$ |
| Boost.Geometry linestring/polygon, `distance`, `crosses` | `geo` (`Line`, `Polygon`, `Relate`) | `line.relate(&poly).is_crosses()` matches OGC crosses; tank test can be hand-written |
| `std::ofstream` CSV | `std::fs::File` + `write!`, or `csv` crate | Quote the design field yourself or let `csv` do it |
| matplotlib script | keep Python, or `plotters` | The CSV contract lets you keep `PlotNetwork.py` unchanged |

Suggested module layout: `geometry.rs` (obstacles, `visible`), `network.rs` (`Station`, `make_stations`), `design.rs` (`design_row`, `analyze`, `DesignResult`), `ellipse.rs`, `io.rs` (`save_results`), `main.rs` (the design runs table).

Point-to-segment distance, if you skip `geo` for the tank (clamp the projection parameter):

$$
t = \mathrm{clamp}\left(\frac{(c - a)\cdot(b - a)}{|b - a|^2},\,0,\,1\right),\qquad d = |c - (a + t(b - a))|
$$

Pitfalls to carry over or fix deliberately:

- **Column indexing** uses station index − 2, so A and B must be first. Consider deriving columns from `fixed` instead (a map from station index to `Option<usize>`).
- **Building `crosses` semantics**: a sightline that only touches a corner or runs along an edge is visible. A naive "segment intersects polygon" test will disagree and change observation counts; check against the 7 and 14 row counts.
- **Polygon orientation**: Boost needed `bg::correct` to reorder and close the ring; `geo` accepts either orientation and auto-closes.
- **σ angle** is 2 arcseconds in radians ($2\pi/648000$), not 1″.
- **min r starts at 1.0** and max shift at 0.0; keep this to match outputs.
- **Negative $\lambda_2$** from round-off would give NaN in sqrt; clamp at 0 if you want robustness.
- **Duplicated ellipse code** (`printEllipse` and `computeEllipse`): one function in Rust.
- **Static constants**: use `const` for σ values and specs; compute k and $\delta_0$ with `std::sync::LazyLock` or hard-code them.
- **Output formatting**: `{:.8}` reproduces `std::fixed` + `setprecision(8)`; Eigen's matrix printout format differs from nalgebra's `Display`, so compare numbers, not text.
- **Errors**: replace C++ exceptions with `Result<_, String>` (or `thiserror`) for invalid stations, singular N and file I/O.
