---
title: "Tutorial LEM-5 — A Weak Layer, Non-Circular"
description: "Build a sand slope over a 2 ft seam of soft clay in XSLOPE, enter the failure surface as a table of points instead of a circle, and search it — reading where the search moved each vertex, which methods support non-circular surfaces, and how steep an end ramp a search will start from."
---

# Tutorial LEM-5 — A Weak Layer, Non-Circular

A 10 ft sand embankment on a 3:1 face, built over a layered foundation with a
water table 2 ft down. Four feet below the toe there is a 2 ft seam of soft clay:
S<sub>u</sub> = 200 psf, against friction angles φ′ of 33° and 37° in the sands
above and below it. The failure mechanism follows the seam, and a circle cannot
run flat along a seam, so the failure surface is entered as a list of points.

![Slope with a weak clay layer](images/lem05_problem_sketch.png){width=1000}

The problem is from the user manual for UTEXASED, the slope
stability program developed by Stephen G. Wright at the University of Texas
at Austin.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~40 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model failure along a weak layer: how to enter a
non-circular surface as a table of vertices, which methods support one, and how
to read what the search did to each vertex and where the track belongs in the
seam.
</div>
<p><span class="tg-pill">four materials</span><span class="tg-pill">piezometric line</span><span class="tg-pill">non-circular surface</span><span class="tg-pill">non-circular search</span><span class="tg-pill">Movement options</span><span class="tg-pill">weak-zone generator</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_noncircular.xlsx](../lem/files/xslope_noncircular.xlsx)</div>
</div>

---

## The problem

**Materials** — four Mohr-Coulomb (`mc`) soils, listed top down. Unit weights are
pcf and cohesions psf. The UTEXASED manual gives one unit weight per soil, so
γsat is left blank:

| name | γ | γsat | option | c | φ | c/p | r-elev | d | psi | t_cut | E | ν | u |
| --- | :---: | :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `Sand Fill` | 120 |  | `mc` | 0 | 37 |  |  |  |  |  |  |  | `piezo` |
| `Sand` | 123 |  | `mc` | 0 | 33 |  |  |  |  |  |  |  | `piezo` |
| `Soft Clay` | 118 |  | `mc` | 200 | 0 |  |  |  |  |  |  |  | `none` |
| `Dense Sand` | 131 |  | `mc` | 0 | 37 |  |  |  |  |  |  |  | `piezo` |

The sands drain freely, so their strengths are effective-stress strengths and
they read the piezometric line (`u` = `piezo`). Above the line, the pore pressure
is zero. The soft clay is undrained: its strength, S<sub>u</sub>, takes no pore
pressure, so its `u` is `none`.

**Geometry** — four profile lines, one per material, each the top of its layer,
with the maximum depth at `-10`:

**Profile Line 1 — material 1 (`Sand Fill`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 30 | 10 |
| 50 | 10 |

**Profile Line 2 — material 2 (`Sand`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -20 | 0 |
| 50 | 0 |

**Profile Line 3 — material 3 (`Soft Clay`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -20 | -4 |
| 50 | -4 |

**Profile Line 4 — material 4 (`Dense Sand`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -20 | -6 |
| 50 | -6 |

Line 1 is the ground surface. Lines 3 and 4, at y = −4 and −6, make the clay a
2 ft seam.

**Water** — a level piezometric line at elevation −2:

| x (ft) | y (ft) |
| :---: | :---: |
| -20 | -2 |
| 50 | -2 |

**The failure surface** — four points, left to right:

| X (ft) | Y (ft) | Movement |
| :---: | :---: | --- |
| 0 | 0 | Free |
| 10.6823 | -5.8 | Horiz |
| 30 | -5.8 | Horiz |
| 39.1221 | 10 | Free |

The two interior points run the surface 19 ft along the seam at y = −5.8, low in
the clay, and the end segments ramp down from the toe and up to the back of the
crest. A circle can't follow that shape.

**Movement** tells the search how it may move each point: `Free` in any
direction, `Horiz` sideways only, and `Fixed` not at all. The end points are
`Free`, and the seam points `Horiz`, so the run can slide along the seam but not
leave it.

Three rules apply to the table:

- The points run left to right, joined by straight segments.
- The first and last points sit on the ground surface, with their Y given.
- **Movement** applies only to a search. A blank cell means `Free`.

---

## Building the model

We start with **File → New** and work down the **Inputs** tree.

### 1. Materials

Click **Materials**. Under **Show parameters for:**, tick **LEM** and **FEM**. The
table above includes the empty `t_cut`, `E` and `ν` columns, which the editor
shows only with **FEM** ticked, so the table pastes as one block. Click
**Add material** four times and paste the four soils, starting at the first
`name` cell:

![The materials editor on this problem's four soils](images/lem05_studio_materials.png){width=1195}

Click **OK**.

### 2. Profile lines

Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
`-10`. Every point is on a 2 ft grid, so we draw the lines:

1. Click **View…** on the preview's toolbar, and set **x min** to `-30`,
   **x max** to `60` and **y min** to `-15`.
2. Under **Snap**, tick **Grid** and set the step beside it to `2`.
3. For each line in turn, click **Add line**, click its points from its table
   above, left to right, and press `Enter`. **Material:** reads the next soil each
   time.

Here is the editor with the four lines drawn:

![The profile lines editor with the four lines](images/lem05_studio_profile.png)

Click **OK**.

### 3. Water

Click **Piezometric lines**. The empty **Line 1** starts drawing. Tick **Grid**
at step `2`, click (−20, −2) and (50, −2), and press `Enter`.
**Line 2 (rapid drawdown)** stays empty:

![The piezometric-lines editor holding the flat water table](images/lem05_studio_piezo.png)

Click **OK**.

### 4. The failure surface

Click **Non-circular pts**, then click **Generate from the weak zone…**. It picks
the weakest zone, the clay, and builds the four points in the table above: a run
along the seam 10% of its thickness above its base, with a ramp to the ground at
each end:

![The editor after the weak-zone generator has run](images/lem05_studio_generate.png)

Click **OK**.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem05_inputs.png){width=1000}

The red dashed polyline is the failure surface: down from the toe, 19 ft along the
bottom of the clay, and up to the back of the crest.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40. **Surface** reads
`Non-circular`, because the model has a non-circular surface and no circles:

![Run LEM on the non-circular model](images/lem05_studio_run_lem.png)

---

## Exploring the results

### What the search found {#what-the-search-found}

When the search completes, the search-results plot shows every surface it tried
and the critical one in red:

![The Spencer search on the four points](images/lem05_search.png){width=1000}

**FS = 1.656.** The search moved each point as its **Movement** allows:

| Point | As entered | Where the search left it | Movement |
| --- | :---: | :---: | --- |
| toe end | (0.00, 0.00) | (−7.57, 0.00) | `Free` |
| seam | (10.68, −5.80) | (4.09, −5.80) | `Horiz` |
| seam | (30.00, −5.80) | (27.23, −5.80) | `Horiz` |
| crest end | (39.12, 10.00) | (40.85, 10.00) | `Free` |

Both seam points slid toward the toe along y = −5.8, stretching the run from
19.3 ft to 23.1 ft, and the end points slid along the ground. With all four points
`Free`, the search reaches only **1.727**, and with the seam points `Fixed`,
**1.763**.

![Spencer on the surface the search found](images/lem05_solution.png){width=1000}

**29.6 ft of the 57.0 ft base is in the clay**: over half the base, in a layer
2 ft thick.

### Which methods support non-circular surfaces {#which-methods-support-non-circular-surfaces}

In **Run LEM…**, the Ordinary Method of Slices (OMS) and Bishop's Simplified are
dimmed. Both take moments about a circle's center, which a non-circular surface
doesn't have. The other five, each run as its own search:

| Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: |
| 1.575 | 1.523 | 1.357 | **1.656** | 1.634 |

<!-- test: file=../lem/files/xslope_noncircular.xlsx, type=noncircular_search, num_slices=40, fs_janbu=1.575, fs_corps=1.523, fs_lowe=1.357, fs_spencer=1.656, fs_mprice=1.634 -->

Spencer satisfies both force and moment equilibrium and is the one to report.

### Limit on the end-ramp angle {#the-end-ramps-a-search-will-start-from}

The search rejects any surface with a segment steeper than 65°, and the first
surface it tests is the one entered. A starting surface with a steeper end ramp
therefore stops the run at once, with **Search produced no valid surfaces.** The
weak-zone generator keeps its ramps at 60° or less, here 28° at the toe and 60° at
the crest.

### Where the track belongs inside the seam {#where-the-track-belongs-inside-the-seam}

These runs hold the surface fixed (**Analysis** = `Single surface`) and change
only the elevation of the two seam points:

| Track elevation | −4.2 | −4.5 | −5.0 | −5.5 | **−5.8** | −6.0 |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| Factor of safety (Spencer) | 2.237 | 2.180 | 2.105 | 2.048 | **2.022** | 2.006 |

The deeper the track, the lower the factor of safety: from 2.237 just under the
top of the seam to 2.006 at its base. Every track is in the same clay, so the difference
comes from the soil around it: a deeper track carries more soil, and its ramps
through the frictional sands are shorter. That is why the generator runs the track
10% of the seam's thickness above its base, at y = −5.8.

### Comparison with a circular search {#what-a-circle-gets-on-the-same-section}

Click **Circles**, then click **Generate starting circles…**. Run the search again
with **Surface** = `Circular`:

![Spencer's critical circle on the same section](images/lem05_solution_circle.png){width=1000}

**FS = 1.770**, 6.8% above the non-circular 1.656. The critical circle is tangent
to the base of the clay at elevation **−6.000**, and 20.0 ft of its 47.4 ft base
lies in the seam. It touches the bottom of the seam at one point, where the
polyline runs 23.1 ft along it.

### The generated surface as a starting point {#the-generated-surface-as-a-starting-point}

Run **Analysis** = `Single surface` with **Surface** = `Non-circular`, which
solves the generated points as they are:

![Spencer on the generated surface](images/lem05_solution_generated.png){width=1000}

<!-- test: file=../lem/files/xslope_noncircular.xlsx, type=single_noncirc, num_slices=40, fs_janbu=1.789, fs_corps=2.650, fs_lowe=2.442, fs_spencer=2.022, fs_mprice=1.977, tolerance=0.005 -->

**FS = 2.022** on the generated surface, against the **1.656** the search reached
from it. A generated surface is a starting shape, not the critical surface: run a
search from it.

---

## Conclusion

This tutorial covered:

- A failure surface entered as a table of points, with Y given at both ends.
- The **Movement** column: `Horiz` slides points along the seam, and `Free`
  moves the ends along the ground.
- Which methods support a non-circular surface, and the 65° limit on end ramps.
- How deep in the seam the track belongs, and why a generated surface still needs
  the search.
- A circle on the same section: close on a shallow seam, but it can't stay in it.

**Where to go next:** [Tutorial LEM-6](lem06_polygon_geometry.md) changes how the
section itself is entered — closed material-zone polygons instead of profile
lines, on bedrock that dips across the model and excludes the circles that would
cut below it. [Tutorial LEM-10](lem10_global_minimum.md) is the circular
counterpart of the same hazard — a section where the surface a search settles on
depends entirely on where it was started.
