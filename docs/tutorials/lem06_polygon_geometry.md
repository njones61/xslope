---
title: "Tutorial LEM-6 — Polygon Geometry"
description: "Build a slope whose bedrock dips across the section in XSLOPE — geometry entered as closed material-zone polygons instead of profile lines, with no maximum depth — then search it and read what the dipping base does to the circles a search may try."
---

# Tutorial LEM-6 — Polygon Geometry

A 20 ft embankment on a foundation whose bedrock is not level: the base of the
section falls from elevation −5 at the right-hand edge to −15 at the left. A
profile-line model cannot represent that. Its bottom boundary is one number, a
single horizontal elevation — so the geometry is entered as closed polygons
instead, one per material zone, and the base of the model is whatever the polygons draw.

![A slope on a dipping base, entered as two material zones](images/lem06_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to enter geometry as material-zone polygons: when
polygons beat profile lines, how to draw a zone point by point in Studio's
preview, how a dipping base constrains the circular search, and how to let
circles truncate against the base instead of being refused by it.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">polygons</span><span class="tg-pill">drawing in the preview</span><span class="tg-pill">dipping base</span><span class="tg-pill">composite surfaces</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_sloping_bottom.xlsx](../lem/files/xslope_sloping_bottom.xlsx)</div>
</div>

---

## The problem

**Geometry** — this model enters its geometry as **polygons**, one closed region
per material zone. Profile lines, used in LEM-3 to LEM-5, give the top of each
layer over one flat maximum depth. Polygons are for zones whose bottom isn't
flat, like the dipping bedrock here, and for lenses, zoned embankments, and
sections from CAD. A model uses one or the other.

Two zones, one table each:

**Polygon 1 — material 1 (`embankment`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 40 | 20 |
| 120 | 20 |
| 120 | 0 |

**Polygon 2 — material 2 (`foundation`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -50 | 0 |
| 120 | 0 |
| 120 | -5 |
| -50 | -15 |

Each ring closes itself: list each corner once, in either direction.

The foundation's base drops from −15 at the left to −5 at the right: dipping
bedrock, at 3.4°. There is no maximum depth. The bottom edge of the zones is the
base of the model, and no failure surface may pass below it.

**Materials** — two Mohr-Coulomb (`mc`) soils, both undrained, the fill weaker
than the foundation. Unit weights are pcf and cohesions psf. Neither soil has pore
pressure, so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `embankment` | 130 |  | `mc` | 400 | 0 |
| `foundation` | 135 |  | `mc` | 800 | 0 |

**Starting circles** — two, sharing a center above the middle of the face at twice
the slope height:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 20 | 40 | Depth | -10.7887 |
| 20 | 40 | Depth | 0 |

The first reaches down to −10.7887, just above the bedrock beneath its center
(−10.88). The second is tangent to the contact between the two soils.

---

## Building the model

We start with **File → New** and work down the **Inputs** tree.

### 1. Materials

Click **Materials**. The editor opens on **Table view**. Under
**Show parameters for:**, tick **LEM** and untick the others. Click
**Add material** twice and paste the two materials from the table above, starting
at the first `name` cell:

![The materials editor on this problem's two soils](images/lem06_studio_materials.png){width=978}

Click **OK**.

### 2. Polygons

Click **Polygons**. There is no **Max depth** field: in a polygon model, the
bottom of the zones is the base of the model. We paste the foundation, then draw
the embankment on it, so the embankment's corners can snap to the foundation:

1. Click **Add polygon**, set **Material:** to `2: foundation`, and paste the
   foundation's corners from its table above into the blank row.
2. Under **Snap** on the preview's toolbar, tick **Grid** and set the step beside
   it to `5`.
3. Click **Add polygon** again and set **Material:** to `1: embankment`.
4. Click the toe at (0, 0), the crest break at (40, 20), the back of the crest at
   (120, 20), and the right-hand corner at (120, 0). The last corner snaps to the
   foundation's corner, marked by a square.
5. Click the toe again to close the ring.

Here three of the embankment's corners are placed, and the pointer is at the
foundation's corner:

![Drawing the embankment: three corners placed on the grid, the pointer at the foundation's corner](images/lem06_studio_polygons.png)

Click **OK**.

### 3. Starting circles

Click **Circles** and click **Generate starting circles…**. It proposes two
circles at (20, 40): one through the toe and one tangent to the contact. Change
the first circle's **Option** to `Depth` and its **Depth** to `-10.7887`, to reach
down toward the bedrock. The generator can't propose that circle itself, because
the dipping base has no single elevation to aim at. The table now matches the one
above:

![The circles editor after the deep seed is typed in](images/lem06_studio_circles.png)

Click **OK**.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem06_inputs.png){width=1000}

The hatched line under the zones is the base of the model, falling across the
section, and the dashed red arcs are the starting circles.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the polygon model](images/lem06_studio_run_lem.png)

---

## Exploring the results

### What the search finds

When the search completes, the search-results plot shows every circle it tried in
gray, the path its refinement followed in green, and the critical circle in red:

![The circular search](images/lem06_search.png){width=1000}

**FS = 1.245**, on a circle centered at (18.27, 43.41) with a radius of 43.41. The
gray circles stop short of the hatched base: the search can't try a circle that
leaves the model.

The solution plot draws the critical circle with the base stresses:

![Spencer on the critical circle](images/lem06_solution.png){width=1000}

Its lowest point is at elevation 0.000: tangent to the contact, in the fill alone.
All 40 slice bases carry c = 400 psf, and the sliding mass weighs 60,559 lb/ft. The
dipping base plays no part here. Solved alone, the deep starting circle comes to
1.656, carrying 167,120 lb/ft against the critical circle's 60,559: everything it
adds is foundation, at twice the fill's cohesion.

<!-- test: file=../lem/files/xslope_sloping_bottom.xlsx, type=single_circle, circle_index=0, method=spencer, num_slices=40, expected_fs=1.656, tolerance=0.005 -->

The solution has the interslice-tension and line-of-thrust warnings a φ = 0 crest
produces. [Tutorial LEM-1](lem01_simple_embankment.md) fixes them with a tension
crack.

### Circles that will not fit {#circles-that-will-not-fit}

1. Click **Circles** and change the first circle's **Depth** to `-12`, 1.2 ft
   deeper. Click **OK**.
2. Click **Run LEM…** with **Analysis** = `Single surface`, which solves the first
   circle. The run fails with *Failure surface extends outside the domain
   polygon*: the arc leaves the model between about x = 12 and x = 34.
3. Run it again with **Composite surfaces (truncate circles at the base)** ticked:

![Spencer on the truncated circle](images/lem06_solution_composite.png){width=1000}

**FS = 1.687.** The surface follows the arc down to the bedrock at x = 11.87, runs
along it for 22.3 ft to x = 34.10, and climbs back out on the arc. 9 of its 39 slice
bases lie on the bedrock. This is a **composite surface** (see
[Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces)).

**Composite surfaces** is off by default. Here the base is real bedrock, so a
surface running along it is physically possible. In a profile-line model the base
is the maximum depth, a limit on the search, and a surface along it means nothing.
The search with the box ticked returns **1.245**, on the same circle as before,
because the critical mechanism never reaches the base.

### A weak foundation {#when-the-base-decides}

Which layer controls depends on the soils:

1. Click **Materials** and change the foundation's **c** to `300`, below the fill's
   400.
2. Click **Circles** and set the first circle's **Depth** back to `-10.7887`.
3. Run the search with **Composite surfaces** unticked:

![Spencer on the same section with a weak foundation](images/lem06_solution_weak.png){width=1000}

**FS = 0.784**, and the mechanism is a different one: the critical circle now
bottoms out at elevation −10.86, grazing the bedrock, with 159,732 lb/ft of soil
above it. The deep starting circle is what lets the search find it. With
**Composite surfaces** ticked, the search returns 0.783: on a base dipping only
3.4°, an ordinary circle follows it closely.

---

## Conclusion

This tutorial covered:

- Material zones entered as polygons, for a base that dips, a lens, or a section
  from CAD.
- The base of the model read off the zones, with no maximum depth.
- A circle that leaves the model, refused or truncated as a composite surface.
- A weak foundation moving the critical mechanism down to the base.

**Where to go next:**
[LEM-8 — A Reinforced Slope](lem08_reinforced_slope.md) builds a slope that
stands only because of its reinforcement. The [tutorials index](index.md) lists the
series. [DXF Import/Export](../usage/dxf.md) is the route from a
CAD drawing to the `polygon` sheet we filled by hand here, and
[Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces)
derives what the truncated surface does to the moment methods that assumed a
constant radius.

---

## Factor of safety by method {#what-the-other-methods-say}

The table gives each method's own search on the model with the strong
foundation, c = 800 psf:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.245 | 1.245 | 1.314 | 1.327 | 1.286 | 1.245 | 1.245 |

<!-- test: file=../lem/files/xslope_sloping_bottom.xlsx, type=circular_search, num_slices=40, fs_oms=1.245, fs_bishop=1.245, fs_janbu=1.314, fs_corps=1.327, fs_lowe=1.286, fs_spencer=1.245, fs_mprice=1.245, tolerance=0.005 -->

The four methods that satisfy moment equilibrium land on the same circle and the
same 1.245: with φ = 0 they give the same factor of safety on any circle. The three
force-equilibrium procedures each settle on a flatter circle of their own and come
out 3–7% higher. Spencer satisfies both force and moment equilibrium and is the one
to report.
