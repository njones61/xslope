---
title: "Tutorial LEM-9 — A Tieback Wall"
description: "Build a 30 ft soldier-pile tieback wall in XSLOPE — two grouted anchors entered as axial reinforcement with a development length at the far end, plus the pile that carries their heads — search it for its critical wedge, solve the Caltrans SNAILZ reference manual's wedge, and measure how much the anchors and the Appl option change the factor of safety."
---

# Tutorial LEM-9 — A Tieback Wall

This tutorial features a 30 ft vertical cut held open by a soldier-pile wall, with
the ground behind it rising another 50 ft to a plateau. Two rows of grouted
tiebacks, declined 25° into the slope, hold the face — 120,344.9 and 164,217.3 lb
bars on 8 ft centers, 15,043 and 20,527 lb per foot of wall. The soldier pile at the
face carries their heads and 5,900 lb/ft of shear across any surface that cuts it.
The problem comes from the Caltrans SNAILZ reference manual, by way of the
Rocscience Slide2 verification corpus — it is [verification problem
VP49](../verification/rocscience.md#vp49), and this page reproduces the values
verified there.

![A soldier-pile tieback wall: two anchor rows in two soil layers](images/lem09_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~40 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model a tieback wall: how to enter grouted anchors
with the Tieback preset and per-foot-of-wall capacities, how to search for the
critical wedge and solve a specified one, and how to measure the anchors'
contribution and the two ways their force can be applied.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">reinforcement lines</span><span class="tg-pill">support types</span><span class="tg-pill">anchors</span><span class="tg-pill">piles</span><span class="tg-pill">non-circular search</span><span class="tg-pill">active vs passive</span></p>
<div class="tgm-model" markdown>**Completed model** — [vp049.xlsx](../verification/files/rocscience/vp049.xlsx) — the same file used by [verification problem VP49](../verification/rocscience.md#vp49)</div>
</div>

---

## The problem

A tieback is a steel bar or strand grouted into a hole drilled through the failing
mass into stable ground, and stressed against a plate on the wall face. It enters
the analysis as a reinforcement line, as the geogrids did in
[LEM-8](lem08_reinforced_slope.md), with three differences:

- **It holds its own line.** A grouted bar is stiff, so its force acts along the
  bar, 25° below horizontal here, not along the slip surface.
- **Its ends differ.** At the wall the plate gives full capacity at once. At the
  far end the grout develops the capacity over a length.
- **It is discrete**, one anchor every 8 ft along the wall, so its capacity enters
  as a force per foot of wall.

The wall is 30 ft high, retaining two soils, with two tiebacks and a soldier pile at
its face. The failure surface is a bilinear wedge from the wall toe, taken from the
reference manual.

---

## Building the model

We start with **File → New** and work down the **Inputs** tree. Each table is
pasted.

### 1. Materials and profile lines

Click **Materials**. Under **Show parameters for:**, tick **LEM** and untick the
others. Click **Add material** twice and paste the two materials, starting at the
first `name` cell. Unit weights are pcf, cohesions psf and φ degrees. Neither soil
has pore pressure, so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `Layer 1` | 120 | 120 | `mc` | 600 | 24 |
| `Layer 2` | 130 | 130 | `mc` | 300 | 34 |

The editor then looks like this:

![The materials editor on the wall's two soils](images/lem09_studio_materials.png){width=978}

Click **OK**. Click **Profile lines** and set **Max depth (bottom boundary
elevation):** to `-20`. For each line in turn, click **Add line**, set its
**Material:**, and paste its points into the blank row. Layer 1's line is the
ground surface behind the wall. Layer 2's runs beneath it and includes the wall
face, a vertical run from (0, 0) to (0, 30):

**Profile Line 1 — material 1 (Layer 1):**

| x (ft) | y (ft) |
| :---: | :---: |
| 33 | 53 |
| 60 | 66 |
| 70 | 71 |
| 178 | 80 |
| 195 | 80 |

**Profile Line 2 — material 2 (Layer 2):**

| x (ft) | y (ft) |
| :---: | :---: |
| -20 | 0 |
| 0 | 0 |
| 0 | 30 |
| 29 | 51 |
| 33 | 53 |
| 195 | 26 |

Here the lower layer is selected:

![The profile lines editor on the lower layer](images/lem09_studio_profile.png)

Click **OK**.

### 2. The failure surface

Click **Non-circular pts** and paste the wedge into the blank row. It is
entered as three points:

| X | Y | Movement |
| :---: | :---: | --- |
| 0 | 0 | Free |
| 37 | 33.6 | Free |
| 61 | 67.069 | Free |

All three are `Free`, so a search moves them, and the end points slide along the
ground. The editor then holds the wedge:

![The non-circular editor holding the wall's wedge](images/lem09_studio_noncirc.png)

Click **OK**.

### 3. Reinforcement lines

Click **Reinforcement lines**. Under **Show parameters for:**, tick **LEM** and
untick the others, and click **Table view**. Then:

1. Paste the endpoint block, `Label` through `y2`, into the first cell. The rows
   come with it. The two tiebacks start at elevations 20 and 8 on the face and run
   35 ft and 33 ft. Both are declined 25°:

   | Label | x1 | y1 | x2 | y2 |
   | --- | :---: | :---: | :---: | :---: |
   | tieback y=20 | 0 | 20 | 31.7208 | 5.20836 |
   | tieback y=8 | 0 | 8 | 29.9082 | -5.9464 |

2. Set each row's **Type** to `tieback`, which fills **Dir** and **Appl**.
3. Paste the capacity block into the first `Tmax` cell. Their capacity values are
   their own table:

   | Tmax | Lp1 | Lp2 | Adhesion | Delta | Tend1 | Tend2 | Spacing |
   | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
   | 15043.1 | 0 | 8.86735 |  |  | 0 | 0 | 1 |
   | 20527.2 | 0 | 12.1 |  |  | 0 | 0 | 1 |

**Type** `Tieback` sets **Dir** to `Axial`, the force along the bar, and **Appl** to
`Active`, an allowable working load:

| Type | Dir | Appl |
| --- | --- | --- |
| Geosynthetic | Tangent | Active |
| Nail | Axial | Active |
| Tieback | Axial | Active |
| Anchor | Axial | Active |

**Tmax** is per foot of wall, the bar capacity divided by the 8 ft spacing, so
**Spacing** stays at 1. **Lp1** = 0 means full capacity at the wall end: the plate.
**Lp2** is the grouted end's development length, the bar capacity divided by the
bond strength of 13,571.68 lb per foot of anchor.

The table view then looks like this:

![The reinforcement editor's table view on the two tiebacks](images/lem09_studio_reinforcement_table.png)

**List view** shows one line at a time, with a preview of the anchors on the
section:

![The reinforcement editor's list view on the upper tieback](images/lem09_studio_reinforcement.png){width=1400}

Click **OK**.

### 4. The soldier pile

Click **Piles**. Under **Show parameters for:**, tick **LEM** and untick the
others, click **Table view**, and paste this row into the first cell. The pile is
a separate input, on its own editor, because a pile resists in shear and bending
rather than in tension:

| Label | x1 | y1 | x2 | y2 | H | Appl | D | S |
| --- | :---: | :---: | :---: | :---: | :---: | --- | :---: | :---: |
| soldier pile | 0.5 | 30 | 0.5 | -7 | 5900 | Active | 0.5 | 1 |

**H** = 5900 is the reference's shear resistance per foot of wall, so **S** = 1.
**D** is the pile diameter. Left blank, H would be computed by the Ito & Matsui
(1975) method ([Piles and Concrete Piers](../piles/lem.md)).

The table view then looks like this:

![The piles editor's table view on the soldier pile](images/lem09_studio_piles_table.png)

**List view** shows the pile as a form, beside a preview of the pile on the
section:

![The piles editor on the soldier pile](images/lem09_studio_piles.png){width=1400}

Click **OK**.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem09_inputs.png){width=1000}

The two gray lines are the anchors, the green bar at x = 0.5 is the soldier pile,
and the red dashed polyline is the failure surface as entered.

Click **Run LEM…** and choose **Method** = `Janbu (Corrected)`, the method this
problem's references report, and **Analysis** = `Auto search`, with the slice count
left at 40:

![The Run LEM dialog on the wall](images/lem09_studio_run_lem.png)

---

## Exploring the results

### What the search finds

The search moves the three points, and the plot draws every surface it tried in
gray with the one it kept in red:

![The Janbu search on the wall](images/lem09_search.png){width=1000}

**FS = 1.431**, on a surface that runs from the wall toe at (0, 0) through
(32.64, 37.52) and out at (55.05, 63.62). The lower leg rises at 49.0° and the
upper at 49.4°: the search has straightened the manual's wedge into nearly a single
plane, and pulled the exit point 6 ft closer to the wall.

The solution plot draws that surface with the anchors and the pile:

![Janbu on the surface the search found](images/lem09_solution.png){width=1000}

The sliding mass weighs 119,150 lb/ft on an 84.1 ft base. The surface crosses the
lower anchor 5.0 ft out from the face and the upper one 12.4 ft out, and both
deliver their full capacity — 35,570 lb/ft between them, which at 25° resolves into
32,238 lb/ft holding the mass back and 15,033 lb/ft pressing down on it. More than
20 ft of each anchor lies behind the surface, beyond its development length, so the
steel governs, not the grout. The pile adds its 5,900 lb/ft of shear where the
surface passes it at the toe.

Each method runs its own search:

| Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: |
| 1.431 | 1.415 | 1.412 | 1.414 | 1.416 |

<!-- test: file=../verification/files/rocscience/vp049.xlsx, type=noncircular_search, num_slices=40, fs_janbu=1.431, fs_corps=1.415, fs_lowe=1.412, fs_spencer=1.414, fs_mprice=1.416, tolerance=0.005 -->

All five land between 1.412 and 1.431. The Ordinary Method of Slices and Bishop's
method take moments about a circle's center, which a polyline doesn't have, so
they can't be run.

### Comparison with a circular search {#why-not-a-circle}

Click **Circles** and click **Generate starting circles…**. The model now has both
surface types, so **Run LEM…** offers a **Surface** choice. Run the same Janbu
search with **Surface** = `Circular`:

![Janbu on the best circle](images/lem09_solution_circle.png){width=1000}

The best circle leaves the wall face at elevation 8, just above the lower anchor,
so it crosses only the upper anchor. It gives **FS = 1.474, 3% above the wedge's
1.431**, and Spencer 1.473 against 1.414. Bishop, which works on a circle, gives
1.487. Searched only in circles, this wall would look 3 to 4% safer than it is.

### The wedge the reference manual gives

Solve the three points as entered: set **Analysis** to `Single surface`,
**Surface** to `Non-circular`, and raise the slice count to 60:

![Janbu on the manual's wedge](images/lem09_solution_wedge.png){width=1000}

**FS = 1.469** with Janbu's correction factor f₀ = 1.024 applied, 1.434 without it,
and 1.439 with Spencer's method; [VP49](../verification/rocscience.md#vp49)
compares them with the published solutions. The wedge carries 157,936 lb/ft on a
90.1 ft base, 33% more soil than the searched surface, and its lower leg leaves the
toe at 42° against the search's 49°. A specified surface is a trial, not
necessarily the critical one.

<!-- test: file=../verification/files/rocscience/vp049.xlsx, type=single_noncirc, num_slices=60, fs_janbu=1.469, fs_spencer=1.439, tolerance=0.005 -->

### Effect of the tiebacks {#what-the-tiebacks-are-worth}

Take both anchors out: in **Reinforcement lines**, click **Table view**, select both
rows, and click **Remove line**. Then run **Run LEM…** with **Analysis** back to
`Auto search` and the slice count back to 40:

![Janbu on the wall with no tiebacks](images/lem09_solution_bare.png){width=1000}

**FS = 0.921** against 1.431: the wall is unstable. The critical surface now exits
at (41.77, 57.22) on the cut slope, 13 ft closer to the wall, and cuts 87,264 lb/ft
of soil against 119,150.

Each support's share, each answer on its own searched surface:

| Support present | Janbu FS |
| --- | :---: |
| Anchors and pile | 1.431 |
| Anchors only | 1.325 |
| Pile only | 0.921 |
| Neither | 0.831 |

The wall doesn't stand without the anchors, and the pile adds about 0.11 on top of
them.

### Active or passive

**Appl** says whether a capacity is an allowable force, applied as it stands, or
an ultimate capacity divided by the factor of safety. The
[VP85 verification problem](../verification/rocscience.md#vp85) is a 20 ft cut in
clay with one horizontal tieback of 9,000 lb/ft, published both ways, each on the
circle its source gives, at 60 slices:

| Model | Appl | XSLOPE FS |
| --- | --- | :---: |
| `vp085a` | Active | 1.568 |
| `vp085b` | Passive | 1.320 |

On the vp085a circle alone, with Bishop and only Appl changing, active gives 1.568
and passive 1.331, against 0.915 with no anchor at all. Neither convention is a
correction of the other. All four Type presets are active; for a nominal capacity,
type `passive` over a line's Appl.

---

## Conclusion

This tutorial covered:

- Grouted tiebacks entered with the **Tieback** preset: force along the bar,
  applied as a working load.
- Different anchorage at the two ends: a plate at the wall, a development length
  at the grouted end.
- A discrete anchor's capacity divided by its spacing into force per foot of wall.
- A soldier pile as a separate shear contribution.
- The wall searched with and without its supports, and active against passive on
  one fixed surface.

**Where to go next:** in [LEM-10](lem10_global_minimum.md) we search a section
that has two competing mechanisms, where the surface a search returns depends
on the circle it started from. The [tutorials index](index.md) lists the series.
[VP49](../verification/rocscience.md#vp49) catalogs this model against the
published solutions it comes from, [Soil Reinforcement in LEM](../reinforcement/lem.md)
derives the capacity envelope and the per-method equations the anchor force enters,
and [Piles and Concrete Piers](../piles/lem.md) covers the support family the
soldier pile belongs to.
