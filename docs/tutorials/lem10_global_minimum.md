---
title: "Tutorial LEM-10 — Finding the Global Minimum"
description: "Two slopes with competing failure mechanisms in XSLOPE: an embankment on soft clay where moving the starting circle moves the answer, and the James Bay dike, where a search from a single reasonable starting circle gives a factor of safety 23% too high — resolved with a minimum slip depth and grid seeding."
---

# Tutorial LEM-10 — Finding the Global Minimum

This tutorial features two slopes that each have more than one failure mechanism,
and searches that return whichever one their starting circles sit nearest. Part A is a 15 ft
cohesionless embankment on 20 ft of soft clay — a shallow slide in the sand
face against a deep failure through the foundation. Part B is the same problem
at full scale on a real section, the James Bay dike, where a search from a single
reasonable starting circle gives a factor of safety 23% too high. The lower of
two factors of safety is not necessarily the design case.

![A 15 ft embankment on a clay foundation](images/lem10_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Open & run</span><p>20–25 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to find the global minimum rather than a local one:
how the seed circle steers what a search finds, how a minimum slip depth rejects
surficial slivers, and when grid seeding beats any hand-placed seed.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">profile lines</span><span class="tg-pill">starting circles</span><span class="tg-pill">circular search</span><span class="tg-pill">grid seeding</span><span class="tg-pill">minimum slip depth</span></p>
<div class="tgm-model" markdown>**Completed models** — [xslope_mult_min_KEY.xlsx](../lem/files/xslope_mult_min_KEY.xlsx) and, for Part B, [xslope_james_bay.xlsx](../lem/files/xslope_james_bay.xlsx) — the James Bay dike of [verification problem VP75](../verification/rocscience.md#vp75), with a single mid-depth starting circle</div>
</div>

---

## Part A — An embankment on soft clay

A 15 ft embankment of clean sand (120 pcf, c = 0, φ = 30°) stands at 2.25:1 on
20 ft of soft undrained clay (120 pcf, c = 450 psf, φ = 0). The section has two
mechanisms. With c = 0, a slab of sand of any thickness, even a vanishingly thin
one, has the same factor of safety against sliding down the face. The soft clay
adds a second, deep mechanism underneath. The completed file has one starting
circle, centered above the face and reaching the bottom of the clay.

### Opening the model

Download [xslope_mult_min_KEY.xlsx](../lem/files/xslope_mult_min_KEY.xlsx) and
open it in Studio with **File → Open**:

![The loaded model](images/lem10_inputs.png){width=1000}

The dashed red arc is the starting circle, bottoming out on the maximum depth at
elevation −20.

---

### Running the analysis

Now we run the search. Click **Run LEM…** and choose **Method** = `Spencer` and
**Analysis** = `Auto search`, with the slice count left at 40:

![The Run LEM dialog on the loaded model](images/lem10_studio_run_lem.png)

Click **Run**. From the file's circle, the search finds the deep mechanism. Click the
**LEM · Solution** tab to see it:

![Spencer on the deep foundation surface](images/lem10_solution_deep.png){width=1000}

**FS = 1.377**, on a circle centered at (16.90, 26.22) with a radius of 46.22 —
tangent to the limiting depth at elevation −20, exiting 21 ft beyond the toe,
106.0 ft of failure surface carrying 204,000 lb/ft of soil. Solved as entered,
the starting circle gives 1.427.

<!-- test: file=../lem/files/xslope_mult_min_KEY.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.377, tolerance=0.005 -->

### Changing the starting circle {#move-the-seed-and-the-answer-moves}

[LEM-3](lem03_layered_slope.md#guarding-against-local-minima) puts a starting
circle at the base of each layer, and this model's embankment has a mechanism of
its own. Open **Circles**, click **Remove all**, and paste a circle tangent to the
top of the foundation instead of the bottom of the clay:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 16.875 | 30 | Depth | 0 |

![The circles editor holding the embankment circle](images/lem10_studio_circles.png)

Click **OK**. Then click **Run LEM…**, set **Method** to `Spencer` and **Analysis**
to `Auto search`, and click **Run**. The **LEM · Search** tab shows the result:

![The search from the embankment circle](images/lem10_search_shallow.png){width=1000}

**FS = 1.299.** The gray arcs are the trial circles; the red critical circle is
the short mark high on the slope — 0.9 ft long, never more than 0.01 ft deep,
moving 0.3 lb/ft of sand.

That is a real limit, not an artifact: on a cohesionless face, the factor of
safety against an infinitely shallow slide is tan φ′ / tan β, which is
tan 30° / tan 23.96° = **1.299** for this 2.25:1 face. It is the minimum of this
model, but not a mechanism a design is checked against.

The answer changes with the starting circle. In
[LEM-3](lem03_layered_slope.md#guarding-against-local-minima) every start reached
the same surface; here two starts reach two mechanisms that share almost nothing.

### The surficial filter

**Ignore surficial (skin) failures** rejects any trial surface less than
**Min slip depth** below the ground. In **Run LEM…**, tick the box and set the
depth to `5`:

![The Run LEM dialog with the surficial filter on](images/lem10_studio_run_lem_filtered.png)

Click **Run**, then click the **LEM · Solution** tab. From the embankment seed, the
search now returns **1.456**, on a circle of radius 38.7 ft that stays inside the fill:

![Spencer on the filtered fill circle](images/lem10_solution_filter5.png){width=1000}

Only at 8 ft does the embankment seed reach 1.377. The filter sets which surfaces
are admissible; the starting circles set which of them the search examines.

### Searching from both circles at once {#which-answer-the-model-reports}

One search over both circles doesn't report both mechanisms. It refines only the
best-scoring circle's neighborhood, so with both circles on the sheet it follows
the deep one and returns **1.377**, in either row order. To find a competing
mechanism, run a search from each circle, as above, or use the grid search of
[Part B](#grid-search).

---

## Part B — The James Bay dike {#part-b-the-james-bay-dike}

Part B applies the same check to a real section,
[verification problem VP75](../verification/rocscience.md#vp75): a James Bay dike
from Duncan and Wright (2005, Fig. 7.16), in metric units. A granular fill
embankment (c′ = 0, φ′ = 30°) with a wide berm rests on three soft φ = 0 clays. A
circle that exits through the berm competes with a wider one that runs beneath it.

### Opening the model

Download [xslope_james_bay.xlsx](../lem/files/xslope_james_bay.xlsx) and open it
in Studio. It has one starting circle an engineer might reasonably place,
centered over the face and reaching mid-depth into the clays:

![The loaded dike](images/lem10_vp75_inputs.png){width=1000}

### Running the analysis

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with **Ignore surficial (skin) failures** on and
**Min slip depth** = `2` — the metric counterpart of Part A's 5 ft:

![The Run LEM dialog on the dike](images/lem10_jb_run_lem.png)

Click **Run**, then click the **LEM · Solution** tab:

![Spencer from the single mid-depth seed](images/lem10_vp75_single.png){width=1000}

**FS = 1.743**, with no warnings, on a circle that exits through the berm. The
berm is there to resist that mechanism, so a surface that passes beneath it also
needs checking.

<!-- test: file=../lem/files/xslope_james_bay.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.743, tolerance=0.005 -->

### Grid search

**Grid search (auto-seed the circular search)** sweeps a grid of circle centers
and tangent elevations, along with the starting circle, and refines the best of them. Click
**Run LEM…** and tick it:

![The Run LEM dialog with grid search on](images/lem10_jb_run_lem_grid.png)

Click **Run**, then click the **LEM · Solution** tab:

![Spencer with grid seeding](images/lem10_vp75_grid.png){width=1000}

**FS = 1.421**, on a wider circle that runs under the berm and daylights beyond
it — 18% below the single seed's answer, against Slide's 1.464 and Duncan &
Wright's published 1.45. The single seed missed by far more than the published
values differ, and reported nothing unusual. The full
**Generate starting circles…** set also finds 1.421 with the 2 m filter on.

<!-- test: file=../lem/files/xslope_james_bay.xlsx, type=circular_search, method=spencer, seed=grid, num_slices=40, expected_fs=1.421, tolerance=0.005 -->

---

## Conclusion

This tutorial covered:

- A section with two minima, where the starting circle decides which one the
  search finds.
- Rejecting shallow skin slides with **Min slip depth**.
- **Grid search**, which needs no starting circle.

**Where to go next:** [LEM-11](lem11_reliability.md) turns the factor of safety into
a probability of failure.

---

## Factor of safety by method

The table gives every method on the Part A file's starting circle, solved as
entered with no search:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.355 | 1.435 | 1.418 | 1.721 | 1.525 | 1.427 | 1.432 |

<!-- test: file=../lem/files/xslope_mult_min_KEY.xlsx, type=single_circle, num_slices=40, fs_oms=1.355, fs_bishop=1.435, fs_janbu=1.418, fs_corps=1.721, fs_lowe=1.525, fs_spencer=1.427, fs_mprice=1.432, tolerance=0.005 -->

Spencer's 1.427 is the value the starting circle gave before the search moved it.
On the same slices Morgenstern-Price agrees with Spencer to 0.3% and Bishop to
0.6%, Janbu is 0.6% lower and the Ordinary Method of Slices (OMS) 5.0% lower. Lowe
& Karafiath and the Corps of Engineers method come out 6.9% and 20.6% higher.
