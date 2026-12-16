---
title: "Tutorial LEM-4 — Water in the Slope"
description: "Build a three-layer slope with a piezometric line in XSLOPE, search it for the critical circle, and measure how much the water lowers the factor of safety on that circle: pore pressure on the slice bases, the γ/γsat unit-weight split, and the r_u alternative."
---

# Tutorial LEM-4 — Water in the Slope

A 44 ft slope in three soil layers, with a piezometric line falling from
elevation 80 behind the crest to the toe. Every strength here is an **effective
stress** strength — a c′ and a φ′ — so each one depends on the pore pressure on
the failure surface: on the critical circle the factor of safety is **1.671 with
the pore pressures switched off and 1.305 with them on.**

![The slope: 44 ft in three soils on a rigid base, with the piezometric line falling from behind the crest to the toe](images/lem04_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~35 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to put water in a slope model: how to define a
piezometric line and the pore pressure it produces on every slice base, what the
two unit-weight columns do, and when to reach for the r<sub>u</sub> alternative.
</div>
<p><span class="tg-pill">three materials</span><span class="tg-pill">piezometric line</span><span class="tg-pill">effective stress</span><span class="tg-pill">saturated unit weight</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_method_slices_problem.xlsx](../lem/files/xslope_method_slices_problem.xlsx)</div>
</div>

---

## The problem

**Materials** — three Mohr-Coulomb (`mc`) soils, listed top down, each an
effective-stress strength with its pore pressure from the piezometric line. Each states **two** unit
weights: γ, what the soil weighs above the water table, and γsat, what it
weighs below it.

Unit weights are pcf, cohesions psf and φ′ degrees, and the row order is the Mat
ID. The columns none of the three soils use are left empty:

| name | γ | γsat | option | c | φ | c/p | r-elev | d | psi | t_cut | E | ν | u |
| --- | :---: | :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `soil 1` | 125 | 130 | `mc` | 400 | 30 |  |  |  |  |  |  |  | `piezo` |
| `soil 2` | 122 | 127 | `mc` | 600 | 28 |  |  |  |  |  |  |  | `piezo` |
| `soil 3` | 115 | 118 | `mc` | 900 | 12 |  |  |  |  |  |  |  | `piezo` |

**c** and **φ** are the effective-stress strengths c′ and φ′, because **u** reads
the piezometric line.

The third soil — the drawing's **soil 3 (foundation)** — is the one to watch: a soft
clay, φ′ = 12°, carrying almost all of its strength as cohesion. It is weaker
than the two layers above it, and it is where the critical surface goes.

**Geometry** — entered as profile lines, one per material and each the top of
its layer (the faster of the two geometry inputs for layered ground; polygons
are the other), with the maximum depth at `0`, the elevation of the rigid base.
Each table is one vertex per row.

**Profile Line 1 — material 1 (`soil 1`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 84 |
| 150 | 84 |
| 174.7 | 64 |

**Profile Line 2 — material 2 (`soil 2`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 64 |
| 174.7 | 64 |
| 204.3 | 40 |

**Profile Line 3 — material 3 (`soil 3`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 40 |
| 320 | 40 |

The ground surface is the top edge of the section the three lines make
together: level crest at 84, a face falling through the break at (174.7, 64)
to the toe at (204.3, 40), then flat ground at 40 running out to x = 320. By
the [top-of-a-layer rule](lem03_layered_slope.md#the-problem), lines 2 and 3
are the contacts — soil 1 is 20 ft thick, soil 2 is 24 ft, and soil 3 runs 40
ft down to the base.

**Water** — a piezometric line of eight points, spanning the full section:

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 80 |
| 75 | 79 |
| 112 | 76 |
| 140 | 70 |
| 170 | 61 |
| 189.5 | 52 |
| 204.3 | 40 |
| 320 | 40 |

It starts 4 ft below the crest, steepens as it approaches the face, and comes
down to the toe — from x = 189.5 on, it lies *on* the lower face and the flat
ground beyond it. That stretch is where the water reaches the surface.

**The starting circle** — one seed for the search to begin from; the surface
this page measures is the one the search finds, not this one:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 195 | 150 | Depth | 18.1 |

The section and this circle come from two exercises in
[CE 544](https://byu-ce544.readthedocs.io/en/latest/), Seepage and Slope Stability
Analysis, a graduate course at Brigham Young University — the
[Ordinary Method of Slices exercise](https://byu-ce544.readthedocs.io/en/latest/unit2/02_limiteq1/limiteq1_class/)
and the
[Bishop's Simplified Method exercise](https://byu-ce544.readthedocs.io/en/latest/unit2/03_limiteq2/limiteq2_class/)
— which solve the method of slices on this one circle in a spreadsheet, with
material properties different from the ones above.

---

## Building the model

We start with **File → New** and work down the **Inputs** tree. None of this
model's points sit on a grid, so each table is pasted rather than drawn.

### 1. Materials

Click **Materials**. Under **Show parameters for:**, tick **LEM** and **FEM**. The
table above includes the empty `t_cut`, `E` and `ν` columns, which the editor
shows only with **FEM** ticked, so the table pastes as one block. Click
**Add material** three times and paste the three soils, starting at the first
`name` cell:

![The materials editor on this problem's three soils](images/lem04_studio_materials.png){width=1195}

Click **OK**.

### 2. Profile lines

Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
`0`. Then, for each of the three lines in turn:

1. Click **Add line**. **Material:** reads the next soil.
2. Paste the line's points from its table above into the blank row.

The preview draws the three lines stacked down the section:

![The profile lines editor with the three lines](images/lem04_studio_profile.png)

Click **OK**.

### 3. The piezometric line

Click **Piezometric lines**. The water table goes on **Line 1**, and
**Line 2 (rapid drawdown)** stays empty. Leave **Type** at `piezo`: the pore
pressure below the line is then the full static head, γw times the depth below
the line. Paste the eight points from the table above into the blank row:

![The piezometric-lines editor holding the water table](images/lem04_studio_piezo.png)

The points should fall smoothly from 80 at the left edge to 40 at the toe. Click
**OK**.

### 4. The starting circle

Click **Circles**, click **Add circle**, and paste the circle from the table
above into the new row. The preview draws it bottoming out 21.9 ft below the toe:

![The circles editor on this problem's one starting circle](images/lem04_studio_circles.png)

Click **OK**.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem04_inputs.png){width=1000}

The three profile lines are drawn in their materials' colors, the heavy blue
line is the piezometric line — note it merging with the ground surface from
the lower face outward — and the red dashed arc is the circle, its center at
(195, 150) above the frame.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the wet model](images/lem04_studio_run_lem.png)


---

## Exploring the results

### What the search finds

When the search completes, the search-results plot shows every circle it tried and
the critical one in red:

![The circular search](images/lem04_search.png){width=1000}

**FS = 1.305**, and the critical circle is not the one we entered: the search
settled on a deep circle through the soft foundation clay — **Xo = 182.37,
Yo = 90.37, Depth = 27.04** — entering the crest well behind the shoulder and
exiting past the toe, with most of its base in soil 3. That is to be expected:
soil 3 is the weakest soil in the section, and circles that stay
above it come back around 1.37 or higher.

<!-- test: file=../lem/files/xslope_method_slices_problem.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.305, tolerance=0.005 -->

### Holding the circle still {#holding-the-circle-still}

The rest of this page measures how much the water lowers the factor of safety.
To change only that one variable, we put the circle the search found into the
model and stop searching.

The search prints the circle it found in the **Log** pane, as
`at (x=182.37, y=90.37, depth=27.04)`:

1. Click **Circles** and set the row to **Xo** `182.37`, **Yo** `90.37` and
   **Depth** `27.04`. Click **OK**.
2. Click **Run LEM…** with **Analysis** = `Single surface`, which solves the
   circle as entered:

![Spencer on the held circle, wet](images/lem04_solution_wet.png){width=1000}

**FS = 1.305** — the search's answer, reproduced on the fixed circle. The blue bars on the slice bases are the legend's **Pore Pressure (u)**,
and on 37 of the 40 slice bases they are not zero. Each one is the piezometric
reading — u = γ<sub>w</sub> × the vertical distance from the base to the line
— and the largest, **2061 psf at x = 163.5**, is a base sitting 33.03 ft below
the line (62.4 × 33.03). The first three slices read zero: the circle enters the
crest at elevation 84, and their bases, down to elevation 75.7, are still above
the line, which runs at about elevation 74 there.

### Effect of the pore pressure {#what-the-water-costs}

Now we take the water out of the strength calculation, and leave everything else
as it is:

1. Click **Materials** and set each row's **u** to `none`. Click **OK**.
2. Run the single surface again:

![Spencer on the held circle, dry](images/lem04_solution_dry.png){width=1000}

**FS = 1.671.** On the same circle, the pore pressure costs **22% of the factor
of safety**. The strength on each base is τ = c′ + (σ − u) tan φ′, so the water
removes only frictional strength: Σ u Δℓ tan φ′ over the slices is
**47,050 lb/ft**.

The other methods on both states:

| | OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| u = `none` | 1.514 | 1.698 | 1.650 | 2.070 | 1.809 | 1.671 | 1.674 |
| Piezometric line | 1.128 | 1.330 | 1.281 | 1.677 | 1.422 | 1.305 | 1.307 |

Every method drops. The Ordinary Method of Slices (OMS) falls furthest behind
Spencer, from 9% under it dry to 14% under it wet. It subtracts the full u·Δℓ from a normal force
computed from the weight alone, which removes too much normal force under high
pore pressure.

The held circle isolates the water's effect, but it is not the dry slope's
critical circle. With every **u** still `none`, run **Auto search**: the dry
critical circle is shallower, at FS = 1.658.

Set each **u** back to `piezo` before going on.

### The two unit-weight columns {#the-two-unit-weight-columns}

Each material has two unit weights: **γ** is the total unit weight above the
water table, and **γsat** the total unit weight below it, with the voids full.
XSLOPE splits each slice at the piezometric line, γ above and γsat below. With
**γsat** blank, it uses **γ** throughout.

To see the split's effect, clear the three **γsat** values in **Materials** and
run the held circle again:

| | ΣW (lb/ft) | FS (Spencer) |
| --- | :---: | :---: |
| γ only (γsat blank) | 346,387 | 1.315 |
| γ above the line, γsat below | 355,845 | 1.305 |

Without γsat, the sliding mass is 2.7% lighter and the factor of safety 0.8%
higher. The pore pressure doesn't change: it comes from the line, not from what
the soil weighs.

γsat is a total unit weight, not a buoyant one. A γsat entered as γ − 62.4
counts the water twice: the slices weigh too little, and the pore pressure is
still subtracted.

Click **Edit → Undo** to put them back before going on.

### r_u — a pore pressure without a line {#r_u-a-pore-pressure-without-a-line}

The **u** column has two more settings. `seep` reads pore pressures from a
finite element seepage solution (see the
[seepage documentation](../seep/overview.md)). `ru` needs no line:
u = r<sub>u</sub> × σ<sub>v</sub> on each slice base, where σ<sub>v</sub> is the
vertical stress from the soil above and r<sub>u</sub> is the value in the **ru**
column. It is the classic chart parameter, useful as a quick estimate when no
line has been drawn. A piezometric line is the better input when you have one,
because its pore pressure doesn't depend on the soil's weight.

---

## Conclusion

This tutorial covered:

- A piezometric line as the model's water table — one polyline, read by every
  material whose `u` option is `piezo`.
- The search finding the deep mechanism a wet foundation really has.
- Effective stress: pore pressure lowers the factor of safety through friction
  alone — by about a fifth here.
- The two unit-weight columns, γ above the water table and γsat below — both
  *total* unit weights, never buoyant.
- r<sub>u</sub> as the chart-era alternative: pore pressure from vertical
  stress, no line required.

**Where to go next:** [Tutorial LEM-5](lem05_weak_layer_noncircular.md) has you
define the failure surface yourself — a 2 ft seam of soft clay no circle can
follow, entered as a table of vertices and searched from there.
The [seepage documentation](../seep/overview.md) replaces the hand-drawn line
with a computed flow field — the `seep` option of the `u` column, which this page
does not use.

---

## Factor of safety by method

The two tables give every method on the starting circle entered above and each
method's own search.

**On the starting circle**, solved as a single surface with no search:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.311 | 1.476 | 1.470 | 1.643 | 1.524 | 1.462 | 1.464 |

<!-- test: file=../lem/files/xslope_method_slices_problem.xlsx, type=single_circle, num_slices=40, fs_oms=1.311, fs_bishop=1.476, fs_janbu=1.470, fs_corps=1.643, fs_lowe=1.524, fs_spencer=1.462, fs_mprice=1.464 -->

Spencer gives 1.462 on this circle, against the 1.305 its search reaches. On the
same slices Spencer and Morgenstern-Price agree to 0.2% and Bishop sits 0.9% above
them; the Ordinary Method of Slices (OMS) comes out 10.3% below and the Corps of
Engineers method 12.4% above.

**Each method's own search**, run on
[xslope_method_slices_problem2.xlsx](../lem/files/xslope_method_slices_problem2.xlsx),
which is this model with three starting circles spread across the section in place
of the one above:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.097 | 1.329 | 1.272 | 1.438 | 1.379 | 1.305 | 1.306 |

<!-- test: file=../lem/files/xslope_method_slices_problem2.xlsx, type=circular_search, num_slices=40, fs_oms=1.097, fs_bishop=1.329, fs_janbu=1.272, fs_corps=1.438, fs_lowe=1.379, fs_spencer=1.305, fs_mprice=1.306 -->

Spencer's search returns the same 1.305 as the search from the single circle, and
Morgenstern-Price's 1.306 agrees with it. Bishop sits 1.9% above Spencer. Of the
force-equilibrium procedures, Janbu comes out 2.5% below Spencer, Lowe & Karafiath
5.7% above and the Corps of Engineers 10.2% above, and OMS is the lowest of the
seven at 1.097, 16.0% below Spencer.
