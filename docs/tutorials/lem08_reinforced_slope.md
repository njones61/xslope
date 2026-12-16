---
title: "Tutorial LEM-8 — A Reinforced Slope (Geogrids)"
description: "Build a 24 ft sand fill held up by six layers of geogrid in XSLOPE — reinforcement lines with a tensile capacity and a pullout length at each end — then search it, measure how much the reinforcement raises the factor of safety over the same slope without it, and read where the critical surface meets the lines."
---

# Tutorial LEM-8 — A Reinforced Slope (Geogrids)

This tutorial features a 24 ft embankment of clean sand — c = 0, φ = 37° —
standing at 1.25:1 under a 240 psf surcharge. Sand alone cannot stand that steep at those numbers; six
layers of geogrid do, each 20 ft long, 4 ft apart vertically, developing 800
lb/ft of tension. The face is wrapped in a 2 ft band of cohesive fill, and the
bottom of the model is 10 ft below the toe. This is Example 5 from the
UTEXASED user manual, S. G. Wright's educational version of UTEXAS.

![A 24 ft sand embankment at 1.25:1 with a 2 ft cohesive band along the face, six geogrid layers 4 ft apart and 20 ft long developing their tension over 4 ft at each end, and a 240 psf surcharge across the crest](images/lem08_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~40 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model soil reinforcement: how to enter geogrid
layers with their tensile capacity and pullout lengths, how a support type sets
the way each force acts, and how to compare the reinforced slope with the
unreinforced one and read the force each crossing actually mobilizes.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">distributed load</span><span class="tg-pill">reinforcement lines</span><span class="tg-pill">capacity envelope</span><span class="tg-pill">pullout length</span><span class="tg-pill">support types</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_reinforce.xlsx](../lem/files/xslope_reinforce.xlsx)</div>
</div>

---

## The problem

The slope is 24 ft high at 1.25:1, with a 240 psf surcharge on the crest. The
reinforced fill, `base`, is clean sand with no cohesion (φ = 37°). `shell` is a 2 ft
band of cohesive fill along the face (c = 300 psf). It keeps the search off the face
itself: a c = 0 sand at 1.25:1 has endless shallow surfaces skimming the face, each
more critical than the mechanism the reinforcement is designed for.

Six geogrid layers, 4 ft apart, each start on the face and run 20 ft back into the
fill. Wherever a trial surface crosses a layer, the layer's tension acts on the sliding
mass at the crossing.

---

## Building the model

We start with **File → New** and work down the **Inputs** tree.

### 1. Materials

Click **Materials**. Under **Show parameters for:**, tick **LEM** and untick the
others. Click **Add material** twice and paste the two materials, starting at the
first `name` cell. Unit weights are pcf and cohesions psf. Neither soil has pore
pressure, so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `shell` | 130 |  | `mc` | 300 | 37 |
| `base` | 130 |  | `mc` | 0 | 37 |

The editor then looks like this:

![The materials editor on this problem's two soils](images/lem08_studio_materials.png){width=978}

Click **OK**.

### 2. Profile lines

Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
`-10`. Every point is on a 2 ft grid, so you can draw the lines or paste them:

1. Click **View…** on the preview's toolbar, and set **x min** to `-40`,
   **x max** to `110` and **y min** to `-15`.
2. Under **Snap**, tick **Grid** and set the step beside it to `2`.
3. For each line in turn, click **Add line** and set its **Material:**. Then click
   its points below, left to right, and press `Enter`, or paste its table into the
   blank row.

**Profile Line 1 — material 1 (`shell`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 30 | 24 |
| 32 | 24 |

**Profile Line 2 — material 2 (`base`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -30 | 0 |
| 2 | 0 |
| 32 | 24 |
| 100 | 24 |

Line 1 is the toe, the face, and 2 ft of crest. Line 2 runs 30 ft in front of the
toe, climbs the face 2 ft behind line 1, and continues along the crest. Here the
face band is selected:

![The profile lines editor on the face band](images/lem08_studio_profile.png)

Click **OK**.

### 3. The surcharge

Click **Distributed loads**, click **Add load**, and paste these two points into
the blank row, 240 psf from the crest break to the right-hand edge:

| X | Y | N |
| :---: | :---: | :---: |
| 30 | 24 | 240 |
| 100 | 24 | 240 |

Leave **Direction:** at
`Normal (perpendicular to the line)`, which on the level crest is straight down:

![The distributed-loads editor holding the crest surcharge](images/lem08_studio_dloads.png)

Click **OK**.

### 4. Reinforcement lines

Click **Reinforcement lines**. Under **Show parameters for:**, tick **LEM** and
untick the others, and click **Table view**. Then:

1. Paste the endpoint block, `Label` through `y2`, into the first cell. The rows
   come with it. Each line here starts on the face and runs 20 ft back into the fill,
   the lowest at the toe:

   | Label | x1 | y1 | x2 | y2 |
   | --- | :---: | :---: | :---: | :---: |
   | Line 1 | 0 | 0 | 20 | 0 |
   | Line 2 | 5 | 4 | 25 | 4 |
   | Line 3 | 10 | 8 | 30 | 8 |
   | Line 4 | 15 | 12 | 35 | 12 |
   | Line 5 | 20 | 16 | 40 | 16 |
   | Line 6 | 25 | 20 | 45 | 20 |

2. Set each row's **Type** to `geosynthetic`, which fills **Dir** and **Appl**.
3. Paste the capacity block into the first `Tmax` cell. It has the same eight values
   on every line:

   | Tmax | Lp1 | Lp2 | Adhesion | Delta | Tend1 | Tend2 | Spacing |
   | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |
   | 800 | 4 | 4 |  |  | 0 | 0 | 1 |

A Type sets **Dir** and **Appl**:

| Type | Dir | Appl |
| --- | --- | --- |
| Geosynthetic | Tangent | Active |
| Nail | Axial | Active |
| Tieback | Axial | Active |
| Anchor | Axial | Active |

**Dir** is the direction the force acts in. `Tangent` is flexible reinforcement,
like a geogrid, pulling along the slip surface; `Axial` is a stiff nail or tieback,
pulling along its own line. **Appl** says whether the force is divided by the
factor of safety: `Active` treats it as an allowable working load, `Passive` as a
nominal capacity. [Soil Reinforcement in LEM](../reinforcement/lem.md) derives both.

**Tmax** is the tensile capacity, 800 lb/ft, an allowable long-term strength.
**Lp1** and **Lp2** are the pullout lengths: the tension rises from zero at each end
to the full Tmax 4 ft in. With **Adhesion** and **Delta** blank, those lengths
apply. **Tend1** and **Tend2** are end anchorage, 0 for friction-only geogrids, and
**Spacing** stays at 1 because geogrid capacities are already per foot of slope.

The table view then looks like this:

![The reinforcement editor's table view on the six layers](images/lem08_studio_reinforcement_table.png)

**List view** shows one line at a time, with a preview of the lines on the
section:

![The reinforcement editor's list view on the first layer](images/lem08_studio_reinforcement.png){width=1400}

Click **OK**.

### 5. Starting circles

Click **Circles** and paste these two circles into the first cell, centered 40 ft
up, one above the toe and one above the middle of the face. The rows come with it:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 0 | 40 | Depth | 0 |
| 15 | 40 | Depth | -10 |

The editor then looks like this:

![The circles editor on the two starting circles](images/lem08_studio_circles.png)

Click **OK**.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem08_inputs.png){width=1000}

The six gray lines step up the face, the purple arrows are the surcharge, and the
dashed red arcs are the starting circles.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the reinforced model](images/lem08_studio_run_lem.png)

---

## Exploring the results

### What the search finds

When the search completes, the search-results plot shows the circles it tried in
gray and the critical circle in red:

![The circular search](images/lem08_search.png){width=1000}

**FS = 1.588**, on a circle centered at (−5.13, 46.65) with a radius of 46.93.
The solution plot draws that circle with the reinforcement it crosses:

![Spencer on the critical circle](images/lem08_solution.png){width=1000}

The surface daylights at the toe, cuts up through the reinforced block, and comes
out on the crest at x ≈ 36, short of the back of the top layer at x = 45. It weighs
29,333 lb/ft, and the reinforcement contributes 4,000 lb/ft of tension — five lines
at the full 800.

### Where the surface meets the lines

Studio lists the crossings in a table under the solution plot: where each line is
crossed, the tension available there, and what limits it
([Forces at the Crossings](../reinforcement/lem.md#forces-at-the-crossings)):

![The reinforcement forces at the crossings of the critical circle](images/lem08_crossings.png){width=533}

Every crossing lands more than 8 ft from the nearer end of its line, twice the 4 ft
it takes to develop the full capacity, so all five deliver 800 lb/ft. Line 2, for
example, runs from x = 5 to 25 and is crossed at x = 14.44, 9.44 ft from end 1.
Line 1, along the toe, lies entirely below the surface and is not crossed.

To see the pullout lengths at work, solve this same circle with other values. Open
**Circles** and paste the critical circle over the first row:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| -5.1309 | 46.6518 | Depth | -0.2803 |

Click **OK**. In **Run LEM…**, set **Analysis** to `Single surface` and run it
once as it stands: it returns the search's 1.588. With `Lp1` = `Lp2` = 0, fully
anchored, the answer stays **1.588**. At 10 ft, the five crossings fall inside
their development zones and mobilize 3,563 lb/ft between them rather than 4,000,
and the factor of safety drops to **1.541**. The table's last column then names
the end that limits each line.

Before going on, set `Lp1` and `Lp2` back to 4 on all six lines, put the first
circle back to `0`, `40`, `Depth`, `0`, and set **Analysis** back to
`Auto search`.

### Effect of the reinforcement {#what-the-reinforcement-is-worth}

Now take the six lines out and search again:

![Spencer on the unreinforced section](images/lem08_solution_bare.png){width=1000}

**FS = 1.168** against 1.588: the six layers raise the factor of safety by 36%,
and the mechanism changes with them. Without the lines the critical surface is a
thin sliver behind the face, 17,107 lb/ft of soil.

On the reinforced model's critical circle, solved as a `Single surface`, the
unreinforced section returns 1.244. The gap between that and 1.168 is the part of
the loss that comes from a worse mechanism becoming available, not from the
missing tension.

Put the six lines back with **Edit → Undo** before going on.

### Effect of the reinforcement length {#how-long-the-lines-have-to-be}

Re-cut all six layers to other lengths, holding each line's face end, and search
again. Every length gets its own search and its own critical circle:

| Line length (ft) | FS | Tension mobilized (lb/ft) | Lines crossed |
| :---: | :---: | :---: | :---: |
| 10 | 1.270 | 468 | 2 of 6 |
| 15 | 1.426 | 1,504 | 4 of 6 |
| 20 | 1.588 | 4,000 | 5 of 6 |
| 25 | 1.588 | 4,000 | 5 of 6 |
| 30 | 1.588 | 4,000 | 5 of 6 |
| 40 | 1.588 | 4,000 | 5 of 6 |

Beyond 20 ft the answer doesn't change: every crossing already lies at least
8.5 ft from the nearer end of its line, so `Tmax` limits the force, not the length.
At 40 ft the search returns the same circle:

![Spencer with 40 ft geogrids](images/lem08_solution_long.png){width=1000}

At 10 ft the critical surface passes behind most of the lines:

![Spencer on the same section with 10 ft geogrids](images/lem08_solution_short.png){width=1000}

Only two lines are crossed, both within 1.5 ft of a tip, where they mobilize 174
and 294 lb/ft instead of 800. At 1.270 the section is barely better than the
unreinforced 1.168. Only between 10 and 20 ft does added length change the answer.

### Effect of Dir and Appl {#what-dir-and-appl-change}

With all six lines set to `Axial`, the search returns **1.606**: the horizontal
geogrids pull along their own axis rather than the slip surface, adding normal
force, and so friction, on the slice bases. With `Passive` instead, so the 800 lb/ft
is divided by the factor of safety, the search returns **1.453**. Neither is a
correction to the other: they are two conventions, which is why each Type sets
them together.

<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=circular_search, num_slices=40, fs_oms=1.282, fs_bishop=1.476, fs_janbu=1.420, fs_spencer=1.471, fs_corps=1.486, fs_lowe=1.478, fs_mprice=1.471 -->
<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=mp_spencer -->
<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=roundtrip -->

---

## Conclusion

This tutorial covered:

- Reinforcement entered as lines, with a tensile capacity applied wherever a
  surface crosses one.
- The capacity envelope: pullout lengths taper the tension toward the ends.
- The **Type** presets, which set **Dir** and **Appl**.
- The reinforced search against the unreinforced one: a different factor of
  safety and a different mechanism.
- Where added length stops mattering: once every crossing clears its pullout
  length, `Tmax` governs.

**Where to go next:** in [LEM-9](lem09_tieback_wall.md) we build the other
reinforced problem — a tieback wall, where the support is discrete and stiff
rather than continuous and flexible, and the Type preset that describes it
changes both **Dir** and **Appl**. In [FEM-2](fem02_reinforcement.md) we run
this same model through the finite element engine, where each line is meshed
into bar elements that carry an axial stiffness and develop their force from the
movement of the soil around them. The [tutorials index](index.md) lists the
series.
[Soil Reinforcement in LEM](../reinforcement/lem.md) derives the capacity
envelope and the per-method equations the force enters, and
[Piles and Concrete Piers](../piles/lem.md) is the other support family — where
shear and bending govern rather than tension.

---

## Factor of safety by method {#what-the-other-methods-say}

The table gives each method's own search:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.482 | 1.595 | 1.526 | 1.609 | 1.597 | 1.588 | 1.588 |

<!-- test: file=../lem/files/xslope_reinforce.xlsx, type=circular_search, num_slices=40, fs_oms=1.482, fs_bishop=1.595, fs_janbu=1.526, fs_corps=1.609, fs_lowe=1.597, fs_spencer=1.588, fs_mprice=1.588, tolerance=0.005 -->

Spencer and Morgenstern-Price land on the same circle at 1.588 and are the ones to
report. The Ordinary Method of Slices (OMS) neglects the interslice forces and comes
out 7% low, and Janbu's corrected method 4% low. UTEXASED's published Example 5
gives 1.646 by Spencer's method on a circle centered at (3.2, 42.0) with a radius of
43.4; XSLOPE gives 1.647 on that circle, and its search finds the lower 1.588.

<!-- test: file=../lem/files/xslope_reinforce.xlsx, type=single_circle, circle_xo=3.2, circle_yo=42.0, circle_r=43.4, method=spencer, num_slices=40, expected_fs=1.647, tolerance=0.005 -->
