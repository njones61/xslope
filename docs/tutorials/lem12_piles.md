---
title: "Tutorial LEM-12 — Piles"
description: "A 20 ft clay slope stabilized by two rows of drilled shafts in XSLOPE: the pile force left blank so Ito & Matsui computes it from the diameter and the spacing at every trial surface, the moment capacity that caps it, the effect of the spacing, and the shallow surface that slides over the pile row."
---

# Tutorial LEM-12 — Piles

This tutorial shows how to model stabilizing piles in a limit equilibrium
analysis. The example is a 20 ft slope in medium-stiff clay that stands at a
factor of safety of 1.149 on its own; two rows of 2 ft drilled shafts
through the face bring it to 1.845. The pile force is not entered anywhere
in the model. XSLOPE computes it instead — the lateral force the soil can
push onto each pile, from the pile diameter and the center-to-center
spacing, by the Ito & Matsui (1975) method — and recomputes it for every
trial surface the search tries. This is the second of
the two ways XSLOPE models a pile: in the tieback wall tutorial
([LEM-9](lem09_tieback_wall.md)) we entered the soldier pile the other way,
with the force stated directly, and here we compare the two routes.

![A 20 ft slope stabilized by two rows of piles](images/lem12_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Open &amp; explore</span><p>~25 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model stabilizing piles: how XSLOPE computes the
lateral force by Ito & Matsui, what pile spacing and structural capacity do to
it, and how to check for the shallow surface that bypasses the row.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">piles</span><span class="tg-pill">Ito &amp; Matsui</span><span class="tg-pill">pile spacing</span><span class="tg-pill">structural capacity</span><span class="tg-pill">specified pile force</span><span class="tg-pill">circular search</span><span class="tg-pill">grid seeding</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_piles.xlsx](../lem/files/xslope_piles.xlsx)</div>
</div>

---

## The slope

A simple slope, so the effects on this page come from the piles: one medium-stiff
clay (γ = 120 pcf, c = 200 psf, φ = 20°, no water) over a rigid base 10 ft below
the toe. The face rises 20 ft at 1:1 from (0, 0) to (20, 20).

Two rows of drilled shafts, 2 ft in diameter at 6 ft centers, stand vertically
through the face down to the rigid base: the upper row at x = 10, the lower at
x = 5. The section models each row per foot of slope.

### Opening the model

Download [xslope_piles.xlsx](../lem/files/xslope_piles.xlsx) and open it in
Studio. The Inputs plot draws the section, the starting circle, and the two pile
rows as green bars:

![The loaded model](images/lem12_inputs.png){width=1000}

The bars have no force label, because on this model the force is computed.

### The pile rows

Click **Piles**. Under **Show parameters for:**, tick **LEM** and untick the
others, and click **Table view**:

![The two pile rows as entered in the file](images/lem12_studio_piles_table.png)

Each row of the sheet describes one pile row. The columns after the
endpoints control how the pile force is computed, limited, and applied:

| Label | x1 | y1 | x2 | y2 | H | Appl | D | S | Vcap | Mcap |
| --- | :---: | :---: | :---: | :---: | :---: | --- | :---: | :---: | :---: | :---: |
| `lower row` | 5 | 5 | 5 | -10 | | active | 2 | 6 | 46000 | 60000 |
| `upper row` | 10 | 10 | 10 | -10 | | active | 2 | 6 | 46000 | 60000 |

**H is empty on both rows.** `H` is the pile force per foot of slope. Left blank,
with a diameter `D` and a spacing `S`, it is computed by the Ito & Matsui method;
a number in `H` is used as given. The force acts perpendicular to the pile, here
horizontal. `Appl` = `active` applies it as it stands; `passive` would divide it
by the factor of safety.

**Vcap and Mcap are per shaft**, not per foot of slope: 46,000 lb of shear and
60,000 ft·lb of moment capacity, for a 2 ft reinforced concrete section. They cap
whatever the soil calculation produces, and here they control the result.

**List view** shows one pile row at a time, as a form in four groups —
**Identity**, **Geometry**, **Capacity / design**, **Behavior** — beside a preview
of the piles on the section. The capacity fields are labeled
**Vcap (per element, lb)** and **Mcap (per element, lb·ft)**:

![The piles editor on the lower row](images/lem12_studio_piles.png){width=1400}

---

## Running the analysis

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the loaded model](images/lem12_studio_run_lem.png)

Click **Run**. The circle in the file runs along the rigid base and gives 2.645;
the search settles on a smaller circle whose lowest point is 4.94 ft above the
base, at 1.845. Where the surface crosses each pile row sets the force the row
provides:

![The Spencer search with the pile rows in place](images/lem12_search.png){width=1000}

<!-- test: file=../lem/files/xslope_piles.xlsx, type=single_circle, circle_index=0, method=spencer, num_slices=40, expected_fs=2.645, tolerance=0.005 -->

**FS = 1.845**, on a circle centered at (3.79, 27.05) with a radius of 32.11,
tangent at elevation −5.06. Click the **LEM · Solution** tab, which marks the two points
where it cuts the piles:

![Spencer on the surface the search found](images/lem12_solution.png){width=1000}

The surface enters 13.5 ft out in front of the toe, exits 15.1 ft behind the crest
and carries 62,436 lb/ft of clay on 61.59 ft of base. It crosses the piles at
elevation −5.02 on the lower shaft and −4.44 on the upper one — 10.02 ft and
14.44 ft of soil above the surface at each pile.

The Log pane prints one line per pile row, from the soil force through the
capacity that governs it to the force each row applies:

```text
Critical FS = 1.845
Sliding mass = 62,436.4 lb/ft over 61.59 ft of failure surface
Pile row 'lower row': Ito & Matsui soil force = 43,843 lb per pile; bending governs (Mcap/Lm, Lm = 3.92) -> 15,307 lb per pile = 2,551.2 lb/ft applied
Pile row 'upper row': Ito & Matsui soil force = 81,370 lb per pile; bending governs (Mcap/Lm, Lm = 5.46) -> 10,987 lb per pile = 1,831.2 lb/ft applied
Total pile resistance = 4,382.5 lb/ft
```

The sections below explain those lines.

### Contribution of each pile row {#what-the-two-rows-are-worth}

To see what the piles contribute, take them out and search again:

1. Click **Piles**, click **Table view**, select both rows, click **Remove pile**,
   and click **OK**.
2. Click **Run LEM…**, set **Analysis** to `Auto search`, and click **Run**.
3. Click the **LEM · Solution** tab:

![Spencer on the same slope with no piles](images/lem12_solution_nopiles.png){width=1000}

**FS = 1.149** on a shallower circle from the toe, tangent at elevation −0.04,
moving 21,514 lb/ft against the 62,436 with the piles. The piles raise the factor
of safety by 0.70 and push the critical surface deeper.

To separate the two rows, fix the surface: on the critical circle with both rows,
solved alone, we remove each row on its own:

| Piles present | Spencer FS |
| --- | :---: |
| Neither | 1.482 |
| Lower row only | 1.677 |
| Upper row only | 1.615 |
| Both | 1.845 |

The lower row contributes slightly more on this surface, though it is the
shallower: its crossing sits nearer the toe, where the base is flatter.

Put both rows back with **Edit → Undo** before going on.

---

## How the force is computed

Ito & Matsui treat the soil between two piles as squeezing plastically through the
gap. The pressure at depth z is p(z) = c·A₁ + γz·A₂, with arching coefficients that
depend on φ and on the spacing S against the gap S − D. Here they are
**A₁ = 7.569 ft** and **A₂ = 4.755 ft**.

The force on one pile is that pressure integrated from the ground down to the
failure surface, so it is recomputed for every trial surface. On the critical
surface above:

| | Lower row | Upper row |
| --- | :---: | :---: |
| Depth to the surface, z<sub>f</sub> (ft) | 10.02 | 14.44 |
| Soil force per pile, F<sub>pile</sub> (lb) | 43,843 | 81,370 |
| Soil force per foot of slope, F<sub>pile</sub>/S (lb/ft) | 7,307.2 | 13,561.7 |

The upper row has 44% more soil above the surface and develops 86% more force per
shaft. [Piles and Concrete Piers](../piles/lem.md#ito-matsui-1975-theory) gives
the derivation. The method applies for S/D between about **2 and 8**; this model's
S/D = 3 is in the middle. These are the forces the soil can deliver; the run
applied far less, because of the shafts' structural capacity.

---

## Effect of the structural capacity {#what-the-structural-capacity-does}

The force used is the least of the soil force, the shear capacity `Vcap`, and the
force the moment capacity allows, M<sub>cap</sub>/L<sub>m</sub>, where L<sub>m</sub>
is the arm from the pressure's centroid down to the failure surface. On the
critical surface, bending governs both shafts:

| | Lower row | Upper row |
| --- | :---: | :---: |
| Soil force per pile (lb) | 43,843 | 81,370 |
| Shear limit, V<sub>cap</sub> (lb) | 46,000 | 46,000 |
| Moment arm, L<sub>m</sub> (ft) | 3.92 | 5.46 |
| Bending limit, M<sub>cap</sub>/L<sub>m</sub> (lb) | 15,307 | 10,987 |
| Force used, per pile (lb) | 15,307 | 10,987 |
| Force used, per foot of slope (lb/ft) | 2,551.2 | 1,831.2 |

The caps cut the delivered force by 65% and 86%. The deeper upper pile delivers
*less*, because its pressure centroid sits higher and the same moment capacity
gives a smaller force at a longer arm. To see how much the caps matter, here is the same circle solved with only the two
capacity cells changing:

| Capacities given | ΣH (lb/ft) | Spencer FS |
| --- | :---: | :---: |
| Vcap and Mcap (as shipped) | 4,382.5 | 1.845 |
| Mcap only | 4,382.5 | 1.845 |
| Vcap only | 14,973.8 | 4.172 |
| Neither | 20,868.8 | 12.143 |

The moment capacity alone limits the force. Without the caps the factor of safety
would be 12.143, which would need the shafts to carry several times the moment
their sections can.

---

## Effect of pile spacing {#what-the-spacing-is-worth}

The spacing is the main variable a designer adjusts. Closer piles don't share a
fixed load: the Ito & Matsui force is the most the soil can press onto a pile
before squeezing through the gap, and a narrower gap makes that harder. At 3 ft,
one pile carries 187,205 lb, more than four times what it carries at 6 ft. Per
foot of slope the force is the per-pile force divided by the spacing, so closing
the spacing from 6 ft to 3 ft raises it 8.5-fold.

Widening the spacing to 12 ft is one cell on each row — **S** from `6` to `12`,
with **H** still blank so the force is recomputed at the new spacing:

![The piles editor at 12 ft spacing](images/lem12_studio_piles_spacing.png)

This sweep holds the search's critical circle fixed, with nothing changing but S
and D at 2 ft. The soil force is per pile, lower row then upper row; ΣH is what
survives the capacities and reaches the slices:

| S (ft) | S/D | A₁ (ft) | A₂ (ft) | Soil force per pile (lb) | ΣH used (lb/ft) | Spencer FS |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 3 | 1.5 | 41.709 | 17.181 | 187,205 / 335,487 | 8,414.9 | 2.359 |
| 4 | 2.0 | 15.184 | 7.526 | 75,818 / 138,047 | 6,427.4 | 2.076 |
| 5 | 2.5 | 9.792 | 5.564 | 53,179 / 97,918 | 5,209.8 | 1.932 |
| 6 | 3.0 | 7.569 | 4.755 | 43,843 / 81,370 | 4,382.5 | 1.845 |
| 8 | 4.0 | 5.621 | 4.046 | 35,660 / 66,865 | 3,327.6 | 1.743 |
| 10 | 5.0 | 4.741 | 3.725 | 31,965 / 60,315 | 2,682.6 | 1.686 |
| 12 | 6.0 | 4.241 | 3.544 | 29,867 / 56,597 | 2,247.1 | 1.650 |
| 16 | 8.0 | 3.695 | 3.345 | 27,575 / 52,534 | 1,696.5 | 1.606 |

The force per foot falls from 8,414.9 lb/ft to 1,696.5 as the gap opens. The top
row, S/D = 1.5, is below the method's range: the row acts more like a wall, which
is modeled with its force stated directly, as in
[LEM-9](lem09_tieback_wall.md#the-problem). At 3 ft spacing, the **Model checks**
panel warns that S/D is below the applicable range.

Now search at 12 ft: click **Run LEM…**, set **Analysis** to `Auto search`, click
**Run**, and click the **LEM · Solution** tab. The search finds a different critical
surface:

![Spencer at 12 ft spacing](images/lem12_solution_wide.png){width=1000}

**FS = 1.410**, and the surface is not the deep one the table's 1.650 was measured
on: it leaves the toe, reaches 9.7 ft deep, exits 7.7 ft behind the crest, and
carries 19,343 lb/ft against the deep surface's 62,436. At 6 ft spacing the rows
held this shallower surface above 1.845; at 12 ft they don't, and it governs. So
the fixed-surface sweep shows only the trend, and any spacing being considered
needs its own search. [VP106](../verification/rocscience.md#vp106) runs this sweep
on a published case.

Set **S** back to `6` on both rows before going on.

---

## Entering the pile force directly {#giving-the-force-yourself}

A pile's force can also be stated outright, as for the soldier pile in
[LEM-9](lem09_tieback_wall.md#the-problem): from a p-y analysis, a structural
check, or a chart. A number in **H** turns the Ito & Matsui calculation off for
that row. As a test, enter the forces the run computed, the two values the report
printed:

| H |
| :---: |
| 2551.2 |
| 1831.2 |

![The piles editor with the force stated on both rows](images/lem12_studio_piles_h.png)

On the search's critical circle, solved alone, both give 1.845: a stated force
and a computed one enter the equations the same way. They differ when the surface moves. Click **Run LEM…**, set **Analysis** to
`Auto search`, and click **Run** to search with the stated forces. Click the
**LEM · Solution** tab to see the result:

![Spencer with the force stated instead of computed](images/lem12_solution_statedh.png){width=1000}

**FS = 1.755**, on a shallower circle from the toe — tangent at elevation −0.04,
14.4 ft below the ground at its deepest, carrying 32,812 lb/ft. Solved on that
circle alone, the two ways of entering the pile no longer agree:

| Surface | Computed (H blank) | Stated (2,551.2 / 1,831.2) | No piles |
| --- | :---: | :---: | :---: |
| The auto search's critical circle | 1.845 | 1.845 | 1.482 |
| The shallower circle above | 1.896 | 1.755 | 1.213 |

With Ito & Matsui, every trial surface gets its own force. On this shallow circle
the computed path develops **5,174.0 lb/ft**, while the stated numbers remain at
the 4,382.4 that was right for the deep circle. A stated force is correct only for
the surface it came from ([VP54](../verification/rocscience.md#vp54)).

Leave `H` blank for a row of vertical shafts with a known diameter and spacing in
the method's range. State `H` when a better source gives it (a p-y analysis, a
load test, a wall's rating), for a wall or a battered pile, or to reproduce a
published model. Then check that the surface the search returns matches the one
the force was derived for.

---

## Looking above the pile row

Every search so far started from the file's circle, which reaches the rigid base.
**Grid search (auto-seed the circular search)** sweeps the section without it
([LEM-10](lem10_global_minimum.md#grid-search)). Click **Run LEM…** and tick it:

![The Run LEM dialog with grid search on](images/lem12_studio_run_lem_grid.png)

Click **Run**, then click the **LEM · Solution** tab:

![Spencer with grid seeding](images/lem12_solution_bypass.png){width=1000}

**FS = 1.703**, below the 1.845 the seeded search reported, on a surface that never
engages the piles. It daylights at (10.00, 10.00), the head of the upper shaft,
runs back to the crest at x = 24.3, and is 6.5 ft deep, moving 6,867 lb/ft. The
depth of soil above the surface at the piles is zero, so the Log reports
**0.0 lb/ft** from the pile rows.

The piles resist the deep mechanism, which makes this shallow one critical. It is
not an artifact: tick **Ignore surficial (skin) failures**, which enables the
**Min slip depth** box below it, and 5 ft there leaves the answer unchanged; the
slope without piles returns 1.149 from the file's circle and 1.150 from the grid.
Raising the pile heads, extending the row upslope, or adding a row above the crest
are the design answers, each searched again from a grid.

---

## Conclusion

This tutorial covered:

- A pile row whose force Ito & Matsui computes for each trial surface.
- The structural capacities that cap that force.
- How pile spacing changes the force and the critical surface.
- A stated force, right only for the surface it came from.

**Where to go next:** [LEM-13](lem13_rock_slope.md) analyzes a rock slope.
[Piles and Concrete Piers](../piles/lem.md) derives the equations.

---

## Factor of safety by method

The table gives each method's own search on the model with both pile rows, each
started from the file's circle:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.634 | 1.854 | 1.692 | 1.881 | 1.975 | 1.845 | 1.845 |

<!-- test: file=../lem/files/xslope_piles.xlsx, type=circular_search, num_slices=40, fs_oms=1.634, fs_bishop=1.854, fs_janbu=1.692, fs_corps=1.881, fs_lowe=1.975, fs_spencer=1.845, fs_mprice=1.845 -->

Morgenstern-Price agrees with Spencer to within 0.001, and Bishop sits 0.5%
above it. The Corps of Engineers method and Lowe & Karafiath come out 2.0% and
7.0% above Spencer, and Janbu and the Ordinary Method of Slices (OMS) 8.3% and
11.4% below it. The grid search in
[Looking above the pile row](#looking-above-the-pile-row) finds Spencer a lower
surface, at 1.703, that slides over the top of the piles.
