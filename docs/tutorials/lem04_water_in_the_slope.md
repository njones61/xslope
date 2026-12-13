---
title: "Tutorial LEM-4 — Water in the Slope"
description: "Build a three-layer slope with a piezometric line in XSLOPE, search it for the critical circle, and measure how much the water lowers the factor of safety on that circle: pore pressure on the slice bases, the γ/γ_sat unit-weight split, and the r_u alternative."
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
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>~10 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>~35 min</p></div>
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
weights: γ, what the soil weighs above the water table, and γ_sat, what it
weighs below it.

Unit weights are pcf, cohesions psf and φ′ degrees, and the row order is the Mat
ID. The columns none of the three soils use are left empty below; a blank cell
and the `0` the worksheet figure further down shows both reach the solver as
zero:

| name | γ | γsat | option | c | φ | c/p | r-elev | d | psi | t_cut | E | ν | u |
| --- | :---: | :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `soil 1` | 125 | 130 | `mc` | 400 | 30 |  |  |  |  |  |  |  | `piezo` |
| `soil 2` | 122 | 127 | `mc` | 600 | 28 |  |  |  |  |  |  |  | `piezo` |
| `soil 3` | 115 | 118 | `mc` | 900 | 12 |  |  |  |  |  |  |  | `piezo` |

`c` and `f` hold the effective-stress strengths c′ and φ′ — the sheet names the
columns for the Mohr-Coulomb pair, and `u` says which stresses they are measured
against.

The third soil — the drawing's **soil 3 (foundation)** — is the one to watch: a soft
clay, φ′ = 12°, carrying almost all of its strength as cohesion. It is weaker
than the two layers above it, and it is where the critical surface goes.

**Geometry** — entered as profile lines, one per material and each the top of
its layer (the faster of the two geometry inputs for layered ground; polygons
are the other), with the maximum depth at `0`, the elevation of the rigid base.
Each table is one vertex per row, in the paired `x` / `y` columns its worksheet
block has.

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

**Water** — a piezometric line of eight points, spanning the full section, one
point per row as the `piezo` worksheet and Studio's editor take them:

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

Every number the model needs is in the tables above, and each table is laid out
exactly as its destination — the template's worksheets and Studio's editors,
same columns in the same order. Select a table's block of values, copy, and
paste it straight into the sheet or editor rather than retyping it — the
eight-point piezometric line especially.

---

## Choose how you want to build it

Three ways to get this model into XSLOPE. They produce the same model — pick
one and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** —
   describe the layers and the water line in a sentence and audit what it
   entered.
2. **[Build the Excel input file](#b-building-the-excel-file)** — four
   worksheets, one of them the piezometric line.
3. **[Build it in Studio](#c-building-it-in-studio)** — the editors, with the
   line drawing itself across the section as you type.

Whichever you choose, rejoin at [Running the analysis](#running-the-analysis).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

The problem drawing above shows the layers, the strengths, the water line and
the dimensions, but not the coordinates the profile lines take. Paste it into the
chat box with the numbers, or describe the whole model:

<div class="prompt-block" markdown>
```text
Build a model with three horizontal soil layers over a rigid base at elevation 0. Layer 1: top at elevation 84, moist unit weight 125 pcf, saturated unit weight 130 pcf, c = 400 psf, phi = 30. Layer 2: top at 64, 122 pcf moist, 127 pcf saturated, c = 600 psf, phi = 28. Layer 3: top at 40, 115 pcf moist, 118 pcf saturated, c = 900 psf, phi = 12. The ground surface runs level at 84 from x = 0 to 150, drops through (174.7, 64) to a toe at (204.3, 40), then runs level at 40 out to x = 320. All three soils take their pore pressure from a piezometric line through (0, 80), (75, 79), (112, 76), (140, 70), (170, 61), (189.5, 52), (204.3, 40), (320, 40). Add one starting circle centered at (195, 150) with the bottom of the circle at elevation 18.1.
```
</div>

### Check its work

- **Three materials, top down**, and every one of them `u` = `piezo`. The
  strengths are effective-stress pairs — a c′ *and* a φ′ — and an
  effective-stress strength without a pore-pressure source reads u = 0
  everywhere. If any material came back with `none`, say: *"All three soils
  read the piezometric line — set every pore pressure option to piezo."*
- **One piezometric line, eight points, spanning x = 0 to 320.** A line that
  stops short of the surface's reach is an error at run time, not a warning.
- **The line never rises above the ground.** Here it touches the ground at the
  toe and runs along it. A piezometric line *above* the ground surface means
  standing water, and the weight of standing water is a distributed load —
  XSLOPE derives it automatically when `main!D25` **Water loads** is `auto` —
  not something to skip.
- **Both unit-weight columns are filled**, and γ_sat is the larger of the pair
  in every row. A saturated soil weighs more than the same soil moist, never
  less, and neither number is ever a buoyant weight —
  [what the pair does](#the-two-unit-weight-columns) is split each slice's
  weight at the water table.
- **The maximum depth is `0`** — the elevation of the rigid base, not a
  thickness.
- **The circle's Depth is `18.1`**, an *elevation*: the loader forms
  R = Yo − Depth = 131.9. A circle entered with a 18.1 ft radius is a
  different, far smaller surface.
- **Units are declared Imperial.**

Continue at [Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy
under a name of your own. Confirm `main!D8` **Units** is `Imperial`, confirm
`main!D25` **Water loads** is `auto`, and leave the rest of that sheet alone.

### 1. The `mat` worksheet

One row per material, and the row number is the ID. Enter (or copy-paste) the
material properties from the table above, as shown below:

![The finished mat worksheet](images/lem04_sheet_mat.png)

**`u` is where each material's pore pressure comes from** — `piezo` reads the
piezometric line, `none` reads nothing, and the
[other two options](#r_u-a-pore-pressure-without-a-line) appear later. The pair
**C:D** are the unit-weight columns: **γ** is what the soil weighs above the
water table, **gsat** what it weighs below it, and filling both lets the engine
[split each slice's weight](#the-two-unit-weight-columns) at the line. Leaving
**gsat** blank is legal and means *γ throughout*.

### 2. The `profile` worksheet

1. `profile!B2` **Max Depth** = `0`. This is an *elevation*.
2. Profile Lines #1–#3 — set each line's **Mat ID** and enter (or copy-paste)
   its vertices from the geometry tables above, one line per material, top
   down.

![The finished profile worksheet](images/lem04_sheet_profile.png)

Lines 1 and 2 each include a stretch of the face, which is why they take three
points; line 3 is the flat top of the bottom layer, and two points draw it.

### 3. The `piezo` worksheet

Select `piezo` for the **Type**, and enter (or copy-paste) the eight
coordinates from the table above, as shown below:

![The finished piezo worksheet](images/lem04_sheet_piezo.png)

A piezometric line is the model's water table, given as its own polyline: the
pore pressure at a point on the failure surface is γ<sub>w</sub> times the
vertical distance below the line, and zero above it. The sheet's own legend
(columns G) lists the two **Type** settings: `piezo` is that static-head
reading, and `phreatic` reduces the head under an inclined stretch of line by
cos² of its local slope — the correction for steady seepage flowing parallel
to the line. This problem's source states heads, so `piezo` is the right
reading. **Piezometric Line 2 stays empty**; it is the second stage of a rapid
drawdown analysis, which this model is not.

### 4. The `circles` worksheet

One circle, as the problem specifies it — enter (or copy-paste) it from the
table above, as shown below. Its **Depth**, `18.1`, is the elevation of the
circle's lowest point, 18.1 ft above the rigid base and 21.9 ft below the toe.

![The finished circles worksheet](images/lem04_sheet_circles.png)

Save the file and continue at [Running the analysis](#running-the-analysis).

---

## C — Building it in Studio {#c-building-it-in-studio}

We start with **File → New** and work down the **Inputs** tree.

### 1. Materials and profile lines

Click **Materials** and set the **Show parameters for:** toggles to **LEM** and
**FEM**. The table above includes the worksheet's empty `t_cut`, `E` and `nu`
columns, and the editor shows those only with **FEM** ticked, so this setting
lets the table paste as one block. In **Table view**, press **Add row** three times and
enter (or copy-paste) the three soils in the order the table above lists them —
the row order fixes the Mat IDs. Both unit-weight columns are filled here and
every row's **u** is `piezo`:

![The materials editor on this problem's three soils](images/lem04_studio_materials.png){width=1195}

Then **Profile lines**: set **Max depth (bottom boundary elevation):** to `0`,
and press **Add line** three times, each line taking its **Material:** and its
vertices from the geometry tables above. The mechanics are the same as in
[LEM-3](lem03_layered_slope.md#c-building-it-in-studio), one line more. With
the ground surface selected, the editor holds its vertices and the preview draws
the three lines stacked down the section:

![The profile lines editor on the ground surface](images/lem04_studio_profile.png)

### 2. The piezometric line

Click **Piezometric lines**. The editor holds the two lines on tabs — the
water table on **Line 1**, and **Line 2 (rapid drawdown)**, which stays empty
here. Leave **Type**, above the table, at *piezo*: the pore pressure under the
line is then the full static head, γw times the depth below the line. Enter the
points from the table above, left to right: the first in the blank row the empty
line opens with, then **Add row** seven times for the rest.

![The piezometric-lines editor holding the water table](images/lem04_studio_piezo.png)

The preview draws the line on the section as you type, which is where a
mistyped elevation shows up: the points should fall smoothly from 80 at the
left edge to 40 at the toe, not jump. The help line above the table states the
one rule the table has — points ordered left to right. Click **OK**.

### 3. The circle

Click **Circles**, press **Add row**, and enter **Xo** `195`, **Yo** `150`,
**Option** `Depth`, **Depth** `18.1`. The preview below the table draws it
bottoming out 21.9 ft below the toe elevation:

![The circles editor on this problem's one starting circle](images/lem04_studio_circles.png)

One circle is enough here: it is the seed the search starts from, and the search
moves it. Click **OK**.

Continue below.

## Running the analysis

However you built it, the model is now the same:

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

There is no need to read the circle off the picture: the search prints it when
it converges, in Studio's **Log** pane, as
`at (x=182.37, y=90.37, depth=27.04)`. Those are the three numbers to enter:

- **Studio** — open **Circles**, and set the one row to **Xo** `182.37`,
  **Yo** `90.37`, **Option** `Depth`, **Depth** `27.04`. Then **Run LEM…** with
  **Analysis** = `Single surface`, which solves the first circle exactly as
  entered.
- **Excel** — `circles!B3` = `182.37`, `circles!C3` = `90.37`, `circles!E3` =
  `27.04`.
- **Assistant** — say: *"Replace the circle with the critical one: Xo 182.37,
  Yo 90.37, Depth 27.04, and run a single-surface analysis."*

![Spencer on the held circle, wet](images/lem04_solution_wet.png){width=1000}

**FS = 1.305** — the search's answer, reproduced on the fixed circle. The blue bars on the slice bases are the legend's **Pore Pressure (u)**,
and on 37 of the 40 slice bases they are not zero. Each one is the piezometric
reading — u = γ<sub>w</sub> × the vertical distance from the base to the line
— and the largest, **2061 psf at x = 163.5**, is a base sitting 33.03 ft below
the line (62.4 × 33.03). The first three slices read zero: the circle enters the
crest at elevation 84, and their bases, down to elevation 75.7, are still above
the line, which runs at about elevation 74 there.

### Effect of the pore pressure {#what-the-water-costs}

Now we take the water out of the strength calculation. Set every material's pore
pressure option to `none` and leave everything else exactly as it is:

- **Studio** — open **Materials** and set each row's **u** to `none`.
- **Excel** — `mat!O11`, `mat!O12`, `mat!O13` = `none`.
- **Assistant** — say: *"Set every material's pore pressure option to none."*

We run the same single surface again:

![Spencer on the held circle, dry](images/lem04_solution_dry.png){width=1000}

**FS = 1.671.** Same circle, same 134.3 ft of base, same 355,845 lb/ft of soil
— the pore pressure costs **22% of the factor of safety** and nothing else
moved. (The weight is identical because the piezometric line is still in the
model for its *other* use, [splitting the weight](#the-two-unit-weight-columns);
switching `u` off stops the line producing pressure, not the soil below it
being saturated.) The green bars are the legend's **Eff Normal Stress (σ')**,
and with u = 0 everywhere the effective normal stress *is* the total normal
stress: all of it contributes frictional strength at tan φ′.

The strength on each base is τ = c′ + (σ − u) tan φ′. Cohesion is untouched
— c′ Δℓ summed over the base is **101,184 lb/ft** in both states, because
neither c′ nor the base changed — so all of the strength the water removes is
friction, and it can be computed: Σ u Δℓ tan φ′ over the 40 slices is
**47,050 lb/ft** of frictional resistance that the pore pressure removes. In the
wet figure the green effective-stress bars are reduced by the blue pore-pressure
bars.

We run the other methods on both states, and the pattern holds everywhere:

| | OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| u = `none` | 1.514 | 1.698 | 1.650 | 2.070 | 1.809 | 1.671 | 1.674 |
| Piezometric line | 1.128 | 1.330 | 1.281 | 1.677 | 1.422 | 1.305 | 1.307 |

Spencer and Morgenstern-Price agree to 0.1% wet or dry — both satisfy force
*and* moment equilibrium, so where they agree either is defensible. Spencer is
the one to report because it reaches the same complete equilibrium on the
simpler assumption — one constant interslice force inclination, where
Morgenstern-Price assumes an interslice force distribution function — which is
why it is the standard reference method. Bishop, which satisfies moment
equilibrium alone, sits 2% above them on this circle. The water also widens the
spread between methods: the Ordinary Method of Slices (OMS) sits 9% under
Spencer dry but 14% under it wet,
because OMS computes each slice's normal force from the weight alone and then
subtracts the full u·dℓ from it — on a deep circle under high pore pressure
that approximation removes too much normal force. This is a known conservative
error of the method, and it is largest in conditions like these.

A held surface also cannot show that the water changes *which* mechanism is
critical, not just how strong it is. Set the three `u` cells to `none` and run
**Auto search** rather than the single surface, and the dry slope's own
critical circle is a shorter, shallower one that never reaches as far into the
foundation — 1.658. Isolating a variable and
finding the critical surface are two different runs, and they answer two
different questions.

Put the water back — the three cells, returned to `piezo` — before going on.

### The two unit-weight columns {#the-two-unit-weight-columns}

The `mat` sheet has two unit weights per material and this model fills
both. **γ** is the total unit weight of the soil as it sits above the water
table — solids plus whatever moisture it holds. **gsat** is the total unit
weight when the voids are full, which is what the soil below the water table
actually weighs; a saturated soil is typically a few pcf heavier. Given both,
the engine splits each slice's column at the water table — γ above, γ_sat
below, with the piezometric line serving as the water table. With **gsat**
blank it uses **γ** for the whole column instead.

That split is already in every number on this page. To measure it, we clear the
three **gsat** cells and run the held circle again:

| | ΣW (lb/ft) | FS (Spencer) |
| --- | :---: | :---: |
| γ only (gsat blank) | 346,387 | 1.315 |
| γ above the line, γ_sat below | 355,845 | 1.305 |

The sliding mass gains 2.7% of its weight, all of it below the water table,
and the factor of safety falls 0.8%. Both effects are small and neither
direction is a rule: added weight adds driving moment, but it also adds normal
stress on a base whose pore pressure is fixed by the line, and which of the two
dominates depends on where the extra weight sits on the arc.

The pore pressure `u` did **not** change. Pore pressure comes from the line's
elevation and the base's, never from what the soil weighs — the two columns and
the `u` option are separate inputs about the same water.

γ_sat is **not** a buoyant unit weight. Both columns are *total* unit
weights, and the water's effects enter the analysis explicitly — the weight of
the pore water through γ_sat, and its pressure through u — never by
pre-subtracting them into an effective weight. A γ_sat entered as
γ − 62.4 builds a model that is wrong twice: the slices weigh too little,
and u is still subtracted from a normal stress that no longer contains the
water it removes. Any cancellation between the two effects belongs in the
analysis, not in the input file.

Restore the three **gsat** cells (or undo) before going on.

### r_u — a pore pressure without a line {#r_u-a-pore-pressure-without-a-line}

The `u` column has two more settings. `seep` reads pore pressures from a
finite element seepage solution — the subject of the
[seepage documentation](../seep/overview.md), and the step to take when the
flow field matters. `ru` needs no piezometric line or seepage solution: it computes
u = r<sub>u</sub> × σ<sub>v</sub> on each slice base, where σ<sub>v</sub> is
the vertical stress of the soil column above it and r<sub>u</sub> is a
per-material ratio entered in the column beside `u` (`mat!P`). It is the
classic chart parameter — Bishop and Morgenstern's stability coefficients are
tabulated against it — and it survives as a quick global estimate
("pore pressures run about a third of overburden") where no line has been
drawn. An r<sub>u</sub> pore pressure *scales with the soil weight*, while a
piezometric line's u depends only on geometry — the two models respond
differently to a change in weight, which is one reason the line, when you have
one, is the better input.

Before saving, confirm the three `u` cells read `piezo` and put back whichever
circle you want the file to contain.

---

## Conclusion

This tutorial covered:

- A piezometric line as the model's water table — one polyline, read by every
  material whose `u` option is `piezo`.
- The search finding the deep mechanism a wet foundation really has.
- Effective stress: pore pressure lowers the factor of safety through friction
  alone — by about a fifth here.
- The two unit-weight columns, γ above the water table and gsat below — both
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
