---
title: "Tutorial LEM-8 — A Reinforced Slope (Geogrids)"
description: "Build a 24 ft sand fill held up by six layers of geogrid in XSLOPE — reinforcement lines with a tensile capacity and a pullout length at each end — then search it, measure how much the reinforcement raises the factor of safety over the same slope without it, and read where the critical surface meets the lines."
---

# Tutorial LEM-8 — A Reinforced Slope (Geogrids)

A 24 ft embankment of clean sand — c = 0, φ = 37° — standing at 1.25:1 under a
240 psf surcharge. Sand alone cannot stand that steep at those numbers; six
layers of geogrid do, each 20 ft long, 4 ft apart vertically, developing 800
lb/ft of tension. The face is wrapped in a 2 ft band of cohesive fill, and the
bottom of the model is 10 ft below the toe. This is Example 5 from the
UTEXASED user manual, S. G. Wright's educational version of UTEXAS.

![A 24 ft sand embankment at 1.25:1 with a 2 ft cohesive band along the face, six geogrid layers 4 ft apart and 20 ft long developing their tension over 4 ft at each end, and a 240 psf surcharge across the crest](images/lem08_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>15–20 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>30–35 min</p></div>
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

**Materials** — two Mohr-Coulomb (`mc`) soils at the same unit weight, told
apart by their cohesion:

Unit weights are pcf and cohesions psf; the row order is the Mat ID the profile
lines reference, and neither soil has pore pressures — `u` stays `none` —
so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `shell` | 130 |  | `mc` | 300 | 37 |
| `base` | 130 |  | `mc` | 0 | 37 |

The reinforced fill is material 2 — clean sand, no cohesion at all. Material 1
is the 2 ft band of cohesive fill along the face, and its 300 psf is there to
keep the search off the face itself: a c = 0 sand at 1.25:1 has an unlimited
supply of shallow surfaces skimming the surface, and every one of them would be
more critical than the mechanism the reinforcement is designed for.

**Geometry** — a profile line is the *top* of a material layer, so the face band
and the fill beneath it take one line each, listed top down, one vertex per row
in the paired `x` / `y` columns:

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

Line 1 is the toe, the top of the 1.25:1 face and 2 ft of crest behind it. Line
2 runs 30 ft out in front of the toe at elevation 0, then climbs the face 2 ft
behind line 1 and continues along the crest to x = 100. The band between the two
is the face wrap. Maximum depth = `-10`, the elevation of the bottom of the
model.

**Surcharge** — 240 psf over the crest, from the crest break to the right-hand
edge:

| X | Y | N |
| :---: | :---: | :---: |
| 30 | 24 | 240 |
| 100 | 24 | 240 |

The direction is left blank, which means the load acts normal to the ground
surface; on a level crest that is straight down.

**Reinforcement** — six lines. A reinforcement line is a straight segment
between two endpoints with a tensile capacity: wherever a trial failure
surface crosses one, that tension is applied to the sliding mass at the
crossing point. Each line here starts on the face and runs 20 ft back into the
fill, the lowest at the toe:

| Label | x1 | y1 | x2 | y2 |
| --- | :---: | :---: | :---: | :---: |
| Line 1 | 0 | 0 | 20 | 0 |
| Line 2 | 5 | 4 | 25 | 4 |
| Line 3 | 10 | 8 | 30 | 8 |
| Line 4 | 15 | 12 | 35 | 12 |
| Line 5 | 20 | 16 | 40 | 16 |
| Line 6 | 25 | 20 | 45 | 20 |

**Type** comes next in the sheet, and it is `Geosynthetic` on every line — a
preset over two settings:

| Type | Dir | Appl |
| --- | --- | --- |
| Geosynthetic | Tangent | Active |
| Nail | Axial | Active |
| Tieback | Axial | Active |
| Anchor | Axial | Active |

**Dir** is the direction the force acts in at the crossing. *Tangent*, which
`Geosynthetic` sets, is flexible reinforcement: a geogrid cannot resist bending,
so as the mass moves the sheet deforms with it and pulls along the slip surface
whatever its own inclination. *Axial* is a nail or a tieback, stiff enough to
hold its own line. **Appl** is whether the force is divided by the factor of
safety: *Active* is an allowable working load applied against the driving side,
*Passive* a nominal capacity that mobilizes with the soil.
[Soil Reinforcement in LEM](../reinforcement/lem.md) derives both. A line left
with no Type at all is a generic tensile line, and behaves as *Tangent* and
*Active* — the same physics, without saying what the reinforcement is.

**Dir and Appl are not entered.** Choosing a Type sets both — in the worksheet
by formula, in Studio's editor by the same preset — and either can be overtyped
afterwards to override it. That is why the capacity values below are their own
table rather than running on from the endpoints: Type and its two settings sit
between.

**How much force is available depends on where the surface crosses.** A geogrid
does not carry its full capacity at its free end — the tension is developed by
friction against the soil, over some length of embedment. The second block
defines this, with the same eight values on every line:

| Tmax | Lp1 | Lp2 | Adhesion | Delta | Tend1 | Tend2 | Spacing |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |
| 800 | 4 | 4 |  |  | 0 | 0 | 1 |

**Tmax** is the tensile capacity, 800 lb/ft. Under *Active* it is an allowable
force: the factor of safety divides only the soil's strength, so the 800 is the
geogrid's long-term strength after any factor of safety the design applies to
the geogrid itself. **Lp1** and **Lp2** are the pullout
lengths at each end: the tension available rises from zero at an end to the full
Tmax 4 ft in, so a crossing within 4 ft of either end mobilizes only its share.
**Adhesion** and **Delta** are blank, which is what selects the development-length
law above: fill them instead and the pullout resistance follows the effective
overburden along the line rather than a fixed length, and Lp1 and Lp2 are then
ignored. **Tend1** and **Tend2** are
end anchorage — a bearing plate, a facing connection — and 0 is the friction-only
case these geogrids are. **Spacing** is
for discrete supports installed at a spacing out of the page; geogrid properties
are already per foot of slope, so it stays at 1. Together the five make the
line's *capacity envelope*, whose breakpoints are drawn on every plot as tension
points.

Four feet at both ends is the published example's own value, and it treats the
two ends alike, although they differ. The buried end sits under 4 to 16 ft of fill and
grips within about two feet; the face end has almost no soil above it and needs
about four. A practitioner would either shorten `Lp2` to match, or leave the
lengths out and fill `Adhesion` and `Delta` instead, which makes the resistance
follow the overburden along the line rather than a fixed length. On this slope
neither one moves the answer: the critical circle crosses every layer more than
8 ft from the nearer tip, well outside any of these development lengths, and
Spencer returns 1.588 on that circle with 4 ft at both ends, with 2 ft at the
buried end, and under the overburden law alike.

**Starting circles** — two, with centers 40 ft up, one above the toe and one
above the middle of the face:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 0 | 40 | Depth | 0 |
| 15 | 40 | Depth | -10 |

The first is tangent to the toe elevation, the second to the bottom of the
model. **Depth is an elevation**, not a thickness.

The tables are the model, and each is laid out exactly as its destination is —
the template's worksheets and Studio's editors, same columns in the same order.
Select a table's block of values, copy, and paste it straight into the sheet or
editor rather than retyping it.

---

## Choose how you want to build it

Three ways to get this model into XSLOPE. They produce the same model — pick one
and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** —
   describe the fill and the six layers in a sentence, and audit what it
   entered.
2. **[Build the Excel input file](#b-building-the-excel-file)** — five
   worksheets, one of them the `reinforce` sheet.
3. **[Build it in Studio](#c-building-it-in-studio)** — the reinforcement
   editor, with the lines redrawing beside them.

Whichever you choose, rejoin at [Running the analysis](#running-the-analysis).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

The drawing at the top of this page shows the geometry, both strengths, the
surcharge and the reinforcement layout. Paste it into the chat box and type
`Build this model`, or describe it:

<div class="prompt-block" markdown>
```text
Build a model for a 24 ft embankment with a 1.25:1 face, toe at (0, 0) and crest break at (30, 24). The fill is 130 pcf sand with c = 0, phi = 37; a 2 ft wide band along the face is the same 130 pcf with c = 300 psf, phi = 37. The crest runs back to x = 100 and the ground continues 30 ft in front of the toe; the bottom of the model is elevation -10. Put a 240 psf surcharge on the crest from x = 30 to x = 100. Add six horizontal geogrid layers of support type Geosynthetic at elevations 0, 4, 8, 12, 16 and 20, each starting on the slope face and 20 ft long, with a tensile capacity of 800 lb/ft and a pullout length of 4 ft at each end. Add starting circles for a critical-surface search.
```
</div>

### Check its work

- **Six reinforcement lines, all 20 ft long.** Each starts *on the face*, so its
  first x is 1.25 times its elevation: 0, 5, 10, 15, 20, 25. A layer that starts
  at the same x on every row is a stack of lines hanging in space at the bottom
  and buried at the top.
- **Type is `Geosynthetic` on all six lines.** It sets the kind of
  reinforcement, and it fills `Dir` with tangent and `Appl` with active. If it came back empty, say: *"Set the support type to Geosynthetic on
  every reinforcement line."*
- **Both ends have a pullout length.** `Lp1` and `Lp2` = 4 on every line. A
  blank or 0 means *fully anchored* — the whole 800 lb/ft available right at the
  free end on the face, which is the opposite of what a geogrid does. If they
  came back empty, say: *"Set the pullout length to 4 ft at both ends of every
  reinforcement line."*
- **Tmax is per foot of slope**, 800 lb/ft, with the spacing left at 1. Geogrid
  capacities are quoted that way already.
- **c = 0 in the fill.** The reinforcement exists because the sand has no
  cohesion; a fill that came back with cohesion in it is a slope that would
  stand without any of this.
- **The face band is a separate material**, 2 ft wide, on its own profile line —
  not a property of the fill and not the ground surface.
- **The surcharge sits on the crest only**, starting at the crest break, and its
  direction is left blank.

Continue at [Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy
under a name of your own. Confirm `main!D8` **Units** is `Imperial` and leave
the rest of that sheet alone.

### 1. The `mat` worksheet

One row per material, and the row number is the ID. Enter (or copy-paste) the
material properties from the table above, as shown below:

![The finished mat worksheet](images/lem08_sheet_mat.png)

### 2. The `profile` worksheet

One block per profile line, with its **Mat ID** above the coordinates. Enter (or
copy-paste) the vertices from the geometry tables above, and set `profile!B2`
**Max Depth** to `-10`:

![The finished profile worksheet](images/lem08_sheet_profile.png)

**Max Depth** is an elevation — `-10` is the bottom of the model, not a
thickness below the toe.

### 3. The `dloads` worksheet

Enter (or copy-paste) the two surcharge points from the table above:

![The finished dloads worksheet](images/lem08_sheet_dloads.png)

`dloads!D5` **Direction** stays blank, which applies the load normal to the
ground surface.

### 4. The `reinforce` worksheet

One row per line, the row number is the line number, and the row is entered in
two blocks. Enter (or copy-paste) the endpoints into the `Label` through `y2`
columns and the capacity values into `Tmax` through `Spacing`:

![The finished reinforce worksheet](images/lem08_sheet_reinforce.png)

Pick `Geosynthetic` from the **Type** drop-down, and **leave Dir and Appl
alone**: both hold a formula that fills them from Type. Typing into either
replaces the formula, which is how a preset is overridden deliberately; pasting
blanks across them erases the formula.

The header colors show which engine reads a column: green for the LEM alone, red
for both, blue for the FEM alone — `Tres`, `E` and `Area` model the lines as
truss elements in a finite element run and are ignored here.

### 5. The `circles` worksheet

Enter (or copy-paste) the two starting circles from the table above:

![The finished circles worksheet](images/lem08_sheet_circles.png)

Save the file and continue at [Running the analysis](#running-the-analysis).

---

## C — Building it in Studio {#c-building-it-in-studio}

### 1. Materials

Click **Materials** in the **Inputs** tree, set the **Show parameters for:**
toggles to **LEM** alone, press **Add row** twice, and enter
(or copy-paste) the two materials from the table above — both at γ = 130 and
φ = 37, told apart by c = 300 and 0:

![The materials editor on this problem's two soils](images/lem08_studio_materials.png){width=945}

### 2. Profile lines

Click **Profile lines**. Two lines, top down — the face band's three vertices,
then the base's four — each on its material, with **Max depth (bottom boundary
elevation):** set to `-10`. With the face band selected, the preview draws it as
the narrow wedge along the face, line 2 running out in front of the toe and back
along the crest behind it:

![The profile lines editor on the face band](images/lem08_studio_profile.png)

### 3. The surcharge

Click **Distributed loads** and enter the two points from the table above,
leaving **Direction:** at `Normal (perpendicular to the line)` — on the level
crest that is straight down. The preview draws the arrows standing on the crest
from the crest break to the right-hand edge:

![The distributed-loads editor holding the crest surcharge](images/lem08_studio_dloads.png)

### 4. Reinforcement lines

Open **Reinforcement lines** in the **Inputs** tree, set its **Show parameters
for:** toggles to **LEM** alone, and press **Table view** — the columns are the
worksheet's, in the same order, so the two blocks from the tables above paste
straight in. Paste the endpoint block (`Label` through `y2`)
into the first cell — the rows come with it — then set each row's **Type** to
`geosynthetic`, which fills **Dir** and **Appl** on its own, and paste the
capacity block into the first `Tmax` cell:

![The reinforcement editor's table view on the six layers](images/lem08_studio_reinforcement_table.png)

Press **List view** to read what was entered one line at a time, as a form in
five groups — Identity, Geometry, Capacity, Anchorage, Type — beside a preview
that draws the lines on the section:

![The reinforcement editor's list view on the first layer](images/lem08_studio_reinforcement.png){width=1400}

The capacity fields show their units — `Tmax (per unit width, lb/ft)` — so a
per-element capacity entered without a spacing is visible as the wrong
quantity. The preview draws the selected line bold with a marker at each end
and at its pullout breakpoints: the shape of its capacity envelope, in place on
the slope. Click a line in the preview to select it, and click **OK** when the
six lines match the tables above.

### 5. Starting circles

Click **Circles** and enter the two circles from the table above, or paste the
block into the first cell — its four columns are the editor's first four, and
the rows come with it. **Depth is an elevation**: 0 is the toe, -10 the bottom
of the model. The preview draws both arcs on the section as you type. The `R`
column reads 0 until you click **OK**, which computes each radius:

![The circles editor on the two starting circles](images/lem08_studio_circles.png)

Continue below.

## Running the analysis

However you built it, you now hold the same model:

![The finished model](images/lem08_inputs.png){width=1000}

The six gray lines step up the face. The
purple arrows are the crest surcharge, and the two dashed red arcs are the
starting circles.

Now we search it. Click **Run LEM…** and choose **Method** = `Spencer` and
**Analysis** = `Auto search`, with the slice count left at 40:

![The Run LEM dialog on the reinforced model](images/lem08_studio_run_lem.png)


---

## Exploring the results

### What the search finds

When the search completes, the search-results plot shows the circles it tried
in gray and the critical circle in red:

![The circular search](images/lem08_search.png){width=1000}

**FS = 1.588**, on a circle centered at (−5.13, 46.65) with a radius of 46.93.
The solution plot draws that circle with the base stresses, the reinforcement
lines it crosses (gray bars, with a red dot 4 ft in from each end where the
line's capacity first reaches the full 800 lb/ft — the stretch between the dots
carries `Tmax`, the stretches outside it are developing it), and the line of
thrust:

![Spencer on the critical circle](images/lem08_solution.png){width=1000}

The surface daylights at the toe, cuts up through the reinforced block and
comes out on the crest at x ≈ 36, short of the back of the block, where the
top layer ends at x = 45. It weighs 29,333
lb/ft, and the reinforcement it crosses contributes 4,000 lb/ft of tension —
five lines at the full 800.

In Studio, the solution view also has an amber strip across the top with one
admissibility warning: interslice tension at one slice boundary near the crest,
at x ≈ 33.4, of 23.5 lb/ft against a largest compression of 2,909. A tension
under 1% of the compression at a single boundary is too small to matter, and
the solution stands; the
[Spencer page](../lem/spencer.md#interpreting-the-admissibility-warnings)
explains what each warning means.

### Where the surface meets the lines

The critical circle crosses five of the six layers, and the capacity envelope
sets the force each one provides. Studio lists the crossings in a table under
the solution plot, and the report prints the same table: the slice each crossing
falls on, the crossing point, the tension available there, the force applied to
the sliding mass, and what limits the tension
([Forces at the Crossings](../reinforcement/lem.md#forces-at-the-crossings)):

![The reinforcement forces at the crossings of the critical circle](images/lem08_crossings.png){width=533}

Every crossing lands more than 8 ft from the nearer end of its line, twice the
4 ft it takes to develop the full capacity. Pullout limits nothing here, so the
last column reads `Tmax` and all five deliver 800 lb/ft. Line 2, for example,
runs from x = 5 to 25 and is crossed at x = 14.44, 9.44 ft from end 1.

To see the pullout lengths at work, we solve this same circle as a **Single
surface** run — no search, so changing `Lp1` and `Lp2` is the only thing that
moves — at two other values. A single-surface run solves the first circle on the
circles sheet, so the critical circle has to be entered there first. Open
**Circles**, click the first `Xo` cell, and paste the critical circle over the
first row:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| -5.1309 | 46.6518 | Depth | -0.2803 |

Click **OK**. In **Run LEM…**, set **Analysis** to `Single surface` and run it
once as it stands: it returns the search's 1.588. At `Lp1` = `Lp2` = 0, fully
anchored, the answer stays **1.588**: anchorage had nothing to add. At 10 ft, a
longer development length than this fill would give, the five crossings fall
inside their development zones, mobilize 3,563 lb/ft between them rather than
4,000, and the factor of safety drops to **1.541**. The table's last column then
names the end each line is limited by: end 1, at the face, for Lines 2 and 6,
and end 2, behind the surface, for Lines 3 to 5.

Line 1 gives nothing at all. It runs from the toe at elevation 0, and the
surface daylights at the toe and climbs away from it, so the whole line lies in
the soil below the sliding mass. A layer the critical surface never crosses is
not in the analysis, and the note above the table lists Line 1 as not crossed.

Before going on, set `Lp1` and `Lp2` back to 4 on all six lines, put the first
circle back to `0`, `40`, `Depth`, `0`, and set **Analysis** back to
`Auto search`. The searches below start from the file's two circles.

### Factor of safety by method {#what-the-other-methods-say}

Each method gets its own search and its own critical circle:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.482 | 1.595 | 1.526 | 1.609 | 1.597 | 1.588 | 1.588 |

<!-- test: file=../lem/files/xslope_reinforce.xlsx, type=circular_search, num_slices=40, fs_oms=1.482, fs_bishop=1.595, fs_janbu=1.526, fs_corps=1.609, fs_lowe=1.597, fs_spencer=1.588, fs_mprice=1.588, tolerance=0.005 -->

Spencer and Morgenstern-Price land on the same circle, both at 1.588, and are
the ones to report. Below them sit the two procedures that leave an equilibrium
condition out: OMS neglects the interslice forces altogether and comes out 7%
low, and Janbu's corrected method, which satisfies force equilibrium but not
moment equilibrium, 4%. Bishop, Lowe & Karafiath and the Corps of Engineers land
0.4 to 1.3% above Spencer, on circles close to Spencer's.

### The UTEXASED solution

UTEXASED's published Example 5 gives FS = 1.646 by Spencer's method, on a critical circle
centered at (3.2, 42.0) with a radius of 43.4. Solved as a single surface on that
circle, XSLOPE's Spencer method gives 1.647. The search on this page finds a
shallower circle, centered at (−5.13, 46.65), at 1.588, which is 3.5% lower than
UTEXASED's.

<!-- test: file=../lem/files/xslope_reinforce.xlsx, type=single_circle, circle_xo=3.2, circle_yo=42.0, circle_r=43.4, method=spencer, num_slices=40, expected_fs=1.647, tolerance=0.005 -->

### Effect of the reinforcement {#what-the-reinforcement-is-worth}

Now we take the six lines out and search the same section again — same soils,
same surcharge, same starting circles, a separate search with its own critical
circle:

![Spencer on the unreinforced section](images/lem08_solution_bare.png){width=1000}

**FS = 1.168** against 1.588: the six layers raise the factor of safety by 36%.
The mechanism changes with them. Without the lines the critical surface is a thin
sliver behind the face, 17,107 lb/ft of soil; with them, the critical mechanism
is the deeper, heavier one above, which cuts through the reinforced block.

Next we solve the unreinforced section on the reinforced model's own critical
circle — one surface, no search. Paste that circle over the first row of
**Circles** again, as above, and run a `Single surface`: the unreinforced
section returns 1.244. Then put the first row back to `0`, `40`, `Depth`, `0`.
The gap between that and the searched 1.168 is the part of the loss that comes
from the slope having a worse mechanism available, not from the missing tension.

Put the six lines back before going on: reopen your saved file, or in Studio
press **Edit → Undo** until the six lines are back.

### Effect of the reinforcement length {#how-long-the-lines-have-to-be}

Next we re-cut all six layers to a different length and search again — the face
end of each line held, the back end moved, so length is the only thing changing.
Every length gets its own search and its own critical circle:

| Line length (ft) | FS | Tension mobilized (lb/ft) | Lines crossed |
| :---: | :---: | :---: | :---: |
| 10 | 1.270 | 468 | 2 of 6 |
| 15 | 1.426 | 1,504 | 4 of 6 |
| 20 | 1.588 | 4,000 | 5 of 6 |
| 25 | 1.588 | 4,000 | 5 of 6 |
| 30 | 1.588 | 4,000 | 5 of 6 |
| 40 | 1.588 | 4,000 | 5 of 6 |

At 40 ft — double the design length — the search returns the same circle and
the same 1.588, with the lines reaching far past every crossing: the extra
length adds nothing.

![Spencer with 40 ft geogrids](images/lem08_solution_long.png){width=1000}

Beyond 20 ft the answer does not change, and the four searches that produced it
show why: each settles on the same circle — center (−5.13, 46.65), the same five
crossings at the same x — and every one of those crossings already lies at least
8.5 ft from the nearer end of its line, twice the 4 ft it takes to develop Tmax.
All five deliver the full 800 lb/ft before anything is lengthened. Adding length
moves the back end further from crossings the back end never governed. On this
section the reinforcement force is limited by the tensile capacity `Tmax`, which
length does not increase.

Short lines are limited in a different way. At 10 ft the critical surface passes *behind* the
back ends of most of the layers:

![Spencer on the same section with 10 ft geogrids](images/lem08_solution_short.png){width=1000}

The gray bars stop well short of the surface in the middle of the face: only two
of the six lines are crossed at all, and both crossings are caught within 1.5 ft
of a tip, inside the pullout ramp, where they mobilize 174 and 294 lb/ft instead
of 800. At 1.270 that section is barely better than the 1.168 of no reinforcement at
all. Between the two regimes — 15 ft, four crossings, 1,504 lb/ft — added length
both reaches more crossings and anchors them better, and it is the only part of
the range where
lengthening a geogrid changes the answer.

### Effect of Dir and Appl {#what-dir-and-appl-change}

Both settings are per line, and both move this answer. When we switch all six
lines to `Axial` — the direction a nail or a tieback would use — the search
returns **1.606**: the horizontal geogrids now pull along their own axis rather
than along the slip surface, which gives less force along the slice bases but
more normal force on them, and on a φ = 37° sand the added friction slightly
outweighs the loss. Switching instead to `Passive`, so the same 800 lb/ft is treated
as a nominal capacity divided by the factor of safety, the search returns
**1.453**. Neither is a correction to the other; they are two published
conventions, which is why the type presets set them together and the reference
page states which setting suits each support.

<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=circular_search, num_slices=40, fs_oms=1.282, fs_bishop=1.476, fs_janbu=1.420, fs_spencer=1.471, fs_corps=1.486, fs_lowe=1.478, fs_mprice=1.471 -->
<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=mp_spencer -->
<!-- test: file=../lem/files/xslope_reinforce_rface.xlsx, type=roundtrip -->

---

## Conclusion

This tutorial covered:

- Soil reinforcement entered as lines — two endpoints and a tensile capacity,
  applied wherever a trial surface crosses one.
- The capacity envelope: pullout lengths taper the tension toward the ends,
  end anchorage lifts it, and spacing turns a per-element capacity into force
  per foot of slope.
- The **Type** presets — Geosynthetic, Nail, Tieback, Anchor — filling the
  direction and application columns in one pick.
- The reinforced search against the unreinforced one: a different factor of
  safety and a different mechanism.
- A length study finding where added embedment stops changing the factor of
  safety — once every crossing clears its pullout ramp, the tensile capacity
  `Tmax` governs.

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
