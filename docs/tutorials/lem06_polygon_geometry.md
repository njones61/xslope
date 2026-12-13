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
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>~10 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>~30 min</p></div>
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

**Geometry** — a section's geometry is entered one of two ways, and this model
uses the second. **Profile lines** give the *top* of each material layer and
a single maximum depth beneath them all, which is the faster input wherever the
layers lie flat and span the section — the geometry of
[LEM-3](lem03_layered_slope.md), [LEM-4](lem04_water_in_the_slope.md) and
[LEM-5](lem05_weak_layer_noncircular.md). **Polygons** give each material zone as
a closed region drawn in its own right. Reach for them when a layer's bottom is
not a horizontal line — dipping or irregular bedrock, as here — and equally for a
lens or a pod of soft material with soil on every side, a zoned embankment whose
core and shells stand side by side rather than stacked, or a section that arrives
from CAD already drawn as closed regions. The two are alternatives, never mixed:
a model uses one sheet or the other.

Two zones here. Each is one small `x` / `y` table, one vertex per row, in the
paired columns its worksheet block has:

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

**A polygon is a closed region, and it closes itself.** The last vertex joins
back to the first, so each ring is listed once around and the first point is
never repeated at the end. Either direction round works — the `polygon` sheet
says so in its own instruction line, *"Polygons coordinates can be input in CW or
CCW order."*

Read the two rings against the drawing. The embankment is the toe at (0, 0), the
crest break at the top of the 2:1 face, the back of the crest, and down the
right-hand edge to elevation 0 — its fourth side is the flat contact it sits on.
The foundation starts 50 ft left of the toe, runs the full width at elevation 0,
drops to −5 at the right-hand edge, and closes along the base back to −15 at the
left. That last edge is the dipping bedrock: 10 ft of fall over 170 ft, a slope
of 3.4°.

The model has no separate ground surface and no maximum depth; both come from
the zones. The section's outline is the union of the two
polygons — the *domain* — and the ground surface is its upper edge, the
foundation from x = −50 to the toe and then the embankment's face and crest. The
lower edge of that same union is the base of the model, drawn hatched on every
plot. No material exists below it, so no failure surface may pass through it:
the base of the zones takes the place of the maximum depth of a profile-line
model, and it does not have to be flat.

**Materials** — two Mohr-Coulomb (`mc`) soils, both undrained, the fill weaker
than the ground it stands on:

Unit weights are pcf and cohesions psf; the row order is the Mat ID the polygon
rings reference, and neither soil has pore pressures — `u` stays `none` —
so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `embankment` | 130 |  | `mc` | 400 | 0 |
| `foundation` | 135 |  | `mc` | 800 | 0 |

**Starting circles** — two, sharing a center above the middle of the face at
twice the slope height:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 20 | 40 | Depth | -10.7887 |
| 20 | 40 | Depth | 0 |

The first is very nearly as deep as a circle from that center can be and still
fit inside the domain: its lowest point sits at elevation −10.7887, and the
bedrock beneath the center is at −10.88. The second is tangent to the contact between the two soils.
**Depth is an elevation**, and on a dipping base a circle tangent to that base
touches it at a single point rather than running along it — which is what the
[last section](#circles-that-will-not-fit) of this page is about.

Every number the model needs is in the tables above, and each is laid out exactly
as its destination — the template's worksheets and Studio's editors, same
columns in the same order. Select a table's block of values, copy, and paste it
straight into the sheet or editor rather than retyping it.

---

## Choose how you want to build it

Three ways to get this model into XSLOPE. They produce the same model — pick one
and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** —
   describe the two zones and the dipping base in a sentence, and audit what it
   entered.
2. **[Build the Excel input file](#b-building-the-excel-file)** — three
   worksheets, one of them the `polygon` sheet.
3. **[Build it in Studio](#c-building-it-in-studio)** — the polygons editor:
   paste the foundation, then draw the embankment in the preview, snapping
   each corner to the grid.

Whichever you choose, rejoin at [Running the analysis](#running-the-analysis).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

The drawing at the top of this page shows the shape and both strengths. Paste
it into the chat box and type `Build this model`, or describe it:

<div class="prompt-block" markdown>
```text
Build a model for a 20 ft embankment with a 2:1 face on a foundation whose bedrock dips: the base of the section is at elevation -15 at x = -50 and rises to -5 at x = 120. Enter the geometry as polygons, one zone per material. The embankment is 130 pcf with c = 400 psf, phi = 0, sitting on the foundation at elevation 0 and running from the toe at x = 0 back to x = 120; the foundation is 135 pcf with c = 800 psf, phi = 0, and its top runs from x = -50 to x = 120 at elevation 0. Add starting circles for a critical-surface search.
```
</div>

### Check its work

- **The geometry is on the `polygon` sheet, not the `profile` sheet.** A model
  states its geometry one way or the other; a dipping base entered as profile
  lines has lost the dip, because a profile-line model's bottom boundary is a
  single elevation. If both sheets came back filled, say: *"Use polygons only —
  clear the profile sheet."*
- **Two zones, each on its own material.** The order of the materials fixes
  their IDs, the fill 1 and the foundation 2, and each polygon names its
  material by that ID. The order of the polygons does not matter.
- **Each ring is listed once**, four vertices apiece, with no repeated closing
  point.
- **The zones meet along elevation 0** and neither overlaps the other. The
  embankment's fourth side and the foundation's top edge are the same contact,
  and a gap between them is a hole in the domain.
- **The base dips the right way** — deeper at the left (−15 at x = −50), shallower
  at the right (−5 at x = 120). Reversed, the model is a different problem with
  the same numbers in it.
- **φ = 0 in both.** The drawing gives a cohesion and no friction angle, which is
  an undrained strength; it never says so. If a friction angle appeared, say:
  *"Both strengths are undrained. Set phi to 0 in both materials and leave the
  pore pressure option at none."*
- **No maximum depth was added.** Polygon input has none, and a value entered
  anyway is an input the loader has no use for.

Continue at [Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy
under a name of your own. Confirm `main!D8` **Units** is `Imperial` and leave the
rest of that sheet alone — no tension crack, no seismic coefficient, and the run
options blank.

### 1. The `mat` worksheet

One row per material, and the row number is the ID. Enter (or copy-paste) the
material properties from the table above, as shown below:

![The finished mat worksheet](images/lem06_sheet_mat.png)

### 2. The `polygon` worksheet

The `profile` sheet stays empty; this is the sheet that replaces it. Set each
polygon's **Mat ID** and enter (or copy-paste) its vertices from the geometry
tables above, one block per zone:

![The finished polygon worksheet](images/lem06_sheet_polygon.png)

Leave **Type** at `material` in both blocks. It sets what kind of region a
polygon is: the other settings on its list make a region an SSR analysis
overlay, a mesh refinement zone or a joint-network region, none of which is
geometry. **Size** is
optional and blank here — it sets a local mesh element size inside the zone, which
matters to a finite element run and not to this one.

There is no Max Depth cell on this sheet, and the one on the `profile` sheet is
not read for a polygon model. The base of the section is the bottom of Polygon 2,
which is why that ring's last two vertices have the two bedrock elevations.

### 3. The `circles` worksheet

Enter (or copy-paste) the two starting circles from the table above, as shown
below:

![The finished circles worksheet](images/lem06_sheet_circles.png)

Save the file and continue at [Running the analysis](#running-the-analysis).

---

## C — Building it in Studio {#c-building-it-in-studio}

### 1. Materials

Click **Materials** in the **Inputs** tree. The editor opens on **Table view**;
set the **Show parameters for:** toggles to **LEM** alone, press **Add row**
twice and enter (or copy-paste) the two materials from the table above — the
block starts at the first `name` cell. The row order fixes the
Mat IDs the polygons reference next:

![The materials editor on this problem's two soils](images/lem06_studio_materials.png){width=978}

### 2. Polygons

Click **Polygons** in the **Inputs** tree. The editor shows the list of polygons
on the left, the selected polygon's vertices in the middle, and the section on
the right. On a new project all three are empty. Unlike the profile-lines editor,
it has no **Max depth** field, because in a polygon model the bottom of the zones
is the base of the model.

There are two ways to enter a polygon. You can type or paste its vertices into
the table, or you can click its corners in the preview. Both fill the same table,
and you can mix them: click a zone or a vertex in the preview to select it, type
over a drawn point to correct it, or drag a typed one in the preview. This
tutorial uses both. It pastes the foundation, then draws the embankment on top of
it, so the embankment's corners can snap to the foundation. Geometry already
drawn in CAD doesn't need entering at all: **File → Import DXF…** builds a polygon
project from a drawing's closed regions (see
[DXF Import/Export](../usage/dxf.md#importing-polygons-from-a-dxf)).

**Paste the foundation.** Press **Add polygon**. Adding the first polygon makes
this a polygon project. Set **Material:** to `2: foundation` and leave **Type:** at
`material`. Click the first `x` cell and paste the foundation ring from the table
above, or type it, pressing **Add row** three times for the corners after the
first. List each corner once, because
the ring closes itself. The zone appears in the preview, filled in its material's
color, with the hatched base under it following the dip.

**Draw the embankment.** Its corners are all round numbers, so a grid makes them
easy to hit. Under **Snap** on the preview's toolbar, tick **Grid** and set the
grid step beside it to `5`; dots mark the grid behind the section. Press
**Add polygon** again, set **Material:** to `1: embankment`, and click the corners
in turn: the toe at (0, 0), the crest break at (40, 20), the back of the crest at
(120, 20), and the right-hand corner at (120, 0). Each click lands on an exact
value:

- The toe is on the foundation's top edge. The click snaps to that edge, and
  with **Grid** on it lands on the grid point there, (0, 0).
- The two crest points are in open space and go to the nearest grid points.
- The last corner is the foundation's own corner, marked by a square as the
  pointer nears it.

![Drawing the embankment: three corners placed on the grid, the pointer at the foundation's corner](images/lem06_studio_polygons.png)

To close the ring, click the toe again, double-click the last corner instead of
single-clicking it, or click the last corner and press `Enter`. The table fills as
you click; check it against the embankment table above. The selected zone is outlined and hatched,
and the other is dimmed. [Editing geometry in the
preview](../studio/editing.md#editing-geometry-in-the-preview) covers moving a
point, undoing a click, and the other snaps. Click **OK**.

### 3. Starting circles

Click **Circles** and press **Generate starting circles…** — on this section
it proposes two circles at the shared center (20, 40): one through the toe and
one tangent to the layer contact. What it cannot propose is the deep seed —
a dipping polygon base has no single base elevation to target — so change the
toe circle's **Depth** to `-10.7887`, reaching down toward the bedrock. The
table then matches the one above, and the preview draws the deeper arc reaching
under the dipping base:

![The circles editor after the deep seed is typed in](images/lem06_studio_circles.png)

The search starts from both candidate mechanisms. Click **OK**.

Continue below.

## Running the analysis

However you built it, the model is now the same:

![The finished model](images/lem06_inputs.png){width=1000}

The two zones are filled in their materials' colors, the hatched line under them
is the base of the domain — falling left to right across the whole section — and
the two dashed red arcs are the starting circles. Both radius arrows start at
the red cross at (20, 40), the center the two circles share.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the polygon model](images/lem06_studio_run_lem.png)


---

## Exploring the results

### What the search finds

When the search completes, the search-results plot shows every circle it
tried in gray, the path its refinement followed in green, and the critical
circle in red:

![The circular search](images/lem06_search.png){width=1000}

**FS = 1.245**, on a circle centered at (18.27, 43.41) with a radius of 43.41.
Notice how the gray family thins out and stops as it approaches the hatched
line: a circle that would cut below the domain is not a surface this model
has, so the dipping base bounds what the search can try.

The solution plot draws the critical circle with the slice base stresses:

![Spencer on the critical circle](images/lem06_solution.png){width=1000}

Its lowest point is at elevation 0.000 — tangent to the contact between the two
soils, running along the top of the foundation without entering it. All 40 slice
bases carry c = 400 psf, the fill's strength (the green bars are the effective
normal stress on each base; the dashed red curve is the line of thrust), and
the sliding mass weighs 60,559 lb/ft. The dipping base is nowhere near it:
beneath the circle's lowest point the bedrock is at −10.98, so this answer
would be the same under a level base at any elevation below −11. Solved on its
own, the deeper of the two starting circles — the deepest that fits — comes to
1.656, carrying 167,120 lb/ft against the critical circle's 60,559 and still a
third safer, because everything it adds is foundation at twice the fill's
cohesion.

<!-- test: file=../lem/files/xslope_sloping_bottom.xlsx, type=single_circle, circle_index=0, method=spencer, num_slices=40, expected_fs=1.656, tolerance=0.005 -->

The solution has the interslice-tension and line-of-thrust warnings a φ = 0
crest produces, which are diagnosed and fixed with a tension crack in
[Tutorial LEM-1](lem01_simple_embankment.md).

### Factor of safety by method {#what-the-other-methods-say}

Each method gets its own search and its own critical circle:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.245 | 1.245 | 1.314 | 1.327 | 1.286 | 1.245 | 1.245 |

<!-- test: file=../lem/files/xslope_sloping_bottom.xlsx, type=circular_search, num_slices=40, fs_oms=1.245, fs_bishop=1.245, fs_janbu=1.314, fs_corps=1.327, fs_lowe=1.286, fs_spencer=1.245, fs_mprice=1.245, tolerance=0.005 -->

The four that satisfy moment equilibrium — OMS, Bishop, Spencer and
Morgenstern-Price — land on the same circle and the same 1.245; with φ = 0 they
give the same factor of safety on any circle. The three force-equilibrium procedures each settle on
a flatter, larger-radius circle of their own and come out 3–7% higher. Spencer
satisfies both force and moment equilibrium and is the one to report.

### Circles that will not fit {#circles-that-will-not-fit}

We take the first starting circle, whose lowest point grazes the bedrock, and
push it 1.2 ft deeper — **Depth** `-12` in place of `-10.7887` — then run it as a
**Single surface**, which solves the first circle on the sheet. There is no
answer:

> **LEM run failed** — Failure surface extends outside the domain polygon

The run is refused because the arc would leave the model between roughly
x = 12 and x = 34, where there is no soil to shear.

The alternative to refusing such a circle is to cut it off at the boundary, and
the Run LEM dialog has a checkbox for exactly that: **Composite surfaces
(truncate circles at the base)**. We tick it and run the same circle again:

![Spencer on the truncated circle](images/lem06_solution_composite.png){width=1000}

**FS = 1.687.** The surface follows the arc down until it meets the bedrock at
x = 11.87, runs *along* the bedrock for 22.3 ft to x = 34.10, and climbs back out
on the arc — 9 of its 39 slice bases sitting on the dipping base itself, each
inclined at the base's own 3.4° rather than at the circle's tangent. A surface
built this way is a **composite surface**; the mechanics are in
[Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces).

The box is off by default because of what the bottom of a model represents.
Here it is real bedrock, so a mechanism running along it is physically possible.
In a profile-line model the bottom is the maximum depth — a limit on how deep
the search looks — and truncating circles against a limit chosen for the search
has no physical meaning.

Running the search itself with the box ticked returns **1.245**, on the same
circle as before. Nothing changed, because the critical mechanism here never
approaches the base. The option matters where the failure follows the base.

### A weak foundation {#when-the-base-decides}

Which layer is weak is a property of the soils, not of the geometry. Now we give
the foundation c = 300 psf — below the fill's 400 — and search again, with the
model otherwise as it was built: set the first circle's **Depth** back to
`-10.7887` and untick **Composite surfaces** before running:

![Spencer on the same section with a weak foundation](images/lem06_solution_weak.png){width=1000}

**FS = 0.784**, and the mechanism is a different one: the critical circle now
bottoms out at elevation −10.86, grazing the bedrock, with 159,732 lb/ft of soil
above it and most of its base in the foundation. This is the mechanism the deep
starting circle was placed for, and the search reached it from that seed.

We run this one with composite surfaces on: it returns 0.783, less than two
tenths of a percent lower. A 3.4° dip is gentle enough that an ordinary circle
can follow it closely for most of its length, so there is little left for
truncation to add.
The difference is larger on a
base that is steep or irregular, or on a soft seam lying directly on rock, where
the mechanism runs flat along the boundary for tens of feet and no circle can
follow it at all.

---

## Conclusion

This tutorial covered:

- Material zones entered as polygons — the geometry to reach for when the base
  dips, a lens will not stack into layers, or the section comes from CAD.
- The ground surface and maximum depth read off the zones rather than entered.
- The domain as a hard constraint on the search: a circle deeper than the base
  is refused, and the **Composite surfaces** option truncates it against the
  bedrock instead.
- Softening the foundation, which moves the critical mechanism down to the
  base.

**Where to go next:**
[LEM-8 — A Reinforced Slope](lem08_reinforced_slope.md) builds a slope that
stands only because of its reinforcement. The [tutorials index](index.md) lists the
series. [DXF Import/Export](../usage/dxf.md) is the route from a
CAD drawing to the `polygon` sheet we filled by hand here, and
[Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces)
derives what the truncated surface does to the moment methods that assumed a
constant radius.
