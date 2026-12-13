---
title: "Tutorial SEEP-1 — Confined Seepage Under a Sheetpile"
description: "Build a confined seepage model in XSLOPE from scratch — with the AI assistant, in the Excel template, or in Studio — mesh it, solve it for the discharge under a sheetpile wall, read the flow net it draws, and measure how the discharge changes as the mesh is refined."
---

# Tutorial SEEP-1 — Confined Seepage Under a Sheetpile

Here we build a two-dimensional groundwater flow analysis from scratch and solve
it for the discharge. We work through what a seepage model
is made of, the difference between a confined and an unconfined problem, the three
boundary condition types a flow region can have and why the choice of boundary
conditions controls the answer, how a finite element mesh is built and how
fine it has to be, and how to read the **flow net** — the grid of head contours and
flow lines the solution is drawn as, and the form a seepage answer was given in
long before there were finite elements.

The example is a sheetpile wall driven 3 m into a 10 m silt foundation, with an
impervious clay blanket laid over the ground upstream of it and 3 m of water
standing behind it. It makes a good first seepage problem because it is small
enough to read by hand: one soil, no water table inside the ground, and a flow net
whose channel count comes out a whole number, so the discharge can be read off it
by counting lines.

![The sheetpile wall driven into the silt foundation, the clay blanket upstream of it, and the two water levels](images/seep01_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Seepage</p></div>
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>~10 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>25–30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to build and run a seepage model: how to assign
boundary conditions, how to mesh a section and choose an element type, how to
read a flow net and the discharge it carries, and how to measure whether the
mesh or the physics is setting the answer.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">confined flow</span><span class="tg-pill">specified head</span><span class="tg-pill">no-flow boundaries</span><span class="tg-pill">mesh generation</span><span class="tg-pill">element types</span><span class="tg-pill">flow net</span><span class="tg-pill">feature refinement</span><span class="tg-pill">parametric study</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_clay_blanket.xlsx](../seep/files/xslope_clay_blanket.xlsx)</div>
</div>

---

## What a seepage analysis computes

A seepage analysis solves for one field: the **total head** *h* at every point of
the ground. Total head is the sum of two parts,

$$ h = z + \frac{u}{\gamma_w} $$

the **elevation head** *z* — how high the point is — and the **pressure head**
*u*/γ<sub>w</sub>, the height of water a standpipe at that point would stand up
to. Water flows from high total head to low total head, never from high pressure
to low pressure, which is why an analysis solves for *h* and reports everything
else from it.

Darcy's law relates the flow velocity to the slope of that field, and combining
it with the requirement that water is neither created nor destroyed gives the
governing equation XSLOPE solves. Once the head field is known, the pore pressure
at every node, the velocity and hydraulic gradient at every node, and the **total
discharge** through the section all follow from it by arithmetic. The
[Seepage Analysis](../seep/overview.md#governing-equations) page gives the
equations and the finite element formulation in full.

### Confined and unconfined problems

A **confined** flow region is saturated everywhere by construction — the whole
domain is below water, and its shape is known before the analysis starts. Flow
between two reservoirs under a cutoff wall, through a foundation beneath a
concrete dam, or into an excavation below the water table is confined. The
governing equation is linear, so the answer comes from a single solve.

An **unconfined** problem has a free surface inside it — a **phreatic surface**,
the boundary between the saturated soil below and the unsaturated soil above,
which is where the pore pressure passes through zero. Flow through an earth dam
is the standard case: the water table inside the dam is part of the answer, not
part of the input, so the solver has to find it. That makes the problem
nonlinear, and it has to be iterated.

XSLOPE decides which of the two it is solving from the model itself rather than
from a setting. Whenever a soil carries an unsaturated law, or the model has an
exit face, it solves saturated–unsaturated flow: the water table finds its own
level, and the solve is iterated. A soil whose unsaturated settings are left
blank stays saturated at any pressure, so a model with no exit face whose soils
are all blank is confined and is solved directly. This tutorial's soil leaves
them blank, so its problem is confined. A confined solution draws no
phreatic surface at all, and a negative pore pressure in one — which happens
wherever a point stands higher than the head driving it — is ordinary suction in a
saturated potential field rather than a water table.

### Boundary condition types

XSLOPE offers three boundary-condition types, entered on the
[**seep bc** sheet](../usage/input_template.md#worksheet-seep-bc) and documented in
full under [Boundary Conditions](../seep/overview.md#boundary-conditions). The
specified-head type comes in two flavors, which is why the table below has four
rows:

| Type | What it states | Typical use |
| --- | --- | --- |
| **Specified head** (`head`) | Total head held at a stated value, every node, all times | Reservoir floor, tailwater, a matched piezometer |
| **Reservoir** (`reservoir`) | Held only while submerged; a face the water uncovers seeps freely, and a face it has not reached is no-flow | A pool that rises or falls; a partly submerged face |
| **Exit face** | Water may leave to the atmosphere; where it starts leaving is part of the answer | Downstream face of a dam; a seeping slope |
| **Specified flux** (`flux`) | Flow rate across the boundary (normal Darcy velocity, positive inward) | Rainfall infiltration, recharge |

This problem is confined and never activates an exit face; in
[SEEP-2](seep02_johnson_dam.md) we build a model around one and state its
condition in full.

An edge with **no boundary condition on it is a no-flow boundary**, and nothing
is entered for it. This default represents a real physical condition — bedrock,
an impervious liner, a cutoff wall, a line of symmetry, and the far ends of a
section drawn wide enough that nothing crosses them. Every edge of a flow region
has one of the three types above or nothing at all. In this problem the clay
blanket and the sheetpile wall are both no-flow boundaries, and neither needs an
entry.

Assessing and assigning the boundary conditions is the most important part of
building a seepage model. A conductivity that is wrong by a factor of two moves
the discharge by a factor of two and moves nothing else; a boundary condition that
is wrong changes the shape of the flow field, and every number that comes out of
it.

---

## The problem

The section is a 10 m layer of silt on rock, 50 m long. A sheetpile wall is
driven 3 m into it at x = 30. Upstream of the wall, a 10 m strip of the ground
surface is covered by a clay blanket, which is impervious. The pool behind the
wall stands 3 m above the ground, and the tailwater in front of it stands at
ground level.

**Material** — one soil, isotropic, with a hydraulic conductivity of 30 m/yr.
`k1` and `k2` are the major and minor principal conductivities — the maximum
permeability and the permeability at right angles to it — and `alpha` is the
angle of the `k1` direction above horizontal, in degrees. An isotropic soil
has `k1` = `k2`, which makes `alpha` irrelevant; it is entered here as 0.
The columns are the first five of the Materials table with **Seepage** alone
showing, in its order, so the row pastes straight into it; the seven columns
beyond `unsat` belong to the unsaturated and transient models
this problem does not use. The row has no strength properties: this
model is analyzed for flow only.

| name | k1 | k2 | alpha | unsat |
| --- | :---: | :---: | :---: | --- |
| `soil` | 30 | 30 | 0 | `lf` |

**Geometry** — Profile Line 1, on material 1 (`soil`), one vertex per row, with
Maximum depth = `0`. The drawing shows the dimensions the line follows — the
ground surface at elevation 10, the wall reaching down to elevation 7, and the
two base corners the maximum depth supplies. It draws the wall as a single
vertical line; the table gives that line a width, three vertices at 29.9, 30 and
30.1, which is what makes the wall's two faces separate boundaries of the flow
region:

![The profile line's vertices](../seep/images/clay_blanket_geometry.png){width=650}

| x (m) | y (m) |
| :---: | :---: |
| 0 | 10 |
| 20 | 10 |
| 29.9 | 10 |
| 30 | 7 |
| 30.1 | 10 |
| 50 | 10 |

Three of those six vertices are the flat ground surface, at x = 0, 20 and 50. The
middle three are the **sheetpile**: the line dives from (29.9, 10) down to
(30, 7) and comes straight back up to (30.1, 10), cutting a 0.2 m slot into the
top of the section. The mesh follows the profile line, so the slot becomes a
narrow notch that the elements have to go around, and its two faces — carrying no
boundary condition — are no-flow. A cutoff wall is modeled this way rather than as
a material: as a slit in the flow region that water cannot cross.

**Boundary conditions** — two specified-head blocks:

| Block | Type | Value (m) | From | To |
| --- | --- | :---: | :---: | :---: |
| Seep BC #1 | `head` | 13 | (0, 10) | (20, 10) |
| Seep BC #2 | `head` | 10 | (30.1, 10) | (50, 10) |

The upstream head of 13 m is the ground at elevation 10 with 3 m of water on it.
It stops at x = 20, not at the wall, and the 10 m of ground surface between x = 20
and the wall has no boundary condition. That gap models the clay blanket: an
impervious blanket is modeled by the absence of a boundary condition, because a
boundary with nothing on it is a no-flow boundary. The blanket forces the water to
enter the ground 10 m further upstream than the wall, which lengthens every flow
path under it. The downstream head of 10 m is the
tailwater standing at ground level, applied from the far side of the sheetpile slot
out to the end of the section.

The remaining boundaries — the base at elevation 0 and the two vertical ends —
have no boundary condition and are therefore no-flow. The base is the rock the silt sits on.
Treating the ends as no-flow is a judgment call: the section is drawn far
enough either side of the wall that the flow has become horizontal by the
time it reaches them, so nothing crosses.

These tables contain the entire model. The vertex table is laid out exactly as
its destination is — the `profile` worksheet and Studio's profile editor, same
columns in the same order — so select its block of values, copy, and paste it
straight into the sheet or editor. Type the material properties and the two
boundary blocks instead: the worksheets and the editors hold those values in
separate cells and fields, not in the tables' layout.

---

## Choose how you want to build it

There are three ways to get this model into XSLOPE. They produce the same model —
pick one and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** —
   hand Studio's assistant the drawing (or a paragraph describing the section) and
   let it build the model, then check its work. This is the fastest path.
2. **[Build the Excel input file](#b-building-the-excel-file)** — fill in the
   template worksheet by worksheet. This is the next-fastest path, and it shows
   you exactly what the file contains.
3. **[Build it in Studio](#c-building-the-problem-in-studio)** — enter the data
   through Studio's editors, watching the section redraw as you go.

Whichever you choose, rejoin at [Building the mesh](#building-the-mesh).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

### What you need first

The assistant is bring-your-own-model: it does nothing until you give it a
provider and credentials. That setup is a one-time job, described in
[The AI assistant](building_models.md#the-ai-assistant).

### Give it the problem

The drawing at the top of this page shows the geometry, the conductivity and the
two water levels.

1. Right-click the problem figure at the top of this page and choose **Copy image**.
2. Click in the assistant's chat box and press Ctrl/Cmd+V to attach it.
3. Type `Build this model` and press **Enter**.

A section this simple is faster to describe than to paste, and a description works
with a model that has no vision. Use this instead if you prefer:

<div class="prompt-block" markdown>
```text
Build a seepage model of flow under a sheetpile wall. The foundation is a single silt layer, 50 m long and 10 m deep on impervious rock, with a level ground surface at elevation 10 and the base at elevation 0. Hydraulic conductivity is 30 m/yr, isotropic. A sheetpile wall at x = 30 penetrates 3 m, so add a narrow slot in the profile line: vertices at (29.9, 10), (30, 7) and (30.1, 10). Upstream there is 3 m of water on the ground, so put a specified head of 13 m along the ground surface from x = 0 to x = 20. From x = 20 to the wall the ground is covered by an impervious clay blanket, so leave that stretch with no boundary condition at all. Downstream the tailwater is at ground level, so put a specified head of 10 m from x = 30.1 to x = 50. Units are SI and the time unit is years.
```
</div>

The assistant builds into the open project, not into a file: its work appears on
the canvas immediately, and each change it makes goes on the undo stack as its own
labeled step. Nothing is saved until you use **Save As**.

### Check its work

Check what it built against the section it was
given, and correct it in the same conversation — plain sentences work, and each
correction is undoable.

- **The blanket is a gap in the boundary condition, with no material of its own.**
  Check this first: the drawing shows the blanket as a colored layer, so the
  assistant may add it as a second material. If a low-conductivity layer was added
  over x = 20 to 30, say: *"The clay blanket is impervious — remove that material
  and model it by leaving the ground surface from x = 20 to x = 30 with no
  boundary condition."*
- **Two specified-head boundaries and no exit face.** With the soil's
  unsaturated settings blank, the problem is confined; an exit face would make
  the solver iterate for a phreatic surface that does not exist here.
- **The upstream head is 13, not 3.** A head is a total head, measured from the
  same datum as the geometry, so 3 m of water on ground at elevation 10 is a head
  of 13.
- **The sheetpile slot reaches elevation 7** and is narrow — a tenth of a meter
  either side of x = 30. If the profile line has the wall as a single vertical
  segment, the mesh has nothing to go around and water will cross it freely.
- **The time unit is declared.** Conductivity, flux and discharge all carry a time
  dimension, and XSLOPE labels them with whatever **Time** says. Leave it blank and
  the plots and forms show these quantities unlabeled.
- **One material, k₁ = k₂ = 30**, with no strength properties. A seepage-only model
  needs none.

Then open the [completed model](../seep/files/xslope_clay_blanket.xlsx) beside
yours and compare. Continue at [Building the mesh](#building-the-mesh).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy
under a name of your own.

Fill the worksheets in the order the model depends on them: `main` first, since
the unit system and time unit it declares are what every number after it means;
then the material; then the geometry; then the boundary conditions.

### 1. The `main` worksheet

This sheet needs exactly three edits:

1. Set `main!D8` **Units** to `SI`. XSLOPE never converts between systems — the
   declaration states what the numbers you type already mean, and drives the
   unit labels on the plots.
2. Set `main!D9` **Time** to `yr`, the base this model's conductivity is
   stated in. On a seepage model this field puts
   `m/yr` on the material form and `m³/yr per m` on the flow net's title.
   Left blank, the arithmetic is unchanged but the results carry no unit
   labels.
3. Set `main!D10` **Unit weight of water** to `9.81` kN/m³, the SI value. That
   cell holds a plain number — the template ships with the Imperial `62.4`
   lb/ft³ in it — so declaring `SI` above does not change it. Studio's Global
   parameters form fills it when you pick a unit system; the worksheet does not.

Nothing else on the sheet applies to this model — the crack and seismic
entries, the mesh presets, **Tension SRF (FEM)**, **Side BC** and
**Water loads** all belong to stability analyses or to choices made later at
mesh time. Leave them however they stand.

![The finished main worksheet](images/seep01_sheet_main.png)

### 2. The `mat` worksheet

The `mat` sheet is wide, and a seepage-only material fills one band of it: the
**Seepage** band at columns AG–AQ. Type the material properties from the table
above into the first row of the table, row 11:

![The seepage band of the finished mat worksheet](images/seep01_sheet_mat.png)

`k1` is the major principal conductivity and `k2` the minor one, with `alpha`
the rotation of those principal directions from the x-axis in degrees.
Setting `k1 = k2 = 30` makes the soil isotropic, and at that point `alpha`
means nothing and stays `0`. The `unsat` column and every column after it
stay blank: they belong to the unsaturated and transient analyses of the
next tutorials, and a confined steady problem reads none of them.
[SEEP-2](seep02_johnson_dam.md) is where they come into play.

Everything to the left of the Seepage band — unit weight, strength option,
cohesion, friction angle — stays empty. A stability analysis would need them; this
one does not read them.

### 3. The `profile` worksheet

A profile line is the *top* of a material layer: everything below it, down to the
next profile line or the maximum depth, is that layer's material. Here one line on
one material defines the whole flow region, closed from below by the rock.

1. `profile!B2` **Max Depth** = `0`. This is an *elevation*, not a thickness: it
   places the impervious base at elevation 0, 10 m under the ground surface.
2. Profile Line #1 — set its **Mat ID** to `1`, and enter (or copy-paste) the six
   points from the table above into the `x` / `y` columns beneath, left to right.

![The finished profile worksheet](images/seep01_sheet_profile.png)

The three middle rows are the sheetpile. Enter them exactly: 29.9, then 30 with
y = 7, then 30.1. The 0.1 m offset either side is what gives the slot a width, and
the width is what makes its two faces separate boundaries of the flow region, so
no element can bridge them and no water can cross. A wall entered as a single
vertical line at x = 30 leaves the ground surface unbroken, and the mesh covers it
as though it were not there.

### 4. The `seep bc` worksheet

This sheet holds ten boundary tables, each a head, flux, reservoir, or exit face
as its type cell says. This problem uses two, both heads, and no exit face.

1. Seep BC #1 — the type cell `B3` = `head`, the value cell `C3` = `13`, and
   the two points `(0, 10)` and `(20, 10)` in the `x` / `y` columns beneath.
2. Seep BC #2 — the type cell `E3` = `head`, the value cell `F3` = `10`, and
   the two points `(30.1, 10)` and `(50, 10)`.

![The finished seep bc worksheet](images/seep01_sheet_seep_bc.png)

Leave the other eight tables empty. With no exit face, and the soil's
unsaturated columns blank, the problem is confined;
an exit face here would send the solver looking for a phreatic surface in a domain
that is saturated throughout.

Leave the ground surface between x = 20 and x = 29.9 out of both blocks. The
no-flow default on that stretch models the clay blanket.

Save the file, and continue at [Building the mesh](#building-the-mesh) — open the
file in Studio and mesh it there.

---

## C — Building the problem in Studio {#c-building-the-problem-in-studio}

Start with **File → New**, an empty project, and switch the toolbar's **Mode**
selector to **Seepage** (or press `Ctrl+2`). The mode decides which analysis the
run buttons start — **Run Seep…** rather than **Run LEM…** — and puts **Build
Mesh…** beside it, which only the finite element workflows need. The **Inputs**
tree is the same in every mode, **Seep BC** included, because one file holds the
inputs for all three analyses. Work down the tree in the order the model depends
on: settings, then the material, then the geometry, then the boundary conditions.

### 1. Global parameters

Click **Global parameters** and set **Units** to `SI`. The unit weight of water
fills itself with `9.81`.

Then set **Time** to `yr`. This field has no effect on a limit equilibrium model;
here it makes the material form label its conductivity boxes
`k1 (m/yr)` and the solution title read `m³/yr per m`. XSLOPE never converts, so
the declaration states what the conductivity you are about to type already means.

Leave the tension crack and seismic fields at `0`, and the two FEM fields empty.

![The global parameters form](images/seep01_studio_global.png)

Click **OK**.

### 2. Materials

Click **Materials**. The editor opens on **Table view**, one material per row, with
a row of toggles above it labeled **Show parameters for:** that decides which
columns the table shows. There are four — **LEM**, **Seepage**, **FEM** and
**Reliability** — and each is remembered between sessions, so the table may not
open with the same ones ticked as the capture below. Leave **Seepage** ticked and
untick the other three: the table then shows the seepage band and nothing else,
which on this model is the whole material.

Press **Add row**, and fill it:

1. **name** = `soil`.
2. **k1 (m/yr)** = `30` and **k2 (m/yr)** = `30`.
3. **alpha** = `0`.
4. Leave **unsat** and everything after it alone — the editor shows the
   `lf` default for the blank cell. Those columns belong to the unsaturated
   and transient analyses of the next tutorials; a confined problem
   evaluates none of them.

![The materials editor with the Seepage columns showing](images/seep01_studio_materials.png)

The unit suffix in the column headers comes from the **Time** setting in the
previous step. If those headers read `k1` with no unit, go back and set it.

### 3. Profile lines

Click **Profile lines**, then **Add line**:

1. Set **Max depth (bottom boundary elevation):** to `0`. This is an *elevation*,
   not a thickness: it places the impervious base 10 m below the ground surface.
2. Set **Material:** to `1: soil`.
3. Copy the two columns of the vertex table above and paste them into the
   grid in one stroke — or type them, pressing **Add row** five times for the
   rows after the first.

There are two ways to enter a line: type or paste its points into the table, or
click them in the preview. Both fill the same table, and you can mix them. This
tutorial pastes them from the table above.
[LEM-6](lem06_polygon_geometry.md#c-building-it-in-studio) draws a zone by
clicking, with each corner snapping to a grid.

![The profile lines editor](images/seep01_studio_profile.png)

The preview redraws as you type, so the sheetpile shows up as soon as its three
vertices are in: a thin spike dropping from the ground surface at x = 30 down to
elevation 7. If the preview shows a wide V instead of a thin spike, one of
the 29.9 / 30.1 values is wrong.

Click **OK**.

### 4. Boundary conditions

Click **Seep BC**. The editor opens on **Set 1**, with a list on the left holding
every boundary in the set, and the selected one's type, value, and points beside
it. The preview on the
right draws every boundary over the section with the selected one highlighted;
clicking a boundary in the preview selects it in the list. (**Set 2** is the
second boundary set a rapid drawdown analysis uses; it stays empty here.)

Press **Add boundary**, and fill the upstream boundary:

1. Leave **Type:** at `head`. Of the other types, `reservoir` holds a node at the
   level only while that node is submerged and releases it to seep when the water
   line drops below it — which matters when the pool falls or the boundary is drawn
   up a slope, and changes nothing on a level boundary that is under water at all
   times. The `flux` and `exit face` types come up in later tutorials.
2. **Head value (m):** = `13`.
3. Enter `0, 10` in the blank row the new boundary starts with, then **Add row**
   once and enter `20, 10`.

![The seepage boundary conditions on the upstream head](images/seep01_studio_seep_bc.png)

Press **Add boundary** again for the downstream boundary — **Type:** `head`,
**Head value (m):** `10`, points `30.1, 10` and `50, 10`.

Do not add an exit face. With no exit face, and
the soil's unsaturated settings blank, the problem is confined.

Leave the ground between x = 20 and x = 29.9 out of both blocks. The no-flow
default on that stretch models the clay blanket.

Click **OK**, and continue below.

---

## Building the mesh

However you built it, you now hold the same model. A limit equilibrium analysis
would run on it as it stands; a seepage analysis cannot, because the finite element
method needs the flow region divided into elements first. Compare your Inputs view
against this before meshing anything:

![The finished model](images/seep01_inputs.png){width=1000}

The dark dashed segment from x = 0 to x = 20 is the upstream specified-head
boundary, and the light line above it at elevation 13, with the inverted triangle,
is the water level that head stands for. Downstream the two coincide: the tailwater
is at ground level, so the light water line at elevation 10 lies directly on the
dashed boundary from x = 30.1 to x = 50 and hides it. The stretch of ground between
the two has neither, which is the blanket. The hatched line at elevation 0 is
the maximum depth, and the spike at x = 30 is the sheetpile.

Click **Build Mesh…**.

**Element type** decides the order of the interpolation inside each element. The
dialog opens on **Quadratic triangles (tri6)** — the safe default, because a
finite element stability analysis requires a quadratic mesh (a limit equilibrium
analysis does not; it reads only pore pressures from the seepage solution).
Change it to **Linear triangles (tri3)** — three nodes at the corners, head
varying linearly across the element. That is enough for a stand-alone seepage
analysis: head is a scalar field, and the smaller system solves faster. In the
[mesh study](#how-fine-the-mesh-has-to-be) below we build this section with all
five element types and measure how much the choice moves the answer.

Element type is the only control this build changes. Everything below it stays at
its default, so the dialog now stands as your settings leave it:

![The Build Mesh dialog](images/seep01_studio_build_mesh.png)

**Auto-size from geometry** is ticked, and **Size divisions** below it sets the
element size to the width of the section divided by that number. Leave it at
`100`: the section is 50 m wide, so the element size is 0.5 m. The grayed
**Target element size** box does not follow the divisions — it holds whatever
size the model itself declares, and this model declares none, so it sits at the
dialog's own `1.000`. The size the build actually uses is the one the Log states
when the mesh is built. Untick **Auto-size from geometry** to
type a size directly instead — useful when you are comparing meshes, which is what
we do in the [mesh study](#how-fine-the-mesh-has-to-be) below.

**Quadrilateral style** is dimmed, because it applies to quadrilateral element
types and this mesh is triangles.

Leave **Refine near features** unticked for now. It drives the element size down
locally around cracks, notches, thin zones and structural lines, and this section
has a feature that wants it — in the
[refinement step](#refining-at-the-sheetpile-toe) below we turn it on and measure
what it buys.

Click **Build**. The Log pane reports the size of what it built, and the mesh
appears with the boundary nodes marked on it:

```text
Auto element size: 0.500 (slope width / 100 divisions)
Building tri3 mesh, target size 0.5…
Mesh built: 2490 nodes, 4726 elements.
```

![The mesh and its boundary nodes](images/seep01_mesh.png){width=1000}

**2,490 nodes and 4,726 triangles** — the element count is on the figure's title
as well, and the node count comes from the log line. The blue squares are the
specified-head nodes, 82 of them, and the two stretches they cover are the two
boundaries. Everything they do not cover — the base, the two ends, the 10 m of
ground under the blanket, and both faces of the sheetpile slot — is no-flow, which
is why we check this picture rather than trusting the sheet: a no-flow
boundary is invisible in the input, and the only way to see it is to see where the
markers stop.

---

## Running the analysis

Click **Run Seep…**:

![The Run Seepage dialog](images/seep01_studio_run_seep.png)

**Convergence tol** is the head-change tolerance the unconfined iteration stops
at, and on a confined problem it is inert — there is no iteration to stop. Leave
it at `0.0001`, and leave **Max iterations** at `400`; both belong to the
unconfined iteration we work through in SEEP-2.

The **Model checks** column beside the controls reads *No problems found for this
run*. Check it before clicking **Run**: a conductivity of zero, a
boundary set that drives no flow, or a mesh built against a different material
table each produce a finished-looking number, and this column lists such problems
before the solve.

Click **Run**. The Log pane reports which path the solver took:

```text
Solving CONFINED seep problem...
Number of fixed-head nodes: 82
Number of exit face nodes: 0
```

With zero exit-face nodes and no unsaturated law on the soil, the problem is
confined, so a single direct solve finishes it.

The solution view arrives with a **Display** panel in the left dock, holding the
plot options of whichever result view is showing
([The Display dock](../studio/interface.md#the-display-dock)). This is how the
view opens:

![The solution as it first draws, at the default 20 contour levels](images/seep01_solution_arrival.png){width=1000}

The black lines are contours of total head and the blue lines are flow lines —
[Reading the flow net](#reading-the-flow-net) below takes them one family at a
time. Before reading anything, try two of the Display options. Tick **Filled
contours**, and the head field becomes a colored wash under the same lines, with
a colorbar for reading values anywhere in the section:

![The same solution with Filled contours ticked](images/seep01_solution_filled.png){width=1000}

Untick it again — the wash is good for seeing the field at a glance, but the
flow net is what we read here. Every change in the panel re-draws the
solution already in hand; nothing is re-solved.

The second option is **Contour levels**: **set it to 10**; it opens at `20`. It
fixes how many lines of both families are drawn, and the arrival view shows what
20 does on this problem — the lines crowd together near the wall, where the head
changes fastest. At 10 the lines can be counted, for the reason given in
[Reading the flow net](#reading-the-flow-net) below, and every seepage figure from
here on is drawn at 10.

![The seepage solution](images/seep01_solution.png){width=1000}

**The total discharge is 40.111 m³/yr per m.** That trailing *per m* states a
convention. The section has no thickness, so every flow quantity a two-dimensional
analysis reports is **per meter of wall measured along its length**: the discharge
under a 60 m stretch of this wall is 60 × 40.111 = 2,406.7 m³/yr. Everything else
a two-dimensional analysis produces carries the same convention — a slice weight, a
reinforcement force, a pile row's share of the soil — and it is the easiest place
to be out by a factor of the wall length.

<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep, element_type=tri3, size_divisions=100, expected_flowrate=40.111, tolerance=0.005 -->

The head ranges from **10.000 m to 13.000 m**, which is the two boundary values and
nothing outside them. That is a property of the governing equation rather than a
coincidence: with no sources or sinks inside the region, the head field can have no
interior maximum or minimum, so every head in the ground lies between the highest
and lowest boundary head. Pore pressure runs from **0 to 126.8 kPa**, the larger at
(0, 0), the base under the upstream pool. It never goes negative, and the two
numbers above are why: the lowest head anywhere is 10 m and the highest elevation
anywhere is also 10 m, so the pressure head *h* − *z* cannot be less than zero
anywhere in the section.

---

## Reading the flow net

The solution plot is a **flow net**: two families of lines that together describe
the whole head field.

The black lines are **equipotentials** — contours of total head. Along one of
them, the head is the same everywhere, so a standpipe anywhere on it stands to
the same level. There are as many as **Contour levels** asks for, evenly spaced
between the two boundary heads, which is where the 10 we set above lands.
The outermost two lie on the boundaries themselves, so eight are visible inside
the ground, and they divide the 3 m head drop into **nine equal drops of
0.333 m**.

The blue lines are **flow lines**, and they are not paths traced by following the
velocity around. They are contours of a **stream function**, a companion field
computed by a second finite element solve on the same mesh. Water flows along a
flow line and never across one, so the strip between two adjacent flow lines is a
**flow channel** carrying a fixed share of the total discharge. The impervious
boundaries are flow lines too, since no water crosses them either: the rock base
and the two ends bound the flow from below, and the blanket and the two faces of
the sheetpile slot bound it from above. Three flow lines are drawn between them,
which makes **four flow channels**.

The two families cross at right angles wherever the soil is isotropic, and the
number of flow lines is not a drawing choice. A flow net reads correctly only when
its cells come out as **curvilinear squares**, and for such a net the discharge is

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

with *N<sub>f</sub>* the number of flow channels and *N<sub>d</sub>* the number of
head drops. XSLOPE knows *q* from the solve and *N<sub>d</sub>* from the contour
count, so it computes the *N<sub>f</sub>* that satisfies the identity and draws
that many flow lines. The channel count on the screen is therefore derived from
the discharge rather than an independent check on it.

The two counts are not on equal footing. *N<sub>d</sub>* is a whole number by
construction — the contour count chooses it, and the drops are equal because the
levels are evenly spaced. *N<sub>f</sub>* is whatever the physics returns,

$$ N_f = \frac{q \, N_d}{k \, \Delta h} = \frac{40.111 \times 9}{30 \times 3} = 4.011 $$

and nothing obliges it to come out whole. On this problem, nine drops happen to
land it within 0.3% of exactly four, so the conventional hand calculation can be
made with the counts on the picture. Reading 4 and 9 off the screen gives

$$ q = 30 \times 3 \times \frac{4}{9} = 40.0 \text{ m³/yr per m} $$

against the finite element answer of 40.111, and the 0.3% between them is the
rounding above and nothing else.

The contour count was set to 10 for this reason. Left at the panel's default of 20 levels,
the same solution gives *N<sub>f</sub>* = 8.47 against 19 drops — nowhere near
whole — and reading the rounded 8 channels off that picture gives
30 × 3 × 8/19 = 37.9, 5.5% under the answer it was drawn from. A net can be
counted only when the channel count lands close to a whole number, and on this
problem 10 levels gives that.

A flow net drawn by hand on graph paper is a legitimate solution to a confined
seepage problem and was the standard one for decades; what the finite element solve
adds is speed, a field you can query at any point, and independence from how well
you draw curves.

The ratio *N<sub>f</sub>*/*N<sub>d</sub>* = 4/9 is the **shape factor**, and on
this problem it is a property of the geometry alone — the length of the blanket,
the depth of the sheetpile, the thickness of the layer. It does not depend on the
head or on the conductivity, which is what we measure in the
[conductivity sweep](#discharge-against-conductivity) below.

---

## Reading the gradient field

The gradient field shows where the head falls fastest, and seepage failures are
assessed from it. The **hydraulic gradient** is the rate at which
head falls with distance, and where flow exits the ground at a gradient
approaching the critical value — about 1.0 for most soils — the seepage force
starts lifting the soil grains. The backward-eroding channel that starts is
**piping**, the classic failure of sheetpile-supported excavations, and the
gradient plot shows where it can start.

To draw it, make three changes in the **Display** panel: set **Variable** to
`Hydraulic gradient magnitude`, tick **Filled contours** back on — the gradient
reads as a filled field, not a flow net — and untick **Flow lines**:

![Hydraulic gradient magnitude](images/seep01_gradient.png){width=1000}

The gradient is largest where the equipotentials of the head plot crowded
together. It is smallest across the two
ends: over the outer 5 m at each, the largest gradient anywhere is 0.015 upstream
and 0.022 downstream, and the head varies by 0.09 m and 0.14 m. This confirms
that the section was drawn wide enough: almost no water moves near the ends, which
is what the no-flow ends assume.

The two peaks are at the sheetpile toe at (30, 7), where the whole flow has to turn
around the end of the wall, and at (20, 10), the upstream edge of the clay blanket,
where the held 13 m head ends and the no-flow blanket begins. Both are
**singularities** — points where the exact solution's gradient is infinite, so no
mesh ever resolves them and every mesh reports whatever its own spacing can reach.

What makes a point singular is the angle the boundary turns through there, in
combination with the boundary conditions on its two sides. A held head meeting a
no-flow face is not by itself a defect — the same pair meets at (0, 10), where the
upstream head runs into the no-flow end wall, and the gradient there is part of
the 0.015 just measured. The difference is the corner. At (0, 10) the flow turns a
right angle off the end wall onto the surface, and the local solution stays
smooth; at (20, 10) the ground runs straight through the junction, and switching
from inflow to no-flow with no corner to turn through is what drives the gradient
toward infinity. The toe is the other singular shape — a slit tip the boundary
doubles back around, with the whole flow squeezing past it. In the next section
we measure what the two of them do to the answer.

---

## How fine the mesh has to be {#how-fine-the-mesh-has-to-be}

A finite element answer is an answer for the mesh it was computed on, and the only
way to measure how much the mesh affects it is to solve the same model again on a
finer one. Rebuild the mesh at a range of element sizes — untick **Auto-size from
geometry** and type each size into **Target element size** — and run each one:

| Target size (m) | Nodes | Triangles | q (m³/yr per m) |
| :---: | :---: | :---: | :---: |
| 2.0 | 191 | 316 | 41.978 |
| 1.0 | 670 | 1,212 | 40.796 |
| 0.5 | 2,490 | 4,726 | 40.111 |
| 0.25 | 9,607 | 18,708 | 39.786 |
| 0.125 | 37,656 | 74,300 | 39.618 |

The discharge falls at every refinement and never turns around, so the coarse
answers are **wrong in a known direction**. Between
the coarsest mesh and the finest the discharge drops 5.6%, and the 0.5 m mesh the
run above used is 1.2% above the 0.125 m one. A coarse mesh cannot resolve the
crowding of the equipotentials at the two singular points, so it under-states how
much the flow has to squeeze around the wall, and over-states how much gets
through.

The sequence also does not converge to a value. The
gradient at each of those two points is infinite in the exact solution, so each
halving of the element size resolves more of an unbounded peak, and the discharge
keeps decreasing slowly. In practice the refinement stops where the
change stops mattering: going from 0.25 m to 0.125 m nearly quadrupled the node
count and moved the discharge by 0.4%.

At the default meshing convention of the section width divided by 120 — an element
size of about 0.42 m — the discharge is **39.983**, and it lands between the 0.5 m
and 0.25 m rows, where the sequence places it. A seepage discharge should
therefore be reported with the mesh it was computed on.

<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep, expected_flowrate=39.983, tolerance=0.05 -->
<!-- Element-type coverage (saturated/confined): solve with tri3, tri6, quad4, quad8, quad9. -->
<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep_elements, expected_flowrate=39.983, tolerance=0.05, target_size=1.5 -->

The element type moves the answer the same way, and more cheaply. The quadratic
types (`tri6`, `quad8`, `quad9`) have extra nodes at the element midsides and let
the head vary quadratically across the element; `quad4` is the linear
quadrilateral, the four-cornered counterpart of tri3. Meshing the same section at
a 1 m target size with each of the five element types gives:

| Element type | Nodes | Elements | q (m³/yr per m) |
| --- | :---: | :---: | :---: |
| `tri3` | 670 | 1,212 | 40.796 |
| `tri6` | 2,551 | 1,212 | 39.866 |
| `quad4` | 568 | 503 | 40.289 |
| `quad8` | 1,638 | 503 | 39.838 |
| `quad9` | 2,141 | 503 | 39.714 |

The three quadratic types land within 0.4% of each other, and each sits below the
linear type built on the same element layout — 2.3% below for the triangles, 1.1%
for the quads — because a quadratic element can bend its head field across itself
where a linear one has to stair-step it. Quadratic triangles at 1 m
reach 39.866 on 2,551 nodes, which is a better answer than linear triangles at
0.5 m reach on 2,490 — the same size of system, spent on element order instead of
element count. On a model that will also be used for a finite element stability
analysis, quadratic elements are required:
linear triangles and quads become artificially stiff under the incompressible
plastic flow of a Mohr-Coulomb collapse and return a factor of safety that is too
high, by 21% for tri3 and 11% for quad4 on the benchmark under
[Element type and volumetric locking](../fem/overview.md#element-type-selection-and-volumetric-locking).

---

## Refining at the sheetpile toe {#refining-at-the-sheetpile-toe}

Halving the element size everywhere is a blunt way to resolve two singular points.
The gradient plot showed that almost all of the section is flowing gently and that
the high gradients are concentrated in two small regions, so the refinement can be
concentrated there too.

Open **Build Mesh…** again, leave the element type and the size divisions where
they are, tick **Refine near features**, and raise **Refinement factor** from its
default of `3` to `4`, which puts the local element size at 0.125 m — the finest
size in the mesh study — around the toe alone:

![The Build Mesh dialog with feature refinement on](images/seep01_studio_build_mesh_refine.png)

The refinement factor is the ratio the local element size is driven down by: with a
0.5 m target and a factor of 4, elements near a detected feature are built at
0.125 m and grow smoothly back to 0.5 m away from it. The features it looks for
are the ones a mesh usually fails at — reinforcement and pile lines, thin material
zones, and crack and notch tips — which is what the bottom of the sheetpile slot
is. Crack tips are refined twice as strongly as the rest, so the mesh at the toe
is finer still.

**Refine thin zones** below it starts unticked on a seepage model like this one.
It is a guarantee for a strength reduction rather than a second refinement
setting: it makes sure a thin material layer gets enough rows of elements across
it to carry a shear band, whatever the element type, and Studio ticks it by
default when every material has a Young's modulus, a model set up for FEM.
Ticking it changes nothing else: the feature refinement above is left exactly as
you set it. This model has one material and no thin layer, so the setting changes
nothing here either way.

Click **Build**. At section scale the two meshes look the same; at the toe they do
not:

![The mesh at the sheetpile toe, uniform and refined](images/seep01_tip.png){width=1000}

In the 3.2 m window drawn here the uniform mesh has **48 nodes** and the refined
one has **297**. The toe is a node on both meshes; its nearest neighbor moves from
**0.500 m away to 0.048 m**, and the count of nodes within half a meter of it goes
from 1 — the toe itself — to 114. The whole mesh grew from 2,490 nodes to 2,753 —
11% — because everything more than a couple of meters from the toe is untouched.
The refinement does not reach the blanket edge. The detector works from the
geometry — notch tips, embedded lines, thin zones, material interfaces — and the
blanket edge is a flat stretch of ground whose singularity comes only from the
boundary conditions, which the detector does not use. The largest gradient within
half a meter of (20, 10) is 0.4297 on the uniform mesh and 0.4295 on the refined
one. The discharge comparison below shows that leaving the blanket edge unrefined
has almost no effect.

Run it again:

![The seepage solution on the refined mesh](images/seep01_solution_refined.png){width=1000}

**39.775 m³/yr per m**, against 40.111 on the uniform mesh of nearly the same size.
The uniform mesh needs to be built at 0.25 m — **9,607 nodes** — to reach 39.786,
which is the same answer to three figures. The comparison also covers the
unrefined blanket edge: the 0.25 m mesh refines it along with everything else, the
feature-refined mesh leaves it at 0.5 m, and the two discharges differ by 0.03% —
the toe sits in the throat the whole flow passes through, and it carries
essentially all of the discharge's mesh error. The refinement reaches that answer
with a 3.5× smaller system, and on a problem where the solve is fast that is a convenience; on a
large model, or on the finite element stability analysis that would run on the same
mesh afterward, it is a large saving in solve time.

The local gradient shows what the refinement is actually resolving. The largest
gradient within half a meter of the toe reads **0.325** on the uniform mesh and
**1.068** on the refined one. This is not a converging estimate: the exact
gradient at the toe is infinite, and the computed value will keep climbing at
every refinement. Convergence is therefore judged on the discharge rather than on
the gradient at the toe: the discharge is an integral
of the flow field over a boundary and converges, while a point value at a
singularity does not converge to anything.

---

## Discharge against conductivity {#discharge-against-conductivity}

The last step measures how the discharge changes when
the soil's hydraulic conductivity changes — the input a site investigation is
least sure about, and often by an order of magnitude.

Studio sweeps it from **Run → Parametric…**, which in seepage mode takes the total
discharge as its output quantity instead of a factor of safety. We fill the
dialog in one control at a time:

- **Mode** = `Design (q target)`, which sweeps one parameter between stated bounds
  and reports where the discharge reaches a target you name. Two more are open
  here: `Sensitivity (tornado + plots)`, which moves several parameters a
  percentage either side of their current values and ranks them, and
  `Back-Analysis (target q)`, the same single-parameter sweep run backwards from a
  discharge you have measured. A fourth, `Factor of safety vs time`, is listed but
  grayed out, since a factor-of-safety curve needs a stability engine and the
  seepage solution is an input to this run;
  [COMBO-3](combo03_fs_vs_time.md) is the tutorial that runs it.
- **Convergence tol** = `0.0001`, the same solver control the Run Seepage dialog
  has and with the same meaning: every step of the sweep is one of those
  runs.
- **Material / BC** = `soil`. The list holds one entry per material, plus
  **Boundary heads** for sweeping a specified head instead of a soil property.
- **Property** = `k1`. In seepage mode the list is the material's seepage
  properties and nothing else — `k1`, `k2`, `alpha`, `kr0`, `h0`.
- **From** `30`, **To** `300`, **Steps** `10` — the bounds and the number of solves
  spread across them, starting at the model's own conductivity so the first swept
  point is the run already made.
- **Target q** = `100`, the discharge the sweep is asked to locate. It reports the
  parameter value that reaches it, interpolating between the two solves that
  bracket it, and says which way to widen the range if nothing does.

![The Parametric dialog set up as a conductivity sweep](images/seep01_studio_parametric.png)

Each step is one seepage solve on the mesh already built, and there are eleven of
them — the model as it stands, plus the ten swept values — so the sweep costs
about eleven runs. On this mesh that is under a second. It reports:

```text
q = 100 at seep:soil:k1 = 126.1 (interpolated between solves).
```

![Discharge against hydraulic conductivity](images/seep01_q_vs_k.png){width=900}

The orange series is that sweep, and it is **not** a straight line: from 30 to
300 m/yr the discharge only rises from 40.1 to 150.6, so q/k₁ falls from 1.337 to
0.502 across the range. The reason is that the sweep changes one principal
conductivity and not the other. At the start of it the soil is isotropic; by the
end k₁ is ten times k₂, and the soil is **anisotropic** — water moves more easily
along one direction than across it. That is a different flow problem: the head
field itself changes shape, and the shape factor with it.

Scale **both** principal conductivities together and the answer is exactly
proportional. The dialog sweeps one property at a time, so the blue series was
made outside it, by writing a short Python function that sets k₂ equal to k₁ at
each step and handing it to the same sweep routine the dialog drives
([Sweeping other quantities: `modify=`](../parametric/sensitivity.md#sweeping-anything-else-modify)
shows how). Writing that function is beyond the scope of this tutorial — and it
is exactly the kind of task to hand the
[AI assistant](#a-building-it-with-the-ai-assistant): ask it to sweep both
conductivities together from 30 to 300 and plot the discharge against k, and it
writes and runs the function for you. The series sits on the proportional line
through the origin to eight significant figures: q/k = 1.33704613 at 30 m/yr and
at every one of the ten values up to 300.
Checking the claim in Studio needs no sweep at all: set both conductivities to
`300` in **Materials** and re-run, and on the same mesh the discharge comes back
exactly ten times the k = 30 value — 401.11 against this section's 40.111.

This is not a numerical coincidence, as the head field shows. Comparing the
solved head at every node against the first of the ten runs, the largest difference
anywhere is 3 × 10⁻¹³ m — machine rounding on a 3 m head drop. **Scaling an
isotropic conductivity does not change the head field at all.** For a homogeneous
region driven entirely by specified heads, a constant conductivity multiplies both
sides of the governing equation and cancels out of it; the head field is a property
of the shape of the region and its boundary values, and the conductivity enters
only afterward, when Darcy's law turns that field into a velocity. So the shape
factor of 4/9 the flow net was read off is fixed, and

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

accounts for the whole result: the discharge is proportional to *k*, proportional to the head
drop across the section, and otherwise a matter of geometry. The head drop behaves
the same way and for the same reason — moving the upstream head from 11 m to 15 m,
a drop of 1 m to 5 m, gives q/Δh = 13.370461 at every one of them.

In practice, uncertainty in the conductivity passes straight through
to the discharge, one for one, and no amount of solving improves on that — a *k*
known to within a factor of three gives a *q* known to within a factor of three.
The head field, and everything read off it — the flow net, the pore pressures
that a stability analysis would take from this solution, the gradient at the
sheetpile toe — is **independent of the conductivity** on a problem like this one.
The moment a second material appears, that stops being true and only the ratio of
the conductivities matters. With one soil, *k* cancels completely.

---

## Conclusion

This tutorial covered:

- A confined model built from three inputs — one soil, a profile line whose
  slot is the sheetpile, and two specified-head boundaries — with every other
  edge no-flow by default.
- The solver reading confined off the model: no exit-face nodes and no
  unsaturated law on the soil, so one direct solve and no phreatic surface.
- A discharge reported per meter of wall — the convention every quantity a
  two-dimensional analysis carries.
- Setting the flow net up to be read — ten contour levels making the channel
  count land near a whole number — and reading the discharge back off it by
  counting lines.
- A discharge that keeps falling with refinement, because the section's two
  singular points never resolve — and how element type and local refinement
  reduce that error.
- A discharge exactly proportional to an isotropic conductivity, and not
  proportional when one principal value moves alone.

**Where to go next:** [Tutorial SEEP-2](seep02_johnson_dam.md) is the next
seepage tutorial — an unconfined problem on a zoned dam, where the water table
is part of the answer and the unsaturated conductivity model we left at its
default here starts doing work. The [tutorials index](index.md) lists the series.
[Seepage Analysis](../seep/overview.md) gives the governing equations, the
boundary-condition types in full, and the flow-net rule the channel count follows;
[Seepage and Slope Stability](../seep/seep_slope.md) is how a solved
head field becomes the pore pressure on a slice base, and where the requirement for
quadratic elements comes from.
