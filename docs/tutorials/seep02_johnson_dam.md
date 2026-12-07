---
title: "Tutorial SEEP-2 — Unconfined Seepage Through a Zoned Dam"
description: "Build the Johnson Reservoir dam in XSLOPE — three stacked profile lines and the boundary set an unconfined problem needs — then work the choices that kind of problem forces: the seepage face that decides where the water leaves, the three unsaturated conductivity models run against each other on one mesh, the base material a zoned flow net has to be scaled to, and what the iteration does when the curve gets steep."
---

# Tutorial SEEP-2 — Unconfined Seepage Through a Zoned Dam

Here we work an unconfined seepage problem — one where the water table inside the
ground is part of the answer rather than part of the input — and the choices that
kind of problem forces on the modeler. We cover the boundary conditions an
unconfined problem needs and the seepage face that is peculiar to it, how the
phreatic surface is arrived at and how much water moves above it, the three
unsaturated conductivity models XSLOPE offers and how much each one changes the
answer, the base material a flow net drawn on a zoned section has to be scaled
to, and what the iteration does when the conductivity curve is steep enough to
slow its convergence.

The example is the Johnson Reservoir dam: a 750 ft section with an 80 ft
embankment on a 100 ft foundation, a sand shell over a clay core keyed 40 ft into
the foundation, and 60 ft of water behind it. A zoned dam suits these topics
better than a one-soil section: the choice of base material is no longer obvious,
and the conductivities are far enough apart that the modeling choices change the
numbers.

![The Johnson Reservoir dam](images/seep02_problem_sketch.png){width=1000}

In [Tutorial SEEP-1](seep01_sheetpile.md) we built a one-soil model three
different ways and solved a confined problem on it. Here we build this dam too —
in Studio, once — because a zoned dam adds two inputs that are easier to learn
by building them: a **stack of profile lines** that divides one section
into three materials, and a **boundary set** with the exit face an unconfined
problem requires. (To skip the construction and go straight to the analysis,
download the completed file below and pick the page back up at
[Building the mesh](#building-the-mesh).)

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Seepage</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~40 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model unconfined seepage: how to give a zoned dam
the boundary set the problem needs, how the phreatic surface and the seepage
face are found, how much the three unsaturated conductivity models differ,
and how to scale a flow net on a zoned section.
</div>
<p><span class="tg-pill">three materials</span><span class="tg-pill">profile lines</span><span class="tg-pill">unconfined flow</span><span class="tg-pill">seepage face</span><span class="tg-pill">phreatic surface</span><span class="tg-pill">unsaturated models</span><span class="tg-pill">relative conductivity</span><span class="tg-pill">flow net base material</span><span class="tg-pill">convergence</span><span class="tg-pill">underseepage</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx); open it to skip the construction and start at [Building the mesh](#building-the-mesh)</div>
</div>

---

## The problem

The section is 750 ft long and 180 ft tall at the crest. A 100 ft foundation runs
the whole length of it, on rock at elevation 0. The embankment sits on that
foundation between the two toes, rising at 2:1 on the upstream face to a 20 ft
crest at elevation 180 and falling at about 2.1:1 downstream.

Inside the embankment is a clay **core** — a low-conductivity zone whose job is to
carry the head drop so the shell does not have to. It rises to elevation 165, 15 ft
below the crest, and it is continued downward as a **cutoff key**: a trench dug
40 ft into the foundation, from elevation 100 down to 60, and backfilled with the
same clay. The foundation continues below that key, so the key narrows the
underseepage path rather than closing it. That distinction is measured further
down this page.

The reservoir stands at elevation 160, which is 60 ft of water over the foundation
surface and 20 ft of freeboard below the crest. The tailwater stands at ground
level, elevation 100. The three zones differ in their conductivities — the shell
at 1 ft/day, the core a thousand times lower at 0.001, the foundation between them
at 0.1 — and every result on this page depends on those ratios rather than on
their absolute size.

---

## What an unconfined analysis has to find

A seepage analysis solves for the total head *h* at every point of the ground, and
everything else — pore pressure, velocity, hydraulic gradient, total discharge —
follows from that field by arithmetic. In [SEEP-1](seep01_sheetpile.md) we work
through what total head is and where the governing equation comes from, and the
[Seepage Analysis](../seep/overview.md#governing-equations) page gives the
equations in full.

What separates an unconfined problem from a confined one is the shape of the
saturated region. A **confined** region is saturated everywhere by construction:
the whole domain lies below water, its outline is known before the analysis
starts, and one direct solve produces the answer. An **unconfined** region has a
free surface inside it, and where that surface sits depends on the answer.

The free surface is the **phreatic surface** — the boundary between the saturated
soil below it and the unsaturated soil above it, which is the locus of points
where the pore pressure passes through zero. Below it the soil is saturated and
the pore pressure is positive. Above it the soil is unsaturated: the pores hold
both air and water, and the pore pressure is negative. The pressure head there,
ψ = *h* − *z* in feet of water, is negative; its magnitude −ψ is the **suction**,
and every suction quoted here is that positive number, which is also the quantity
Studio's own conductivity curves are plotted against.

Water still moves through the unsaturated zone, but not as freely. The
conductivity there falls as the suction grows, because the wider pores drain
first and what is left is a thinner, more tortuous path. XSLOPE carries that as a
**relative conductivity** *k<sub>r</sub>*(ψ), a dimensionless factor between 0 and
1 that multiplies the saturated conductivity of the material:
*k<sub>r</sub>* = 1 at and below the phreatic surface, and it falls off above it.
That factor depends on the head, and the head is what is being solved for, so an
unconfined problem is nonlinear and has to be iterated.

XSLOPE reads which of the two it is solving off the model rather than off a
setting. Whenever a soil carries an unsaturated law, or the model has an exit
face, it solves saturated–unsaturated flow and iterates, so the water table finds
its own level. A soil whose unsaturated settings are left blank stays saturated
at any pressure, so a model with no exit face whose soils are all blank is
confined and is solved directly.

---

## Boundary conditions on an unconfined problem

The boundary condition types XSLOPE offers are the same on both kinds of
problem, and are tabulated in
[SEEP-1](seep01_sheetpile.md#boundary-condition-types). Every
boundary condition is defined the same way: by a **polyline** — the sequence of
points along the boundary where the condition applies — with a value beside it
where the type takes one. Three of the types place the water:

**Specified head** (`head`) holds the total head at a stated value along a
polyline, at every node, at all times. A reservoir floor is the usual case, and
the value is a total head measured from the model's own datum, not a depth of
water.

**Reservoir** (`reservoir`) holds a node at the stated level only while that node
is submerged. A node the water has covered and then uncovered by falling is released
to seep, and a node the water has not reached is no-flow. On a steady problem with
the polyline drawn under the water the choice changes nothing: the pool never moves,
so every node stays under it and the two types produce the same solution. The
distinction matters on a **transient** run, where a falling pool leaves nodes
standing above the water; the [Transient Seepage](../seep/transient.md) page covers
the reservoir type.

**Specified flux** (`flux`) prescribes the rate at which water crosses the
boundary rather than the head on it. It is the boundary to use when the known
quantity is a flux: rainfall infiltrating a surface, recharge over a field, a
drain removing water at a set rate.

All other boundaries are **no-flow** by default — the right condition for
bedrock, an impervious liner, a line of symmetry, or the far ends of a section
drawn wide enough that nothing crosses them.

### The seepage face

The fourth type is the one an unconfined problem needs. An **exit face** — a *seepage face* in the older literature — is a boundary
where water may discharge to the atmosphere. A downstream dam slope, an excavation
wall and a cut that seeps are the standard cases.

What makes it different from the other three is that nothing about it can be
stated in advance. The phreatic surface meets the slope at some point; below that
point the face is wet and water is leaving through it, and above it the face is
dry and nothing crosses. Where that point sits is part of the answer, so the
boundary condition cannot be written as a head or as a flux — it is a condition
that switches:

- Wherever seepage is occurring, the pressure on the face is atmospheric, so
  ψ = 0 and the total head equals the elevation.
- Above the discharge point, nothing crosses, so ∂*h*/∂*n* = 0.

XSLOPE resolves this by an **active set** iteration, following SEEP2D. Every node
of the exit face is provisionally held saturated at atmospheric pressure. A node
is released to no-flow if its head would fall below its own elevation, or if the
boundary would have to push water *into* the domain to hold it — a free-draining
face can only let water out. A released node is taken back into the face when its
pressure climbs back to zero and the sweep is no longer pushing water into it.
The sweep repeats until the set stops changing,
which is one of the three conditions the run has to satisfy before it reports an
answer. [Exit face (seepage face)](../seep/overview.md#exit-face-seepage-face)
gives the full statement, including how the set is tracked per element edge
rather than per node on a quadratic mesh.

An exit face is entered as a single polyline on the
[**seep bc** sheet](../usage/input_template.md#worksheet-seep-bc), with no value
beside it. There is nothing to give it a value from.

---

## Building the model

Start with **File → New**, an empty project, and switch the toolbar's **Mode**
selector to **Seepage** (`Ctrl+2`) so the run buttons start a seepage analysis.
Work down the **Inputs** tree in the order the model depends on: settings, then
the materials, then the geometry, then the boundary conditions. We build it in
Studio below; the same tables paste into the
[Excel template](../usage/input_template.md)'s `mat`, `profile` and `seep bc`
worksheets just as well. And to skip the construction entirely, download
[xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx), open it with
**File → Open**, and pick the page back up at
[Building the mesh](#building-the-mesh).

### 1. Global parameters

Click **Global parameters** and set **Units** to `Imperial`; the unit weight of
water fills itself with `62.4`. Set **Time** to `day`. Together the two make
heads and pore pressures read `ft` and `psf`, put `k1 (ft/day)` on the material
form, and make every discharge on this page cubic feet per day per foot of dam;
[SEEP-1](seep01_sheetpile.md#1-global-parameters) is where these fields are
explained. Leave the rest of the form alone, and click **OK**.

### 2. Materials

Click **Materials**. As on SEEP-1, set the **Show parameters for:** toggles to
**Seepage** alone, so the table shows the seepage band of the `mat` worksheet and
nothing else. Press **Add row** three times — the zones go in the order the
profile lines will use, top of the section first — and fill the three rows:

![The three zones with the seepage columns showing](images/seep02_studio_materials.png)

| name | k1 (ft/day) | k2 (ft/day) | alpha | unsat | kr0 | h0 (ft) |
| --- | :---: | :---: | :---: | --- | :---: | :---: |
| `shell` | 1 | 1 | 0 | `lf` | 0.01 | -1 |
| `core` | 0.001 | 0.001 | 0 | `lf` | 0.01 | -1 |
| `foundation` | 0.1 | 0.1 | 0 | `lf` | 0.01 | -1 |

All three zones are isotropic — `k1` equals `k2`, so `alpha` means nothing and
stays at 0 — and the whole of the zoning is in the conductivities, as the problem
statement said. Unlike the confined model in SEEP-1, the `unsat` selector and the
two parameters after it are entered here rather than left blank: they are read above
the phreatic surface, and an unconfined problem has one. Set **unsat** to `lf`,
**kr0** to `0.01` and **h0** to `-1` on every row — what those numbers mean, and
what the other two models in the selector would do instead, is the subject of
[a later section](#the-three-unsaturated-models).

(The completed download also carries strength properties — unit weights,
cohesions, friction angles — because the same workbook feeds the limit
equilibrium and finite element analyses of the
[seepage-to-stability worked example](../seep/seep_slope.md#worked-example). A
seepage analysis never reads them, so we leave them empty here.)

Click **OK**.

### 3. Profile lines

A profile line is the *top* of a material's zone: everything below it, down to
the next profile line or the maximum depth, is that material.
[The model in SEEP-1](seep01_sheetpile.md#3-profile-lines) needed one line; a zoned
section takes a **stack** of them, one per row of the material table and in the
same order, and how the lines share their vertices is what carves a single
section into shell, core and foundation. Every vertex the three lines need is on
the drawing:

![The section with every vertex labeled](images/seep02_problem_coords.png){width=1000}

Click **Profile lines**, and set **Max depth (bottom boundary elevation):** to
`0`. As on SEEP-1, this is an *elevation*, not a thickness: it places the
impervious rock the foundation rests on. Then press **Add line** once per zone,
set each line's **Material**, and paste (or type) its vertex table.

**Line 1 — `shell`** is the embankment surface, toe to toe:

| x | y |
| :---: | :---: |
| 200 | 100 |
| 320 | 160 |
| 360 | 180 |
| 380 | 180 |
| 550 | 100 |

The vertex at (320, 160) is not a bend — the face runs straight through it. It is
where the reservoir surface meets the slope, and it is in the geometry so that
the mesh puts a node exactly there, which is where the upstream head boundary
will end.

**Line 2 — `core`** is the top of the clay:

| x | y |
| :---: | :---: |
| 320 | 100 |
| 360 | 165 |
| 380 | 165 |
| 420 | 100 |

The key does not appear on this line, because a profile line is a *top*: the key
is carved out from below, by the foundation's own line, next.

**Line 3 — `foundation`** is the ground surface outside the embankment — and
under the core it dives around the key:

| x | y |
| :---: | :---: |
| 0 | 100 |
| 320 | 100 |
| 360 | 60 |
| 380 | 60 |
| 420 | 100 |
| 750 | 100 |

The dive from (320, 100) down to elevation 60 and back up to (420, 100) is the
key's outline: everything between this line and the core's line above it is clay,
so the notch this line cuts out of the foundation is exactly the trench the key
was placed in. Its two rim vertices, (320, 100) and (420, 100), also sit on the
core's line — shared vertices, entered identically on both, which is what makes
the two zones meet without a gap or an overlap.

![The profile lines editor on the foundation line](images/seep02_studio_profile.png)

The preview redraws as you type, so the key shows up as soon as the dive's four
vertices are in. Click **OK**.

### 4. Boundary conditions

Click **Seep BC**. The editor opens on **Set 1** — the dialog we walk through in
the [boundary-condition step](seep01_sheetpile.md#4-boundary-conditions) of
SEEP-1 — and the set this problem needs is three entries. As with the profile
lines, paste each table into the points grid, or **Add row** and type it.

**Head 1 — the reservoir.** Press **Add boundary**, leave **Type:** at `head`, set
**Head value (ft):** to `160`, and enter (or copy-paste) the points:

| x | y |
| :---: | :---: |
| 0 | 100 |
| 200 | 100 |
| 320 | 160 |

The polyline runs along the foundation surface from the upstream end of the
section to the embankment toe, then up the upstream face to elevation 160 — the
vertex the shell line includes for this purpose. Everything on that
polyline is under water, so holding it at a head of 160 is exact.

**Head 2 — the tailwater.** Press **Add boundary** again, with **Type:** `head`
and **Head value (ft):** = `100`, applied along the downstream foundation surface
from the toe of the dam out to the end of the section:

| x | y |
| :---: | :---: |
| 550 | 100 |
| 750 | 100 |

**Exit face.** Press **Add boundary**, set **Type:** to `exit face`, and enter
its two points:

| x | y |
| :---: | :---: |
| 380 | 180 |
| 550 | 100 |

![The exit face on the downstream slope](images/seep02_studio_seep_bc.png)

The exit face has points and no value, and it covers the whole downstream
slope from the crest at (380, 180) to the toe at (550, 100). Drawing it over the
entire slope rather than over the part expected to be wet is the correct habit:
the active set finds the discharge point, and a face drawn short enough to stop
below the real discharge point would force the water out through a boundary that
was never asked to carry it.

The whole downstream side could in fact be one boundary: an exit face that
continues past the toe along the flat ground to (750, 100), with no tailwater
head at all. Along that flat stretch the tailwater head of 100 equals the ground
elevation — and head = elevation is exactly the condition a saturated exit-face
node enforces, so the two are the same statement written two ways, and solving
it either way returns the same discharge to four figures. The explicit head is
kept because it also states where the tailwater stands, which is what puts the
downstream water level on the Inputs plot.

Everything else is no-flow — the rock at elevation 0, the two ends of the section,
and the strip along the top of the dam between the two: the crest, and the part of
the upstream slope that stands above the reservoir surface. Click **OK**.

### 5. The finished inputs

The Inputs plot draws what you built — the section, the three zones, and the
boundary conditions on them:

![The finished model](images/seep02_inputs.png){width=1000}

The dark dashed segments are the two specified-head boundaries and the pale lines
with the inverted triangles above them are the water levels those heads stand for
— 160 ft upstream, 100 ft downstream. The heavy red dashed line down the whole
downstream slope is the exit face. The hatched line at elevation 0 is the maximum
depth, the impervious rock the foundation rests on.

Save the model with **File → Save** under any name; the completed file calls it
`xslope_johnson_res.xlsx`.

---

## Building the mesh

However the model was arrived at, it has no mesh yet. Build the one this page
runs on — the linear element type and the element size of the
[SEEP2D cross-check](../verification/seep.md#verification-seep2d-johnson) on the verification page.
Click **Build Mesh…**:

![The Build Mesh dialog](images/seep02_studio_build_mesh.png)

Set **Element type** to **Linear triangles (tri3)**, which is the right choice for
a stand-alone seepage run: head is a scalar field, so there is nothing for a
linear element to lock up on.

Leave **Auto-size from geometry** ticked. It takes the element size from the width
of the section rather than from a number typed in feet, so the next field sets
the size.

Set **Size divisions** to `120`. The section is 750 ft wide, so the element size
becomes 750/120 = 6.25 ft. The grayed **Target element size** box does not follow
the divisions — it holds whatever size the model itself declares, and this model
declares none, so it sits at the dialog's own `1.000`. The size the build uses is
the one the Log states.

Leave every other control at its default — each one is explained in
[Building the mesh](seep01_sheetpile.md#building-the-mesh) in SEEP-1, and none of
them affects this model.

Click **Build**. The mesh comes out at **2,913 nodes and 5,543 triangles**, with
the boundary nodes marked on it:

![The mesh and its boundary nodes](images/seep02_mesh.png){width=1000}

The blue squares are the specified-head nodes, 88 of them across the two head
boundaries. The red circles are the 31 exit-face nodes on the downstream slope.
The three material zones and the two boundary types are all visible on it at once:
the core and its key are drawn in their own color, so a key that failed to reach
elevation 60 or a core that failed to reach elevation 165 would show here rather
than in the answer.

---

## Running the analysis

Click **Run Seep…**:

![The Run Seepage dialog](images/seep02_studio_run_seep.png)

**Convergence tol** is the head-change tolerance the unconfined iteration is
tested against, and unlike on the confined problem in SEEP-1 it applies here.
Leave it at `0.0001` for now — we measure what changing it does in a later
section.

The **Model checks** panel filling the right half of the dialog is the preflight
report for this run: it reads the geometry, the material table and the boundary
set before anything is solved, and an error in it blocks the run. On this model it
reports **No problems found for this run.**

Click **Run**. The Log pane opens with the path the solver took:

```text
Solving UNCONFINED seep problem...
Number of fixed-head nodes: 88
Number of exit face nodes: 31
Starting unsaturated flow iteration...
Convergence tolerance: 1.800000e-02
```

The 31 exit-face nodes make this problem unconfined. The tolerance
printed on the last line is not the 0.0001 that was typed: it is scaled by the
model's head scale — the larger of the height of the domain, 180 ft here, and the
range of the specified heads — to 0.0001 × 180 = 0.018 ft. That 0.018 ft is
compared against the head change itself: the largest change in head at any node
between sweeps, in feet. Both sides of the test are lengths measured across the
model, so neither depends on where the elevation datum is put — this dam is held
to the same 0.018 ft whether its base is drawn at elevation 0 or at 1000.
Because the tolerance is a fraction of the model's own scale rather than a length,
one default works on a 10 m sheetpile section and on a 180 ft dam.

The run finishes in **20 iterations**. In the **Display** panel, tick
**Filled contours** — useful on a zoned section, where the wash shows the
core carrying the drop. **Base material** already reads `3: foundation`: the
selector opens on the zone whose conductivity makes the flow lines legible; in
[Scaling the flow net](#scaling-the-flow-net-on-a-zoned-section) below we work
through what that control does and why the other two choices fail here:

![The seepage solution](images/seep02_solution.png){width=1000}

**The total discharge is 1.9553 ft³/day per ft** — per foot of dam measured along
its axis, the convention every quantity a two-dimensional analysis reports carries.
The [SEEP2D cross-check](../verification/seep.md#verification-seep2d-johnson) on the verification page solves this same
mesh with the USACE SEEP2D program, on the identical topology, and SEEP2D
returns 1.9544.

<!-- test: file=files/xslope_johnson_res.xlsx, type=seep, element_type=tri3, size_divisions=120, expected_flowrate=1.9553, tolerance=0.005 -->

The head ranges from **100.000 ft to 160.000 ft**, which is the two boundary values
and nothing outside them, because a region with no sources or sinks inside it can
have no interior maximum or minimum of head.

The pore pressure runs from **−2,569.5 psf to 9,971.1 psf**. The negative end
differs from SEEP-1: a confined solution cannot produce a pore pressure
below zero anywhere, and here the whole upper part of the downstream half of the
dam stands above the phreatic surface and is in suction. The largest suction is
**41.18 ft** — a pressure head of −41.18 ft — at (401.9, 169.7), on the downstream
slope about 10 ft below the crest, where the slope stands well above the phreatic
surface and the flow through the unsaturated soil is slowest.

The heavy black line across the section is the phreatic surface. It leaves the
reservoir at elevation 160 where the water meets the upstream slope, runs nearly
flat through the upstream shell, drops steeply through the core, and continues
down through the downstream shell to meet the downstream slope near the toe.

---

## Where the water goes

Three measurements taken from the solved field show how the flow divides between
the zones.

**The core carries the head drop.** At elevation 110 the core runs from x = 326 to
x = 414, so reading the solved head at x = 315 and x = 425 straddles it with about
10 ft of shell either side. Those two readings are **159.32 ft** and **113.19 ft**:
the core absorbs **46.13 ft of the 60 ft** total drop — 77% of it, across 88 ft of
a 750 ft section. The shell either side of it stands at nearly the full reservoir
head or nearly the full tailwater head, and the steep hydraulic gradient that would
otherwise run through the embankment is confined to a zone built to take it.

**The key does not stop the underseepage.** Integrating Darcy's horizontal velocity
up the dam centerline at x = 370 gives **1.9624 ft³/day per ft** crossing that
section, which is the total discharge to within the discretization. Of it,
**1.7670 — 90.0% — passes below elevation 60**, the bottom of the cutoff key,
through foundation the key does not reach. Only a tenth of the water that reaches
the tailwater goes through the core itself. The key reaches 40 ft into a 100 ft
foundation, leaving 60 ft of foundation open beneath it, so this dam's discharge is
set by the foundation rather than by the embankment.

**Some of the flow is above the phreatic surface.** Above the phreatic surface the
conductivity is reduced by *k<sub>r</sub>*, not switched off, so the unsaturated
soil still carries water. Splitting the same velocity integral at the phreatic
surface, in the downstream shell where the unsaturated zone is thickest:

| Section | q across it (ft³/day per ft) | Phreatic surface (ft) | Above it | Share |
| :---: | :---: | :---: | :---: | :---: |
| x = 400 | 1.9554 | 124.97 | 0.1020 | 5.2% |
| x = 450 | 1.9463 | 112.32 | 0.1154 | 5.9% |
| x = 500 | 1.9902 | 108.85 | 0.1766 | 8.9% |

Each of those section integrals reproduces the reported total discharge only to
within 2% — x = 400 to within 0.1%, x = 450 0.5% low, x = 500 1.8% high — so
the shares beside them are good to a few points rather than to the tenth. Between
about a twentieth and a tenth of the flow crossing the downstream shell travels
through unsaturated soil. The share is small but not zero, so the choice of
unsaturated model can affect the discharge.

The pore-pressure field shows the same result as a field rather than as numbers.
In the **Display** panel, set **Variable** to `Pore pressure`:

![Pore pressure and the phreatic surface](images/seep02_pressure.png){width=1000}

Contours below the phreatic surface are positive pressures increasing with depth,
and the crowding of them through the core is the 46 ft of head the core takes. The
region above the surface, in the downstream shell and the top of the core, is all
negative.

### How the phreatic surface is arrived at

The phreatic surface is not an object the solver tracks. It is the ψ = 0 contour of
the solved pressure-head field, drawn afterward by the plotting routine on any
solution whose pore pressure goes negative somewhere.

The solver iterates on the two things that make the problem nonlinear.
Each sweep recomputes the pressure head from the current head field, averages
*k<sub>r</sub>*(ψ) over the area of each element, scales that element's saturated
stiffness by the average, solves the resulting linear system, and updates the
exit-face active set. Averaging *k<sub>r</sub>* over the element rather than
switching it node by node spreads the wet-to-dry transition over one element
instead of snapping it across a node. Once the active set has held for ten
iterations, the solver finishes with Newton steps, which solve for the heads and
the conductivities together and count as iterations like the others
([Newton steps](../seep/overview.md#newton-steps)).

The phreatic surface is resolved to
about one element — 6.25 ft here — so a phreatic elevation quoted to better than
that is quoting the interpolation rather than the physics. The surface is a consequence of the head field, so it moves only when the head field moves: in the
next section we run three different unsaturated models and find the surface
moving by about a foot between them.

---

## Scaling the flow net on a zoned section

Set **Variable** back to `Total head` to see the flow net again. The blue lines
on the solution plot are flow lines, contours of a stream function
computed by a companion solve on the same mesh. Water flows along a flow line and
never across one, so the strip between two adjacent flow lines is a **flow
channel** carrying a fixed share of the discharge.
Reading a flow net is covered in [SEEP-1](seep01_sheetpile.md#reading-the-flow-net).

How many flow lines get drawn is not a matter of taste. A flow net reads correctly
only when its cells come out as curvilinear squares, and for such a net

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

with *N<sub>f</sub>* the number of flow channels and *N<sub>d</sub>* the number of
head drops. The renderer knows *q*, and *N<sub>d</sub>* is one less than the
head-contour count requested through **levels**, so it computes the
*N<sub>f</sub>* that satisfies the identity and asks the contouring routine for
*N<sub>f</sub>* + 1 stream-function levels — one more line than channels, and
never fewer than two.

The remaining input is the *k*. On the single-soil problem in SEEP-1 there was
only one candidate and the choice made no difference. On a zoned section there are
three, they differ by three orders of magnitude, and the answer changes by three
orders of magnitude with them. The choice is the Display panel's **Base
material** selector — one entry per material, opening on the zone XSLOPE picks
for the solution and following that pick until you choose by hand — and on this
dam it matters. Try all three. With 20 contour levels, so 19 head
drops of 3.158 ft each, and a 60 ft head drop:

| base_mat | Zone | k (ft/day) | N<sub>f</sub> = q·N<sub>d</sub>/(k·Δh) | φ contour levels requested |
| :---: | --- | :---: | :---: | :---: |
| 1 | shell | 1 | 0.62 | 2 |
| 2 | core | 0.001 | 619.17 | 620 |
| 3 | foundation | 0.1 | 6.19 | 7 |

![The same solution with each zone as the base material](images/seep02_base_mat.png){width=1000}

Scaled to the shell, the net asks for less than one flow channel, so the count
falls to its floor of two levels, both of them on the extreme values of the stream
function; the top panel has no flow lines in it at all. Scaled to the core, it asks for 619 channels,
and nearly the whole section fills with solid blue, with only the core coarse
enough to show individual lines. Only the foundation gives a
net that can be read, for an arithmetic reason: 90% of
the discharge crosses the foundation, so the foundation is the zone the identity
above is nearly true of, and a net drawn in a zone that carries almost none of the
flow has to be either impossibly coarse or impossibly fine to satisfy it.

Figures drawn outside Studio — the sample page's, a report's — pick the base
material by the same arithmetic: the zone whose channel count lands nearest a
readable one, which for a net of *N<sub>d</sub>* drops is about
*N<sub>d</sub>*/2 channels. On this model that is the foundation, which is what
the sample figure and every flow net on this page are drawn with.

Reading the drawn net back checks the result. The bottom panel has 6 flow
channels and 19 head drops in the foundation, so

$$ q = 0.1 \times 60 \times \frac{6}{19} = 1.895 \text{ ft³/day per ft} $$

against the computed 1.9553 — 3.1% low, and the whole of that gap is the rounding
of 6.19 channels down to the 6 that can actually be drawn.

---

## The three unsaturated models

Above the phreatic surface the governing equation carries *k<sub>r</sub>*(ψ), and
XSLOPE offers three functions for it, chosen per material through the `unsat`
column. Open **Materials** and press **List view** — with **Seepage** alone
ticked, the form shows an **Identity** group — the material's name and display
color — and a **Conductivity** group under it, and nothing else:

![The conductivity group and the curve it draws](images/seep02_studio_materials_unsat.png)

**Unsat model** is the selector, and the plot beside the form redraws as it
changes, so the curve a choice implies is visible before anything is run. Its
axis is labeled *matric suction, ψ* and runs positive, which is the suction
rather than the pressure head. (This ψ is not the `mat` sheet's ψ *column* — that
one is a rapid-drawdown strength parameter, in the LEM band.) The parameter
fields below the selector follow the selection: with `lf` chosen, `kr0` and `h0`
are shown and the van Genuchten and Gardner parameters are hidden, because the
linear front does not read them.

### What each model assumes

**Linear front** (`lf`) is the default and the model the build above selected. It holds
*k<sub>r</sub>* at 1 in the saturated soil, falls linearly to a floor value
*kr<sub>0</sub>* as the pressure head reaches *h<sub>0</sub>*, and stays at that
floor beyond it. It takes two parameters, needs no special functions, and gives a
transition across the phreatic surface that a solver finds easy. It is not based
on soil physics — it is a shape chosen to be well-behaved — and the
[seepage overview](../seep/overview.md#linear-front-lf) recommends it for slope
stability work, where suction is conservatively neglected in the strength anyway
and the shape of the curve has little influence on the result.

**van Genuchten** (`vg`) is the standard model of unsaturated soil mechanics, a
retention curve of parameters α and *n* passed through Mualem's conductivity
relation. Its parameters are measurable and tabulated: the
[overview](../seep/overview.md#van-genuchten-model) lists the
Carsel & Parrish (1988) table by USDA soil texture, the same dataset HYDRUS and
most unsaturated-flow codes use. Choose it when the soils are characterized, when
an unsaturated result has to be defensible, or when the model is being compared
against a code that uses it.

**Gardner** (`gard`) is the power form *k<sub>r</sub>* = 1/(1 + *a*|ψ|<sup>*n*</sup>),
the legacy option in SEEP/W and Slide. Choose it to reproduce a model imported from
one of those packages, which will carry *a* and *n* in exactly this form, or to
match a curve fitted to measured data. It has no published texture table to read
parameters off; the [seepage overview](../seep/overview.md#gardner-gard)
tabulates fitted equivalents for the twelve Carsel & Parrish textures,
produced the same way as the fits below.

The van Genuchten and Gardner models share one pair of input columns, `vg_a` and
`vg_n`, read according to whichever is selected.

### Parameters for these three soils

Running the three models against each other means giving each of them parameters
for the same soil, and the parameters for each model come from a different source;
the linear front's do not come from the soil at all.

The linear front's were entered in the build: *kr<sub>0</sub>* = 0.01 at
*h<sub>0</sub>* = −1 ft, the same pair on all three materials. That pair is a
numerical shape rather than a measurement of any of these soils, and its floor of
0.01 accounts for most of the difference in discharge measured below.

The van Genuchten parameters come from the Carsel & Parrish table, each material
matched to the nearest texture by saturated conductivity — sandy clay loam for the
1 ft/day shell, clay loam for the 0.1 ft/day foundation, clay for the core. The
table gives α in 1/cm, and XSLOPE is unit-agnostic, so α is converted to this
model's foot by multiplying by 30.48. *n* is dimensionless and carries over
unchanged.

The shell and the foundation match well. The core does not: the clay Carsel &
Parrish measured is a natural soil of about 0.16 ft/day, over a hundred times this
core's 0.001, and no texture in that dataset comes down to an engineered clay
fill. The core's curve is therefore the shape of a clay rather than a measurement
of this one.

The Gardner parameters have no table to read off, so each material's pair is a
least-squares fit to that same material's van Genuchten curve, in
log *k<sub>r</sub>* over suctions from 0.01 to 100 ft. Fitting them that way
means the three-way comparison compares models rather than soils.

| Material | k (ft/day) | Texture | vg `a` (1/ft) | vg `n` | gard `a` | gard `n` | RMS misfit |
| --- | :---: | --- | :---: | :---: | :---: | :---: | :---: |
| shell | 1 | sandy clay loam | 1.798 | 1.48 | 115.5 | 2.29 | 0.164 |
| core | 0.001 | clay | 0.244 | 1.09 | 128.2 | 1.03 | 0.252 |
| foundation | 0.1 | clay loam | 0.579 | 1.31 | 52.8 | 1.61 | 0.237 |

The last column is the root-mean-square difference between the Gardner and van
Genuchten curves in log<sub>10</sub> *k<sub>r</sub>* over that range of suctions —
about a quarter of a log cycle at worst, which is as close as a two-parameter power
law gets to a van Genuchten curve. Gardner's *a* is not van Genuchten's α and the
values are not comparable: with *n* fixed, *k<sub>r</sub>* falls to one half at a
suction of *a*<sup>−1/*n*</sup>, so a large *a* means a curve that starts dropping
immediately.

Drawn against each other on this dam's own soils and parameters, with both axes
logarithmic, the curves differ by several log cycles over a suction range that
itself spans several log cycles, and the linear front's straight line appears as
a steep drop on the log axes:

![The three relative-conductivity curves per material](images/seep02_kr_models.png){width=1000}

The van Genuchten and Gardner curves lie close together on the shell and the
foundation, which is what the fit was for. On the core they part most: 0.47 for
Gardner against 0.17 for van Genuchten at a hundredth of a foot of suction, four
tenths of a log cycle. They cross near a tenth of a foot, and Gardner runs the
lower of the two from there out to about ten feet. Averaged over the whole
suction range that parting is the 0.252 in the table above, the worst of the
three fits. The linear front follows neither of them.
Between zero and one foot of suction it stays much wetter: at half a
foot it is halfway down its straight line, at
*k<sub>r</sub>* = 0.01 + 0.99 × 0.5 = 0.505, an order of magnitude above the other
two. Below one foot it stops falling entirely and holds its floor of 0.01, while
the other two keep falling — the shell's van Genuchten curve runs all the way onto
the solver's own 10<sup>−8</sup> guard at the right edge of the plot. Over the ten
to forty feet of suction that are ordinary in this dam the two curved laws reach
10<sup>−4</sup> to 10<sup>−7</sup> — the shell's steep curve
furthest down, the core's flattest one least — which leaves the linear front from
fifteen times more conductive in the core to tens of thousands of times in the
shell.

### Running all three

Change the `unsat` column and its parameters on all three materials, rebuild
nothing, and run again. The mesh, the geometry, the conductivities and the boundary
conditions are identical across the three runs; only the curve above the phreatic
surface changes.

| Model | q (ft³/day per ft) | Iterations | Flow above the phreatic surface at x = 500 |
| --- | :---: | :---: | :---: |
| `lf` | 1.9553 | 20 | 8.9% |
| `vg` | 1.8642 | 26 | 7.6% |
| `gard` | 1.8651 | 27 | 7.7% |

The two calibrated models agree with each other to **0.05%** in discharge, and
both sit **4.6 to 4.7% below** the linear front. That gap is all that the
choice of model changes in this dam's total discharge.

On the phreatic surface it changes less still:

![The phreatic surface under each model](images/seep02_phreatic_models.png){width=1000}

At section scale the three surfaces are one line. Read station by station, the
linear front and van Genuchten differ by at most **1.04 ft**, the linear front and
Gardner by at most **0.92 ft**, and van Genuchten and Gardner by at most
**0.11 ft** — on a dam 80 ft tall, under a 60 ft head, on a mesh whose elements are
6.25 ft.

These are differences between three runs on one mesh, so the discretization error
common to all three cancels out of them. That is why a shift smaller than
one element can be read at all.

Which model to choose follows from those two comparisons, and it is why the
[overview](../seep/overview.md#unsaturated-flow-formulation) recommends the linear
front for stability work. It is also the simplest of the three — two parameters
and no measured curve to defend. The pore pressures that drive a stability
analysis are the ones *below* the phreatic surface, and those are set by the
saturated conductivities and the boundary conditions. If the deliverable is a factor of
safety, any of the three gives it. If the deliverable is a discharge — a seepage
collection design, a reservoir loss estimate, a comparison against a measured
tailwater flow — a 4.7% spread matters, and the model whose parameters can be
defended from measurements is the one to use.

The gap comes from the floor. The linear front holds *k<sub>r</sub>* at its
floor of 0.01 through the deep unsaturated zone, far above the conductivity the
other two models leave there — and rerunning it with *kr<sub>0</sub>* lowered to
10<sup>−4</sup>, which the shell's van Genuchten curve is already below at five
feet of suction, brings its discharge to 1.8706, against van Genuchten's 1.8642 and Gardner's
1.8651: 93% of the gap closes on that one parameter. The curve's shape barely matters by
comparison — sweeping *h<sub>0</sub>* twentyfold moves the discharge by a similar
4.5% — because on a dam whose unsaturated zone stands tens of feet above the
water inside it, what the curve does in its first foot of suction has little
effect, and its floor value controls most of the result.

---

## What the unsaturated parameters cost in convergence

Pushing the floor down cost a few iterations as well as discharge: the runs at
*kr<sub>0</sub>* = 3×10<sup>−4</sup> and 10<sup>−4</sup> took 28 and 27 iterations
against the shipped model's 20.

### The three conditions

An unconfined run stops when all three of these hold at once, and reports
`converged = False` if it runs out of iterations first.

**Head change.** The largest change in head at any node between sweeps, below the
tolerance from the **Run Seepage** dialog scaled by the model's head scale — 0.018 ft
here. Both sides of the test are lengths, so the test does not change with the
elevation datum. This measures whether the head field has stopped moving.

**Flow closure.** Water in equals water out at every node, to within 0.1% of
the total inflow.

**Exit-face stability.** The active set unchanged since the previous sweep. A
discharge computed while nodes are still switching between seeping and no-flow
belongs to no one set of boundary conditions.

The head tolerance is the only one of the three the dialog exposes, and it turns
out to change the answer hardly at all:

| Convergence tol | Scaled to (ft) | q | Iterations |
| :---: | :---: | :---: | :---: |
| 0.001 | 0.18 | 1.955288 | 14 |
| 0.0001 | 0.018 | 1.955287 | 20 |
| 0.00001 | 0.0018 | 1.955287 | 20 |
| 0.000001 | 0.00018 | 1.955287 | 20 |

A thousandfold tightening moves the discharge in the seventh figure and costs six
extra iterations, all of them between the loosest setting and the default. The
flow-closure condition holds every run until the conductivity field has stopped
lagging the head field to within 0.1% of the inflow, whichever head tolerance is
asked for, and the Newton steps that finish the run carry the heads far inside any
of these tolerances within a few steps, so the three tighter runs take the same 20
iterations. Leave the dialog's tolerance at its default. The number of iterations a
run needs depends on the steepness of the conductivity curve. The next section runs a
steeper curve, which needs several times as many, and shows what happens when the
iteration limit stops it short.

### A run that does not converge {#the-run-that-does-not-finish}

An example of potentially problematic input is a more extreme linear front:
the floor lowered from 0.01 to 10<sup>−4</sup>, and reached at 10 ft of suction
instead of 1 ft.
Set `unsat` to `lf` with `kr0` = `0.0001` and `h0` = `-10` on all three materials.
Set **Max iterations** on the **Run Seepage** dialog to `50` and run it. The solver
uses all 50 iterations and then stops:

```text
Iteration 50: residual = 1.965940e+00, closure = 7.708e+00, relax = 0.200, 1/31 exit face active
Iteration 50: element 434's kr solved for directly at every sweep — did not settle (50 sweeps)
Warning: Did not converge in 50 iterations
…
WARNING: seepage solution did not converge — flowrate is unreliable (solution['converged'] is False).
```

The solver writes the second line when it reaches the limit and makes the one
further attempt described under [Convergence](../seep/overview.md#convergence) on
the seepage overview. Here that attempt does not settle either.

This combination of parameters needs more than 50 iterations, though nothing is
wrong with the model. A steep conductivity curve converges slowly: each ordinary iteration
computes conductivities from heads and heads from conductivities, and the steeper
the curve, the more iterations the two take to come close enough to the answer for
the Newton steps to finish the run. Set **Max iterations** back to its default of
`400` and the same run converges, in **75 iterations**, at *q* = **1.9760**. The
shipped model takes 20.

Check `converged` before quoting a flowrate. A run that hits the limit still
returns one, 1.9288 here, 2.4% from the converged answer, and the number itself
looks like any other. Studio flags the run in two places: the status bar reads
*Seepage (BC set 1) did not converge: the field shown is the solve's last iterate
(the log has the sweeps)*, and the plot title reads **Seepage Solution (did not
converge)**. A script that calls the solver directly gets only the `converged`
flag and the log's warning. Prefer a gentler relative-conductivity curve when nothing about
the result depends on its shape, which on a stability model is the usual case.

---

## Raising the core's conductivity {#giving-the-seepage-face-something-to-do}

On every run so far only one of the exit face's 31 nodes has been active, at
(544.5, 102.58), 2.6 ft above the downstream toe. The reason is the core. The core drops the
head to within about 13 ft of the tailwater, so the phreatic surface in the
downstream shell runs low — elevation 113.3 at the downstream edge of the core,
103.7 at x = 540 — and stays well under the slope above it, meeting the face 2.6 ft
above the toe. Everything higher up the slope is dry.

Raising the core's conductivity is two cells on one row — **k1** and **k2** on
material 2 — and it raises the discharge point up the face. Everything else, including the exit-face
polyline itself, stays exactly as it was:

| Core k (ft/day) | q (ft³/day per ft) | Exit-face nodes wet | Highest wet node | Iterations |
| :---: | :---: | :---: | :---: | :---: |
| 0.001 | 1.9553 | 1 of 31 | (544.5, 102.6) | 20 |
| 0.01 | 2.2274 | 1 of 31 | (544.5, 102.6) | 20 |
| 0.1 | 4.3497 | 2 of 31 | (539.0, 105.2) | 22 |
| 1 | 10.3009 | 8 of 31 | (506.1, 120.6) | 7 |

![The phreatic surface and its exit point as the core's conductivity rises](images/seep02_core_sweep.png){width=1000}

With the core given the shell's own conductivity, the embankment becomes one soil
and the cutoff key becomes a trench of that soil through the foundation, ten times
more conductive than the foundation around it. The discharge is **5.3 times** what
the intact core allows, and the water
comes out **20.6 ft above the toe** instead of 2.6 ft above it, over 8 of the 31
nodes. Nothing about the boundary condition was changed to produce that. The active
set found a different discharge point because the head field changed, which is
the property that separates an exit face from the other three boundary types: it is
the only one whose extent is an output.

The discharge point matters beyond the seepage analysis. Water emerging partway up
a downstream slope carries a seepage force out of the face and saturates the soil
above the toe, which is the condition that drives shallow downstream instability and
the reason a real dam of this kind has a filter or a toe drain.
[Sample Problem 4](../seep/samples.md#4-earth-dam-with-core-and-filter) is a dam
with one.

---

## From this head field to a stability analysis

A pore pressure at every node of the mesh is what a stability analysis needs, and
the completed file is set up to pass it on: all three materials have `seep` in the
**u** column of the material table's LEM band, so every slice base and every element
reads the solved field rather than a piezometric line.

The pore pressures are passed by file. A solved run writes `xslope_johnson_res_mesh.json` and
`xslope_johnson_res_seep.csv` beside the workbook, and loading the workbook again
for a stability run picks both up by name — the run above already wrote that pair
beside your own file. The copy of this model used on the
[Seepage and Slope Stability](../seep/seep_slope.md) page ships with a pair for the same reason.

The one thing that has to be decided before the seepage run, rather than after, is
the element type. A finite element stability analysis requires quadratic elements,
so a mesh built at `tri3` for a fast seepage solve has to be rebuilt at `tri6`
before it can be used for one. That is why that copy's shipped mesh is quadratic —
3,362 nodes and 1,605 `tri6` elements — and it returns 1.9563 ft³/day per ft
against the 1.9553 of the linear tri3 mesh built above.

[Seepage and Slope Stability](../seep/seep_slope.md#worked-example) carries this
same dam through the rest of the workflow: a Spencer search on the seepage-derived
pore pressures at **FS = 1.28**, and a finite element strength-reduction analysis on
the same mesh and the same field at **FS = 1.28**.

---

## Conclusion

This tutorial covered:

- Building a zoned section from stacked profile lines — each line the top of its
  material, with shared vertices making the zones meet exactly.
- The boundary set an unconfined problem needs, with the exit face drawn over the
  whole downstream slope so the solver can find the discharge point itself.
- Reading the solution: the phreatic surface, the head drop concentrated in the
  core, and most of the flow passing under the cutoff key.
- Scaling the flow net to the zone that carries the through-flow — the one base
  material that gives a readable net on a zoned section.
- The three unsaturated conductivity models, which moved the discharge by under
  5% and the phreatic surface by about a foot; the linear front is the
  simplest and the right default for stability work.
- What a run that fails to converge looks like, and the habits that matter:
  check `converged` before quoting a flowrate, and raise **Max iterations**
  rather than loosening the tolerance when a steep curve needs more iterations.

**Where to go next:** [Tutorial SEEP-3](seep03_reservoir_drawdown.md) is the
next seepage tutorial — a reservoir drawn down through a cored dam, where the
boundary heads change with time and the answer depends on the time. The
[tutorials index](index.md) lists the series.
[Seepage Analysis](../seep/overview.md) gives the governing equations, all three
unsaturated models with their parameter tables, and the convergence conditions in
full; the [seepage verification page](../verification/seep.md#verification-seep2d-johnson) reports this model's
cross-check against the USACE SEEP2D program on an identical mesh;
[Seepage and Slope Stability](../seep/seep_slope.md) takes this head field into a
limit equilibrium search and a finite element strength reduction on the same file;
and [Sample Problem 6](../seep/samples.md#6-johnson-reservoir-zoned-drawdown-transient)
is this same dam solved through a 45-day reservoir drawdown.
In [SEEP-1](seep01_sheetpile.md) we build a seepage model from scratch.
