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

The section is 750 ft long, on rock at elevation 0, with a 100 ft foundation under
the whole length. The embankment rises at 2:1 upstream to a 20 ft crest at
elevation 180 and falls at about 2.1:1 downstream.

Inside it is a clay **core** that carries the head drop. It rises to elevation 165
and continues 40 ft down into the foundation as a **cutoff key**, to elevation 60.
The foundation continues below the key, so the key narrows the underseepage path
without closing it.

The reservoir stands at elevation 160 and the tailwater at ground level, 100. The
shell's conductivity is 1 ft/day, the core's 0.001, and the foundation's 0.1.

---

## What an unconfined analysis has to find

A **confined** region is saturated everywhere, and one solve gives the answer
([SEEP-1](seep01_sheetpile.md)). An **unconfined** region has a free surface inside
it, the **phreatic surface**, where the pore pressure is zero. Below it the soil is
saturated. Above it the pore pressure is negative: the pressure head ψ = *h* − *z*
is negative, and its magnitude −ψ is the **suction**.

Water still moves above the phreatic surface, but less freely: the wider pores
drain first. XSLOPE multiplies the saturated conductivity by a **relative
conductivity** *k<sub>r</sub>*(ψ), 1 when saturated and falling with suction.
Because *k<sub>r</sub>* depends on the head being solved for, the solve is
iterated. XSLOPE iterates whenever a soil has an unsaturated law or the model has
an exit face.

---

## Boundary conditions on an unconfined problem

The boundary types are the same as in
[SEEP-1](seep01_sheetpile.md#boundary-condition-types): each is a polyline with a
value where the type takes one, and every other edge is no-flow. A specified head
is a total head from the model's datum, not a depth of water.

### The seepage face

An unconfined problem needs an **exit face**, a boundary where water may leave to
the atmosphere, like a downstream dam slope. Where the phreatic surface meets the
slope isn't known in advance. Below that point the face is wet and the head equals
the elevation; above it, nothing crosses. XSLOPE finds the point by iteration: a
node is released when holding it would push water into the ground, and taken back
when its pressure returns to zero
([Exit face (seepage face)](../seep/overview.md#exit-face-seepage-face)). An exit
face has no value.

---

## Building the model

Start with **File → New** and switch the toolbar's **Mode** selector to
**Seepage** (`Ctrl+2`). To skip the construction, download
[xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx), open it, and pick up at
[Building the mesh](#building-the-mesh).

### 1. Global parameters

Click **Global parameters**, set **Units** to `Imperial` and **Time** to `day`,
so discharges read in cubic feet per day per foot of dam. Click **OK**.

### 2. Materials

Click **Materials**. Under **Show parameters for:**, tick **Seepage** and untick the
others. Click **Add material** three times, top of the section first — and fill the
three rows:

| name | k1 (ft/day) | k2 (ft/day) | alpha | unsat | kr0 | h0 (ft) |
| --- | :---: | :---: | :---: | --- | :---: | :---: |
| `shell` | 1 | 1 | 0 | `lf` | 0.01 | -1 |
| `core` | 0.001 | 0.001 | 0 | `lf` | 0.01 | -1 |
| `foundation` | 0.1 | 0.1 | 0 | `lf` | 0.01 | -1 |

![The three zones with the seepage columns showing](images/seep02_studio_materials.png)

All three zones are isotropic, and the zoning is all in the conductivities. Unlike
SEEP-1, **unsat**, **kr0** and **h0** are entered: they are read above the phreatic
surface, which an unconfined problem has.
[A later section](#the-three-unsaturated-models) explains them. Click **OK**.

### 3. Profile lines

A zoned section takes a stack of profile lines, one per material in the same order.
Every vertex is on the drawing:

![The section with every vertex labeled](images/seep02_problem_coords.png){width=1000}

Click **Profile lines**, and set **Max depth (bottom boundary elevation):** to `0`,
the impervious rock. Every point is on a 5 ft grid, so set up the preview to draw
on it, zoomed in on the dam:

1. Click **View…** on the preview's toolbar, and set **x min** to `180`,
   **x max** to `570` and **y min** to `50`.
2. Under **Snap**, tick **Grid** and set the step beside it to `5`.

Then add the three lines. Each new line comes with the next material already set
as its **Material:**, so leave it.

**Line 1, material 1 (`shell`)**

1. Click **Add line**.
2. Click (200, 100), (320, 160), (360, 180), (380, 180) and (550, 100), and press
   `Enter`. Or copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 200 | 100 |
   | 320 | 160 |
   | 360 | 180 |
   | 380 | 180 |
   | 550 | 100 |

Line 1 is the embankment surface, toe to toe. The vertex at (320, 160) is where the
reservoir meets the slope, so the mesh puts a node there for the head boundary to
end at.

**Line 2, material 2 (`core`)**

1. Click **Add line**.
2. Click (320, 100), (360, 165), (380, 165) and (420, 100), and press `Enter`. Or
   copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 320 | 100 |
   | 360 | 165 |
   | 380 | 165 |
   | 420 | 100 |

Line 2 is the top of the clay.

**Line 3, material 3 (`foundation`)**

Line 3 runs the full width, so zoom out first. All of its points are on a 10 ft grid,
which is easier to hit at this scale.

1. Click **View…**, and set **x min** to `-20`, **x max** to `770` and **y min** to
   `-20`. Set the grid step to `10`.
2. Click **Add line**.
3. Click (0, 100), (320, 100), (360, 60), (380, 60), (420, 100) and (750, 100), and
   press `Enter`. Or copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 0 | 100 |
   | 320 | 100 |
   | 360 | 60 |
   | 380 | 60 |
   | 420 | 100 |
   | 750 | 100 |

Line 3 is the ground surface outside the embankment. Under the core it dives down
to elevation 60 and back, which cuts the clay key out of the foundation. Its rim
vertices, (320, 100) and (420, 100), are shared with the core's line, so the two
zones meet without a gap:

![The profile lines editor on the foundation line](images/seep02_studio_profile.png)

Click **OK**.

### 4. Boundary conditions

Click **Seep BC**. Each boundary is drawn along the model's outline: click its two
ends, and the outline's corners between them are added.

**Head 1, the reservoir**

1. Click **Add boundary**, leave **Type:** at `head`, and set **Head value (ft):**
   to `160`.
2. Click (0, 100), then (320, 160), where the reservoir meets the upstream face,
   and press `Enter`. The boundary takes in the toe at (200, 100) on the way. Or
   copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 0 | 100 |
   | 200 | 100 |
   | 320 | 160 |

**Exit face**

1. Click **Add boundary** and set **Type:** to `exit face`.
2. Click the crest corner at (380, 180), then the toe at (550, 100), and press
   `Enter`. Or copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 380 | 180 |
   | 550 | 100 |

**Head 2, the tailwater**

1. Click **Add boundary**, leave **Type:** at `head`, and set **Head value (ft):**
   to `100`.
2. Click the downstream toe at (550, 100), then (750, 100), and press `Enter`. Or
   copy and paste these coordinates into the table:

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 550 | 100 |
   | 750 | 100 |

The numbered dots mark the clicks, in order:

![The three boundaries, with their clicks numbered](images/seep02_studio_seep_bc.png)

The exit face covers the whole downstream slope, crest to toe. Draw it over the
whole slope, not just the part you expect to be wet: the solver finds where the
water comes out. Everything else is no-flow. Click **OK**.

### 5. The finished inputs

The Inputs plot shows the finished model:

![The finished model](images/seep02_inputs.png){width=1000}

The dashed segments are the two heads, with their water levels above them, and the
red dashed line down the downstream slope is the exit face.

---

## Building the mesh

Click **Build Mesh…**:

![The Build Mesh dialog](images/seep02_studio_build_mesh.png)

Set **Element type** to **Linear triangles (tri3)**, enough for a seepage run on
its own. Leave **Auto-size from geometry** ticked and set **Size divisions** to
`120`, so the elements are 750/120 = 6.25 ft. Leave the rest at its defaults. This
is the mesh of the
[SEEP2D cross-check](../verification/seep.md#verification-seep2d-johnson).

Click **Build**. The mesh comes out at **2,913 nodes and 5,543 triangles**, with
the boundary nodes marked on it:

![The mesh and its boundary nodes](images/seep02_mesh.png){width=1000}

The blue squares are the 88 specified-head nodes and the red circles the 31
exit-face nodes. Check that the core and its key, drawn in their own color, reach
elevations 165 and 60.

---

## Running the analysis

Click **Run Seep…**:

![The Run Seepage dialog](images/seep02_studio_run_seep.png)

Leave **Convergence tol** at `0.0001` for now; a later section measures what it
does. **Model checks** should read **No problems found for this run.**

Click **Run**. The Log pane opens with the path the solver took:

```text
Solving UNCONFINED seep problem...
Number of fixed-head nodes: 88
Number of exit face nodes: 31
Starting unsaturated flow iteration...
Convergence tolerance: 1.800000e-02
```

The tolerance on the last line is the 0.0001 scaled by the model's height, 180 ft:
0.0001 × 180 = 0.018 ft of head change between sweeps. Scaling it to the model
lets one default work on a 10 m section and a 180 ft dam.

The run finishes in **20 iterations**. In the **Display** panel, tick
**Filled contours** to see the core carrying the drop. **Base material** reads
`3: foundation`; [below](#scaling-the-flow-net-on-a-zoned-section) we see why:

![The seepage solution](images/seep02_solution.png){width=1000}

**The total discharge is 1.9553 ft³/day per ft** of dam. The USACE SEEP2D program
returns 1.9544 on the same mesh
([SEEP2D cross-check](../verification/seep.md#verification-seep2d-johnson)).

<!-- test: file=files/xslope_johnson_res.xlsx, type=seep, element_type=tri3, size_divisions=120, expected_flowrate=1.9553, tolerance=0.005 -->

The head ranges from **100.000 ft to 160.000 ft**, which is the two boundary values.
The pore pressure runs from **−2,569.5 psf to 9,971.1 psf**. Unlike SEEP-1, it goes
negative: the upper downstream part of the dam is above the phreatic surface. The
largest suction is **41.18 ft** — a pressure head of −41.18 ft — at (401.9, 169.7),
on the downstream slope below the crest.

The heavy black line is the phreatic surface. It runs nearly flat through the
upstream shell, drops steeply through the core, and meets the downstream slope near
the toe.

---

## Where the water goes

**The core carries the head drop.** Just either side of the core at elevation 110,
at x = 315 and 425, the head is **159.32 ft** and **113.19 ft**: the core takes
**46.13 ft of the 60 ft** drop, 77%, across 88 ft of a 750 ft section.

**The key doesn't stop the underseepage.** Of the 1.9624 ft³/day per ft crossing the
dam's centerline, **1.7670, 90.0%, passes below elevation 60**, under the key. The
foundation, not the embankment, sets this dam's discharge.

**Some of the flow is above the phreatic surface.** The unsaturated soil still
carries water, at a reduced conductivity. Splitting the flow at the phreatic surface
in the downstream shell:

| Section | q across it (ft³/day per ft) | Phreatic surface (ft) | Above it | Share |
| :---: | :---: | :---: | :---: | :---: |
| x = 400 | 1.9554 | 124.97 | 0.1020 | 5.2% |
| x = 450 | 1.9463 | 112.32 | 0.1154 | 5.9% |
| x = 500 | 1.9902 | 108.85 | 0.1766 | 8.9% |

About a twentieth to a tenth of the flow travels through unsaturated soil, so the
unsaturated model can affect the discharge. To see the pressures, set **Variable**
to `Pore pressure` in **Display**:

![Pore pressure and the phreatic surface](images/seep02_pressure.png){width=1000}

Below the phreatic surface the pressures are positive and grow with depth; above
it, in the downstream shell and the top of the core, they are negative.

The phreatic surface is the zero-pressure contour of the solved field, drawn after
the solve. It is resolved to about one element, 6.25 ft here, so don't quote it more
precisely than that. The solver iterates on the conductivity and the exit face
together, and finishes with Newton steps
([Newton steps](../seep/overview.md#newton-steps)).

---

## Scaling the flow net on a zoned section

Set **Variable** back to `Total head`. XSLOPE draws the number of flow lines that
makes the cells square for a stated conductivity
([SEEP-1](seep01_sheetpile.md#reading-the-flow-net)):

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

On a zoned section the *k* could be any of three, three orders of magnitude apart.
The Display panel's **Base material** chooses it. Try all three; with 20 contour
levels, 19 head drops, and a 60 ft drop:

| base_mat | Zone | k (ft/day) | N<sub>f</sub> = q·N<sub>d</sub>/(k·Δh) | φ contour levels requested |
| :---: | --- | :---: | :---: | :---: |
| 1 | shell | 1 | 0.62 | 2 |
| 2 | core | 0.001 | 619.17 | 620 |
| 3 | foundation | 0.1 | 6.19 | 7 |

![The same solution with each zone as the base material](images/seep02_base_mat.png){width=1000}

Scaled to the shell, the net asks for less than one channel and draws no flow
lines. Scaled to the core, it asks for 619, and the section fills with solid blue.
Only the foundation gives a readable net, because 90% of the discharge crosses it.
XSLOPE opens on the zone whose channel count is most readable, here the
foundation.

Reading the drawn net back checks the result. The bottom panel has 6 flow
channels and 19 head drops in the foundation, so

$$ q = 0.1 \times 60 \times \frac{6}{19} = 1.895 \text{ ft³/day per ft} $$

against the computed 1.9553, 3.1% low because 6.19 channels round down to 6.

---

## The three unsaturated models

XSLOPE offers three relative-conductivity functions, chosen per material in the
`unsat` column. Open **Materials**, click **List view**, and with **Seepage** alone
ticked the form shows the **Conductivity** group:

![The conductivity group and the curve it draws](images/seep02_studio_materials_unsat.png)

The plot redraws as you change **Unsat model**, and only the parameters that model
reads are shown. Its axis is the suction, positive. (This ψ isn't the `mat` sheet's
ψ column, a rapid-drawdown strength parameter.)

### What each model assumes

**Linear front** (`lf`), the default, holds *k<sub>r</sub>* at 1 when saturated and
falls linearly to a floor *kr<sub>0</sub>* at pressure head *h<sub>0</sub>*. It isn't
based on soil physics, but it converges easily, and the
[seepage overview](../seep/overview.md#linear-front-lf) recommends it for
stability work.

**van Genuchten** (`vg`) is the standard model of unsaturated soil mechanics, with
parameters α and *n* tabulated by soil texture
([overview](../seep/overview.md#van-genuchten-model)). Use it when the soils are
characterized or the result has to be defended.

**Gardner** (`gard`), *k<sub>r</sub>* = 1/(1 + *a*|ψ|<sup>*n*</sup>), is the legacy
option in SEEP/W and Slide. Use it to reproduce a model from those programs
([overview](../seep/overview.md#gardner-gard)).

Both read their parameters from the `vg_a` and `vg_n` columns.

### Parameters for these three soils

The linear front's *kr<sub>0</sub>* = 0.01 and *h<sub>0</sub>* = −1 ft are a
numerical shape, not a measurement. The van Genuchten parameters come from the
Carsel & Parrish table, each material matched by conductivity, with α converted
from 1/cm to 1/ft. The core is only a shape: no texture in the table is as tight as
an engineered clay. The Gardner parameters are fitted to each material's van
Genuchten curve, which means the three-way comparison compares models rather than
soils.

| Material | k (ft/day) | Texture | vg `a` (1/ft) | vg `n` | gard `a` | gard `n` | RMS misfit |
| --- | :---: | --- | :---: | :---: | :---: | :---: | :---: |
| shell | 1 | sandy clay loam | 1.798 | 1.48 | 115.5 | 2.29 | 0.164 |
| core | 0.001 | clay | 0.244 | 1.09 | 128.2 | 1.03 | 0.252 |
| foundation | 0.1 | clay loam | 0.579 | 1.31 | 52.8 | 1.61 | 0.237 |

The last column is the fit's misfit, in log cycles. On log axes the curves look
like this:

![The three relative-conductivity curves per material](images/seep02_kr_models.png){width=1000}

Van Genuchten and Gardner lie close together, as fitted. The linear front stays much
wetter in the first foot of suction, then holds its floor of 0.01, while the other
two fall to 10<sup>−4</sup> to 10<sup>−7</sup> at the ten to forty feet of suction
found in this dam.

### Running all three

Run `vg` and then `gard`. For each:

1. Click **Materials**, set `unsat` to the model on all three materials, enter
   its `a` and `n` from the table above, and click **OK**.
2. Click **Run Seep…** and click **Run**.

With the `lf` run from before, the three models give:

| Model | q (ft³/day per ft) | Iterations | Flow above the phreatic surface at x = 500 |
| --- | :---: | :---: | :---: |
| `lf` | 1.9553 | 20 | 8.9% |
| `vg` | 1.8642 | 26 | 7.6% |
| `gard` | 1.8651 | 27 | 7.7% |

The two calibrated models agree to **0.05%**, and both sit **4.6 to 4.7% below**
the linear front. The phreatic surface moves even less:

![The phreatic surface under each model](images/seep02_phreatic_models.png){width=1000}

Station by station the surfaces differ by at most **1.04 ft**, on a dam 80 ft tall
with 6.25 ft elements.

The pore pressures a stability analysis uses are below the phreatic surface, so for
a factor of safety any of the three will do. For a discharge, such as a reservoir
loss, the 4.7% spread matters, and a model with measured parameters is the one to
use. The gap comes from the linear front's floor: lowered to 10<sup>−4</sup>, its
discharge is 1.8706, and 93% of the gap closes.

---

## What the unsaturated parameters cost in convergence

The position of the phreatic surface isn't known in advance, so an unconfined run finds
it by iteration. This section shows when the iteration stops, and why a steep
conductivity curve needs more of it.

### The three conditions

An unconfined run stops when three things hold at once: the head change is below
the scaled tolerance, water in equals water out at every node to within 0.1%, and
the exit face's active set has stopped changing. Otherwise it reports
`converged = False`. The tolerance is the only one the dialog exposes, and it turns
out to change the answer hardly at all:

| Convergence tol | Scaled to (ft) | q | Iterations |
| :---: | :---: | :---: | :---: |
| 0.001 | 0.18 | 1.955288 | 14 |
| 0.0001 | 0.018 | 1.955287 | 20 |
| 0.00001 | 0.0018 | 1.955287 | 20 |
| 0.000001 | 0.00018 | 1.955287 | 20 |

A thousandfold tightening moves the discharge in the seventh figure. Leave the
tolerance at its default. What decides the number of iterations is the steepness
of the conductivity curve.

### A run that does not converge {#the-run-that-does-not-finish}

Try a steeper linear front: set `unsat` to `lf` with `kr0` = `0.0001` and
`h0` = `-10` on all three materials. Click **Run Seep…**, set **Max iterations** to `50`, and click **Run**. The solver uses all 50 iterations and then stops:

```text
Iteration 50: residual = 1.965940e+00, closure = 7.708e+00, relax = 0.200, 1/31 exit face active
Iteration 50: element 434's kr solved for directly at every sweep — did not settle (50 sweeps)
Warning: Did not converge in 50 iterations
…
WARNING: seepage solution did not converge — flowrate is unreliable (solution['converged'] is False).
```

Nothing is wrong with the model: a steep curve just needs more iterations. Set
**Max iterations** back to `400` and the same run converges, in **75 iterations**,
at *q* = **1.9760**.

Check `converged` before quoting a flowrate. A run that hits the limit still
returns one, 1.9288 here, and it looks like any other. Studio flags it: the status
bar reads *Seepage (BC set 1) did not converge: the field shown is the solve's last
iterate (the log has the sweeps)*, and the plot title reads **Seepage Solution (did
not converge)**.

---

## Raising the core's conductivity {#giving-the-seepage-face-something-to-do}

So far only one of the exit face's 31 nodes has been wet, 2.6 ft above the
downstream toe: the core keeps the phreatic surface low. Raising the core's
conductivity is two cells on one row — **k1** and **k2** on material 2 — and it
raises the discharge point up the face:

| Core k (ft/day) | q (ft³/day per ft) | Exit-face nodes wet | Highest wet node | Iterations |
| :---: | :---: | :---: | :---: | :---: |
| 0.001 | 1.9553 | 1 of 31 | (544.5, 102.6) | 20 |
| 0.01 | 2.2274 | 1 of 31 | (544.5, 102.6) | 20 |
| 0.1 | 4.3497 | 2 of 31 | (539.0, 105.2) | 22 |
| 1 | 10.3009 | 8 of 31 | (506.1, 120.6) | 7 |

![The phreatic surface and its exit point as the core's conductivity rises](images/seep02_core_sweep.png){width=1000}

With the core as conductive as the shell, the discharge is **5.3 times** larger and
the water comes out **20.6 ft above the toe**, over 8 nodes. Nothing about the
boundary changed: an exit face is the only boundary whose extent is an output.
Water leaving partway up a slope saturates the soil above the toe and can drive
shallow instability, which is why dams like this have a filter or toe drain
([Sample Problem 4](../seep/samples.md#4-earth-dam-with-core-and-filter)).

---

## From this head field to a stability analysis

The completed file passes its pore pressures on: all three materials have `seep`
in the **u** column, so a stability run reads the solved field. A solved run writes
`xslope_johnson_res_mesh.json` and `xslope_johnson_res_seep.csv` beside the
workbook, and loading it again picks both up. A finite element stability analysis
needs quadratic elements, so rebuild the mesh at `tri6` first.
[Seepage and Slope Stability](../seep/seep_slope.md#worked-example) carries this
dam on to a Spencer search and a strength reduction, both at **FS = 1.28**.

---

## Conclusion

This tutorial covered:

- A zoned section built from stacked profile lines.
- An unconfined problem's boundaries, with the exit face over the whole downstream
  slope.
- Reading the phreatic surface, the head drop across the core, and the flow under
  the key.
- Scaling the flow net on a zoned section.
- The three unsaturated models, and why the linear front is the default for
  stability work.
- A run that doesn't converge, and checking `converged` before quoting a discharge.

**Where to go next:** [SEEP-3](seep03_reservoir_drawdown.md) lowers the reservoir
through a cored dam. [Seepage Analysis](../seep/overview.md) has the equations and the
unsaturated models in full.
