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
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~45 min</p></div>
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

A seepage analysis solves for the **total head** *h* at every point of the ground:

$$ h = z + \frac{u}{\gamma_w} $$

the **elevation head** *z* plus the **pressure head** *u*/γ<sub>w</sub>. Water flows
from high total head to low. From the head field come the pore pressure, the
velocity and hydraulic gradient, and the **total discharge** through the section
([Seepage Analysis](../seep/overview.md#governing-equations)).

### Confined and unconfined problems

A **confined** flow region is saturated everywhere, and its shape is known before
the analysis, as in flow under a cutoff wall. The equation is linear and solves in
one step. An **unconfined** problem, like flow through an earth dam, has a
**phreatic surface** inside it whose position is part of the answer, so the
solve is iterated.

XSLOPE decides from the model: a soil with an unsaturated law, or an exit face,
makes the problem unconfined. This tutorial's soil leaves its unsaturated settings
blank and has no exit face, so the problem is confined.

### Boundary condition types

XSLOPE offers these boundary-condition types
([Boundary Conditions](../seep/overview.md#boundary-conditions)):

| Type | What it states | Typical use |
| --- | --- | --- |
| **Specified head** (`head`) | Total head held at a stated value | Reservoir floor, tailwater |
| **Reservoir** (`reservoir`) | Held only while submerged | A pool that rises or falls |
| **Exit face** | Water may leave to the atmosphere | Downstream face of a dam |
| **Specified flux** (`flux`) | Flow rate across the boundary, positive inward | Rainfall infiltration |

An edge with **no boundary condition is a no-flow boundary**: bedrock, a liner, a
cutoff wall, or the far ends of a wide enough section. Here the clay blanket and
the sheetpile are both no-flow, with nothing entered. Boundary conditions matter
most: a wrong conductivity scales the discharge, but a wrong boundary condition
changes the whole flow field.

---

## The problem

The section is a 10 m layer of silt on rock, 50 m long. A sheetpile wall is
driven 3 m into it at x = 30. Upstream of the wall, a 10 m strip of the ground
surface is covered by a clay blanket, which is impervious. The pool behind the
wall stands 3 m above the ground, and the tailwater in front of it stands at
ground level.

**Material** — one soil, isotropic, with a hydraulic conductivity of 30 m/yr. `k1`
and `k2` are the principal conductivities and `alpha` the angle of `k1`; an
isotropic soil has `k1` = `k2`. The soil has no strength properties: this model is
for flow only.

| name | k1 | k2 | alpha | unsat |
| --- | :---: | :---: | :---: | --- |
| `soil` | 30 | 30 | 0 | `lf` |

**Geometry** — Profile Line 1, on material 1 (`soil`), with Maximum depth = `0`.
The drawing shows the ground at elevation 10, the wall down to elevation 7, and the
two base corners the maximum depth supplies. The wall is a thin slot, 29.9 to
30.1, so its two faces are separate boundaries:

![The profile line's vertices](../seep/images/clay_blanket_geometry.png){width=650}

| x (m) | y (m) |
| :---: | :---: |
| 0 | 10 |
| 20 | 10 |
| 29.9 | 10 |
| 30 | 7 |
| 30.1 | 10 |
| 50 | 10 |

The middle three vertices are the **sheetpile**: a 0.2 m slot into the top of the
section, which the mesh goes around. Its faces carry no boundary condition, so
water can't cross the wall.

**Boundary conditions** — two specified-head blocks:

| Block | Type | Value (m) | From | To |
| --- | --- | :---: | :---: | :---: |
| Seep BC #1 | `head` | 13 | (0, 10) | (20, 10) |
| Seep BC #2 | `head` | 10 | (30.1, 10) | (50, 10) |

The upstream head of 13 m is the ground at elevation 10 with 3 m of water on it. It
stops at x = 20: the 10 m of ground up to the wall has no boundary condition, which
models the impervious clay blanket. The downstream head of 10 m is the tailwater
at ground level. The base and the two ends are no-flow; the ends are drawn far
enough from the wall that nothing crosses them.

---

## Building the model

Start with **File → New** and switch the toolbar's **Mode** selector to
**Seepage** (`Ctrl+2`). The run buttons then start **Run Seep…**, with
**Build Mesh…** beside it.

### 1. Global parameters

Click **Global parameters**, set **Units** to `SI`, and set **Time** to `yr`. The
time unit labels the conductivity `k1 (m/yr)` and the discharge `m³/yr per m`;
XSLOPE never converts units.

![The global parameters form](images/seep01_studio_global.png)

Click **OK**.

### 2. Materials

Click **Materials**. Under **Show parameters for:**, tick **Seepage** and untick the
others. Click **Add material**, and fill it:

1. **name** = `soil`.
2. **k1 (m/yr)** = `30` and **k2 (m/yr)** = `30`.
3. **alpha** = `0`.

Leave **unsat** and the columns after it alone: they belong to unconfined and
transient analyses.

![The materials editor with the Seepage columns showing](images/seep01_studio_materials.png)

Click **OK**.

### 3. Profile lines

Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
`0`. Click **Add line**, set **Material:** to `1: soil`, and paste the vertex table
above into the blank row:

![The profile lines editor](images/seep01_studio_profile.png)

The sheetpile shows as a thin spike at x = 30, down to elevation 7. A wide V
instead means one of the 29.9 / 30.1 values is wrong. Click **OK**.

### 4. Boundary conditions

Click **Seep BC**. **Set 1** is the one we use; **Set 2** is for rapid drawdown
and stays empty. For each of the two boundaries in the table above:

1. Click **Add boundary** and leave **Type:** at `head`.
2. Set **Head value (m):**, `13` for the upstream boundary and `10` for the
   downstream one.
3. Paste or type its two points into the blank row: `0, 10` and `20, 10`
   upstream, `30.1, 10` and `50, 10` downstream.

![The seepage boundary conditions on the upstream head](images/seep01_studio_seep_bc.png)

Don't add an exit face, and leave the ground from x = 20 to 29.9 out of both
boundaries: that is the blanket. Click **OK**.

---

## Building the mesh

The seepage analysis needs a mesh. First check the Inputs view:

![The finished model](images/seep01_inputs.png){width=1000}

The dashed segment from x = 0 to 20 is the upstream head, with its water level at
elevation 13. Downstream the tailwater is at ground level, so its line lies on the
dashed boundary from x = 30.1 to 50. The ground between them has neither: the
blanket.

Click **Build Mesh…**.

Change **Element type** to **Linear triangles (tri3)**. Quadratic triangles are
needed for a finite element stability analysis, but linear ones are enough for
seepage alone, and solve faster. Leave the rest at its defaults:

![The Build Mesh dialog](images/seep01_studio_build_mesh.png)

**Auto-size from geometry** with **Size divisions** `100` makes the elements
0.5 m, the 50 m width over 100. Leave **Refine near features** unticked for now;
[later](#refining-at-the-sheetpile-toe) we turn it on.

Click **Build**. The Log pane reports the size of what it built, and the mesh
appears with the boundary nodes marked on it:

```text
Auto element size: 0.500 (slope width / 100 divisions)
Building tri3 mesh, target size 0.5…
Mesh built: 2490 nodes, 4726 elements.
```

![The mesh and its boundary nodes](images/seep01_mesh.png){width=1000}

**2,490 nodes and 4,726 triangles** — the element count is on the figure's title.
The blue squares are the 82 specified-head nodes. Everything they don't cover,
including the ground under the blanket and both faces of the slot, is no-flow.
A no-flow boundary is invisible in the input, so check where the markers stop.

---

## Running the analysis

Click **Run Seep…**:

![The Run Seepage dialog](images/seep01_studio_run_seep.png)

**Convergence tol** and **Max iterations** apply only to an unconfined problem;
leave them. **Model checks** should read *No problems found for this run*.

Click **Run**. The Log pane reports which path the solver took:

```text
Solving CONFINED seep problem...
Number of fixed-head nodes: 82
Number of exit face nodes: 0
```

With no exit face and no unsaturated law, the problem is confined and solves in one
step. The solution opens with a **Display** panel in the left dock
([The Display dock](../studio/interface.md#the-display-dock)):

![The solution as it first draws, at the default 20 contour levels](images/seep01_solution_arrival.png){width=1000}

The black lines are contours of total head and the blue lines are flow lines.
Tick **Filled contours** to see the head as a colored field:

![The same solution with Filled contours ticked](images/seep01_solution_filled.png){width=1000}

Untick it again, and set **Contour levels** to `10`, so the lines can be counted
([below](#reading-the-flow-net)):

![The seepage solution](images/seep01_solution.png){width=1000}

**The total discharge is 40.111 m³/yr per m.** *Per m* means per meter of wall
along its length: under a 60 m stretch, 60 × 40.111 = 2,406.7 m³/yr. Every
two-dimensional result carries the same convention.

<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep, element_type=tri3, size_divisions=100, expected_flowrate=40.111, tolerance=0.005 -->

The head ranges from **10.000 m to 13.000 m**, which is the two boundary values: with
no sources inside, the head can't go outside them. Pore pressure runs from **0 to
126.8 kPa**, the larger at the base under the upstream pool.

---

## Reading the flow net

The solution plot is a **flow net**. The black lines are **equipotentials**, lines
of equal total head; at 10 contour levels they divide the 3 m head drop into **nine
equal drops of 0.333 m**. The blue lines are **flow lines**: water flows along them
and never across, so the strip between two is a **flow channel** carrying an equal
share of the discharge. The impervious boundaries are flow lines too. Three flow
lines are drawn between them, making **four flow channels**.

A flow net with square cells gives the discharge as

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

with *N<sub>f</sub>* flow channels and *N<sub>d</sub>* head drops. Reading 4 and 9
off the plot gives

$$ q = 30 \times 3 \times \frac{4}{9} = 40.0 \text{ m³/yr per m} $$

against the finite element 40.111. XSLOPE draws the number of flow lines that
satisfies this from the computed discharge, so the count is not an independent
check. Here it comes out 4.011, close enough to whole to count; at 20 levels it
would be 8.47, which is why we set 10. The ratio *N<sub>f</sub>*/*N<sub>d</sub>* is
the **shape factor**, a property of the geometry alone.

---

## Reading the gradient field

The **hydraulic gradient** is how fast the head falls with distance. Where flow
leaves the ground at a gradient near about 1.0, it can lift the soil grains and
start **piping**. In **Display**, set **Variable** to
`Hydraulic gradient magnitude`, tick **Filled contours**, and untick
**Flow lines**:

![Hydraulic gradient magnitude](images/seep01_gradient.png){width=1000}

Near the two ends the gradient is tiny, 0.015 upstream and 0.022 downstream,
which confirms the section is wide enough. The two peaks are at the sheetpile toe
at (30, 7), where the whole flow turns around the wall, and at (20, 10), the
upstream edge of the blanket. Both are **singularities**: the exact gradient there
is infinite, so every mesh reports whatever its own spacing can reach.

---

## How fine the mesh has to be {#how-fine-the-mesh-has-to-be}

To measure how much the mesh affects the answer, rebuild it at a range of element
sizes — untick **Auto-size from geometry** and type each size into **Target element
size** — and run each one:

| Target size (m) | Nodes | Triangles | q (m³/yr per m) |
| :---: | :---: | :---: | :---: |
| 2.0 | 191 | 316 | 41.978 |
| 1.0 | 670 | 1,212 | 40.796 |
| 0.5 | 2,490 | 4,726 | 40.111 |
| 0.25 | 9,607 | 18,708 | 39.786 |
| 0.125 | 37,656 | 74,300 | 39.618 |

The discharge falls at every refinement, so the coarse answers err in a known
direction: a coarse mesh can't resolve the crowding at the two singular points. It
never settles on a value, because those gradients are infinite, so stop where the
change stops mattering: from 0.25 m to 0.125 m the node count nearly quadruples and
the discharge moves 0.4%. At the default size, the section width over 120, the
discharge is **39.983**, and it lands between the 0.5 m and 0.25 m rows. Report a
discharge with the mesh it came from.

<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep, expected_flowrate=39.983, tolerance=0.05 -->
<!-- Element-type coverage (saturated/confined): solve with tri3, tri6, quad4, quad8, quad9. -->
<!-- test: file=../seep/files/xslope_clay_blanket.xlsx, type=seep_elements, expected_flowrate=39.983, tolerance=0.05, target_size=1.5 -->

The element type moves the answer the same way, and more cheaply. Meshing the same
section at a 1 m target size with each of the five element types gives:

| Element type | Nodes | Elements | q (m³/yr per m) |
| --- | :---: | :---: | :---: |
| `tri3` | 670 | 1,212 | 40.796 |
| `tri6` | 2,551 | 1,212 | 39.866 |
| `quad4` | 568 | 503 | 40.289 |
| `quad8` | 1,638 | 503 | 39.838 |
| `quad9` | 2,141 | 503 | 39.714 |

The three quadratic types land within 0.4% of each other, below the linear ones.
Quadratic triangles at 1 m reach 39.866 on 2,551 nodes, better than linear
triangles at 0.5 m on 2,490. A model that will also run a finite element stability
analysis needs quadratic elements
([volumetric locking](../fem/overview.md#element-type-selection-and-volumetric-locking)).

---

## Refining at the sheetpile toe {#refining-at-the-sheetpile-toe}

The high gradients are concentrated in two small regions, so the refinement can be
too. Open **Build Mesh…** again, tick **Refine near features**, and raise
**Refinement factor** from `3` to `4`, which builds 0.125 m elements around the
toe and grows them back to 0.5 m away from it:

![The Build Mesh dialog with feature refinement on](images/seep01_studio_build_mesh_refine.png)

The refinement looks for the features a mesh usually fails at: reinforcement and
pile lines, thin zones, and crack and notch tips, which is what the bottom of the
slot is. Leave **Refine thin zones** as it is; this model has no thin layer.

Click **Build**. At section scale the two meshes look the same; at the toe they do
not:

![The mesh at the sheetpile toe, uniform and refined](images/seep01_tip.png){width=1000}

The toe's nearest neighbor moves from **0.500 m away to 0.048 m**. The whole mesh
grew from 2,490 nodes to 2,753, because everything a few meters from the toe is
untouched. The blanket edge isn't refined: the detector works from the geometry,
and that singularity comes only from the boundary conditions.

Run it again:

![The seepage solution on the refined mesh](images/seep01_solution_refined.png){width=1000}

**39.775 m³/yr per m**, against 40.111 on the uniform mesh of nearly the same size.
The uniform mesh needs 0.25 m elements, **9,607 nodes**, to reach the same answer,
39.786: the toe carries essentially all of the discharge's mesh error. Judge
convergence on the discharge, not on the gradient at the toe, which climbs at every
refinement toward its infinite exact value.

---

## Discharge against conductivity {#discharge-against-conductivity}

The last step sweeps the hydraulic conductivity, the input a site investigation
is least sure of. Click **Run → Parametric…**, which in seepage mode reports the
discharge, and set:

- **Mode** = `Design (q target)`;
- **Material / BC** = `soil` and **Property** = `k1`;
- **From** `30`, **To** `300`, **Steps** `10`;
- **Target q** = `100`.

![The Parametric dialog set up as a conductivity sweep](images/seep01_studio_parametric.png)

Each step is one solve on the mesh already built. On this mesh that is under a
second. It reports:

```text
q = 100 at seep:soil:k1 = 126.1 (interpolated between solves).
```

![Discharge against hydraulic conductivity](images/seep01_q_vs_k.png){width=900}

The orange series isn't a straight line, because the sweep changes `k1` alone: by
the end, k₁ is ten times k₂, and the soil is **anisotropic**, a different flow
problem. Scale **both** conductivities together and the discharge is exactly
proportional, the blue series. Set both to `300` in **Materials** and re-run, and
the discharge comes back exactly ten times the k = 30 value: 401.11 against
40.111.

With one soil and specified heads, scaling the conductivity doesn't change the head
field at all; it only scales the velocity. So

$$ q = k \, \Delta h \, \frac{N_f}{N_d} $$

holds exactly: the discharge is proportional to *k* and to the head drop, and
otherwise a matter of geometry. Uncertainty in *k* passes straight through to the
discharge, but the head field, the flow net, and the pore pressures don't depend
on it. With a second material, only the ratio of the conductivities matters.

---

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
