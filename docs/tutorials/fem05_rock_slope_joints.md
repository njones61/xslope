---
title: "Tutorial FEM-5 — A Rock Slope on Its Joints"
description: "A 12 m rock face cut by a bedding plane and a release joint, solved by strength reduction with the joints as the only thing that can weaken — the joints worksheet, elastic rock, a factor of safety checked against tan φ / tan β by hand, and then the same slope cut by a whole generated set of joints that topple instead of sliding."
---

# Tutorial FEM-5 — A Rock Slope on Its Joints

In a rock slope the strength that controls stability is usually that of the
discontinuities rather than of the rock. Intact rock is strong; the bedding planes, the joints and the faults that cut
through it are not, and a rock slope nearly always fails by moving along them.
This tutorial shows how to put those surfaces into a finite element stability
run as **joint lines** — lines the mesh is split along, with an interface element
holding the two faces together — and how to read the answer a strength reduction
gives when the joints are the only thing it can weaken.

We do it twice on the same face, a 12 m rock cut at 60°. **Part 1** takes the
slope cut by two joints — a bedding plane dipping 35° out of the face and a
vertical release joint 2 m behind the crest — where the mechanism is a single
slab sliding out and the factor of safety can be checked by hand. **Part 2** takes the same slope cut by a whole set of them,
generated from a dip and a spacing rather than typed one line at a time, where
the rock breaks into columns that tip instead of sliding.

![The face the tutorial starts from: 12 m of elastic rock cut at 60°, with no joints yet](images/fem05_problem_sketch_bare.png){width=800}

Strength reduction itself, the mesh and the convergence controls are covered in
[FEM-1](fem01_strength_reduction.md), and are not repeated here. There is a
second way to model a rock slope, in which the rock mass gets a strength of its
own and no discontinuities are drawn at all; that is
[LEM-13](lem13_rock_slope.md), and it answers a different question. Here the rock
is elastic and all of the strength is in the joints.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Finite element</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how the discontinuities in a rock slope are entered as
joint lines, how to check a jointed answer against a closed-form solution, how to
generate a joint network instead of typing one, and which rock slope problems
this method can solve.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">elastic rock</span><span class="tg-pill">joints worksheet</span><span class="tg-pill">bedding plane</span><span class="tg-pill">release joint</span><span class="tg-pill">plane failure</span><span class="tg-pill">closed-form check</span><span class="tg-pill">strength reduction</span><span class="tg-pill">hybrid criterion</span><span class="tg-pill">iteration limit</span><span class="tg-pill">joint region</span><span class="tg-pill">generated network</span><span class="tg-pill">parallel set</span><span class="tg-pill">block toppling</span><span class="tg-pill">joint slip</span><span class="tg-pill">deformed blocks</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_rock_joints_start.xlsx](files/xslope_rock_joints_start.xlsx),
the section and the rock with nothing on the joints worksheet; this is the file
the page starts from

**Completed models** — [xslope_rock_joints.xlsx](files/xslope_rock_joints.xlsx),
part 1's slab on its two joint lines,
[xslope_rock_toppling.xlsx](files/xslope_rock_toppling.xlsx), part 2's generated
column set, and [xslope_rock_voronoi.xlsx](files/xslope_rock_voronoi.xlsx), the
same zone as a Voronoi block mass. The toppling model comes with its mesh and its
solved strength reduction in the same folder, so it can be opened and read without running
anything
</div>
</div>

---

## Part 1 — A slab on two joints

First the simplest jointed slope: one slab on a bedding plane, with a release joint
behind it, small enough to check by hand.

### The slope and its two joints

The face stands **12 m** high at **60°**, in one **elastic** rock (26 kN/m³, E = 5,000
MPa, ν = 0.25). A **bedding plane** dips 35° out of the face and daylights at the toe.
A vertical **release joint** 2 m behind the crest lets the slab separate. Both are
cohesionless at φ = 40°. The slope is made up so its answer can be
[checked by hand](#checking-the-answer-by-hand):

![A 12 m rock face at 60 degrees, cut by a bedding plane dipping 35 degrees out of the face and a vertical release joint 2 m behind the crest](images/fem05_problem_sketch.png){width=800}

---

### Opening the starter file

Download [xslope_rock_joints_start.xlsx](files/xslope_rock_joints_start.xlsx) and
open it with **File → Open…**. It holds the section as one rock polygon, in metric
units, with no joints:

![The starter file: the section as one polygon of rock, with nothing on the joints worksheet](images/fem05_inputs_start.png){width=900}

---

### Entering the two joint lines

A joint line is a straight segment with a strength on it, one row on the **Joints**
worksheet. Only the endpoints and `phi` need typing; the other columns stay as they
open ([Joints and Interface Elements](../fem/joints.md)).

The endpoints follow from the slope. At 60° the toe is at
x = 14 + 12 / tan 60° = **20.928**, and at the release joint's x = 12 the bedding
plane stands (20.928 − 12) × tan 35° = **6.252** above the base.

Open **Joints**, click **Table view**, and enter the two rows below, or paste
them straight into the table.

| Label | x1 | y1 | x2 | y2 | c | phi |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| bedding | 12.000 | 6.252 | 20.928 | 0.000 | 0 | 40 |
| release | 12.000 | 6.252 | 12.000 | 12.000 | 0 | 40 |

The editor then looks like this:

![The joints editor with the two rows of this model entered](images/fem05_studio_joints_editor.png){width=1118}

The Inputs plot draws joint lines in their own style:

![The two joint lines on the Inputs plot, drawn in the joint line style](images/fem05_inputs_joints.png){width=900}

---

### Why the rock is elastic

The rock is **elastic**, so the strength reduction weakens only the joints, and the
factor of safety is a factor on the joints alone, which the hand check can match. A
rock with its own strength is the design case, but it has no closed-form answer.

---

### Building the mesh

Click **Run → Build Mesh…**: **tri6** at a target size of **1.5 m**.
The Log pane reports what it built: **768 nodes, 344 elements, and 12 joint
elements on 2 jointed lines.**

![The mesh, with the two jointed lines drawn over it](images/fem05_mesh.png){width=900}

---

### Running the slab

Click **Run → Run FEM…**. As in
[FEM-3](fem03_block_wall_joints.md#running-the-wall-alone), a jointed model needs a
higher iteration limit:

![Run FEM on the meshed slab: SSRM, the default bracket, a raised iteration limit, the Hybrid criterion and the accelerated solver](images/fem05_studio_run_fem.png){width=818}

Set **Max iterations per trial** to **100,000**, and leave **Failure criterion** on
**Hybrid** and **Accelerate convergence** ticked.

Click **Run**. It takes about **two minutes** (nearer three without the
[compiled kernel](../fem/solver.md#fast-kernel)) and reports

<!-- test: file=files/xslope_rock_joints.xlsx, type=fem_ssrm, expected_fs=1.199, element_type=tri6, target_size=1.5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-5-slab-ssrm, expected_elements=344, expected_nodes=768 -->

>>**FS = 1.199**

The results view shows **Joint slip** in place of shear strain, since the elastic
rock can't strain plastically. Set **Field state** to **Last converged**, the last
strength the slab stood at:

![The joint slip at the critical factor: the bedding plane bright along nearly its whole length, the release joint drawn as two parted lines where it has opened](images/fem05_joint_slip.png){width=900}

Along the bedding plane the slip grows from 0.14 mm at the release joint to 0.39 mm at
the toe. The release joint is drawn as two parted lines: it has **opened**, so it
carries no stress. **Deformed mesh** draws the blocks the joints cut (tick **Color by
block** to tint each one):

![The deformed blocks at the critical factor: the slab has moved down the bedding plane and away from the release joint](images/fem05_fem_blocks.png){width=900}

The slab moved as one body; nothing inside it deformed.

---

### Checking the answer by hand

For a dry block on a cohesionless plane dipping at β:

>>FS = (*W* cos β tan φ) / (*W* sin β) = tan φ / tan β

The weight cancels, so the slab's size and shape don't matter. With φ = 40° and
β = 35°,

>>FS = tan 40° / tan 35° = **1.198**

against the run's **1.199**.

The release joint's φ doesn't enter, because it has opened: changing it to 25° still
gives **1.199**.

---

## Part 2 — Generating a joint network

A real rock mass is described by joint **sets**: a dip and a spacing. Part 2 keeps the
same slope and starter file (reopen it, or delete Part 1's rows). A **base plane**
dips 30°, and the wedge above it is filled with a generated set, making a stack of
columns:

![The Part 2 problem: the same 12 m face at 60°, a base plane dipping 30° from x = 9, 5 m behind the crest, to the toe, and above it a joint region filled by a set of columns dipping 110° at 1.5 m spacing](images/fem05_problem_sketch_topple.png){width=800}

First, where the set exists: the whole section, a material, or a **joint region**, a
polygon of **Type** `joints` that only outlines ground. Here the columns belong to the
wedge above the base plane, so open **Polygons**, click **Add polygon**, set **Type**
to `joints` and **Name** to `Toppling zone`, and paste its vertices: from the base
plane's tip at (9, 6.8868), down to the toe at (20.9282, 0), up the face to the crest at (14, 12), and back along the ground surface to (9, 12):

| x | y |
| :---: | :---: |
| 9.0000 | 6.8868 |
| 20.9282 | 0.0000 |
| 14.0000 | 12.0000 |
| 9.0000 | 12.0000 |

Then describe the set: open **Joints** and click **Build network…**:

![The Build network dialog describing the column set](images/fem05_studio_build_network.png){width=840}

- **Name**: `col`. The rows are named `col-01`, `col-02`, and so on, and can be
  selected and removed together.
- **Kind**: `Parallel set`. (`Cross-jointed` crosses two sets; `Voronoi` makes a blocky
  mass.)
- **Dip (deg)**, counterclockwise from horizontal: **110°** here is a set standing
  70° from horizontal, leaning back into the slope, which makes columns.
- **Spacing**: the distance between one trace and the next, 1.5 m.
- **Offset**: shifts the pattern; 1.25 m here moves the traces to leave whole columns
  at each end.
- **Within**: `Joint region: Toppling zone`.
- **Joint properties**: `0` under **c** and `35` under **phi**.

**OK** writes the previewed traces as ordinary rows; that set comes to **five**
traces. To change a set later, delete its rows and build another.

The base plane is one surface, dipping 30° to the toe at φ = 35°. Enter the row below
on the joints editor's **Table view**, or paste it in.

| Label | x1 | y1 | x2 | y2 | c | phi |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| base plane | 9.0000 | 6.8868 | 20.9282 | 0.0000 | 0 | 35 |

Click **OK**. The Inputs plot shows the base plane and the five columns on it:

![The generated network on the Inputs plot: five columns standing on the base plane](images/fem05_inputs_network.png){width=900}

---

### Running the toppling stack

Rebuild the mesh at the same settings. The Log pane reports **947 nodes, 402
elements, and 41 joint elements on 6 jointed lines**. Run it as in Part 1. It takes
about two minutes and reports

<!-- test: file=files/xslope_rock_toppling.xlsx, type=fem_ssrm, expected_fs=1.105, element_type=tri6, target_size=1.5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-5-topple-ssrm, expected_elements=402, expected_nodes=947, f_stand=1.1015625, f_fail=1.109375, check=edges -->

>>**FS = 1.105**

![The deformed blocks: the columns lean out over the base plane rather than sliding along it](images/fem05_fem_blocks_topple.png){width=900}

On **Last converged**, the columns don't slide down the base plane. Each rotates
forward about its downslope corner, opening the joint behind it: **block toppling**.
The joint slip shows the same as contact states:

![Joint slip on the toppling stack: the base plane slipping along most of its length, the column joints opened along their lower parts and in contact only at their tops](images/fem05_joint_slip_topple.png){width=900}

Each column joint has opened except near the top, where the columns lean on one
another. The base plane slips where the column feet bear, most under the lowest
column, and has opened between them.

---

### Solution time for a joint network {#what-a-network-costs}

Every trace adds interface elements, and each has to reach its own equilibrium. The
same region at three spacings:

| Spacing | Traces | Nodes | Joint elements |
| --- | :---: | :---: | :---: |
| 3 m | 2 | 834 | 25 |
| 1.5 m | 5 | 947 | 41 |
| 0.75 m | 11 | 1,001 | 70 |

The interfaces set the solution time. So start coarse, at two or three times the real
spacing, and refine only once you have the mechanism, checking that the answer has
stopped moving.

The `Voronoi (blocky mass)` generator fills a region with blocks at no preferred
orientation. Over the same zone, at a block size of 2 m and a seed of 7 — which makes
the random tessellation repeatable — it writes **50 joint lines**
([xslope_rock_voronoi.xlsx](files/xslope_rock_voronoi.xlsx)):

![The same region filled by the Voronoi generator instead: about fifteen blocks and 50 joint lines on the base plane](images/fem05_inputs_voronoi.png){width=900}

Meshed at the same 1.5 m it comes to **1,303 nodes, 531 elements and 82 joint
elements**. It takes about **five minutes** and reports

<!-- test: file=files/xslope_rock_voronoi.xlsx, type=fem_ssrm, expected_fs=1.090, element_type=tri6, target_size=1.5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-5-voronoi-ssrm, expected_elements=531, expected_nodes=1303 -->

>>**FS = 1.090**

The mass comes to rest up to 1.0859; at 1.0938 it is still creeping at the limit, and
raising the limit to 200,000 gives the same answer. The figures show why it is close
to the columns' 1.105 but fails differently:

![Joint slip on the Voronoi mass: the base plane slipping along all but its upper end, a chain of block walls slipping from its upper tip up to the crest, and the walls nearest the face opened](images/fem05_joint_slip_voronoi.png){width=900}

![The deformed Voronoi blocks: the mass slides out along the base plane as a broken slab rather than toppling](images/fem05_fem_blocks_voronoi.png){width=900}

With no columns to rotate, the blocks slide out along the base plane as one broken
slab.

---

## What this method can and cannot do

The interface element is a small-strain contact between **fixed pairs of nodes**: it
can slip, open, and close again, but each pair keeps its partner for the whole run.
That covers plane failure, toppling, step-path surfaces, and blocky masses, as long as
the blocks keep the same contacts. On problems with closed forms it reproduces them:
Part 1 to within a bisection step, and Goodman & Bray's (1976) toppling columns to
within 2 percent ([RJ-1a to RJ-1d](../verification/rs2_joints.md#rj-1a)).

It can't follow large rotations, new contacts, or run-out: the deformed section shows
the mechanism that starts, not where the blocks end up. For that, use a distinct
element program such as UDEC or a rockfall program
([Joints and Interface Elements](../fem/joints.md)).

---

## Conclusion

This tutorial covered:

- Discontinuities entered as joint lines on the joints worksheet, with their
  endpoints set by the geometry of the mechanism rather than chosen.
- Elastic rock, which leaves the strength reduction nothing but the joints to
  weaken, and what giving the rock a strength instead would change.
- The settings a jointed run needs: the Hybrid failure criterion, an iteration
  limit large enough for the joints to reach equilibrium, and the accelerated
  solver the dialog turns on for them.
- A factor of safety checked against tan φ / tan β by hand, and what that check
  does and does not depend on.
- A joint set generated from a dip and a spacing over a joint region, and the
  toppling mechanism the set produces on a slope that slid before.
- What this kind of joint element can model, and where a different tool is
  needed.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Joints and Interface Elements](../fem/joints.md) describes the element, the split
mesh and every column of the joints worksheet, and
[Worksheet: joints](../usage/input_template.md#worksheet-joints) documents the
inputs with the rest of the template. In
[FEM-3](fem03_block_wall_joints.md) the same element holds a structure together
rather than a rock mass — a segmental block wall whose every contact is a joint —
and in [LEM-13](lem13_rock_slope.md) a rock slope is solved the other way, with a
Hoek-Brown strength given to the rock mass itself and no discontinuities drawn in
it at all.
