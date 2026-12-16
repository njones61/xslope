---
title: "Tutorial FEM-3 — A Block Wall on Slip Joints"
description: "A 3.6 m segmental block wall modeled the way it is built — as a stack of separate blocks on slip joints under the base, behind the back face and between every course — run alone and then with three geogrid layers tied into the facing, and then whether a geosynthetic sheet should be modeled as a bar bonded to the soil or as a surface the soil slides on."
---

# Tutorial FEM-3 — A Block Wall on Slip Joints

A segmental retaining wall is not one body. It is a stack of separate blocks
that can slide on the ground under them, slide and part from the fill behind
them, and slide and tip on each other. A finite element model that meshes that
stack as a single solid cannot do any of those things, and it will report the
wall as far stronger than it is.

This tutorial shows how to put each of those contacts into the model as a **slip
joint** — a line the mesh is split along, with an interface element carrying the
normal and shear stress between the two faces — and then runs the wall, 3.6 m of
six block courses with a 2:1 backfill slope behind it, twice: standing on its own
blocks, and with three layers of geogrid tied into the facing.

![A 3.6 m segmental block wall of six 0.6 m courses on a 3.2 m foundation, with three geogrid layers tied into the blocks and a 2:1 backfill slope behind it](images/fem03_problem_sketch.png){width=1000}

Then it takes up a second question, which comes up on every model with a
geosynthetic in it. A sheet can be modeled two ways: as a **bar bonded into the
soil**, which carries tension across whatever surface cuts through it, or as a
**slip surface**, which the soil above it can slide along. The two give very
different answers, and Part 3 runs a pair of small models to show when each is
the right one.

The tutorial runs in three parts. **Part 1** builds the wall on its slip joints
with no geogrid and runs it, so the joints can be seen working on their own.
**Part 2** ties three geogrid layers into the same wall and runs it again.
**Part 3** leaves the wall and uses a pair of small models to show when a sheet
should be a bonded bar and when it should be a slip surface.

Strength reduction, meshing and the convergence controls are covered in
[FEM-1](fem01_strength_reduction.md); reinforcement lines, the capacity envelope
and the axial stiffness a bar needs are covered in
[FEM-2](fem02_reinforcement.md) and [LEM-8](lem08_reinforced_slope.md). Neither
is repeated here.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Finite element</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~60 min, 2 h with the optional long run</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how the contacts in a block wall are entered as slip
joints, what a strength reduction does to them, how to tell a wall that fails
from one that keeps moving, how a geosynthetic layer behaves as a bonded bar
against the same layer as a slip surface, and when each is the right model.
</div>
<p><span class="tg-pill">four materials</span><span class="tg-pill">slip joints</span><span class="tg-pill">joints worksheet</span><span class="tg-pill">interface element</span><span class="tg-pill">block wall</span><span class="tg-pill">elastic blocks</span><span class="tg-pill">local element size</span><span class="tg-pill">geogrid</span><span class="tg-pill">end ties</span><span class="tg-pill">bonded bar</span><span class="tg-pill">jointed sheet</span><span class="tg-pill">hybrid criterion</span><span class="tg-pill">iteration limit</span><span class="tg-pill">joint slip</span><span class="tg-pill">deformed blocks</span><span class="tg-pill">1D details</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_block_wall_start.xlsx](files/xslope_block_wall_start.xlsx),
the section, the four materials and the six block courses, with nothing on the
joints worksheet; this is the file the page starts from

**Completed models** — [xslope_block_wall.xlsx](files/xslope_block_wall.xlsx),
the wall on its seven joint lines, and
[xslope_block_wall_grid.xlsx](files/xslope_block_wall_grid.xlsx), the same wall
with its three geogrid layers. Part 3 has four small models of its own, linked
where it uses them
</div>
</div>

---

## The problem

The wall stands **3.6 m** high in **six 0.6 m courses** of modular block
**1.2 m deep**, on a 3.2 m foundation, with a 6 m zone of reinforced granular
fill behind it and a 2:1 backfill slope rising 2 m above the crest. The section
is 24 m wide.

Three materials are Mohr-Coulomb soils. The fourth, the block, is **elastic**: the
concrete is far stronger than the soil, so the strength reduction has nothing in it
to weaken. The wall's strength comes from its contacts.

| material | γ (kN/m³) | c′ (kPa) | φ′ (°) | E (MPa) | ν |
| --- | :---: | :---: | :---: | :---: | :---: |
| foundation | 20 | 15 | 30 | 40 | 0.3 |
| reinforced fill | 20 | 0 | 36 | 50 | 0.3 |
| retained fill | 19 | 5 | 28 | 25 | 0.3 |
| block | 23 | elastic | elastic | 10,000 | 0.2 |

Real segmental walls usually have a small batter; this one is drawn vertical to keep
the input short. A batter only adds a joint line per course.

---

## What a slip joint is

A joint line is a line the mesh is **split along**, so the material on each side is a
separate body. An interface element joins them, carrying compression across and
Coulomb shear along. At the shear limit the faces **slip**; in tension the joint
**opens**. Without joints the six courses are one concrete column that can only bend.
With them, each course can slide on the one below, and the back face can part from
the fill ([Joints and Interface Elements](../fem/joints.md)).

---

## Part 1 — The wall on its slip joints, without geogrid

First the wall alone, on its seven slip joints with no reinforcement: the baseline
for Part 2.

### Entering the wall's contacts

Open [xslope_block_wall_start.xlsx](files/xslope_block_wall_start.xlsx) with
**File → Open…**. It holds the section, the four materials, and the six block
polygons, in metric units, with no joints:

![The starter file: the block courses, the two fill zones and the foundation, with no joints entered](images/fem03_inputs_start.png){width=1000}

The wall has seven contacts: under the base of the column, along its back face, and
between each pair of courses. Open **Joints**, click **Table view**, and enter the
seven rows below, or paste them straight into the table.

| Label | x1 | y1 | x2 | y2 | c | phi |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| base | 8.0 | 0.0 | 9.2 | 0.0 | 0 | 34 |
| back face | 9.2 | 0.0 | 9.2 | 3.6 | 0 | 30 |
| course-01 | 8.0 | 0.6 | 9.2 | 0.6 | 0 | 35 |
| course-02 | 8.0 | 1.2 | 9.2 | 1.2 | 0 | 35 |
| course-03 | 8.0 | 1.8 | 9.2 | 1.8 | 0 | 35 |
| course-04 | 8.0 | 2.4 | 9.2 | 2.4 | 0 | 35 |
| course-05 | 8.0 | 3.0 | 9.2 | 3.0 | 0 | 35 |

Leave the other columns as they open: `t_cut` at 0 (a block contact carries no
tension), and the rest blank:

![The joints editor with the wall's seven contacts entered](images/fem03_studio_joints_editor.png){width=1102}

The friction angles are block on compacted foundation (34°), block against granular
fill (30°), and block on block (35°), all without cohesion. The other columns:

- **c_res**, **phi_res**: strength after first slip, for a rough joint. Blank means no
  drop.
- **dil**: dilation angle. Blank is zero.
- **kn**, **ks**: contact stiffnesses. Blank takes them from the softer material.
- **Jred**: whether the strength reduction weakens the joint. Blank means yes; `No`
  is for a construction detail like a shear key.

The seven lines on the Inputs plot:

![The seven joint lines on the Inputs plot](images/fem03_inputs_joints.png){width=1000}

---

### Building the mesh

Click **Run → Build Mesh…**: **tri6**, a target size of **0.8 m**, and **Refine thin
zones** unticked. Each block polygon already carries its own **Size** of 0.3 m, which
refines the column without refining the whole section.

The Log pane reports **1,980 nodes, 903 elements, and 36 joint elements on 7
jointed lines**.

![The mesh, refined through the block column and coarse across the rest of the section](images/fem03_mesh.png){width=1000}

The split doesn't show: the node copies stand at the same point, and only the
jointed lines' style marks it.

---

### Running the wall alone

Click **Run → Run FEM…**. Leave the defaults except one:

![Run FEM on the meshed wall, with the iteration limit raised](images/fem03_studio_run_fem.png){width=860}

**Max iterations per trial — change it to 100,000.** A joint settles by slipping a
little each iteration, so a jointed trial can take tens of thousands. A trial cut off
early counts as not standing and lowers the answer. Raising the limit costs little:
a trial that settles stops there.

Leave **Accelerate convergence** ticked; it takes longer steps once the joints have
settled. The Log's opening lines for the run report whether it was on:
`Max iterations per trial: 100,000; convergence acceleration on`. Leave **Failure
criterion** on **Hybrid**, which counts a trial as standing when the wall has stopped
even if a joint keeps slipping slightly.

Click **Run**. It takes about **seven minutes** (nearer twelve without the
[compiled kernel](../fem/solver.md#fast-kernel)) and reports

<!-- test: file=files/xslope_block_wall.xlsx, type=fem_ssrm, expected_fs=1.137, element_type=tri6, target_size=0.8, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-blocks-ssrm, expected_elements=903, expected_nodes=1980 -->

>>**FS = 1.137**

![The deformed blocks at the critical factor: the block column has leaned out away from the fill behind it](images/fem03_fem_blocks_failure.png){width=918}

On a jointed model the displacement panel draws the **blocks** the joints cut, with
slipping joint faces in green and closed ones in gray. The block column has leaned
away from the fill, and the fill has come forward into the gap.

Click **1D Details…**, set **Field state** to **Last converged**, and select the back
face:

![1D details of the back face at the critical factor: the normal stress along the contact, the shear stress sitting on the Coulomb limit with 28 of 30 stations marked slipping and both ends open, and the slip growing from the base to 70 mm near the top](images/fem03_1d_details_back_face.png){width=1000}

The shear stress sits on the Coulomb limit at all but the two open ends, and the slip
grows to 70 mm near the top. Reading each contact the same way:

| contact | spans slipping | largest slip |
| --- | :---: | :---: |
| back face | 28 of 30 | 70 mm |
| base | 5 of 9 | 13 mm |
| course-01 | 5 of 9 | under 0.01 mm |
| course-02 | 1 of 9 | under 0.01 mm |
| course-03 to course-05 | none | — |

The wall failed on its back face: the column slid down past the fill five times as
far as it slid forward on its base, and the top four courses moved as one piece. A
wall meshed as one solid couldn't show that. The shear strain shows the reinforced
fill straining up from the heel:

![Viscoplastic shear strain at the critical factor](images/fem03_fem_shear_failure.png){width=1000}

**Displacement vs F** shows the search itself, each trial against the largest
displacement it reached:

![Displacement against strength reduction factor for the wall alone: the wall comes to rest at 1.0, 1.125 and 1.133, and at every strength above the movement does not slow or runs away](images/fem03_ssrm_curve.png){width=800}

A filled point is a trial where the wall came to rest; an open point is one stopped
while still moving. The wall rests up to 1.133 and never above. The Log's closing
summary says the same:

> The factor of safety is 1.137, the midpoint of the bracket F = 1.1328 to
> 1.1406. At F = 1.1328 the slope reached equilibrium in 363 iterations. At
> F = 1.1406 it did not: over the last
> 50,000 iterations the movement did not slow (each block of 10,000 iterations
> moved the slope 100% as far as the one before), so the trial was counted as
> sliding.

Read this summary on every run. A factor of safety of 1.137 is far too low: the blocks
are holding the fill back by their weight alone. Part 2 adds the geogrid.

---

## Part 2 — The same wall with geogrid

### Entering the three layers

Three geogrid layers sit on every second course joint, at 0.6, 1.8, and 3.0 m, and run
5.0 m back. Open **Reinforcement**, click **Table view**, and tick **FEM** alone under
**Show parameters for**. Then enter the three rows below, or paste them into the worksheet.

| Label | x1 | y1 | x2 | y2 |
| --- | :---: | :---: | :---: | :---: |
| grid-01 | 9.2 | 0.6 | 14.2 | 0.6 |
| grid-02 | 9.2 | 1.8 | 14.2 | 1.8 |
| grid-03 | 9.2 | 3.0 | 14.2 | 3.0 |

Then the properties, which paste in the order the FEM view shows. Tres stays blank;
the three layers are alike.

| Tmax | Lp1 | Lp2 | Adhesion | Delta | Tend1 | Tend2 | Spacing | Tres | E | Area | Joint |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 40 | 0 | 0 | 1 | 30 | 40 | 0 | 1 |  | 1000000 | 0.001 | Yes |
| 40 | 0 | 0 | 1 | 30 | 40 | 0 | 1 |  | 1000000 | 0.001 | Yes |
| 40 | 0 | 0 | 1 | 30 | 40 | 0 | 1 |  | 1000000 | 0.001 | Yes |

With `Adhesion` and `Delta` filled, the pullout capacity comes from the overburden
and `Lp1` and `Lp2` gray out. Leave **kn**, **ks**, and **Jred** blank. The editor
then looks like this:

![The reinforcement editor's table view with the three geogrid layers: label, endpoints, capacity, pullout law and end capacities](images/fem03_studio_reinforce_editor_a.png){width=975}

![The same three rows, continued: spacing, the FEM-only stiffness columns and Joint reading Yes](images/fem03_studio_reinforce_editor_b.png){width=551}

The key columns:

- **Tmax**: the sheet's tensile capacity, 40 kN/m.
- **Adhesion**, **Delta**: the sheet-soil interface strength, 1 kPa and 30°. On a
  jointed sheet they are also the strength of the surface the soil slides along.
- **E**, **Area**: axial stiffness, EA = 1,000 kN/m.
- **Tend1**, **Tend2**: end capacities. The facing end is tied at the full 40 kN/m;
  the buried end, 0, is held only by the soil.
- **Joint** = **Yes**: the sheets lie along planes a mass can slide on
  ([Part 3](#part-3-when-a-sheet-is-a-slip-surface-and-when-it-is-bonded) gives the
  rule).

The three layers on the Inputs plot:

![The three layers running back from the block column](images/fem03_inputs_grid.png){width=1000}

---

### What the geogrid adds

Rebuild the mesh at the same settings as Part 1.
The mesh grows to **2,139 nodes, 927 elements and 90 joint elements on 10 jointed
lines**; each sheet splits the mesh above and below it:

![The mesh with the three geogrid layers in place: ten jointed lines, the seven wall contacts and the three sheets](images/fem03_mesh_grid.png){width=1000}

Run it exactly as in Part 1, with **Max iterations per trial** at 100,000. It takes
about twice as long, and reports

<!-- test: file=files/xslope_block_wall_grid.xlsx, type=fem_ssrm, expected_fs=1.515625, fs_bound=lower, element_type=tri6, target_size=0.8, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-grid-ssrm, expected_elements=927, expected_nodes=2139 -->
<!-- The prose below prints the default solver path's run (fast_kernel='auto', what a reader's Studio does): FS ≥ 1.50, the trial at F = 1.5156 still creeping at the 100,000-iteration limit. This tag keeps the reference-path lock (fast_kernel=False), FS ≥ 1.51 at 1.515625, which is how the suite decides it. The bound sits on the iteration limit, so the two paths land one bisection cell apart. -->

>>**FS ≥ 1.50**

This time the result is a bound rather than a number, and the Log gives the
reason:

> No failure was found up to F = 1.5156. The slope came to rest at every
> strength tried up to F = 1.5078, moving further each time; at that strength
> it had moved 0.0636 m. At F = 1.5156 it was still creeping, more slowly all
> the time, when the 100,000-iteration limit came, so the run could not tell
> whether it would stop. The factor of safety is at least 1.50. To go further,
> raise Max iterations per trial.

The wall came to rest at every strength the search confirmed. The trial at 1.5156
was still creeping when it ran out of iterations, so the run reports the last
strength confirmed to stand. Studio marks such a run three ways: the
title reads **FS ≥ 1.50**, the Log shows that paragraph, and the results toolbar
gains **Continue with a higher limit…**. Leave that button for now.

### Results at the default iteration limit {#if-you-stop-here}

**Displacement vs F** shows the wall coming to rest at every strength confirmed,
moving a little further each time, to 6.4 cm at 1.5078:

![Displacement against strength reduction factor with the geogrid in place: the wall comes to rest at 1.0, 1.5 and 1.5078, and every trial above that was still moving when the limit came](images/fem03_ssrm_curve_grid.png){width=800}

The blocks panel shows the last, undecided trial. (With more than eight jointed lines
the element grid is hidden; **Element edges** brings it back.) The sheets slip only
over short lengths at the facing:

![The deformed blocks with the geogrid in place](images/fem03_fem_blocks_grid_failure.png){width=855}

At F = 1.5078 the back face has slid **35 mm** and the base **9 mm**, and the wall is at
rest. Without the layers it slid 70 mm at F = 1.133 and then failed. The shear strain
is in the same band as Part 1's but faint, under 0.02:

![Viscoplastic shear strain at the last trial, still undecided, with the geogrid in place](images/fem03_fem_shear_grid_failure.png){width=1000}

In **1D Details…**, on **Last converged**, select `grid-02`, the middle layer:

![The middle layer's 1D details: the bar's tension peaking at 27% of its capacity about 2 m from the facing, and the interface at its Mohr-Coulomb limit only at the facing end](images/fem03_1d_details.png){width=1000}

The tension peaks at 11 kN/m about 2 m from the facing, **27%** of capacity. The
interface reaches its limit only at the facing end, where it has slid 1.5 mm;
elsewhere the soil grips the sheet. The geogrid works as a tie, anchored in fill that
doesn't move. The sheets are jointed because they meet the back face, itself a joint:
a bonded bar can't end on a surface the soil slides along. Here that hardly matters
yet; further up the search the sheets slide through the soil.

### Results with a higher iteration limit {#if-you-let-it-run}

To go further, click **Continue with a higher limit…** and enter 1,000,000. The
search keeps the trials it has decided and goes on. It takes about an hour; run it,
or read the results below. It reports

>>**FS = 1.996**

The wall comes to rest at every strength up to 1.9922, moving further each time, to
30 cm, and runs away at 2.0:

![Displacement against strength reduction factor with a million-iteration limit: the wall comes to rest at every strength up to 1.9922, moving further each time, and runs away at 2.0](images/fem03_ssrm_curve_grid_long.png){width=800}

It fails when the geogrid reaches capacity. At F = 1.9922 the bottom layer carries
98.6% of its 40 kN/m:

![The bottom layer's 1D details at F = 1.9922: the bar's tension reaching its capacity about 1.5 m from the facing](images/fem03_1d_details_grid_long.png){width=1000}

(The shear stress zigzags between stations; the element averages are smooth
([why](../fem/joints.md#shear-zigzag)).) The failure, drawn at half scale, shows the
column pushed out and sunk into the foundation, and the sheets dragged through the
fill:

![The failed wall, drawn at half scale: the block column pushed out and sunk into the foundation, the fill behind it dropped, and the geogrid layers slid through the fill](images/fem03_fem_blocks_grid_long_failure.png){width=848}

The shear band runs from in front of the toe, where the wall punches into the
foundation, up through the reinforced fill to the crest:

![Viscoplastic shear strain at the failed state: a band from just in front of the toe of the block column, where the foundation is punched, up through the reinforced fill to the crest; the bottom layer at its capacity on the reinforcement force scale](images/fem03_fem_shear_grid_long_failure.png){width=1000}

### What the factor of safety means for this wall

This wall gives way only when the soil is at half its strength and the facing has
moved 30 cm. Long before that it has moved more than a wall in service is allowed: 6
cm at 1.5, 13 cm at 1.75. Draw your allowable movement across the Displacement vs F
plot; where the resting points cross it is the factor of safety on that criterion.
Report the movement along with the factor of safety. And when the closing summary
says *No failure was found* or *at least*, raise the limit and let the run finish.

---

## Part 3 — When a sheet is a slip surface, and when it is bonded

Should a sheet be a **bonded bar** or a **slip surface**? It's one cell, `Joint`, and
the answer can differ a lot.

- **Bonded** (`Joint` blank or `No`): the soil on both sides moves together, and the
  sheet carries tension across a failure surface, as in
  [FEM-2](fem02_reinforcement.md).
- **Slip surface** (`Joint = Yes`): the mesh splits along the sheet, and the soil can
  slide along it, with the sheet's Adhesion and Delta as the surface's strength.

Which is right depends on whether the failure runs **across** the sheet or **along**
it. A simpler problem shows both: a 5 m embankment on 2:1 slopes with a 12 m crest, on
a 4 m foundation, with one 32 m sheet under it, each version built twice with only
`Joint` changed. Mesh each file at **tri6, 1.2 m** (the dialog keeps 0.8 m until you
change it), and run at this page's settings.

![The Part 3 embankment: 5 m high on 2:1 slopes with a 12 m crest, on a 4 m foundation, with one 32 m sheet under it](images/fem03_sheet_problem_sketch.png){width=1000}

The fill is the same in both: γ = 20 kN/m³, c′ = 5 kPa, φ′ = 34°.

### A base geotextile on soft clay

Here the embankment sits on soft clay (c = 20 kPa, φ = 0), the weak part of the
section. The sheet is a base geotextile with Tmax = 100 kN/m and an interface of
5 kPa and 20°.

Run it first with `Joint` at `No`, the sheet as a bonded bar,
[xslope_base_geotextile_bonded.xlsx](files/xslope_base_geotextile_bonded.xlsx):

<!-- test: file=files/xslope_base_geotextile_bonded.xlsx, type=fem_ssrm, expected_fs=1.566, element_type=tri6, target_size=1.2, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-sheet-bonded-ssrm, expected_elements=610, expected_nodes=1333 -->

>>**FS = 1.566**

![Deformed mesh, base geotextile as a bonded bar](images/fem03_deform_sheet_bonded.png){width=827}

![Shear strain, base geotextile as a bonded bar](images/fem03_shear_sheet_bonded.png){width=1000}

Then `Joint = Yes`,
the sheet as a slip surface,
[xslope_base_geotextile_jointed.xlsx](files/xslope_base_geotextile_jointed.xlsx):

<!-- test: file=files/xslope_base_geotextile_jointed.xlsx, type=fem_ssrm, expected_fs=1.566, element_type=tri6, target_size=1.2, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-sheet-jointed-ssrm, expected_elements=610, expected_nodes=1443 -->

>>**FS = 1.566**

![The deformed blocks with the geotextile as a slip surface, its two faces colored by slip](images/fem03_deform_sheet_jointed.png){width=1000}

![Shear strain, the same sheet as a slip surface](images/fem03_shear_sheet_jointed.png){width=1000}

The two agree exactly. The clay squeezes out from under the embankment, and the sheet
lies across that mechanism, stretched to its full 100 kN/m. Little slides along it,
so the slip surface adds nothing.

### A smooth geomembrane liner on a firm foundation

Now the foundation is firm (c′ = 30 kPa, φ′ = 32°) and the sheet is a smooth
geomembrane liner, Tmax = 50 kN/m, with the weakest interface in the section:
0.5 kPa and 10°. If the fill can slide along it, it will.

Run it the same two ways. First `Joint` at `No`, the liner as a bonded bar,
[xslope_liner_bonded.xlsx](files/xslope_liner_bonded.xlsx):

<!-- test: file=files/xslope_liner_bonded.xlsx, type=fem_ssrm, expected_fs=2.167, element_type=tri6, target_size=1.2, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-liner-bonded-ssrm, expected_elements=610, expected_nodes=1333 -->

>>**FS = 2.167**

![Deformed mesh, the liner as a bonded bar](images/fem03_deform_liner_bonded.png){width=833}

![Shear strain, the liner as a bonded bar: the band runs down both slope faces](images/fem03_shear_liner_bonded.png){width=1000}

Bonded, the fill can't move along the liner, so the slope faces fail, at 2.17.

Then `Joint = Yes`, the liner as a slip surface,
[xslope_liner_jointed.xlsx](files/xslope_liner_jointed.xlsx):

<!-- test: file=files/xslope_liner_jointed.xlsx, type=fem_ssrm, expected_fs=1.285, element_type=tri6, target_size=1.2, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=hybrid, max_iter=100000, benchmark=FEM-3-liner-jointed-ssrm, expected_elements=610, expected_nodes=1443 -->

>>**FS = 1.285**

![The deformed blocks with the liner as a slip surface: two wedges of fill sliding out on it](images/fem03_deform_liner_jointed.png){width=1000}

![Shear strain, the same liner as a slip surface: the strain collects where each wedge meets the sheet](images/fem03_shear_liner_jointed.png){width=1000}

Jointed, two wedges of fill slide out along the liner, which carries almost no
tension. The slope gives way at 1.285, forty percent below the bonded answer, which
badly overstates its safety.

### Choosing between a bonded bar and a slip surface {#the-rule}

| model | interface δ | as a bonded bar | as a slip surface |
| --- | :---: | :---: | :---: |
| base geotextile on soft clay | 20° | 1.566 | 1.566 |
| smooth geomembrane liner | 10° | 2.167 | 1.285 |

Where the failure doesn't run along the sheet, a bonded bar is enough and cheaper.
Where it can, only the jointed model finds it. When in doubt, run it both ways.

### Model checks on the bonded liner {#what-the-model-checks-say-before-anything-is-run}

Open the bonded liner file and the Run FEM dialog's model checks show three warnings
that this sheet should be a slip surface:

![The model checks on the bonded liner](images/fem03_preflight_liner.png){width=1000}

It lies on a material boundary, flat, across the whole fill, with a Delta well below
the soil's friction angle. The bonded base geotextile raises the first two warnings
too, but there the two runs agree. A warning says to check, and running both ways is
the check.

### Why the wall's own sheets could not be run both ways

Part 2's layers end on the back face, a joint line, where every node exists twice. A
bonded bar needs a single node to attach to, so those sheets have to be jointed.

---

## Conclusion

This tutorial covered:

- The contacts in a block wall entered as joint lines — under the base, on the
  back face and between every course — and the blocks declared elastic so the
  strength reduction weakens the contacts rather than the concrete.
- Every column of the joints worksheet, what a blank means in each, and where a
  contact's friction angle comes from.
- A local element size on the block polygons, which resolves a 0.6 m course
  without refining the whole section.
- The iteration limit a jointed run needs, and how the displacement-vs-F plot
  and the closing summary tell a wall that fails from one that keeps moving.
- That a trial cut off early is not a failed trial: a jointed model settles
  slowly, and when the summary says the factor of safety depends on the limit
  or reports it as "at least", raise the limit and let the run finish.
- The wall standing on its own blocks against the same wall with three geogrid
  layers tied into the facing.
- Whether a failure surface cuts across a geosynthetic sheet or runs along it,
  and how each case is modeled, measured both ways on two small models.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Joints and Interface Elements](../fem/joints.md) describes the element and the
split mesh, [Soil Reinforcement](../reinforcement/fem.md) describes the bar, the
interface and the ties, and
[Worksheet: joints](../usage/input_template.md#worksheet-joints) documents the
inputs with the rest of the template. In
[FEM-5](fem05_rock_slope_joints.md) the same element is used with no
reinforcement anywhere near it — a rock slope whose only strength is the strength
of the surfaces cutting through it.
