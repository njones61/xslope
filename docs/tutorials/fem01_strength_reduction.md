---
title: "Tutorial FEM-1 — Strength Reduction Basics"
description: "A 50 ft embankment solved twice in XSLOPE — once with Spencer's method and once by finite element strength reduction — the elastic properties a mesh needs and what they do not change, the bracket the search bisects, the two convergence controls on the run dialog, and the mechanism read out of shear strain, a deformed mesh and displacement vectors."
---

# Tutorial FEM-1 — Strength Reduction Basics

In every stability tutorial before this one we found a factor of safety by
choosing a failure surface and checking the equilibrium of the soil above it.
Here we never choose a surface. A finite element analysis meshes the whole slope,
gives the soil a stiffness as well as a strength, and solves for the stress and
the displacement at every point of it. The **strength reduction method** (SSRM on
the dialogs) turns that solver into a stability analysis: it weakens the soil,
step by step, until the slope can no longer hold itself up. Where it fails, and
on what shape, is something the run reports rather than something we supply.

The example is a 50 ft embankment on a rigid base with a 2:1 face — one soil, no
water, no loads — the simplest slope the method can be shown on. We solve it twice. First
with **Spencer's method**, on its own search, and that answer is the reference
for the rest of the page. Then we mesh the same model, run it by
**strength reduction**, and put the two numbers side by side. In between come the
three things a finite element stability run needs that a limit equilibrium run
does not: two elastic properties, a mesh, and the convergence controls of the
search.

![The embankment, its soil, and the elastic properties added later on this page](images/fem01_problem_sketch.png){width=1000}

In [LEM-1](lem01_simple_embankment.md) we built a slope of this kind from
nothing, covering the geometry, the material and the circular search, and mesh
building and element order are covered in
[SEEP-1](seep01_sheetpile.md#building-the-mesh); neither is repeated here. We
start from a **starter file** that already
contains the section, the soil strength and one starting circle, so the only
inputs we add are the ones the finite element side needs.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Finite element</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~25 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to find a factor of safety by strength reduction:
what the two elastic properties a mesh needs do and do not change, how to mesh a
slope for a stability run and what the boundaries of the mesh are held by, how
the search brackets and bisects the critical factor and how far to let each
trial run before believing the number, and how to read the mechanism it finds
out of shear strain, a deformed mesh and displacement vectors.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">Mohr-Coulomb</span><span class="tg-pill">finite element</span><span class="tg-pill">strength reduction</span><span class="tg-pill">Young's modulus</span><span class="tg-pill">Poisson's ratio</span><span class="tg-pill">quadratic triangles</span><span class="tg-pill">side boundary conditions</span><span class="tg-pill">tensile cutoff</span><span class="tg-pill">bisection bracket</span><span class="tg-pill">iteration budget</span><span class="tg-pill">shear strain</span><span class="tg-pill">deformed mesh</span><span class="tg-pill">displacement vectors</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_ssrm_embankment_start.xlsx](files/xslope_ssrm_embankment_start.xlsx),
the section, the soil strength and one starting circle, with no elastic
properties and no mesh settings; this is the file the page starts from

**Completed model** — [xslope_ssrm_embankment.xlsx](files/xslope_ssrm_embankment.xlsx),
the same model with E and ν filled in and the element type and target size
declared; open it to skip [the elastic properties](#youngs-modulus-and-poissons-ratio) —
its Build Mesh dialog opens with auto-sizing already off at 3.5 ft, and its Run
FEM dialog opens with one warning rather than two errors. Neither file has a
mesh, so the meshing step below is done on either one
</div>
</div>

---

## What strength reduction does

The method solves the slope repeatedly, with the soil made weaker each time. At a trial reduction factor *F*, both Mohr-Coulomb strength
parameters are divided by it:

>>*c*<sub>r</sub> = *c* / *F* &nbsp;&nbsp;&nbsp; tan φ<sub>r</sub> = tan φ / *F*

If **Tension SRF** is on, a tensile cutoff is divided by *F* too.

The finite element solver then looks for a state where the stress is in equilibrium
and inside the weakened envelope. It iterates: stress outside the envelope is pulled
back onto it and the excess is shed to the surrounding soil. Each pass is one
**viscoplastic** iteration. As *F* rises the state takes more iterations to reach,
and past some value it doesn't exist: the displacements keep growing. **The factor
of safety is the largest *F* the slope still stands at.** No surface is assumed, so
the mechanism comes out of the solution
([Shear strength reduction](../fem/solver.md#shear-strength-reduction-method-ssrm)).

---

## The problem

The embankment is **50 ft** high on a rigid base at elevation 0, with a 60 ft crest
and a **2:1** face down to a toe at x = 160. It is one Mohr-Coulomb soil, dry, loaded
only by its own weight. E and ν are added
[further down](#youngs-modulus-and-poissons-ratio), where the finite element run
needs them. The problem is
[Griffiths & Lane's (1999) Example 1](../verification/ssrm.md#verification-griffiths1).

---

## Opening the starter file

Download [xslope_ssrm_embankment_start.xlsx](files/xslope_ssrm_embankment_start.xlsx)
and open it with **File → Open…**. It opens in **LEM** mode, in imperial units:

![The starter file: one profile line, the rigid base, and one starting circle](images/fem01_inputs.png){width=1000}

It holds one profile line, the rigid base at elevation 0, and one starting circle
centered at (120, 80) with a radius of 80 ft, a base-tangent circle.

---

## The limit equilibrium answer

Click **Run → Run LEM…**

![Run LEM on the starter file](images/fem01_studio_run_lem.png)

The dialog opens on **Spencer**, **Auto search** and 40 slices; leave them. Spencer
satisfies both force and moment equilibrium, the closest limit equilibrium match to
a finite element run. Click **Run**.

![Spencer's critical circle](images/fem01_lem_solution.png){width=1000}

**Spencer's method gives FS = 1.376** on a toe circle centered at (144.94,
120.46) with a radius of 120.46 ft, entering the crest at x = 47.2 and leaving
at x = 158.5. Morgenstern-Price (1.376) settles on the same circle, and Bishop's
simplified method (1.378) on one with a radius 0.43 ft larger.

<!-- test: file=files/xslope_ssrm_embankment_start.xlsx, type=circular_search, num_slices=40, fs_spencer=1.376, fs_bishop=1.378, fs_mprice=1.376, tolerance=0.005 -->

---

## Building the mesh

Switch the mode to **FEM**, and **Run FEM…** appears in the Run menu. It stays
disabled until a mesh exists — *"Build a mesh first (Build Mesh…)."*

Click **Run → Build Mesh…**

![Build Mesh, set for a stability run](images/fem01_studio_build_mesh.png)

Leave **Element type** at **Quadratic triangles (tri6)**. Linear elements **lock** in
a Mohr-Coulomb mechanism and read too high: on this embankment tri3 reads **+28%**
([volumetric locking](../fem/overview.md#element-type-selection-and-volumetric-locking)).

Untick **Auto-size from geometry** and set that box to `3.5`, the size the
verification page uses. (The auto size, 1.6 ft, would give 10,313 nodes and make
every trial several times slower, for detail this mechanism doesn't need.) Click
**Build**.

The mesh comes out at **2,286 nodes and 1,087 triangles**:

![The mesh, with the boundary conditions marked on it](images/fem01_mesh.png){width=1000}

The red triangles along the base are **fixed** nodes, the rigid base. The blue circles
up the left side are **rollers**, free to move vertically. The right end runs out to
the toe, so it has none. The Run FEM dialog can fix the sides instead; here it makes
no difference, since the mechanism is far from the boundary
([What XSLOPE assigns automatically](../fem/overview.md#what-xslope-assigns-automatically)).

---

## Young's modulus and Poisson's ratio

The mesh exists, so **Run → Run FEM…** is available. Click it.

![The run refused: two errors, and Run disabled](images/fem01_studio_run_fem_no_elastic.png)

**Model checks — 2 errors · 1 warning**, and the **Run** button is disabled. A finite
element run computes displacements first, so it needs a stiffness: a positive
Young's modulus and a real Poisson's ratio.

Click **Cancel**, then **Materials**, and tick **FEM** alone under **Show parameters
for:**. Both elastic columns are blank, which loads as zero. Enter the two values, in
the columns headed `E (psf)` and `ν`:

| E (psf) | ν |
| :---: | :---: |
| 2088500 | 0.3 |

![The materials table with the FEM parameters filled in](images/fem01_studio_materials.png)

Leave `γsat` and `t_cut` blank. Click **OK** and save the model with
**File → Save As…**.

### Where E comes from, and what it changes

E = 2,088,500 psf and ν = 0.3 are Griffiths and Lane's nominal values, not
measurements ([typical elastic parameters](../fem/overview.md#typical-elastic-parameters)
lists ranges by soil type). Here a nominal stiffness hardly matters:

| E (psf) | vs. the file | SSRM FS | Largest displacement at *F* = 1 (ft) |
| :---: | :---: | :---: | :---: |
| 208,850 | ×0.1 | 1.3633 | 0.5700 |
| 2,088,500 | ×1 | 1.3711 | 0.05700 |
| 20,885,000 | ×10 | 1.3711 | 0.005700 |

Across a hundredfold range the factor of safety moves by one bisection step, while the
displacements scale exactly as 1/E. E sets how far the slope moves, not whether it
stands. A rough E is fine for a factor of safety, but not for predicting movement.

---

## Running the strength reduction

Click **Run → Run FEM…** again.

![Run FEM on the completed model](images/fem01_studio_run_fem.png)

**Model checks — 1 warning**: the material has no tensile cutoff, so it can carry
tension up to *c*/tan φ, 312.5 / tan 20° = **858.6 psf**. The source problem has no
cutoff, so we run it as posed. On your own models, enter a `t_cut` (`0` for no
tension; [Tensile strength in the SSRM](../fem/solver.md#tensile-strength-in-ssrm)).

The rest of the dialog opens on what this run needs: **SSRM (find FS)**, a bracket of
1.00 to 2.00, and the **Non-convergence** failure criterion
([SSRM failure criteria](../fem/solver.md#ssrm-failure-criteria)). Click **Run**.

### How the search finds the answer

The search first checks that *F* min converges and *F* max fails, then bisects: a
converged trial raises the lower end, a failed one lowers the upper end.

The Log reports each trial:

| Trial | *F* | Result | Iterations | Bracket after it |
| --- | :---: | --- | :---: | :---: |
| lower bound | 1.0000 | converged | 56 | — |
| upper bound | 2.0000 | failed | 341 | [1.0000, 2.0000] |
| 1 | 1.5000 | failed | 2,231 | [1.0000, 1.5000] |
| 2 | 1.2500 | converged | 124 | [1.2500, 1.5000] |
| 3 | 1.3750 | failed | 12,000 | [1.2500, 1.3750] |
| 4 | 1.3125 | converged | 304 | [1.3125, 1.3750] |
| 5 | 1.3438 | converged | 316 | [1.3438, 1.3750] |
| 6 | 1.3594 | converged | 328 | [1.3594, 1.3750] |
| 7 | 1.3672 | converged | 393 | [1.3672, 1.3750] |

**FS = 1.3711**, the midpoint of the final bracket [1.3672, 1.3750], in nine solves.

<!-- test: file=files/xslope_ssrm_embankment.xlsx, type=fem_ssrm, expected_fs=1.3711, element_type=tri6, target_size=3.5, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=FEM-1-ssrm, f_stand=1.3671875, f_fail=1.375, check=edges, expected_elements=1087, expected_nodes=2286 -->

The iteration count rises toward the critical factor, from 56 at *F* = 1.00 to 393 at
1.3672. Past it the count means nothing: the trial at 1.3750 was still moving when it
spent its whole budget.

---

## The two convergence controls

### Tolerance (SSRM) {#tolerance-is-the-width-of-the-bracket}

**Tolerance (SSRM)** is how narrow the bracket must get before the search stops. It
is not a solver tolerance. Tighter costs one trial per halving:

| Tolerance | FS | Final bracket | Trials |
| :---: | :---: | :---: | :---: |
| 0.05 | 1.3594 | [1.3438, 1.3750] | 7 |
| 0.01 (default) | 1.3711 | [1.3672, 1.3750] | 9 |
| 0.005 | 1.3691 | [1.3672, 1.3711] | 10 |

The default is a sensible place to leave it: the last halving moves the answer 0.002.

### Max iterations per trial {#max-iterations-per-trial-decides-how-long-a-near-critical-trial-may-work}

**Max iterations per trial**, 12,000, is a budget, not a hard limit. A trial that
spends it while its movement is dying away gets more, up to the **Iteration
ceiling** of 50,000; one that isn't slowing is recorded as failed. Set to 3,000, this
model returns the same 1.3711. A trial that reaches the ceiling still settling is
reported as **inconclusive** in the Log; none does here.

---

## The two answers side by side

| Reading | FS |
| --- | :---: |
| Spencer's method, searched on this page | 1.376 |
| Strength reduction, this page's run | 1.371 |
| Strength reduction, as [the FEM overview reports it](../fem/overview.md#what-to-expect) for this model | 1.372 |
| Griffiths & Lane's own finite element result | 1.4 |

The two methods agree within half a percent. On a homogeneous slope with one clean
rotational mechanism there is little room to disagree. Spencer assumes a circle,
slices, and interslice forces; strength reduction assumes none of that, but needs a
mesh, a stiffness, and an iteration budget. With a weak seam, a wall, or a
non-circular mechanism, strength reduction is the better check.

---

## Reading the failed state

The results open on the **FEM · Results** tab. **Plot type** chooses the plot, and
**Field state** switches the slope plots between **At failure** and **Last
converged**.

### Viscoplastic shear strain

With **Plot type** on the viscoplastic shear strain, the band of strain is the failure
mechanism:

![The mechanism, found without assuming a surface](images/fem01_shear_strain.png){width=1000}

It runs from the crest at about x = 50 to the toe, where the strain reaches 0.672, in
the same place as Spencer's critical circle. Nothing about its shape was entered.

### Deformed mesh

The deformed mesh shows the crest settled, the face bulged, and the toe pushed
forward:

![The deformed grid over the original outline](images/fem01_deformed.png){width=1000}

The displacements are exaggerated: **Scale ×** on **Auto** draws the largest one at
the **Auto size** percentage of the mesh height. Type a number to pin it, or hold the
spin arrow to animate the failure.

### Displacement vectors

The vectors point down and out at the crest and nearly horizontal at the toe, a
rotational collapse:

![Arrows rotating from the crest to the toe](images/fem01_displacement_vectors.png){width=1000}

### The converged and failed states {#what-failure-actually-looked-like}

The run keeps two states:

| | Last converged trial | Captured failed state |
| --- | --- | --- |
| *F* | 1.3672 | 1.5768 |
| Equilibrium reached | yes | no |
| Viscoplastic iterations | 393 | 12,000 — the budget |
| Largest displacement (ft) | 0.999 | 8.090 |
| Relative to the elastic response | 17.6× | 142.6× |

At *F* = 1.3672 the band has yielded and the crest has moved about 1 ft, but it
**stops**. At *F* = 1.58 it doesn't: the movement keeps growing. That is what the
method calls failure. The failed state comes from one extra solve at FS × 1.15 (the
**Capture margin**), so the mechanism is developed enough to draw; it doesn't affect
the factor of safety.

Switch **Field state** to **Last converged**. Each state is scaled to its own range, so
read the color bar: it tops out near **0.32**, about half the failed state's 0.67. The
band is already there; past the critical factor it runs away:

![The converged state at F = 1.3672, scaled to its own strain range](images/fem01_shear_strain_converged.png){width=1000}

---

## Conclusion

This tutorial covered:

- Strength reduction as a search over *F* rather than over surfaces: *c*/*F* and
  tan φ/*F* at every trial, and the factor of safety as the largest *F* the
  slope still finds equilibrium at.
- The two elastic properties a mesh needs, where a nominal E comes from, and the
  measurement that E fixes the scale of every displacement while moving the
  factor of safety by at most one bisection step.
- Quadratic elements as a requirement rather than a preference, a target element
  size chosen against what the mechanism needs, and the base and side conditions
  the mesh is held by.
- The bracket the search validates and bisects, and the iteration count climbing
  from 56 to 393 as the trials approach the critical factor.
- Two controls that are easy to confuse: the tolerance that sets the
  bracket's stopping width, and the per-trial iteration budget, after which a
  trial that is still moving goes on only if its movement is dying away.
- Reading the mechanism out of shear strain, a deformed mesh and displacement
  vectors, and the converged state against the failed one, each on its own
  color scale.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Finite Element Analysis](../fem/overview.md) gives the formulation, the
viscoplastic iteration, the four failure criteria, K0 initial stress, exclusion
zones and the rest of the plot types;
[the SSRM benchmarks](../verification/ssrm.md#verification-griffiths1) run this
embankment and five more Griffiths & Lane problems against their published
answers. In [LEM-1](lem01_simple_embankment.md) the same kind of slope is solved
by limit equilibrium from scratch, and in
[SEEP-1](seep01_sheetpile.md#building-the-mesh) mesh generation and element order
are worked through on a problem where that choice is a trade rather than a
requirement. In [FEM-2](fem02_reinforcement.md) we take the method to a
reinforced slope, where the bars have a stiffness of their own and the two
engines' answers differ, and we measure why.
