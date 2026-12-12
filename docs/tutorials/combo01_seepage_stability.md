---
title: "Tutorial COMBO-1 — Seepage → LEM → FEM"
description: "One XSLOPE file run three ways — a finite element seepage solution on the Johnson Reservoir dam, then a Spencer search and a strength reduction on the same mesh and the same pore pressures — and the one material column that decides whether the stability engines read the seepage answer or ignore it."
---

# Tutorial COMBO-1 — Seepage → LEM → FEM

The tutorials before this one work one analysis at a time: the limit equilibrium
pages find a factor of safety, the seepage pages find a head field, the finite
element pages find a factor of safety a second way. Here we run all three from
a single file, in the order a real analysis runs them — seepage first, because
its answer is what the other two need.

A seepage analysis produces a pore pressure at every node of a mesh. Both
stability engines need exactly that, and neither one re-enters it: the limit
equilibrium search reads the field at every slice base, the strength reduction
reads it inside every element, and both read it off the same mesh the seepage
run was solved on. No file is exported, no value is retyped, and nothing about
the water is stated twice.

We work on the Johnson Reservoir dam, already built. In
[SEEP-2](seep02_johnson_dam.md) we construct this model from scratch and work
the seepage physics through in detail; here we open the finished workbook and
spend the page on the three runs and the one column that connects them.

![The Johnson Reservoir dam](images/seep02_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Seepage + limit equilibrium + finite element</p></div>
<div class="tgt-tile"><span class="tg-label">Open &amp; run</span><p>~20 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how one model supports three analyses: how to mesh once
for all of them, how a seepage solution reaches a stability run, what each
material's pore-pressure option decides, and what keeps the three results
consistent with the inputs they came from.
</div>
<p><span class="tg-pill">three materials</span><span class="tg-pill">unconfined seepage</span><span class="tg-pill">quadratic triangles</span><span class="tg-pill">shared mesh</span><span class="tg-pill">pore-pressure option</span><span class="tg-pill">u = seep</span><span class="tg-pill">Spencer</span><span class="tg-pill">circular search</span><span class="tg-pill">strength reduction</span><span class="tg-pill">shear strain</span><span class="tg-pill">stale results</span></p>
<div class="tgm-model" markdown>
**Model** — [xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx), the
completed Johnson Reservoir dam, built in [SEEP-2](seep02_johnson_dam.md) and
opened here as it stands. It has no mesh and no solution, so we make all
three runs below from scratch
</div>
</div>

---

## The dam

The section is 750 ft long. A 100 ft foundation runs its whole length on rock at
elevation 0, and an 80 ft embankment sits on that foundation: a shell rising at
2:1 upstream to a 20 ft crest at elevation 180 and falling at about 2.1:1
downstream, with a clay **core** through the middle of it that is continued
downward as a **cutoff key** 40 ft into the foundation. The reservoir stands at
elevation 160 and the tailwater at elevation 100.

The materials table holds the properties of the three zones for both problems.
Their conductivities are what the seepage run reads — the shell at 1 ft/day, the
core a thousand times lower at 0.001, the foundation between them at 0.1 — and their
strengths and stiffnesses are what the two stability runs read: the shell at
c = 100 psf and φ = 35°, the core at 400 psf and 18°, the foundation at 100 psf
and 27°, with Young's modulus E and Poisson's ratio ν beside them for the finite
element run. Both stability runs weigh the shell, core, and foundation at moist
unit weights of 130, 125, and 127 pcf, and at saturated unit weights of 135, 130,
and 132 pcf below the water table. The geometry and the boundary conditions are
covered in full in [SEEP-2](seep02_johnson_dam.md).

We open the file with **File → Open…**. The toolbar's mode strip reads
LEM | Seepage | FEM, and we make the three runs below in that strip's three
positions, in the order Seepage, LEM, FEM. Switch it to **Seepage** and the
Inputs plot draws what the file contains for that mode:

![The model as the file carries it](images/combo01_inputs.png){width=1000}

Three profile lines carve the section into shell, core, and foundation; the dark
dashed segments are the two specified-head boundaries with the water levels they
stand for above them, 160 ft upstream and 100 ft downstream; the heavy red dashed
line down the whole downstream slope is the exit face; and the hatched line at
elevation 0 is the maximum depth, the rock the foundation rests on. The strengths
and stiffnesses the two stability runs read are on the same file, on the
materials table, and they are never entered a second time.

---

## The seepage run

The seepage analysis comes first because the other two read its answer. It takes
three steps: we build the mesh every engine will share, solve the steady flow
through the dam on it, and see where the solution is stored so the stability runs
can find it.

### One mesh for all three analyses

Switch the mode strip to **Seepage** (`Ctrl+2`) and click **Run → Build Mesh…**

![Build Mesh, at its own defaults](images/combo01_studio_build_mesh.png)

Leave every control as it is and click **Build**. Two of the defaults are
important here:

**Element type** is **Quadratic triangles (tri6)**. On a seepage run alone the
element order is a trade — head is a scalar field, and a linear mesh solves it
faster for a little less accuracy, which is what we build in
[SEEP-2](seep02_johnson_dam.md). Here it is not a trade. The same mesh goes on to
carry the strength reduction, and linear elements lock volumetrically in an
elastic-plastic solution and report a factor of safety that is too high — in
[FEM-1](fem01_strength_reduction.md#building-the-mesh) the error is +28% for
tri3. Because both analyses share one mesh, the element type has to be
chosen for the stricter of the two, which is why quadratic is both the default
and the requirement here.

**Auto-size from geometry** is ticked at **100** size divisions, so the element
size is the width of the section divided by that: 750/100 = 7.5 ft. The grayed
**Target element size** box does not follow the divisions — it holds whatever
size the model itself declares, and this model declares none, so it sits at the
dialog's own `1.000`. The Log states the size the build uses.

The mesh comes out at **8,082 nodes and 3,923 triangles**, with the seepage
boundary conditions marked on it:

![The mesh and its boundary conditions](images/combo01_mesh.png){width=1000}

The blue squares are the specified-head nodes at elevations 160 and 100, and the
red circles down the downstream slope are the exit face — the boundary where
water may leave the dam, and the one that makes this an unconfined problem.
The three material zones are drawn in their own colors, so the core and its key
are visible in the mesh rather than only in the answer.

### Solving it

The boundary conditions are on the mesh, so the flow solution is one run of the
seepage dialog. Click **Run → Run Seep…**

![Run Seepage, at its defaults](images/combo01_studio_run_seep.png)

The **Model checks** panel shows the preflight report for this run, and on this
model it reports **No problems found for this run.** Leave **Convergence tol** at
`0.0001` and **Max iterations** at `400`, and click **Run**. The unconfined
iteration settles in about **27 iterations**, and the run is over almost as soon
as it starts. The Log pane's closing lines show the last iteration it printed and
the convergence it reached:

```text
Iteration 25: residual = 4.631814e-03, closure = 4.268e-03, relax = 0.500, 1/52 exit face active
Converged in 27 iterations (residual = 1.119e-03, closure = 8.304e-04, exit face stable)
Flow closure check: inflow = 6.506483e-01, outflow = 6.506202e-01, error = 2.818074e-05
```

Iteration counts like this one can differ by a few between computers, and the
residuals printed beside them differ with them; the discharge does not.

![The seepage solution](images/combo01_seepage.png){width=1000}

**The total discharge is 1.951 ft³/day per ft** — per foot of dam measured along
its axis, the convention every quantity a two-dimensional analysis reports
carries. (In [SEEP-2](seep02_johnson_dam.md#running-the-analysis) the same model
on a linear mesh at 6.25 ft gives 1.9553; the 0.2% difference comes from the
mesh.) The head runs from 100.000 ft to 160.000 ft, the two boundary
values and nothing outside them, and the heavy black line is the **phreatic
surface** — the locus of points where the pore pressure passes through zero,
which is drawn from the solved field rather than entered.

<!-- test: file=files/xslope_johnson_res.xlsx, type=seep, element_type=tri6, size_divisions=100, expected_flowrate=1.951, tolerance=0.005 -->

Everything that follows uses that solved field. It is now attached to the
model in the session, as a pore pressure at each of the 8,082 mesh nodes, and it
is written beside the workbook as `xslope_johnson_res_mesh.json` and
`xslope_johnson_res_seep.csv` so that re-opening the file picks both up by name.

---

## The pore-pressure option (u column) {#the-column-that-connects-the-modes}

With a seepage solution in hand, we next make sure the stability runs use it.
Neither the Run LEM nor the Run FEM dialog has a control for that; the
connection is made once, on the materials table, by each material's
**pore-pressure option** — the `u` column. Click **Materials** in the Inputs
tree and set the **Show parameters for:** toggles to **LEM** alone, which
narrows the table to the columns the two stability engines read:

![The three materials, with u = seep on every row](images/combo01_studio_materials.png)

The column takes four values, and it is set per material rather than once for the
model, so a section can mix them:

| `u` | Where the pore pressure comes from |
| --- | --- |
| `none` | Nowhere — a dry material, or a total stress analysis |
| `piezo` | A piezometric line drawn on the `piezo` sheet |
| `seep` | The finite element seepage solution |
| `ru` | A pore-pressure ratio applied to the vertical total stress |

All three of this dam's materials are set to `seep`, so the field solved above
is applied at every slice base and in every element. It is a stability input,
not a seepage one: it sets what the two stability engines do with a field the
seepage run produced, and it has no effect on the seepage run itself.

Leaving a material on anything else changes the answer measurably, and the
seepage run computes the same field either way without reporting whether any
material uses it. With all three materials set to `none` instead, on this same
mesh and this same solved field, the Spencer search below returns **FS = 1.629**
against the 1.276 it returns at `seep` — 27.6% higher, on a shallower circle that
becomes critical once the pore pressure is removed. The seepage analysis still ran,
converged, and reported its discharge; every slice base took zero pore pressure,
and the solved field only set the water table below which the soil is weighed
at its saturated unit weight.

The model checks catch the omission both ways. A material set to `seep` on a
model that has no solved field is an **error** that blocks the run — *"takes
pore pressure from a seepage solution (u = seep), but this model carries no
mesh"* on the file as first opened, and *"…carries no pore-pressure field"* once
a mesh is built but not yet solved — so the sequence cannot be run backwards. A solved field
that no material reads raises a **warning** — *"This model carries a solved
seepage field, but no material takes its pore pressure from it"* — and the run
is allowed, because a total stress analysis on a wet section is a legitimate
thing to ask for. Setting the column is the modeler's decision; the warning
ensures it is made deliberately.

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, u_option=none, seep=steady, element_type=tri6, size_divisions=100, num_slices=40, expected_fs=1.629, tolerance=0.005 -->

---

## The limit equilibrium run

Switch the mode strip to **LEM** (`Ctrl+1`) and click **Run → Run LEM…**

![Run LEM, with Spencer selected](images/combo01_studio_run_lem.png)

**Method** opens on **Spencer**, the dialog's default. Spencer satisfies both
force and moment equilibrium, which makes it the closest limit equilibrium
statement of what the strength reduction run solves, so it is the method we
compare the two engines on. Leave **Analysis** on **Auto search** and **Number
of slices** at 40, and click **Run**.

The checks column reads **No problems found for this run**. The three materials
use `u = seep`, and the field they need is in the model because the seepage run
produced it.

The Log pane follows the search. Its last two refinement steps and its closing
lines read:

```text
[↻ iteration 9] center=(505.97, 258.32), FS=1.2763, grid=2.9854
[↻ iteration 10] center=(505.97, 258.32), FS=1.2763, grid=1.4927
[✓ converged] Iter=10, FS=1.2763 (ΔFS<0.0005) at (x=505.97, y=258.32, depth=78.17), elapsed time=4.72 seconds
Critical FS = 1.276
Sliding mass = 1,279,440.6 lb/ft over 284.28 ft of failure surface
```

![Spencer's critical circle](images/combo01_lem_solution.png){width=1000}

**Spencer's method gives FS = 1.276** on a circle centered at (505.97, 258.32)
with a radius of 180.15 ft. It enters the upstream face at x = 347.0, elevation
173.5 — above the reservoir and 6.5 ft below the crest — cuts down through the
core, crosses into the foundation where the core pinches out at x = 420, bottoms
at elevation 78.2, and comes out on the foundation surface at x = 591.9, about
42 ft beyond the downstream toe. The search evaluated 62 candidate circles over
the 10 refinement steps the log counts.

The seepage solution appears twice on this figure. The thin gray contours
behind the section are the solved total head, and the pale blue band under the
failure surface is the **pore pressure on each slice base**, interpolated from
that field: read off the slice table's `u` column it runs from 0 to 1,963 psf
across the 40 slices, largest where the surface is deepest and zero on the two
slices that lie above the phreatic surface. The green hatched band above it is the
effective normal stress the strength was computed from, which is that base's
total normal stress less the blue.

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, seep=steady, element_type=tri6, size_divisions=100, num_slices=40, expected_fs=1.276, tolerance=0.005 -->

---

## The finite element run

Switch the mode strip to **FEM** (`Ctrl+3`). The mesh is already built — the same
one the seepage run was solved on — so **Run → Run FEM…** is available
immediately.

![Run FEM, at its defaults](images/combo01_studio_run_fem.png)

**Model checks** reports **No problems found for this run**, and **Run** is
enabled.

The dialog opens on the defaults this run needs. **Analysis** is **SSRM
(find FS)**, the strength reduction: it divides both Mohr-Coulomb strength
parameters by a trial factor *F*, solves the whole slope for equilibrium under
its own weight, and reports the largest *F* the slope still stands at.
**F min (SSRM)** and **F max (SSRM)** are 1.00 and 2.00, the ends of the bracket
to search, and **Tolerance (SSRM)** is 0.0100, the width the bracket is bisected
down to. All of them are covered in
[FEM-1](fem01_strength_reduction.md). Leave everything as it is and click
**Run**. This is the long run of the page, taking far longer than the seepage
solve and the search before it.

![Shear strain at failure](images/combo01_fem_shear.png){width=1000}

**Strength reduction gives FS = 1.262**. The shear strain field above is the
mechanism the run found. No surface was assumed; the band of straining soil is
located by the solution.

The band starts at the upstream face just below the crest, curves down through
the core and the downstream shell into the foundation, and comes out beyond the
toe — the mechanism the Spencer search found, arrived at without a surface being
prescribed.

<!-- test: file=files/xslope_johnson_res.xlsx, type=fem_ssrm, seep=steady, element_type=tri6, size_divisions=100, expected_fs=1.262, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=COMBO-1-ssrm, expected_elements=3923, expected_nodes=8082, f_stand=1.2578125, f_fail=1.265625, check=edges -->

The pore pressures reached this run the same way they reached the search: off the
materials' `u` column, interpolated from the same mesh nodes into each element, where they reduce the effective mean stress and with it the strength available.
The Run FEM dialog has no water control of its own, and the mesh underneath it
was never rebuilt — the run used the seepage answer because the materials' `u`
column specifies it.

The results show the pore pressures the run used. On the **FEM · Results** tab,
set **Plot type** in the Display panel to **Pore pressure**:

![The FEM · Results tab with Plot type set to Pore pressure](images/combo01_studio_fem_pore_pressure.png){width=1000}

Each element is colored by the pore pressure it received from the seepage
solution, highest at the bottom of the foundation under the reservoir and lower
toward the tailwater. Ground above the water table carries no pore pressure and
is white: the top of the upstream shell, the upper part of the core, and most of
the downstream shell. The heavy black line is the phreatic surface, drawn as in the
seepage results, dropping through the core to a low water table in the
downstream shell. The plot is the same at every *F*, because the pore pressure
is an input to the strength reduction rather than a result of it
([Pore pressure](../fem/overview.md#pore-pressure)).

---

## How the three analyses stay consistent {#what-integration-means-here}

One definition produced three results. The geometry was entered once, the
materials once and the reservoir level once, and the mesh built once; the
seepage run turned that into a head field, and both stability engines read the
pore pressures out of it without a single input being restated.

The three stay consistent because each result is derived from the inputs it
was computed on, and Studio drops it when those inputs change. Editing any input
clears a stale LEM solution, and editing the **geometry** — a profile line, the
maximum depth, the endpoints of a reinforcement or pile row — also clears the
**mesh**, so the seepage and finite element modes require a fresh **Build
Mesh** and the seepage solution has to be re-run before either stability engine
will read it again. [Stale results and the mesh](../studio/editing.md#stale-results-and-the-mesh)
states the rule in full. The practical effect is that the three answers on this
page cannot silently belong to three different models.

The two factors of safety are 1.276 and 1.262, 1.1% apart, on the same
mechanism: a deep surface from the upstream face just below the crest, down
through the core and the downstream shell, into the foundation and out beyond the
toe. They are independent routes to it — the search prescribes a circular surface
and checks the equilibrium of the soil above it, while the strength reduction
develops the mechanism out of the stress field and never chooses a surface — so
their agreement is a check on the combined workflow rather than a restatement of
one result.

---

## Conclusion

This tutorial covered:

- One quadratic mesh for all three analyses, chosen for the strictest of them.
- A seepage run that leaves a pore pressure at every mesh node.
- The materials table's `u` column: `seep` reads that field, `none` ignores it
  (Spencer 1.629 instead of 1.276).
- Spencer 1.276 and strength reduction 1.262 from the same model and field,
  with nothing exported or retyped.
- Results go stale when the inputs they depend on change.

**Where to go next:** [Seepage and Slope Stability](../seep/seep_slope.md)
gives the interpolation, the negative-pressure treatment and the element-type
requirement in full. In [SEEP-2](seep02_johnson_dam.md) we build this dam
and work its seepage physics; strength reduction and the Run FEM dialog's
controls are covered in [FEM-1](fem01_strength_reduction.md). The
[tutorials index](index.md) lists the series.
