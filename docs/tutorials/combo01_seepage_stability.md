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

One materials table holds everything: the conductivities the seepage run reads, and
the strengths, unit weights, and stiffnesses the two stability runs read
([SEEP-2](seep02_johnson_dam.md) covers the geometry and boundaries).

Open the file with **File → Open…**. We run the three analyses in the order Seepage,
LEM, FEM, each from the toolbar's mode strip. Switch it to **Seepage**:

![The model as the file carries it](images/combo01_inputs.png){width=1000}

---

## The seepage run

The seepage analysis comes first because the other two read its answer.

### One mesh for all three analyses

Switch the mode strip to **Seepage** (`Ctrl+2`) and click **Run → Build Mesh…**

![Build Mesh, at its own defaults](images/combo01_studio_build_mesh.png)

Leave the defaults and click **Build**. The mesh is **Quadratic triangles (tri6)**
because the same mesh carries the strength reduction, where linear elements lock and
read too high ([FEM-1](fem01_strength_reduction.md#building-the-mesh)). The element
size is the 750 ft width over 100 divisions, 7.5 ft.

The mesh comes out at **8,082 nodes and 3,923 triangles**, with the seepage
boundary conditions marked on it:

![The mesh and its boundary conditions](images/combo01_mesh.png){width=1000}

The blue squares are the specified heads and the red circles the exit face.

### Solving it

Click **Run → Run Seep…**:

![Run Seepage, at its defaults](images/combo01_studio_run_seep.png)

Leave the defaults and click **Run**. The unconfined iteration settles in about
**27 iterations**. The Log's closing lines:

```text
Iteration 25: residual = 4.631814e-03, closure = 4.268e-03, relax = 0.500, 1/52 exit face active
Converged in 27 iterations (residual = 1.119e-03, closure = 8.304e-04, exit face stable)
Flow closure check: inflow = 6.506483e-01, outflow = 6.506202e-01, error = 2.818074e-05
```

(Iteration counts can differ by a few between computers; the discharge doesn't.)

![The seepage solution](images/combo01_seepage.png){width=1000}

**The total discharge is 1.951 ft³/day per ft**, within 0.2% of
[SEEP-2](seep02_johnson_dam.md#running-the-analysis)'s linear mesh. The head runs from
100.000 ft to 160.000 ft, the two boundary values, and the heavy black line is the
phreatic surface.

<!-- test: file=files/xslope_johnson_res.xlsx, type=seep, element_type=tri6, size_divisions=100, expected_flowrate=1.951, tolerance=0.005 -->

The solved field is now attached to the model, and written beside the workbook as
`xslope_johnson_res_mesh.json` and `xslope_johnson_res_seep.csv`, so reopening the
file picks it up.

---

## The pore-pressure option (u column) {#the-column-that-connects-the-modes}

The stability runs read the seepage field through each material's **pore-pressure
option**, the `u` column. Click **Materials** and tick **LEM** alone:

![The three materials, with u = seep on every row](images/combo01_studio_materials.png)

The column takes four values, and it is set per material rather than once for the
model, so a section can mix them:

| `u` | Where the pore pressure comes from |
| --- | --- |
| `none` | Nowhere — a dry material, or a total stress analysis |
| `piezo` | A piezometric line drawn on the `piezo` sheet |
| `seep` | The finite element seepage solution |
| `ru` | A pore-pressure ratio applied to the vertical total stress |

All three materials are set to `seep`. Set them to `none` instead, and the Spencer
search below returns **FS = 1.629** against 1.276: the seepage still ran, but no
slice used its pore pressures.

The model checks catch the omission both ways. `seep` with no solved field is an
error — *"takes pore pressure from a seepage solution (u = seep), but this model carries no mesh"* — so the steps can't run backwards. A solved field that no material
reads raises a **warning** — *"This model carries a solved seepage field, but no material takes its pore pressure from it"* — but the run is allowed, since a total
stress analysis is legitimate.

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, u_option=none, seep=steady, element_type=tri6, size_divisions=100, num_slices=40, expected_fs=1.629, tolerance=0.005 -->

---

## The limit equilibrium run

Switch the mode strip to **LEM** (`Ctrl+1`) and click **Run → Run LEM…**

![Run LEM, with Spencer selected](images/combo01_studio_run_lem.png)

Leave **Spencer**, **Auto search**, and 40 slices, and click **Run**. The materials'
`u = seep` finds the field the seepage run made.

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
173.5 — above the reservoir — cuts through the core, bottoms at elevation 78.2 in
the foundation, and comes out on the foundation surface at x = 591.9, beyond the
toe. The search evaluated 62 candidate circles.

The pale blue band under the surface is the pore pressure on each slice base, taken
from the seepage field: it runs from 0 to 1,963 psf across the 40 slices.

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, seep=steady, element_type=tri6, size_divisions=100, num_slices=40, expected_fs=1.276, tolerance=0.005 -->

---

## The finite element run

Switch the mode strip to **FEM** (`Ctrl+3`). The mesh is already built, so click
**Run → Run FEM…**:

![Run FEM, at its defaults](images/combo01_studio_run_fem.png)

Leave the defaults ([FEM-1](fem01_strength_reduction.md) explains them) and click
**Run**. This is the long run of the page.

![Shear strain at failure](images/combo01_fem_shear.png){width=1000}

**Strength reduction gives FS = 1.262**, on the same mechanism the Spencer search
found, with no surface assumed.

<!-- test: file=files/xslope_johnson_res.xlsx, type=fem_ssrm, seep=steady, element_type=tri6, size_divisions=100, expected_fs=1.262, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=COMBO-1-ssrm, expected_elements=3923, expected_nodes=8082, f_stand=1.2578125, f_fail=1.265625, check=edges -->

The pore pressures reached this run the same way, through the `u` column. To see them,
on the **FEM · Results** tab set **Plot type** in the Display panel to **Pore pressure**:

![The FEM · Results tab with Plot type set to Pore pressure](images/combo01_studio_fem_pore_pressure.png){width=1000}

Ground above the water table is white. The plot is the same at every *F*: pore
pressure is an input to the strength reduction
([Pore pressure](../fem/overview.md#pore-pressure)).

---

## How the three analyses stay consistent {#what-integration-means-here}

The model was entered once, and both stability engines read the seepage answer
without restating anything. Studio keeps the three consistent by dropping stale
results: editing the geometry clears the mesh, so the seepage has to be re-run before
either stability engine will read it
([Stale results and the mesh](../studio/editing.md#stale-results-and-the-mesh)).

The two factors of safety, 1.276 and 1.262, are 1.1% apart on the same mechanism,
reached by independent routes.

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
