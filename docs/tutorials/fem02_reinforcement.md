---
title: "Tutorial FEM-2 — Reinforcement: LEM vs FEM"
description: "Six layers of geogrid in a 24 ft sand fill, solved by Spencer's method and then by finite element strength reduction — the two limits every reinforcement model has, the axial stiffness the finite element engine requires, the elastic-perfectly-plastic run against the peak-residual one, how much the residual capacity changes the answer on this slope, and what changes when the bond is read from the overburden instead of a stated length."
---

# Tutorial FEM-2 — Reinforcement: LEM vs FEM

Here we look at how a finite element analysis models soil reinforcement, and how
its answer differs from the limit equilibrium answer for the same slope.
Both engines read the same reinforcement lines out of the same file, and they do
different things with them. A limit equilibrium method has no strain in it:
wherever a trial surface crosses a line it adds the tensile force that line can
develop at the crossing point, and the rest of the line does not enter the
calculation. A finite element method meshes each line into a row of bar elements
sharing nodes with the soil around them, and the force in every one of those
elements comes out of how far the soil beside it has moved.

The example is the geogrid-reinforced sand fill from
[LEM-8](lem08_reinforced_slope.md) — six layers of geogrid in a 24 ft fill under
a crest surcharge — and we solve it three times. Spencer's method gives the
reference answer. Then we mesh the same model and run it by **strength
reduction** twice: once with the layers holding their full strength after they
yield, which is what every mainstream finite element code assumes unless told
otherwise, and once with a residual capacity that takes effect after the layer
ruptures.

![A 24 ft reinforced sand fill: six geogrid layers developing their tension over 4 ft at each end, a cohesive face band, and a crest surcharge](images/fem02_problem_sketch.png){width=1000}

Work through [LEM-8](lem08_reinforced_slope.md) first if you have not: that is
where we built this model, and it covers reinforcement lines, the capacity
envelope and pullout lengths, all of which we lean on here. Strength reduction,
meshing for a stability run and the controls that decide whether a trial is
allowed to finish are covered in [FEM-1](fem01_strength_reduction.md). Neither is
repeated here. We start from a **starter file** that contains the whole
LEM-8 model, so the inputs we add are the ones the finite
element engine needs and the limit equilibrium engine does not: the soils' two
elastic properties, and three columns on every reinforcement line.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Finite element (strength reduction)</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how reinforcement enters a finite element stability
analysis: the two limits a reinforcement model has, the axial stiffness the
run needs, how to read what each layer is doing at the factor of safety, and how
much the post-peak assumption costs.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">reinforcement lines</span><span class="tg-pill">capacity envelope</span><span class="tg-pill">pullout length</span><span class="tg-pill">bar elements</span><span class="tg-pill">axial stiffness</span><span class="tg-pill">elastic-perfectly-plastic</span><span class="tg-pill">residual capacity</span><span class="tg-pill">strength reduction</span><span class="tg-pill">quadratic triangles</span><span class="tg-pill">thin zones</span><span class="tg-pill">overburden pullout</span><span class="tg-pill">1D details</span><span class="tg-pill">shear strain</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_reinforced_slope_start.xlsx](files/xslope_reinforced_slope_start.xlsx),
the LEM-8 model with the finite element inputs blank: Young's modulus and
Poisson's ratio on both soils, and `Tres`, `E (psf)` and `Area` on all six
reinforcement lines; this is the file the page starts from

**Completed model** — [xslope_reinforced_slope.xlsx](files/xslope_reinforced_slope.xlsx),
the same model with the soils' elastic pair and the three reinforcement columns
filled in and the element type and target size declared; open it to skip to
[the runs](#the-elastic-perfectly-plastic-run). Neither file has a mesh, so the
meshing step below is done on either one
</div>
</div>

---

## The problem

The fill stands **24 ft** high at **1.25:1** on a foundation 10 ft below the toe,
with a **240 psf** surcharge on the crest. The fill is clean sand with no cohesion;
a 2 ft band of cohesive fill, the `shell`, wraps the face. Six geogrid layers, each
**20 ft** long and 4 ft apart, carry **800 lb/ft** with a pullout length of **4 ft at
both ends**. The model is UTEXASED Example 5, built in
[LEM-8](lem08_reinforced_slope.md). The stiffnesses and the residual capacity on the
sketch aren't in the starter file; we enter them when the finite element run needs
them.

---

## Opening the starter file

Download [xslope_reinforced_slope_start.xlsx](files/xslope_reinforced_slope_start.xlsx)
and open it with **File → Open…**. It opens in **LEM** mode, in imperial units:

![The starter file: two profile lines, six reinforcement lines, the crest surcharge and two starting circles](images/fem02_inputs.png){width=1000}

---

## The limit equilibrium answer

Click **Run → Run LEM…**, choose **Method** = `Spencer` and **Analysis** =
`Auto search`, and click **Run**. (The note in **Model checks**, that the lines have
no axial stiffness, matters only to the finite element run.)

![Spencer's critical circle through the reinforced block](images/fem02_lem_solution.png){width=1000}

**Spencer's method gives FS = 1.588**, on a circle centered at (−5.13, 46.65)
with a radius of 46.93 ft. The surface comes out on the crest at **x = 36.0**,
inside the reinforced block. It crosses five layers and takes 800 lb/ft from each,
for 4,000 lb/ft of tension in total
([LEM-8](lem08_reinforced_slope.md#where-the-surface-meets-the-lines)).

<!-- test: file=files/xslope_reinforced_slope_start.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.588, tolerance=0.005 -->

---

## How each engine models a reinforcement line {#what-a-reinforcement-line-is-to-each-engine}

A reinforcement line has two limits on its force:

- **Bond**: the force the soil can transfer into it by friction. Near an end there's
  little embedment, so the capacity ramps up from zero over the pullout lengths `Lp1`
  and `Lp2`, 4 ft here, to the full 800 lb/ft. That ramp and plateau are the
  **capacity envelope**. (`Adhesion` and `Delta` instead compute the ramp from the
  depth of burial; [we try that below](#pullout-from-the-overburden).)
- **Rupture**: the strength of the geogrid itself, `Tmax`. With `Tres` blank, a line
  that reaches it holds it, **elastic-perfectly-plastic**, the usual default. With a
  `Tres`, it drops to that residual.

Both engines use the same envelope, but differently:

![The same layer, seen by each engine](images/fem02_bar_two_engines.png){width=1000}

The **limit equilibrium** engine reads the envelope at the one point where the trial
surface crosses the line, and applies that force to the sliding mass. Nothing about
stiffness or strain enters, so `Tres` means nothing to it.

The **finite element** engine makes each line a row of tension-only bars sharing
nodes with the soil. Each bar's force is its axial stiffness *EA* times its strain,
capped by the envelope at its position. So each layer develops a force profile along
its length, and it needs `E` and `Area`.

[Soil reinforcement in LEM](../reinforcement/lem.md) and
[soil reinforcement in FEM](../reinforcement/fem.md) give the formulations
and the four end conditions of the envelope;
[Reinforcement Types](../reinforcement/types.md) gives the entries
for each kind of support.

---

## Building the mesh

Switch the mode to **FEM** and click **Run → Build Mesh…**:

![Build Mesh, set for this reinforced run](images/fem02_studio_build_mesh.png)

Leave **Element type** at **Quadratic triangles (tri6)**. Untick **Auto-size from
geometry** and set **Target element size** to `2`, which puts 10 elements on each
layer.

Untick **Refine thin zones** too. The sand is steeper than its friction angle, and
only the cohesive `shell` holds the face up. Refine that band and the model starts to
find a different, shallow sloughing of the face, and the factor of safety drifts
toward it. We want the mechanism through the reinforced block. (To study a finer mesh
without that, the Run FEM dialog has **Ignore surficial (skin) failures** and an
**SSR exclusion**.) Click **Build**.

The mesh comes out at **4,388 nodes and 2,113 triangles**, with the six lines
discretized into **60 bar elements**, 10 per line:

![The mesh, with the reinforcement lines carried onto element edges](images/fem02_mesh.png){width=1000}

Each line is built into the mesh, its bars on element edges, sharing nodes with the
soil: soil movement stretches the layer, and the layer pulls back. The `shell` is the
thin blue veneer down the face.

---

## The stiffnesses the run needs

The run still needs the stiffnesses
([FEM-1](fem01_strength_reduction.md#youngs-modulus-and-poissons-ratio)). Click
**Materials**, tick **FEM** alone under **Show parameters for:**, and give both soils
these values in the columns headed `E (psf)` and `ν`;
`t_cut` already reads 0 (no tension):

| E (psf) | ν |
| :---: | :---: |
| 1000000 | 0.3 |

![The materials table with both soils' elastic properties entered](images/fem02_studio_materials.png)

Click **OK**.

Open **Reinforcement** in the Inputs dock, click **Table view**, and tick **FEM**
alone. The blue columns at the right are the ones only the finite element run reads:

![The reinforcement table on the starter: Tres, E and Area empty](images/fem02_studio_reinforce_blank.png)

The capacity columns are already complete. `Joint`, `kn`, `ks` and `Jred` are for a
line the soil can slide along; leave them blank.

Fill `E (psf)` and `Area` on all six rows, and leave `Tres` empty:

| E (psf) | Area |
| :---: | :---: |
| 800000 | 0.1 |

That gives an axial stiffness *EA* = **80,000 lb/ft**. Click **OK** and save the model
with **File → Save As…**.

---

## The elastic-perfectly-plastic run

Click **Run → Run FEM…** again:

![Run FEM on your saved model, Tres still blank: one warning, and Run enabled](images/fem02_studio_run_fem.png)

The one warning names the thin `shell` we chose not to refine. Leave the defaults
(each run takes a few minutes) and click **Run**.

**FS = 1.566**, **1.4% below** Spencer's 1.588.

### Viscoplastic shear strain

The results open on the shear strain at failure, with each layer colored by its
force:

![The mechanism, and the force in every bar element it crosses](images/fem02_shear_strain_epp.png){width=1000}

The band runs from the toe up *behind* the reinforced block to the crest near
**x = 49**, where Spencer's circle cut through the block at x = 36.0. Every layer is
deep red, 800 lb/ft, through its middle: at failure the geogrid is fully mobilized.

### Reading what each layer is doing

Click **1D Details…** on the results toolbar and set **Field state** to **Last
converged**, the last state in equilibrium. Lines 2 to 6 read **yielded**: an
element is at the full 800 lb/ft. Line 1, at the toe, reads **pullout**: it is
slipping at its bond limit near the face. Select line 5:

![Line 5 at the last converged trial, elastic-perfectly-plastic](images/fem02_bar_profile_epp.png){width=1000}

The dashed line is the capacity envelope and the blue line the force, one point per
bar. The force reaches 800 lb/ft in the middle (rupture) and rides the ramp at the
buried end (bond). The lower strip is the bond transfer, dT/ds: positive where the
moving soil drags force into the layer, negative where the stable soil takes it back
out. The force peaks where it changes sign.

---

## The peak-residual run

Open **Reinforcement** again and enter `600` in the `Tres` column on all six rows:

![The same table with the residual capacity entered](images/fem02_studio_reinforce_filled.png)

Click **OK**, then **Run → Run FEM…** and **Run**.

**FS = 1.535**. Post-peak behavior cost **0.031**, 2.0%.

<!-- test: file=files/xslope_reinforced_slope.xlsx, type=fem_ssrm, expected_fs=1.535, element_type=tri6, target_size=2, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=FEM-2-ssrm, f_stand=1.53125, f_fail=1.5390625, check=edges, expected_elements=2113, expected_nodes=4388 -->

At this answer no layer has ruptured yet. At the next trial the first layer reaches
800, drops to 600, and its lost load cascades: three more follow and the trial
fails. The residual doesn't weaken the layers before they rupture; here the first
rupture leads to failure.

### The peak-residual results {#what-changed-in-the-results-and-what-did-not}

The band is in the same place, at a lower factor of safety:

![The mechanism with the residual in place](images/fem02_shear_strain_pr.png){width=1000}

On **Last converged**, line 5's profile now shows the residual as a dotted purple
line, capped by the envelope near the ends:

![Line 5 with a residual capacity entered](images/fem02_bar_profile_pr.png){width=1000}

Nothing has dropped to it: the drops happened in the failed trials, and each trial
starts fresh. All six lines now read **pullout**, at their bond limits, where before
five were at rupture. Set **Field state** back to **At failure** to see the drops:

![The 1D Details panel, line 5 selected](images/fem02_studio_1d_details.png)

Line 5 reads **softened**: two interior elements sit on the 600 lb/ft residual,
marked with purple squares, and the 200 lb/ft they shed goes to their neighbors.

### The failed state

The deformed mesh shows the reinforced block sliding out over the toe, the layers
stretched and hinging where the band crosses them:

![The deformed mesh at failure](images/fem02_deformed_pr.png){width=1000}

The displacement vectors turn from down at the crest to out at the toe, and die out
behind the buried tips:

![Displacement vectors at failure](images/fem02_displacement_vectors_pr.png){width=1000}

---

## Pullout from the overburden

So far the bond develops over a fixed 4 ft at each end, whether the end is under 16
ft of fill or at the face. The `Adhesion` and `Delta` columns compute it from the
depth of burial instead. The interface carries *a* + σ′<sub>v</sub> tan δ per unit
area on both faces, so per foot of length

*r*(s) = 2 (*a* + σ′<sub>v</sub>(s) tan δ)

and the capacity is that rate integrated in from the nearer end, capped at `Tmax`.
Without pullout tests,
[FHWA-NHI-10-024](https://www.fhwa.dot.gov/engineering/geotech/pubs/nhi10024/nhi10024.pdf)
gives geogrids *F*\* = (2/3) tan φ′ with a correction α = 0.8 and no adhesion. For
φ′ = 37°, *F*\*α = 0.402, so **Adhesion = 0** and **Delta = 22°**.

Open **Reinforcement** once more. Clear the `Tres` column, so the only change from
the first run is the pullout law, and enter `0` under `Adhesion (psf)` and `22` under
`Delta` on all six rows. `Lp1` and `Lp2` are then ignored. Click **OK**, then
**Run → Run FEM…** and **Run**.

**FS = 1.527**, against 1.566 with the stated 4 ft lengths, 2.5% lower. Click
**1D Details…** and select line 2:

![Line 2 under the overburden law: a curved capacity envelope](images/fem02_bar_profile_law.png){width=1000}

The envelope is now a curve. Near the face, under little cover, the law allows
**42, 168 and 378 lb/ft** at 1, 2 and 3 ft, where the fixed ramp allowed 200, 400 and
600. At the buried end, under 16 ft of fill, it reaches 800 within half a foot. A
fixed length over-rates a shallow end and under-rates a deep one, and reinforced
slopes are critical at the face.

The factor of safety changes little, but the layers change more:

![The mechanism at failure under the overburden law](images/fem02_shear_strain_law.png){width=1000}

The band is where it was. But the lower five layers are now red to their buried tips,
and the outer few feet at the face are pale: the weak end moved from the tail to the
face.

Both answers move: the finite element one by 2.5%, and the limit equilibrium one by
1.8%, to **1.560** when the search is run again with the law. Its critical circle now daylights 6.5 ft past the toe and
clips line 1 near the face, where the law allows less. (σ′<sub>v</sub> counts only
the soil above, not the crest surcharge, as FHWA directs for a live load.)

![Spencer's critical circle under the overburden law: daylighting beyond the toe and clipping line 1 near the face](images/fem02_lem_solution_law.png){width=1000}


---

## The three answers together

| Reading | FS |
| --- | :---: |
| Spencer's method | 1.588 |
| Strength reduction, elastic-perfectly-plastic | 1.566 |
| Strength reduction, 600 lb/ft residual | 1.535 |

Of the 0.054 between Spencer and the residual run, 0.031 is the post-peak behavior.
The other 0.023 is how the engines find a layer's force. Spencer applies the full
800 lb/ft at each crossing; the finite element run lets each layer carry what the
soil around it actually mobilized, which is less. And Spencer's surface must be a
circle, while the finite element band goes around the back of the block.

---

## What the two stiffnesses change

In [FEM-1](fem01_strength_reduction.md#where-e-comes-from-and-what-it-changes) the
soil's modulus hardly mattered. A reinforced slope has two stiffnesses. Scaling
them separately:

| Soil E | Layer E | FS |
| :---: | :---: | :---: |
| ×0.1 | ×1 | 1.5273 |
| ×1 (the file) | ×1 | 1.5352 |
| ×10 | ×1 | 1.3633 |
| ×10 | ×10 | 1.5352 |

Ten times the soil's stiffness alone drops the factor of safety to 1.363: stiffer soil
strains less, so the layers stretch less and carry less. Scale both by ten and it
returns to 1.5352. The model responds to the **ratio** of soil to layer stiffness, so
choose the two values together.

---

## How much the residual strength changes the answer

Running the model across a range of residuals:

| `Tres` | FS |
| :---: | :---: |
| blank | 1.5664 |
| 800 | 1.5664 |
| 600 | 1.5352 |
| 400 | 1.5117 |
| 0 | 1.4570 |

`Tres` = 800 matches the blank run, since nothing ever drops. Below that the answer
falls, to 1.457 for a brittle zero, about 7% below the blank run. Leaving it blank
assumes the geogrid holds its capacity, as most codes do; zero assumes it snaps. Treat
a residual as a back-analysis parameter, not a design default.

---

## Conclusion

This tutorial covered:

- The two limits every reinforcement model has — bond, which limits what the
  embedment can develop and slips perfectly plastically once reached, and
  rupture of the reinforcement itself, whose aftermath is the `Tres` column.
- What each engine does with those limits: a limit equilibrium method applies
  the envelope as a prescribed force at one crossing, and a finite element method
  meshes the line into bar elements whose force emerges from the movement of the
  soil around them.
- The three finite element reinforcement inputs, the axial stiffness *EA* two of
  them amount to, and the model checks that block a run without them.
- The per-trial iteration budget and the ceiling it extends to, left at their
  defaults for every run.
- Reading a reinforced result: the mechanism out of shear strain, and each
  layer's force profile, bond transfer and how it is working, out of the 1D details panel at
  the last converged trial.
- How the two engines' answers stand against each other, a residual capacity that
  lands on steps rather than a curve, and what changes when the bond is read from
  the depth of burial instead of a stated length.

**Where to go next:** [Soil reinforcement in FEM](../reinforcement/fem.md) and
[soil reinforcement in LEM](../reinforcement/lem.md) give both formulations; in
[LEM-8](lem08_reinforced_slope.md) we build this model from scratch and measure
what the geogrid adds to the bare section, and in
[FEM-1](fem01_strength_reduction.md) the method is run on an unreinforced
embankment. In [FEM-4](fem04_piles.md) we put stabilizing piles through the same
two-engine comparison, and measure which engine a discrete row belongs in and
which a continuous wall does.
