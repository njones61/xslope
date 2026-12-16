---
title: "Tutorial LEM-13 — A Rock Slope (Hoek-Brown)"
description: "A 10 m rock cut whose strength comes from four field observations instead of a cohesion and a friction angle: solved by Spencer's method and then by finite element strength reduction on the same file, and then swept — the Geological Strength Index across its whole range and the blast-disturbance factor across its own — to find which of the four field inputs the factor of safety actually depends on."
---

# Tutorial LEM-13 — A Rock Slope (Hoek-Brown)

This tutorial features a rock slope with no cohesion and no friction angle to
enter. Part A is a 10 m
cut at 45° in a mass so heavily jointed that its strength is a small fraction of
the intact rock's, taken through Spencer's method and then through finite element
strength reduction on the same file. In Part B we sweep the two inputs that are
judgments rather than measurements, to see which of the four the answer depends
on. A rock mass gets its strength from a curve, and the four numbers that define
the curve are field observations rather than laboratory constants.

![A 10 m rock slope at 45 degrees on a 5 m foundation](images/lem13_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium, finite element</p></div>
<div class="tgt-tile"><span class="tg-label">Open &amp; run</span><p>~60 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to analyze a rock slope with the generalized
Hoek-Brown criterion: what the four inputs mean and where they come from, what
XSLOPE derives from them, how the criterion reaches a method of slices that wants
a cohesion and a friction angle, and which of the four field inputs the factor
of safety is actually sensitive to.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">Hoek-Brown</span><span class="tg-pill">GSI</span><span class="tg-pill">disturbance factor</span><span class="tg-pill">instantaneous tangent</span><span class="tg-pill">circular search</span><span class="tg-pill">quadratic triangles</span><span class="tg-pill">strength reduction</span><span class="tg-pill">parametric study</span><span class="tg-pill">design sweep</span><span class="tg-pill">model checks</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_rock_slope.xlsx](files/xslope_rock_slope.xlsx),
the weak rock mass of [the Hoek-Brown verification problem](../verification/ssrm.md#hoek-brown).
It has no mesh, so the meshing step is done on the file as downloaded</div>
</div>

---

## Part A — A heavily jointed rock mass {#part-a-a-rock-mass-broken-almost-to-rubble}

A straight 45° slope, H = 10 m, in one rock mass at γ = 25 kN/m³, dry, over a
foundation that runs 5 m below the toe with 20 m of level ground on either side.
This is example 1 of Hammah, Yacoub, Corkum & Curran (2005), "The shear strength
reduction method for the generalized Hoek-Brown criterion" (Proc. 40th U.S.
Symposium on Rock Mechanics, ARMA/USRMS Paper 05-810) — the paper that introduced
strength reduction on this criterion — and it is the verification case for the
`hb` option in both engines.

### Why a rock mass has no cohesion and no friction angle

A jointed rock mass's strength depends on the intact blocks and on how badly the
joints break them up, which a cohesion and friction angle can't describe. The
**generalized Hoek-Brown criterion** does, in principal stresses:

$$\sigma'_1 = \sigma'_3 + \sigma_{ci}\left(m_b \dfrac{\sigma'_3}{\sigma_{ci}} + s\right)^{a}$$

It takes four inputs, each something a geologist records:

- **σ<sub>ci</sub>**, the uniaxial compressive strength of the intact rock: here
  30 MPa.
- **GSI**, the **Geological Strength Index**, from 0 to 100, read off a chart of
  blockiness and joint condition: 100 is intact rock, and 5, here, is a mass with
  no interlocking left.
- **m<sub>i</sub>**, a rock-type constant, from about 4 for claystone to 25 for
  granite: here 2.
- **D**, the **disturbance factor**, from 0 for a carefully excavated face to 1 for
  a heavily blasted one: here 0.

From those four, XSLOPE derives the three rock-mass constants the equation
actually uses, by the relations of Hoek, Carranza-Torres & Corkum (2002):

$$m_b = m_i \exp\!\left(\frac{GSI - 100}{28 - 14D}\right), \quad
s = \exp\!\left(\frac{GSI - 100}{9 - 3D}\right), \quad
a = \tfrac12 + \tfrac16\!\left(e^{-GSI/15} - e^{-20/3}\right)$$

m<sub>b</sub>, *s* and *a* are never entered. As GSI falls, m<sub>b</sub> and *s*
drop toward zero and *a* rises from 0.5 toward 0.65.

The method of slices needs shear strength against normal stress, so XSLOPE converts
the criterion with **Balmer's (1952) transformation** and, at each slice's own
normal stress, uses the **instantaneous tangent**: the straight line touching the
curved envelope there, read as a cohesion c<sub>i</sub> and a friction angle
φ<sub>i</sub>. An outer iteration re-linearizes as the normal stresses settle
([Hoek-Brown strength](../lem/overview.md#hoek-brown-strength)).

### Opening the model

Download [xslope_rock_slope.xlsx](files/xslope_rock_slope.xlsx) and open it in
Studio:

![The loaded model](images/lem13_inputs.png){width=1000}

Open **Materials**, set **Show parameters for:** to **LEM** alone, and switch to
**List view**:

![The Hoek-Brown material](images/lem13_studio_materials.png)

The rock's **Model (option)** is `hb`, with **σci** = 30000, **GSI** = 5,
**mi** = 2, **D** = 0. σci is in the model's stress unit, kPa: XSLOPE never
converts units, and 30 MPa is 30,000 kPa. The box on the plot shows the constants
these give: m<sub>b</sub> = 0.0672, *s* = 2.60 × 10<sup>−5</sup>, *a* = 0.619 —
reproducing Hammah's printed m<sub>b</sub> and *a*.

Here is the envelope over the stresses this slope generates:

![The rock mass's envelope over the slope's own stress range](images/lem13_envelope.png){width=800}

The shaded band is the range of normal stress on the critical surface found next.
The curve is steepest near zero and flattens with confinement, so each slice base
gets its own cohesion and friction angle. The dashed line is the tangent at
45.6 kPa, the average base stress: cohesion c<sub>i</sub> = 15.6 kPa (the line's
intercept) and friction angle φ<sub>i</sub> = 25.9° (its slope). The unconfined
strength of the rock **mass**, σ<sub>ci</sub>·s<sup>a</sup>, is 43.5 kPa at this
GSI, about one part in 700 of the intact rock's: the jointing has removed almost
all of it.

### Running the analysis

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the loaded model](images/lem13_studio_run_lem.png)

Click **Run**:

![Spencer's critical circle](images/lem13_spencer.png){width=1000}

**FS = 1.152**, against Hammah's published 1.152, on a circle centered at
(18.15, 20.05) tangent at elevation 4.89, 16.81 m of failure
surface carrying 920 kN/m of rock. Bishop's simplified method on the same file
gives 1.150 against the paper's 1.153.

<!-- test: file=files/xslope_rock_slope.xlsx, type=circular_search, num_slices=40, fs_spencer=1.152, fs_bishop=1.150, tolerance=0.005 -->

### Strength along the critical surface {#what-the-criterion-supplied-along-the-surface}

Each slice base got its own tangent. Across the 40 slices the effective normal
stress reaches 71.8 kPa at the deepest part of the arc and falls to −3.9 kPa at the
crest, where the surface is nearly vertical. The tangent cohesion runs from
c<sub>i</sub> = 11.4 to 18.6 kPa, with φ<sub>i</sub> from 23.4° to 36.9°.
Length-weighted, the pair averages c<sub>i</sub> = 15.8 kPa and
φ<sub>i</sub> = 26.8°, at a mean normal stress of 45.6 kPa. That one pair, entered
as Mohr-Coulomb, would overstate the crest's strength and understate the toe's:
the equivalent pair is an output of the analysis, not an input.

### The same file through strength reduction

Now solve the slope in the finite element engine by strength reduction. The
elastic properties it needs are already on the materials table. Switch the mode
strip to **FEM** and click **Run → Build Mesh…**:

![Build Mesh, on the size the file declares](images/lem13_studio_build_mesh.png)

**Element type** is **Quadratic triangles (tri6)**, which strength reduction
needs, and **Target element size** reads `0.900`, the size the file declares.
Click **Build**. The mesh comes out at **3,112 nodes and 1,485 triangles**:

![The mesh](images/lem13_mesh.png){width=1000}

Now click **Run → Run FEM…**

![Run FEM on the meshed model](images/lem13_studio_run_fem.png)

The dialog opens on **SSRM (find FS)** with the settings the file declares. Click
**Run**; this takes far longer than the search.

**FS = 1.153**. Hammah et al. report 1.15 for the same slope,
solved both with the generalized criterion and with an equivalent Mohr-Coulomb
fit.

<!-- test: file=files/xslope_rock_slope.xlsx, type=fem_ssrm, expected_fs=1.153, element_type=tri6, target_size=0.9, tolerance=0.01, f_min=0.8, f_max=1.6, k0=1, benchmark=LEM-13-ssrm, f_stand=1.15, f_fail=1.15625, check=edges, expected_elements=1485, expected_nodes=3112 -->

![The mechanism at failure](images/lem13_shear_strain.png){width=1000}

The **FEM · Results** tab opens on **At failure**. The shear-strain band runs from
the toe up through the face to the crest: the same mechanism as Spencer's circle,
found without assuming a surface shape.

![Displacement vectors at failure](images/lem13_displacement_vectors.png){width=1000}

The three results from one file:

| Reading | XSLOPE | Hammah et al. |
| --- | :---: | :---: |
| Bishop's simplified | 1.150 | 1.153 |
| Spencer's method | 1.152 | 1.152 |
| Strength reduction | 1.153 | 1.15 |

The two engines agree to 0.1%, and each lands within 0.3% of the published value.

---

## Part B — Sensitivity to the Hoek-Brown inputs {#part-b-which-inputs-move-the-answer}

σ<sub>ci</sub> comes from a laboratory press and m<sub>i</sub> from a table, but GSI
and D are judgments made at the outcrop, and the main source of uncertainty in a
rock slope. A **Parametric study** measures how much the factor of safety depends
on each, re-searching the critical surface at every step.

### Sweeping the Geological Strength Index

Click **Run → Parametric…**. Set **Mode** to `Design (FS target)` and leave
**Method** on `Spencer` and **Number of slices** at 40. Under **Parameter**, set
**Material** to `rock` and **Property** to `hb_gsi`. Then set **From** `5`, **To**
`20`, **Steps** `6` and **Target FS** `1.5`, and leave
**Re-search the critical surface at each step** ticked:

![The Parametric dialog set up for the GSI sweep](images/lem13_studio_parametric.png)

The sweep stops at 20: above it the slope is far from failure, and each search
takes much longer. Click **Run**:

![Factor of safety against GSI](images/lem13_gsi_sweep.png){width=800}

The factor of safety more than doubles, from 1.152 at GSI = 5 to 2.807 at 20. The
green marker reads the target off the solved points — **GSI = 8.608 for FS = 1.5**
— so three and a half points of a chart-read index separate this cut from a
typical permanent-slope requirement. Each step solved with its own rock-mass
constants:

| GSI | m<sub>b</sub> | *s* | *a* | σ<sub>ci</sub>·s<sup>a</sup> (kPa) | FS |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | 0.0672 | 2.60 × 10<sup>−5</sup> | 0.619 | 43.5 | 1.152 |
| 8 | 0.0748 | 3.64 × 10<sup>−5</sup> | 0.598 | 66.7 | 1.439 |
| 11 | 0.0833 | 5.07 × 10<sup>−5</sup> | 0.580 | 97.0 | 1.740 |
| 14 | 0.0927 | 7.08 × 10<sup>−5</sup> | 0.565 | 135 | 2.069 |
| 17 | 0.1032 | 9.88 × 10<sup>−5</sup> | 0.553 | 182 | 2.419 |
| 20 | 0.1149 | 1.38 × 10<sup>−4</sup> | 0.544 | 239 | 2.807 |

### Effect of GSI on the envelope {#why-the-index-carries-it}

The constant that matters most here is *s*, which sets the strength at low
confinement, and this slope carries only 46 kPa on average. The mass's unconfined
strength, σ<sub>ci</sub>·s<sup>a</sup>, climbs from 43.5 kPa at GSI 5 to 239 kPa at
GSI 20. The envelopes at GSI 5, 30 and 70 differ in both height and curvature:

![The same rock at three values of GSI](images/lem13_gsi_envelopes.png){width=800}

### The disturbance factor

D measures excavation damage, from 0 for a machined face to 1 for heavy production
blasting. Raising it lowers m<sub>b</sub> and *s*, like a lower GSI. Open
**Run → Parametric…** again and change **Property** to `hb_d`, **From** `0`,
**To** `1`, **Steps** `5`. Click **Run**:

![Factor of safety against the disturbance factor](images/lem13_d_sweep.png){width=800}

The factor of safety falls from 1.152 at D = 0 to 0.176 at D = 1. The target is
never reached, and the banner says so rather than extrapolating: the factor of
safety spans [0.176, 1.15] over the whole range of D. The curve crosses FS = 1
instead, between D = 0 and 0.25:

| D | m<sub>b</sub> | *s* | σ<sub>ci</sub>·s<sup>a</sup> (kPa) | FS |
| :---: | :---: | :---: | :---: | :---: |
| 0 | 0.0672 | 2.60 × 10<sup>−5</sup> | 43.5 | 1.152 |
| 0.25 | 0.0414 | 9.98 × 10<sup>−6</sup> | 24.0 | 0.874 |
| 0.50 | 0.0217 | 3.15 × 10<sup>−6</sup> | 11.8 | 0.616 |
| 0.75 | 0.0088 | 7.72 × 10<sup>−7</sup> | 4.92 | 0.378 |
| 1 | 0.0023 | 1.33 × 10<sup>−7</sup> | 1.66 | 0.176 |

Nothing about the rock changed, only the excavation. Unlike GSI, D can't reach the
1.5 target: even D = 0 gives 1.152. A mass at GSI 5 won't stand a 45° cut at 1.5
however carefully it is excavated; the rock has to be better, or the slope flatter.

### Steep friction angles and method choice {#a-friction-angle-steep-enough-to-stop-a-method}

A Hoek-Brown envelope is steepest at low confinement, and how steep is set by
m<sub>i</sub>. This rock's instantaneous friction angle at zero confinement is
36.9° at GSI = 5 and 34.7° at GSI = 70, peaking at only 47.0° in between. With a
granite's m<sub>i</sub> = 25, the same two ends give 72.5° and 71.9°.

Above about 55°, the Corps of Engineers and Lowe & Karafiath methods, which fix
the interslice force inclination in advance, can fail to solve, as they do for a
steep Mohr-Coulomb material. Choosing either on a Hoek-Brown material puts a
warning in **Model checks**:

![Corps of Engineers selected on the Hoek-Brown material](images/lem13_studio_run_lem_corps.png)

Spencer and Morgenstern-Price solve for the inclination, which is why this page
uses Spencer. On this soft rock, every method converges.

---

## Conclusion

This tutorial covered:

- The four Hoek-Brown inputs, and the three constants XSLOPE derives from them.
- The instantaneous tangent, recomputed at every slice base.
- One rock slope by Spencer and by strength reduction, agreeing to 0.1%.
- Sweeps of GSI and D, and why GSI carries so much weight at low confinement.

**Where to go next:** the [tutorials index](index.md) lists the series.
In [LEM-11](lem11_reliability.md) we turn the same kind of input uncertainty into
a probability of failure instead of a sweep.
In [LEM-7](lem07_strength_envelopes.md) we cover the other two nonlinear strength
options — a power-curve envelope and an undrained strength that grows with depth —
and the [Limit Equilibrium Method overview](../lem/overview.md#hoek-brown-strength)
gives Balmer's transformation and the two cautions a rock slope raises: the
methods that can fail with steep instantaneous friction angles, and the shallow
crest mechanism that can develop in a very weak rock mass.
In [FEM-1](fem01_strength_reduction.md) we take strength reduction on its own, on
an embankment.
