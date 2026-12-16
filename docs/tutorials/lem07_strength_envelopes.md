---
title: "Tutorial LEM-7 — Strength Options Beyond Mohr-Coulomb"
description: "Two slopes whose strength is not a straight line in XSLOPE: Baker's compacted clay, where a curved envelope gives a factor of safety below one and its linear fit gives 1.5, and Low's layered clay, where undrained strength grows with depth and keeps the critical surface above the base of the model, and the same clays as strength ratios, which they become once they consolidate under the slope."
---

# Tutorial LEM-7 — Strength Options Beyond Mohr-Coulomb

This tutorial features slopes whose soil strength is not a pair of numbers. Part A is a 6 m
compacted-clay slope where the same triaxial data set is fitted twice — once as
a curved power envelope, once as the straight Mohr-Coulomb line — and the two
fits give opposite results on whether the slope stands. Part B is a layered undrained
slope whose lowest clay gets stronger the deeper the surface cuts, and where
flattening that profile to a single strength moves the failure to the bottom of
the model. Part C enters the same clays as ratios of the vertical effective
stress, which makes them stronger under the slope than in front of it, as they
become once they consolidate under its weight. The choice of strength model can
change the answer as much as the geometry can.

![A 6 m slope in compacted clay with a nonlinear strength envelope](images/lem07_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Open &amp; run</span><p>40–50 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to use strength options beyond Mohr-Coulomb: how to
enter a non-linear envelope, a strength that varies with elevation, and a
strength that is a ratio of the effective stress, and how to measure what each
choice does to the factor of safety and the critical surface against its linear
or constant stand-in.
</div>
<p><span class="tg-pill">power-curve envelope</span><span class="tg-pill">Mohr-Coulomb</span><span class="tg-pill">strength with depth</span><span class="tg-pill">strength ratio</span><span class="tg-pill">undrained strength</span><span class="tg-pill">starting circles</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed models** — [xslope_baker_clay.xlsx](../lem/files/xslope_baker_clay.xlsx), the compacted-clay slope of [verification problem VP44](../verification/rocscience.md#vp44) with its power-curve envelope, and [xslope_low_clay.xlsx](../lem/files/xslope_low_clay.xlsx), the layered undrained slope of [verification problem VP23](../verification/rocscience.md#vp23) with its depth-varying strength</div>
</div>

---

## Part A — A curved envelope and its straight-line fit

A straight 43° slope, H = 6 m, cut in compacted Israeli clays at
γ = 18 kN/m³, dry, with no layering: one soil, one profile line, a maximum
depth 4 m below the toe, and a single starting circle. This is example problem
1 of Baker (2003), "Inter-relations between experimental and computational
aspects of slope stability analysis" (International Journal for Numerical and
Analytical Methods in Geomechanics 27, 379–401).

The clay was tested in triaxial compression, and the results were fitted twice.
The completed file contains the first fit — a **power curve**, τ = 1.107·σ′^0.86
(Baker's A = 0.58, n = 0.86, T = 0), which curves down toward the origin and
gives the soil no strength at all at zero normal stress. The second fit, which
we enter later, is the straight Mohr-Coulomb envelope through the same test
points: c′ = 11.64 kPa, φ′ = 24.7°, which at zero normal stress still gives
11.64 kPa of cohesion.

### Opening the model

We start by downloading
[xslope_baker_clay.xlsx](../lem/files/xslope_baker_clay.xlsx) and opening it in
Studio — **File → Open**. The Inputs plot draws the section: one profile line,
the hatched maximum depth at elevation −4, and the starting circle in the
file.

![The loaded model](images/lem07_baker_inputs.png){width=1000}

Open **Materials**, set the **Show parameters for:** toggles to **LEM** alone,
and switch to **List view**, which puts the strength parameters beside a plot of
the envelope they define. The clay's
**Model (option)** is `pow`, and the four coefficients under it are the power
curve's. The option's full form is

$$\tau = a\,(\sigma' + d)^{\,b} + c$$

and here `pow_a` = 1.107 and `pow_b` = 0.86 with `pow_c` and `pow_d` at zero,
which reduces it to τ = 1.107·σ′^0.86:

![The power-curve material](images/lem07_studio_materials_pow.png)

The plot beside the fields draws the curve, which passes through the origin.

### Running the analysis

Now we run the search. Click **Run LEM…** and choose **Method** = `Spencer` and
**Analysis** = `Auto search`, with the slice count left at 40:

![The Run LEM dialog on the loaded model](images/lem07_studio_run_lem.png)

Click **Run**. The search refines the file's circle onto a surface close to
the slope face:

![Spencer on the power envelope](images/lem07_baker_pow.png){width=1000}

**FS = 0.958** — below one, on a circle centered at (−5.22, 12.61) tangent at
elevation −1.04, 9.18 m of failure surface carrying 98.6 kN/m of soil. Slide
reports 0.960, and Baker 0.97. The surface is shallow, and the effective normal
stress along its slice bases averages 8.3 kPa: the low end of the envelope, where
a curve through the origin gives little strength.

<!-- test: file=../lem/files/xslope_baker_clay.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=0.958, tolerance=0.005 -->

### Entering the linear fit {#enter-the-linear-fit}

Next we swap in the straight-line fit. Open **Materials** again, change the
clay's **Model (option)** from `pow` to `mc`, and enter Baker's fitted envelope:

| option | c | φ |
| --- | :---: | :---: |
| mc | 11.64 | 24.7 |

The power-curve coefficients can stay: `mc` doesn't read them. The form now shows
the two fields `mc` uses:

![The Mohr-Coulomb material](images/lem07_studio_materials_mc.png)

The plot is now a straight line, meeting the strength axis at c′ = 11.64 kPa.
Click **OK**, then run the same Spencer auto search again:

![Spencer on the Mohr-Coulomb envelope](images/lem07_baker_mc.png){width=1000}

**FS = 1.519** — Slide reports 1.536 and Baker 1.50 — on a circle centered at
(−0.23, 9.22), tangent to elevation 0.00 and 10.96 m long, carrying
306.6 kN/m of soil. That is three times the mass of the power curve's surface: the
straight envelope's cohesion makes the shallow surface strong enough that the
critical surface moves deeper.

<!-- test: file=../lem/files/xslope_baker_clay.xlsx, type=circular_search, method=spencer, num_slices=40, mat1_option=mc, mat1_c=11.64, mat1_phi=24.7, expected_fs=1.519, tolerance=0.005 -->

The two envelopes cross at σ′ = 89.4 kPa, so they agree at the high stresses where
the clay was tested. The critical surfaces carry far less: 8.3 kPa on average
along the power curve's, 24.1 along the Mohr-Coulomb one. At 10 kPa the curve
gives 8.02 kPa of shear strength where the line gives 16.24, and most of the
line's value is its 11.64 kPa of cohesion. The straight fit is extrapolated below
the tested range, and there it gives the clay strength the curve does not: the
difference between a factor of safety below one and one of 1.5.

### London clay, where the two fits agree

The difference comes from extrapolation, not from the curvature. Baker's example
problem 3, [verification problem VP61](../verification/rocscience.md#vp61), is the
same slope with both fits to CD triaxial data on London clay that include very low
normal stresses: a power curve τ = 3.39344·(σ′+0.152)^0.6 and a Mohr-Coulomb
envelope c′ = 6.0 kPa, φ′ = 32°.

Each fit is its own model in the verification corpus:
[vp061a.xlsx](../verification/files/rocscience/vp061a.xlsx) has the power curve
and [vp061b.xlsx](../verification/files/rocscience/vp061b.xlsx) the straight line.
Open the first. It carries a mesh, so Studio opens it on **FEM**: switch the mode
strip to **LEM** (`Ctrl+1`) and run Spencer's search:

![Spencer on the London clay power curve](images/lem07_london_pow.png){width=1000}

**FS = 1.466**, against Slide's 1.468 and Baker's 1.48. Now the second model, again
with the mode strip on **LEM**:

![Spencer on the London clay Mohr-Coulomb fit](images/lem07_london_mc.png){width=1000}

**FS = 1.367**, against Slide's 1.366 and Baker's 1.35. Here the curve is 7% above
the line, and the two critical surfaces are nearly the same. Where the tests cover
the stresses on the critical surface, the choice of fit makes little difference.

---

## Part B — Strength that grows with depth

A 2:1 slope 8 m high stands on a bench at elevation 8 and tops out at 16, over two
soft clays down to a rigid base at elevation 0. This is a worked example from Low
(1989), "Stability analysis of embankments on soft ground" (ASCE Journal of
Geotechnical Engineering 115(2)), and
[verification problem VP23](../verification/rocscience.md#vp23).

The slope body is a stiff soil (γ = 20 kN/m³, c = 95 kPa, φ = 15°). The clay
beneath it, from elevation 8 down to 4, is undrained at a constant c = 15 kPa. The
lowest clay, from 4 down to 0, gains strength with depth: 15 kPa at its top to
30 kPa at the base, as a normally consolidated clay does under its growing
overburden.

### Opening the model

Download [xslope_low_clay.xlsx](../lem/files/xslope_low_clay.xlsx) and open it in
Studio. The Inputs plot draws the three profile lines, the rigid base at elevation
0, and the starting circle:

![The loaded model](images/lem07_low_inputs.png){width=1000}

Open **Materials**, switch to **List view**, and select the third row. Its
**Model (option)** is `cp`, an undrained strength that varies linearly with
elevation:

![The depth-varying material](images/lem07_studio_low_materials_cp.png)

`c` = 15 is the strength at the reference elevation, `r-elev` = 4 is that
elevation, and `c/p` = 3.75 is the rate the strength gains per unit of
elevation below it: s<sub>u</sub> = c + c/p·max(0, r-elev − y). The plot draws the
strength from 15 kPa at the top of the layer to 30 kPa at the base.

### Running the analysis

Now we search this section. Click **Run LEM…** and choose **Method** =
`Bishop's Simplified` and **Analysis** = `Auto search`, raising **Number of
slices** to `50`:

![The Run LEM dialog on the layered model](images/lem07_studio_low_run_lem.png)

Click **Run**:

![Bishop on the depth-varying strength](images/lem07_low_cp.png){width=1000}

**FS = 1.142**, against Low's published 1.14 and Slide's 1.192 (the
[VP23 page](../verification/rocscience.md#vp23) compares the published values). The
circle is centered at (18.00, 16.05), 39.30 m of surface carrying 4937.0 kN/m of
soil, and its lowest point is at **elevation 0.83**, just above the rigid base. Of
the 39.30 m of surface, 20.02 m lies in the lowest clay, and the strength mobilized
along that stretch averages 22.88 kPa.

<!-- test: file=../lem/files/xslope_low_clay.xlsx, type=circular_search, method=bishop, num_slices=50, expected_fs=1.142, tolerance=0.005 -->

### Replacing the profile with a constant strength {#flatten-the-profile}

The search stopped short of the base because, going deeper, every meter adds
driving weight but also 3.75 kPa of strength. Now replace the profile with a
constant strength: open **Materials**, select the third row, and change
**Model (option)** from `cp` to `mc` with the layer's average strength, a typical
single value:

| option | c | φ |
| --- | :---: | :---: |
| mc | 22.5 | 0 |

The plot flattens to a horizontal line:

![The constant-strength material](images/lem07_studio_low_materials_const.png)

Click **OK** and run the same Bishop auto search at 50 slices:

![Bishop on a constant undrained strength](images/lem07_low_const.png){width=1000}

**FS = 1.084**, and the critical circle now sits **tangent to elevation 0**, on
the rigid base. It is 41.89 m long against 39.30 m, and 23.13 m of it runs through
the lowest clay. With a constant strength nothing holds the surface up, so the
search takes the deepest circle the model allows.

<!-- test: file=../lem/files/xslope_low_clay.xlsx, type=circular_search, method=bishop, num_slices=50, mat3_option=mc, mat3_c=22.5, expected_fs=1.084, tolerance=0.005 -->

The drop isn't only from a low constant. The same edit at four constants:

| Lower-layer strength | s<sub>u</sub> (kPa) | Bishop FS | Tangent elevation |
| --- | :---: | :---: | :---: |
| Constant, layer top | 15.00 | 0.880 | 0.00 |
| Constant, layer average | 22.50 | 1.084 | 0.00 |
| Constant, mobilized average | 22.88 | 1.094 | 0.00 |
| Growing 15 → 30 (`cp`) | — | **1.142** | **0.83** |

The third row is the fairest: 22.88 kPa is the strength the `cp` profile mobilized
along its own critical surface. As a constant it still gives only 1.094, because
the surface drops to the base, lengthens by 2.6 m, and picks up 659 kN/m more
soil. The strength profile decides which surface is critical. A constant from the
top of the layer gives 0.880 and one from the bottom gives 1.280: 45% apart, from
the modeling choice alone.

---

## Part C — Strength from the effective stress {#part-c-strength-from-the-effective-stress}

In Part B, the lower clay's strength depends only on elevation: at elevation 2 it
is the same under the crest as in front of the toe, as it was before the slope was
built. Once the clay has consolidated under the slope's weight, its undrained
strength depends on the **vertical effective stress**, σ′<sub>v</sub>, instead, and
the clay under the crest, with more soil above it, is stronger. The `ratio` option
models this as s<sub>u</sub> = max(c, r·σ′<sub>v</sub>), where r is the
**strength ratio** and c a minimum strength.

### Entering both clays as ratios

Open [xslope_low_clay.xlsx](../lem/files/xslope_low_clay.xlsx) again, so the
lower clay is back to its `cp` profile. Open **Materials**, set the **Show
parameters for:** toggles to **LEM** alone, switch to **List view**, and select the
third row, **Lower Soil**. Change **Model (option)** to `ratio` and enter these values:

| option | c | φ | c/p |
| --- | :---: | :---: | :---: |
| ratio | 15 | 0 | 0.1875 |

For `ratio`, **c/p** holds the ratio r and **c** the minimum strength; φ is not
read. The plot shows the strength holding at 15 kPa until σ′<sub>v</sub> reaches
80 kPa, then growing in proportion:

![The lower clay as a strength ratio](images/lem07_studio_low_materials_ratio.png)

Now select the second row, **Middle Soil**, and make the same edit.

### Comparing the ratio with Part B's strengths

These values give exactly Part B's strengths in front of the toe. With no water
and every soil at 20 kN/m³, σ′<sub>v</sub> is 20 kN/m³ times the depth of soil above
a point. The ground is at elevation 8 in front of the toe and 16 under the crest:

| Point | Soil above it | σ′<sub>v</sub> (kPa) | Ratio strength (kPa) | Part B strength (kPa) |
| --- | :---: | :---: | :---: | :---: |
| In front of the toe, elevation 8: top of the middle clay | 0 m | 0 | 15 | 15 |
| In front of the toe, elevation 4: top of the lower clay | 4 m | 80 | 15 | 15 |
| In front of the toe, elevation 0: base of the lower clay | 8 m | 160 | 30 | 30 |
| Under the crest, elevation 8 | 8 m | 160 | 30 | 15 |
| Under the crest, elevation 4 | 12 m | 240 | 45 | 15 |
| Under the crest, elevation 0 | 16 m | 320 | 60 | 30 |

In front of the toe the two agree in both clays: 0.1875 is Part B's 3.75 kPa per
meter divided by 20 kN/m³. Under the crest, the extra 8 m of soil makes both clays
two to three times stronger.

### Searching with both clays as ratios

Click **OK** and run the same Bishop auto search at 50 slices:

![Bishop with both clays as strength ratios](images/lem07_low_ratio_both.png){width=1000}

**FS = 1.613**, up from 1.142 in Part B. The critical circle is about as deep and
long as Part B's: its lowest point is at elevation 1.06, against 0.83, and it is
38.56 m long, against 39.30 m. What changed is the strength along it: 19.11 m runs
through the lower clay, where the strength averages 34.18 kPa, against 22.88 kPa
along Part B's circle.

<!-- test: file=../lem/files/xslope_low_clay.xlsx, type=circular_search, method=bishop, num_slices=50, mat2_option=ratio, mat2_c=15, mat2_cp=0.1875, mat3_option=ratio, mat3_c=15, mat3_cp=0.1875, expected_fs=1.613, tolerance=0.005, benchmark=LEM-7-ratio-both -->

### Choosing between the profile and the ratio

| Clays | Bishop FS | Lowest point of the circle, elevation (m) |
| --- | :---: | :---: |
| Part B: lower clay `cp`, middle clay constant | 1.142 | 0.83 |
| Part C: both clays as ratios | 1.613 | 1.06 |

The two models agree in front of the toe and differ under the slope, so the choice
turns on one question: has the clay consolidated under the slope's weight? An
embankment loads soft clay faster than it drains, so at the end of construction
the clay has Part B's strength, and FS = 1.142. As it consolidates, its strength
rises toward the ratio's, and the factor of safety toward 1.613. The end of
construction is the critical time, which is why some embankments are built in
stages. Use the ratio only for a clay that has consolidated under the slope.

---

## Conclusion

This tutorial covered:

- The `pow` strength option — a curved envelope from four coefficients, drawn
  live in the materials editor.
- A curved fit against a straight line through the same triaxial data: the
  linear fit extrapolates cohesion the tests never measured, and on shallow
  surfaces it can overstate the answer badly.
- The `cp` option for an undrained strength that grows with depth.
- The `ratio` option for an undrained strength tied to the vertical effective
  stress. It agrees with `cp` under level ground and is stronger under a slope,
  and it applies once the clay has consolidated under the slope's weight.
- Replacing a strength profile with a constant changes the surface the search
  selects, not just the number it reports.

**Where to go next:** the [tutorials index](index.md) lists the series.
In [LEM-4](lem04_water_in_the_slope.md) we cover the other input that changes
the strength on a slice base — the pore pressure that turns total stress into
effective — and the [Limit Equilibrium Method overview](../lem/overview.md)
gives each strength option's equation.
In [LEM-13](lem13_rock_slope.md) we take the third nonlinear option, the `hb`
Hoek-Brown envelope for rock, through both engines.
