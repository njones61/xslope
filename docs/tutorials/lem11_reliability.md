---
title: "Tutorial LEM-11 — Reliability"
description: "A submerged clay slope in XSLOPE whose factor of safety is 1.359 and whose probability of failure is 17%: the standard-deviation columns, the Taylor series and Monte Carlo run on the same model, and the effect of halving one σ."
---

# Tutorial LEM-11 — Reliability

Every tutorial before this one ends in a single number: enter the best
estimate of each soil property and a deterministic analysis returns one factor
of safety. A stochastic analysis starts from **more** data, not less. A site
investigation yields more than a best estimate of each property: the tests
scatter, and the width of that scatter says how well the property is known.
Nor does the scatter have to be measured on site — typical uncertainties for
the properties of each soil type are well documented
([Parameter Uncertainty](../reliability/index.md#parameter-uncertainty)
tabulates them), so a defensible standard deviation can be assigned from
published values without a large testing program. Entering a standard deviation
beside each value brings that second piece of information into the analysis, and
the result is a distribution of factors of safety, summarized by a **probability of failure** and a
**reliability index** rather than by one number.
[Reliability Analysis](../reliability/index.md) gives the theory behind both.

A probability is also the more meaningful number to act on. In design and
retrofitting, "FS = 1.35" says nothing about how likely the slope is to fail
or how much a proposed fix reduces that likelihood — one slope at 1.35 can be far riskier than
another at the same value — while "one chance in six, and the retrofit takes
it to one in a hundred" is a statement a decision can rest on, and one that
can be weighed against cost and consequence.

The slope on this page — 30 ft of undrained clay standing under 40 ft of water —
makes the difference concrete. The deterministic answer is FS = 1.359; the
stochastic answer is that the slope has roughly one chance in six of failing.
The factor of safety does not change; the reliability analysis adds a measure of
how well it is known.

![A submerged 30 ft slope with uncertain unit weight and cohesion](images/lem11_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Open &amp; run</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to run a reliability analysis: what the
standard-deviation columns mean, how to estimate the reliability index and
probability of failure by the Taylor series and by Monte Carlo, and how to find
which uncertainty drives the answer.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">undrained strength</span><span class="tg-pill">distributed load</span><span class="tg-pill">standard deviations</span><span class="tg-pill">Taylor series (TSPM)</span><span class="tg-pill">Monte Carlo</span><span class="tg-pill">variance Pareto</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_reliability.xlsx](../lem/files/xslope_reliability.xlsx)</div>
</div>

---

## The slope

One soil: an undrained clay, γ = 120 pcf, c = 400 psf, φ = 0, over a rigid base
20 ft below the toe. The face rises 30 ft at 1.5:1, and the whole section is
under water to elevation 40. The water is a flat piezometric line, and the
model's **Water loads** option, `auto`, turns the standing water into surface
loads. The clay's **u** is `none`: a total-stress φ = 0 analysis uses no pore
pressures.

The reliability analysis needs two more numbers: a standard deviation of 8 pcf on
the unit weight and 100 psf on the cohesion.

### Opening the model

Download [xslope_reliability.xlsx](../lem/files/xslope_reliability.xlsx) and open
it in Studio. The Inputs plot draws the section, the starting circle, the water
line, and the water loads it derives, in water blue:

![The loaded model](images/lem11_inputs.png){width=1000}

The arrows are longest on the flat, where the water is 40 ft deep and presses
2496 psf, and shortest over the crest, where 10 ft of water presses 624 psf.

### The standard deviations

Open **Materials**, switch to **List view**, and under **Show parameters for:**
tick **LEM** and **Reliability**. **Reliability** puts a **± σ** box beside every
parameter that can have a standard deviation:

![The clay with its standard deviations](images/lem11_studio_materials.png)

The clay reads **γ** = `120` **± σ** `8` and **c** = `400` **± σ** `100`. A
blank or zero σ means the value is known exactly and is not varied. As fractions
of their values, the **coefficients of variation** are 6.7% for the unit weight
and 25% for the cohesion, both inside the published ranges
([Reliability Analysis](../reliability/index.md#parameter-uncertainty)).

---

## The deterministic run

We start with the ordinary deterministic answer. Click **Run LEM…** and choose
**Method** = `Spencer` and **Analysis** = `Auto search`, with the slice count
left at 40:

![The Run LEM dialog on the loaded model](images/lem11_studio_run_lem.png)

Click **Run**. The circle in the file already reaches the rigid base at
elevation −20, and solved on its own it gives 1.369, so the search cannot take it
any deeper. It moves the circle in instead — radius 80 ft to 68.00,
failure surface 152.73 ft to 142.12, factor of safety 1.369 to 1.359:

![Spencer on the most-likely values](images/lem11_solution.png){width=1000}

**FS = 1.359**, on a circle centered at (22.50, 48.00), still tangent to the
rigid base, carrying 370,449 lb/ft of clay. The rest of this page measures how
reliable that number is.

<!-- test: file=../lem/files/xslope_reliability.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.359, tolerance=0.005 -->
<!-- test: file=../lem/files/xslope_reliability.xlsx, type=single_circle, circle_index=0, method=spencer, num_slices=40, expected_fs=1.369, tolerance=0.005 -->
<!-- test: file=../lem/files/xslope_prob_submerged_KEY.xlsx, type=reliability, method=spencer, expected_beta=0.949, tolerance=0.03 -->
<!-- test: file=../lem/files/xslope_prob_submerged_KEY.xlsx, type=reliability_mc, method=spencer, search=true, n_samples=10000, converge_rel=0.10, expected_beta=0.992, tolerance=0.02, expected_pf=0.162, pf_tol=0.02 -->
<!-- test: file=../lem/files/xslope_prob_submerged_KEY.xlsx, type=reliability_rs, method=spencer, search=true, n_surrogate=10000000, expected_beta=1.010, tolerance=0.01, expected_pf=0.1630, pf_tol=0.005 -->

---

## The Taylor series

The **Taylor Series Probability Method** (TSPM) is the most widely used method in
geotechnical reliability. It solves the model at the most-likely values (MLV) and
again with each uncertain parameter moved one standard deviation up and down:
1 + 2N solves, five here. From them it returns the **reliability index β**, the
number of standard deviations the factor of safety sits above failure, and the
probability of failure. It assumes the factor of safety changes in a straight
line with each parameter and assumes the shape of its distribution; Monte Carlo,
below, makes neither assumption.

Click **Run → Reliability…**, and leave **Method** on `Taylor series (TSPM)`,
with **LEM method** = `Spencer` and 40 slices:

![The Reliability dialog on the Taylor series](images/lem11_studio_reliability_taylor.png)

Leave **Search for the critical surface at each solve (MLV and MLV ± σ)**
ticked, so each of the five solves finds its own critical surface. **Standard
deviations in this file** lists what the run will vary.

Click **Run**. The result view shows the reliability statistics in its title
over the surface they were computed on:

![The Taylor-series result](images/lem11_taylor.png){width=1000}

The per-parameter table is written to the Log pane:

| Parameter | MLV | σ | MLV+σ | MLV−σ | F⁺ | F⁻ | ΔF |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Mat 1 gamma | 120 | 8 | 128 | 112 | 1.193 | 1.578 | 0.385 |
| Mat 1 c | 400 | 100 | 500 | 300 | 1.699 | 1.019 | 0.680 |

Each row is one ±σ pair: **F⁺** is the factor of safety with that parameter at
MLV + σ, **F⁻** at MLV − σ, and **ΔF** the swing between them. Heavier clay drives
harder, so the unit weight's **F⁺ is the lower** of its pair. The variance is
σ<sub>F</sub>² = Σ(ΔF/2)², which gives **σ<sub>F</sub> = 0.391** and
**COV<sub>F</sub> = 0.287**. From these comes the lognormal reliability index
**β<sub>LN</sub> = 0.949**, a **reliability of 82.86%** and a **probability of
failure of 17.14%**. The normal index,
β<sub>N</sub> = (F<sub>MLV</sub> − 1)/σ<sub>F</sub> = **0.920**, gives a
probability of failure of **17.89%**; the run summary shows both.

The legend names F⁺ and F⁻ surfaces you can't see: all five searches returned the
same circle, so they lie under the F<sub>MLV</sub> surface. On a single φ = 0 clay,
scaling the strength or the weight doesn't move the critical circle. On a layered
slope the perturbed surfaces separate.

---

## Monte Carlo

Monte Carlo samples instead of approximating. It draws a value for each uncertain
parameter from its distribution, solves that version of the slope, and repeats,
ten thousand times. Each realization is an equally likely version of the slope,
and the probability of failure is the fraction that come back below FS = 1,
counted directly. The search runs once, at the most-likely values, and every
realization is solved on that surface.

Open **Reliability…** again and change **Method** to `Monte Carlo`. The
controls below the surface options become active:

![The Reliability dialog on Monte Carlo](images/lem11_studio_reliability_mc.png)

The controls:

- **MC samples** `10000` is the number of realizations. Here about one in six
  fails, so 10,000 resolve P<sub>f</sub> to well under a percentage point; a rarer
  failure needs more.
- **MC seed** `20240117` starts the random numbers, so the same file gives the
  same realizations every time.
- **MC distribution** `Normal` is the shape each σ describes. `Lognormal` can
  never go negative, for a σ large enough to matter.
- **MC sampling** `Latin hypercube` spreads the draws evenly over each
  distribution, so results repeat more closely than purely random draws
  ([Monte Carlo](../reliability/monte_carlo.md)).
- **Stop when P_f converges** ends the run once P<sub>f</sub> is known to a stated
  tolerance. Leave it unticked here.

Click **Run**. The run takes about 25 seconds, against about 15 for the Taylor series' five
searches. The result is the histogram of all ten thousand factors of safety:

![The Monte Carlo FS histogram](images/lem11_mc.png){width=1000}

**Mean FS = 1.386, σ<sub>F</sub> = 0.404**, and the shaded region left of FS = 1
holds **1,613 of the 10,000 realizations — P<sub>f</sub> = 16.13%**, counted
directly. β<sub>normal</sub> = (F̄ − 1)/σ<sub>F</sub> = **0.956**, and the lognormal
β<sub>LN</sub> = **1.001** computed from the same moments the Taylor series uses.

17.14% from five solves, 16.13% from ten thousand: the two agree to about a
percentage point, which is the usual result
([when they part company](../reliability/index.md#when-to-use-monte-carlo-versus-the-taylor-series)).

The means differ: 1.359 at the mean inputs, 1.386 as the mean of the factors of
safety. They differ when F doesn't change in a straight line with a parameter. The
cohesion's F⁺ and F⁻ average to 1.359 exactly, because with φ = 0 the factor of
safety is a straight line in c. The unit weight's pair averages **+0.0267 above**
F<sub>MLV</sub>, and the Monte Carlo mean sits **+0.0274 above** it: the bend in
the γ response accounts for the whole gap.

### Trying random sampling

Set **MC sampling** to `Random` and **Run** again. The result is
**P<sub>f</sub> = 16.43%**, inside the ±0.7-point band 10,000 realizations
resolve. Latin hypercube lands closer to the same place from run to run. Before
going on, set **MC sampling** back to `Latin hypercube`.

---

## The response surface

Monte Carlo's answer still has sampling error, about ±0.7 percentage points here.
The response surface removes it. It solves the real model at a handful of
chosen points, fits a smooth formula through the answers, and runs ten million
realizations on the formula. Most of its real solves go to checking that the
formula reproduces the model.

Open **Reliability…** once more and set **Method** to
`Response surface (RS)`; the sample count and convergence stop gray out, because realizations
on the formula are nearly free:

![The Reliability dialog on the response surface](images/lem11_studio_reliability_rs.png)

Click **Run**. The engine solves the real model 9 times to fit the formula, then
700 more times to check the fit: 500 solves spread across the inputs and 200
concentrated where the formula predicts failure:

![The response-surface FS histogram](images/lem11_rs.png){width=1000}

**P<sub>f</sub> = 16.3%** and **β<sub>LN</sub> = 1.010**, beside Monte Carlo's
16.13% and 1.001. Across the 500 checking solves, the formula reproduced the real
factor of safety with a typical error of 0.018 (R² = 0.998), and none landed on
the other side of FS = 1 from the formula's prediction
([response surface](../reliability/monte_carlo.md#sampling-a-fitted-response-surface)).

---

## Reading β against P<sub>f</sub>

β and P<sub>f</sub> are two forms of one result: P<sub>f</sub> = Φ(−β)
([Reliability Analysis](../reliability/index.md#reliability-equation)):

| Estimator | F | σ<sub>F</sub> | β | P<sub>f</sub> |
| --- | :---: | :---: | :---: | :---: |
| Taylor series (TSPM) | 1.359 | 0.391 | 0.949 (lognormal) | 17.14% |
| Monte Carlo, 10,000 samples (Latin hypercube) | 1.386 | 0.404 | 1.001 (lognormal) | 16.13% (counted) |
| Monte Carlo, 10,000 samples (random) | 1.386 | 0.410 | 0.982 (lognormal) | 16.43% (counted) |
| Response surface, 10⁷ formula realizations | 1.387 | 0.401 | 1.010 (lognormal) | 16.30% (counted on the formula) |

P<sub>f</sub> is the one that communicates: a one-in-six chance of failure means
something to a client; β is what design manuals set targets with. They don't
move at the same rate: β = 0.949 is P<sub>f</sub> = 17.1%, β = 2 is 2.3%, and
β = 3 is 0.13%.

A small P<sub>f</sub> is hard to count: at 0.05%, 10,000 realizations catch about
five failures. That is the case the response surface is for.

---

## Which uncertainty to reduce

The spread σ<sub>F</sub> = 0.391 comes from two sources, and the split shows
which one further testing should target. Click **Run → Parametric…**, leave
**Method** on `Spencer`, and set **Plot type** to `Variance Pareto (σ)`:

![The Parametric dialog set to the variance Pareto](images/lem11_studio_parametric_variance.png)

Click **Run**. The bars are the two parameters, tallest first:

![Each parameter's share of the factor-of-safety variance](images/lem11_variance.png){width=800}

Each bar is the parameter's (ΔF/2)² as a share of σ<sub>F</sub>²: the cohesion
accounts for **75.7%** of the variance and the unit weight **24.3%**. Cohesion
dominates because its uncertainty is wide, not because the slope is more
sensitive to it: per percent of change, the factor of safety is twice as
sensitive to the unit weight.

Monte Carlo can rank the parameters too. Open **Run → Parametric…** again, set
**Plot type** to `Monte Carlo rank correlation (σ)` and **MC samples** to
`10000`, and click **Run**:

![The Monte Carlo rank-correlation bars](images/lem11_rank.png){width=800}

Cohesion comes in at +0.86 and unit weight at −0.46. The signs show which way
each pushes: stronger clay, safer slope; heavier clay, less safe, since weight
drives the slide and adds nothing to a φ = 0 clay's strength.

Three quarters of the uncertainty traces to σ(c), which is often one of the least
certain numbers in the model. So we test how much the answer depends on it.

### Halving σ(c)

Open **Materials**, select the clay, and change the **± σ** beside **c** from
`100` to `50`. In the table view the first two cells then read:

| σ(γ) | σ(c) |
| :---: | :---: |
| 8 | 50 |

![The clay with its cohesion σ halved](images/lem11_studio_materials_edit.png)

Click **OK** and run **Reliability…** again on the Taylor series, then a second
time on Monte Carlo, with everything else as before:

![The Monte Carlo histogram after the edit](images/lem11_mc_tightened.png){width=1000}

The histogram narrows. Beside the run before it:

| Run | F | σ<sub>F</sub> | β<sub>LN</sub> | P<sub>f</sub> |
| --- | :---: | :---: | :---: | :---: |
| TSPM, σ(c) = 100 | 1.359 | 0.391 | 0.949 | 17.14% |
| TSPM, σ(c) = 50 | 1.359 | 0.257 | 1.545 | 6.12% |
| Monte Carlo, σ(c) = 100 | 1.386 | 0.404 | 1.001 | 16.13% |
| Monte Carlo, σ(c) = 50 | 1.387 | 0.269 | 1.607 | 4.80% |

**The factor of safety is unchanged at 1.359**, but the probability of failure
fell from about one in six to about one in twenty, and the failed count in the
Monte Carlo campaign fell from 1,613 realizations to 480. The σ estimates deserve
the same care as the strengths; when one is uncertain, run a second plausible
value.

The unit weight's ΔF is unchanged, but it now makes up 56% of the smaller variance
instead of 24%. The ranking has flipped, so re-run the Pareto after any σ
changes.

---

## When to use which

All three engines read the same σ columns and none needs an input the others do
not, so the choice is about cost and about what is being asked.

| Engine | Real solves here | What it returns | What it assumes |
| --- | :---: | --- | --- |
| Taylor series | 5 | β and P<sub>f</sub>, normal and lognormal, the per-parameter table | F changes in a straight line near the means |
| Monte Carlo | 2,000–10,000 | the whole distribution; P<sub>f</sub> *counted* | only the input distributions |
| Response surface | ~710 | MC-grade statistics with sampling error removed | F fits a curved formula — an assumption it checks |

- **The Taylor series** is the quick first look: five solves, and it drives the
  variance Pareto.
- **Monte Carlo** is the reference answer. It assumes nothing about the
  distribution of the factor of safety, so use it when the straight-line
  assumption fails, as for a σ so large that the mean minus σ isn't physical
  ([VP34](../verification/rocscience.md#vp34)), or when the other two disagree.
- **The response surface** is for probabilities too small to count, when its
  self-checks pass. It refuses a model it can't fit, as on VP34. Quote its
  P<sub>f</sub> with the fit-quality numbers it prints.

Start with the Taylor series, decide with Monte Carlo, and bring in the response
surface when failures are too rare to count. No engine randomizes the failure
surface: the Taylor series searches at each solve, and the sampling engines hold
the surface found at the most-likely values.

---

## Conclusion

This tutorial covered:

- The **± σ** boxes a reliability run reads.
- The Taylor series: a probability of failure from five solves.
- Monte Carlo on the same surface, agreeing to about a percentage point.
- The variance Pareto, and the effect of halving the σ that drives the spread.
- When to use each of the three engines.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Reliability Analysis](../reliability/index.md) gives the theory and the equation
each index is built from, the [Taylor Series](../reliability/taylor.md) and
[Monte Carlo](../reliability/monte_carlo.md) pages document the two engines, and
[Reliability Analysis (FEM)](../reliability/fem.md) runs the same Taylor series
with a strength-reduction factor of safety in place of a limit-equilibrium
search.
