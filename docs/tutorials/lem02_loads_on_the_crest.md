---
title: "Tutorial LEM-2 — Loads on the Crest"
description: "Put a surcharge on the crest of a slope in XSLOPE — as a distributed load, as a line load, pushed normal to the surface or straight down — and solve for the cohesion that would carry it at a target factor of safety."
---

# Tutorial LEM-2 — Loads on the Crest

A stockpile is going on the crest of the embankment from
[Tutorial LEM-1](lem01_simple_embankment.md): 750 psf over a 10 ft strip, set back
5 ft from the top of the face. The slope, the soil and the rigid base are
unchanged — the load is the only new input.

![The embankment carrying the crest surcharge](images/lem02_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~25 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to apply loads to a slope model: how to enter
distributed and line loads and set their direction, how each load moves the factor of safety and the critical surface, and how
to sweep strength against a target factor of safety.
</div>
<p><span class="tg-pill">distributed loads</span><span class="tg-pill">line loads</span><span class="tg-pill">load direction</span><span class="tg-pill">design mode</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_crest_surcharge.xlsx](../lem/files/xslope_crest_surcharge.xlsx) — the LEM-1 embankment with the surcharge added</div>
</div>

---

## The problem

We start from the embankment of [Tutorial LEM-1](lem01_simple_embankment.md).
Open your model from that tutorial in Studio, or open its completed file,
[xslope_simple_embankment.xlsx](../lem/files/xslope_simple_embankment.xlsx).
Nothing in it changes here:

| | |
| --- | --- |
| **Material** | one Mohr-Coulomb soil, γ = 125 pcf, c = 500 psf, φ = 0 |
| **Geometry** | a 20 ft embankment, 1:1 face, level crest, rigid base at y = 0 |
| **Failure surface** | one starting circle, center (10, 40), tangent to the base |

The surcharge is a **distributed load**: an intensity in force per unit area,
applied along a line of points on the ground surface, per unit width of slope.
Two points define the load here, because the intensity is uniform between
them:

| X (ft) | Y (ft) | Normal (psf) |
| :---: | :---: | :---: |
| 25 | 20 | 750 |
| 35 | 20 | 750 |

Between x = 25 and x = 35 the ground carries 750 psf; outside that strip it
carries nothing. **A distributed load stops where its points stop** — the
intensity is not spread over the rest of the crest, and it is not tapered at the
ends unless you enter a point saying so.

---

## Adding the load

Click **Distributed loads** in the **Inputs** tree. The editor has two tabs. An
ordinary analysis uses **Set 1**. **Set 2 (rapid drawdown)** is for the second
stage of a rapid drawdown, and stays empty here.

You can type or paste a load's points into the table, or click them on the
ground in the preview. We draw this one:

1. Under **Snap** on the preview's toolbar, tick **Grid** and set the step beside
   it to `5`.
2. Click **Add load**.
3. Click the crest at x = 25 and again at x = 35. Each click lands on the ground
   surface.
4. Press `Enter` to finish the load.
5. A new load's points start at a stress of 0. Type `750` in the **Normal**
   column for both points.
6. Leave **Direction** at **Normal**. On the level crest it gives the same
   force as **Vertical**. On a slope face they differ: use **Vertical** for a
   weight such as a stockpile, and **Normal** for a pressure such as water.

Here is the editor with the load drawn and its stress entered. The table matches
the one above:

![The distributed-loads editor holding the surcharge](images/lem02_studio_dloads.png)

Click **OK**. The canvas shows the load standing on the crest:

![The finished model](images/lem02_inputs.png){width=1000}

## Running the analysis

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the loaded model](images/lem02_studio_run_lem.png)


---

## Exploring the results

### The effect of the surcharge {#what-the-surcharge-did}

The solution plot draws the critical circle the search settled on, with the base
stresses under it and the surcharge standing on the crest:

![Spencer on the loaded model](images/lem02_solution_load.png){width=1000}

**FS = 0.919.** The unloaded slope stood at 1.282; 750 psf over 10 ft of crest
takes 28% off it and puts the embankment below 1. The drop is large for a
small-looking load because the critical surface moved to the loaded strip, as the
figure and the table below show.

| | unloaded | with the surcharge |
| --- | :---: | :---: |
| Factor of safety (Spencer) | 1.282 | 0.919 |
| Circle radius (ft) | 40.0 | 33.8 |
| Surface exits the crest at x = | 44.6 | 35.0 |
| Length of the surface (ft) | 50.9 | 42.8 |
| Weight of the sliding mass (lb/ft) | 60,984 | 40,923 |

The critical circle is *smaller* than the unloaded one and reaches a third less
soil, yet it is the more critical of the two. It exits the crest at x = 35.0 —
the far edge of the loaded strip, to the inch. The search settled on the surface
that carries the entire surcharge and no soil beyond it, because past x = 35
every extra foot of arc adds strength without adding load: with φ = 0 the
resistance is c times the length of the surface, and this one is 8 ft shorter
than the unloaded critical surface while carrying 7500 lb/ft more force.

### The warnings from Tutorial LEM-1 {#the-warnings-lem-1-left-behind}

The uncracked embankment in LEM-1 could not be solved cleanly: Spencer and Bishop
disagreed (1.282 against 1.215) because the crest slices were being asked to
carry tension, and 49 of Spencer's 173 trial circles admitted no solution at
all. Now run the loaded model with Bishop, the Ordinary Method of Slices (OMS)
and Morgenstern-Price. For each:

1. Click **Run → Run LEM…**.
2. Set **Method** and leave **Analysis** on `Auto search`.
3. Click **Run**.

All three return **0.919 on the same circle** as Spencer.

The surcharge presses down on the crest, against that tension, and the change
shows up in the forces between the slices. On the critical surface in LEM-1
Spencer's most tensile interslice force was −3266 lb/ft against a largest
compression of 5671 — 58% of it. Under the surcharge it is −836 lb/ft against
6222, or 13%. The interslice tension warning therefore remains, smaller: the
crest of a φ = 0 slope is prone to tension.

### Finding the cohesion for a target factor of safety {#what-strength-would-carry-it}

The model with the surcharge is not supportable: its factor of safety, 0.919, is
below 1. The next question is what strength would raise the factor of safety
to the value required, and a parametric sweep answers it.

**Design mode** varies one input across a range, solves the model at every step,
and reports the value where the answer crosses a target. Here we ask it what
cohesion would hold FS = 1.5 under the surcharge.

Click **Run → Parametric…**:

![The Parametric dialog set up for the design sweep](images/lem02_studio_parametric.png)

1. **Mode** = `Design (FS target)`.
2. Under **Parameter**, **Material** = `soil` and **Property** = `c`. The
   **Sweeping** line echoes back what that resolves to, `mat:soil:c`.
3. **From** `500`, **To** `1200`, **Steps** `8`, **Target FS** `1.5`.
4. Leave **Re-search the critical surface at each step** ticked, so each step
   finds its own critical circle.
5. **Run**.

![The design sweep](images/lem02_design.png){width=700}

**c = 816.5 psf.** The soil would need 63% more cohesion to carry this stockpile
at a factor of safety of 1.5. The line is straight because, with φ = 0, the same
circle is critical at every step, so the factor of safety rises in proportion
to c.

The same sweep works on any other input, such as the unit weight. Flattening
the face or moving the stockpile back from the crest are other ways to reach
the target.

### The same force as a line load

A **line load** is a concentrated force per unit width, acting at one point on
the ground surface: a footing, or the weight of a wall facing. The surcharge
above amounts to 750 psf × 10 ft = **7500 lb/ft**. Now we put all of it on the
single point at the middle of the strip:

| Label | x (ft) | y (ft) | P (lb/ft) | Angle (deg) |
| --- | :---: | :---: | :---: | :---: |
| footing | 30 | 20 | 7500 | -90 |

1. Click **Distributed loads** in the **Inputs** tree, select the load in the
   list, click **Remove load**, and click **OK**.
2. Click **Line loads**, tick **Grid** at step `5`, and click **Add load**.
3. Click the crest at x = 30.
4. Type `footing` under **Label** and `7500` under **P**. The **Angle** is
   already `-90`.

Here is the line-loads editor with the load in place:

![The line-loads editor](images/lem02_studio_lloads.png)

**Angle is measured from horizontal**, and −90 is straight down: the default,
and the only value a dead weight ever needs. `P` is a
magnitude and must be positive; the direction lives entirely in the angle.

Click **OK** and run the Spencer search again:

![Spencer with the line load](images/lem02_solution_lload.png){width=1000}

**FS = 0.855**, against 0.919 for the same total force spread over the strip. The
concentrated form is the more severe of the two, and the reason is the same one
as before: the critical surface stops where the load stops. It exits the crest at
x = 30.1 — just past the load point — where the spread version had to run out to
x = 35 to collect the last of the strip. That is 3.7 ft less arc, and with φ = 0
the resistance is c times the arc length: 19,564 lb/ft against 21,419. The two loads
have the same resultant, and the concentrated one lets the slope fail on a
shorter surface.

---

## Conclusion

This tutorial covered:

- Distributed loads along the ground surface and line loads at a point, each
  with a direction.
- Loads reshape the critical surface, so every load case gets its own search.
- Design mode: sweeping one input to find the value that meets a target factor
  of safety, re-searching the surface at every step.

**Where to go next:** [Tutorial LEM-3](lem03_layered_slope.md) gives the ground
under the slope a second material.
[Design Mode](../parametric/design.md) and
[Back-Analysis](../parametric/back_analysis.md) carry the sweep above further —
every parameter it can vary, and what a sweep that never reaches its target
reports instead.

---

## Factor of safety by method

The table gives each method's own search on the model with the crest surcharge:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.919 | 0.919 | 0.951 | 0.954 | 0.940 | 0.919 | 0.919 |

<!-- test: file=../lem/files/xslope_crest_surcharge.xlsx, type=circular_search, num_slices=40, fs_oms=0.919, fs_bishop=0.919, fs_janbu=0.951, fs_corps=0.954, fs_lowe=0.940, fs_spencer=0.919, fs_mprice=0.919 -->
<!-- test: file=../lem/files/xslope_simple_embankment_mods.xlsx, type=circular_search, num_slices=40, fs_oms=0.986, fs_bishop=0.986, fs_janbu=0.969, fs_corps=1.050, fs_lowe=1.040, fs_spencer=0.986, fs_mprice=0.986 -->

The Ordinary Method of Slices (OMS), Bishop, Spencer and Morgenstern-Price all
give 0.919. The three force-equilibrium procedures come out 2.3 to 3.9% higher:
Lowe & Karafiath at 0.940, Janbu at 0.951 and the Corps of Engineers at 0.954.
All seven put the loaded slope below 1.
