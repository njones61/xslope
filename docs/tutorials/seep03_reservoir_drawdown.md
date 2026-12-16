---
title: "Tutorial SEEP-3 — Transient Seepage: Reservoir Drawdown"
description: "Model a reservoir drawn down through a cored earth dam in XSLOPE — the storage properties that let soil give water up as the head falls, a steady solution used as the initial condition, a time series driving the upstream boundary, and the frames, head histories and mass balance a transient solution is read from."
---

# Tutorial SEEP-3 — Transient Seepage: Reservoir Drawdown

Here we work a **transient** seepage problem — one where the boundary conditions
change with time and the solution changes with them — and see what such an
analysis adds to a steady one. Two of the additions are things the modeler
supplies: the **storage properties** that decide how much water a soil gives up
as the head in it falls, and the **schedule** that states when the boundary moves
and which instants get saved. A third is computed rather than entered — the
**initial condition** the transient run starts from. The answer is a sequence of
solutions rather than one, and the last sections show how to read it: as
frames on a play bar, as a head history at a point, and as a water budget
comparing the water crossing the boundary with the water leaving storage.

The example is a small earth dam on rock, 22 m tall and 110 m long, with a
granular shell and a clay core, holding a reservoir at elevation 18 m, which is
then lowered to equal the tailwater elevation over 45 days. It suits these
topics because the two zones drain at very different rates: the
shell follows the pool down, the core does not, and the head left inside the core
after the drawdown ends is what a rapid-drawdown stability check has to account
for.

![The dam, its two zones, and the properties that make them behave differently](images/seep03_problem_sketch.png){width=1000}

In [Tutorial SEEP-2](seep02_johnson_dam.md) we built a zoned dam from nothing and
solved the steady unconfined flow through it, and we do not repeat that work
here. We start from a **starter file** that already contains the geometry, the
two zones and the material properties, so the build on this page is only the
part that is new — the boundary set, and then the transient schedule that drives
it. (To skip the construction and go straight to the analysis, download the
completed file below and pick the page back up at
[Building the mesh](#building-the-mesh).)

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Seepage</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model transient seepage: what storage properties
the materials need, how to define time-varying boundary conditions with a time
series, how to run a transient simulation, and how to read the results — frames,
head histories, and the mass balance.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">transient seepage</span><span class="tg-pill">specific storage</span><span class="tg-pill">specific yield</span><span class="tg-pill">time series</span><span class="tg-pill">reservoir boundary</span><span class="tg-pill">initial condition</span><span class="tg-pill">saved frames</span><span class="tg-pill">head history</span><span class="tg-pill">mass balance</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_earth_dam_drawdown_start.xlsx](files/xslope_earth_dam_drawdown_start.xlsx),
the section, the two zones and their properties, with no boundary conditions and
no schedule; this is the file the build below starts from

**Completed model** — [xslope_earth_dam_drawdown.xlsx](files/xslope_earth_dam_drawdown.xlsx),
the same model with the boundary set and the schedule filled in; open it to skip
the construction and start at [Building the mesh](#building-the-mesh)
</div>
</div>

---

## The problem

The dam is 110 m long and 22 m tall, on rock at elevation 0, with both faces at
about 2.3:1. A clay **core** runs the full height to 4 m below the crest; the rest is
granular **shell**. The reservoir stands at elevation 18 and the tailwater at 2:

![The vertex coordinates of the section](../seep/images/earth_dam1_pts.png){width=650}

The pool is held at 18 for 2 days, drawn down to 2 over the next 45 days, and held
there for the rest of a 360-day run. Three breakpoints define that schedule:
(0, 18), (2, 18), and (47, 2).

![The pool schedule the reservoir boundary follows](images/seep03_schedule.png){width=1000}

---

## What a transient analysis adds

A transient analysis solves for the total head as it changes with time,
*h*(*x*, *y*, *t*). It needs two things a steady analysis
([SEEP-1](seep01_sheetpile.md), [SEEP-2](seep02_johnson_dam.md)) does not.

### The storage properties

When the boundary moves, the soil gives up or takes on water. Two material
properties say how much
([Storage properties](../seep/transient.md#storage)):

- **Specific storage, *S<sub>s</sub>*** (1/m): the water saturated soil releases per
  unit fall in head, through compression of the skeleton and the water. It acts
  below the phreatic surface.
- **Specific yield, *S<sub>y</sub>*** (dimensionless): the fraction of the soil that
  drains as the water table passes down through it. It is much larger, and acts
  where the water table is falling.

### The initial condition and the transient run

The run starts from a **steady solve at the t = 0 boundary values**
([initial conditions](../seep/transient.md#initial-conditions)), so we solve the
full-pool steady problem first. The solver then steps through time, choosing its
own step size, and keeps the **saved frames** whose times you set.

---

---

## Opening the starter file

Download [xslope_earth_dam_drawdown_start.xlsx](files/xslope_earth_dam_drawdown_start.xlsx),
open it with **File → Open…**, and switch the toolbar's **Mode** to **Seepage**. It
holds the section and the materials, but no boundary conditions or schedule. Its
**Units** are `SI` and its **Time** is `day`, so every time on the schedule is in
days.

Click **Materials** and tick **Seepage** alone under **Show parameters for:**. The
table shows the seepage columns, the rightmost of which need a scroll to the right to
reach:

| name | k1 (m/day) | k2 (m/day) | alpha | unsat | kr0 | h0 (m) | vg_a | vg_n | l | Ss (1/m) | Sy |
| --- | :---: | :---: | :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `shell` | 1.5 | 0.5 | 0 | `lf` | 0.01 | -0.3 | 0 | 0 | 0.5 | 0.0003 | 0.22 |
| `core` | 0.012 | 0.005 | 0 | `lf` | 0.01 | -0.3 | 0 | 0 | 0.5 | 0.003 | 0.03 |

Both zones are **anisotropic**, `k1` about three times `k2`, as compacted horizontal
lifts produce; with `alpha` blank, `k1` lies along x. The `unsat` columns are the
linear front of [SEEP-2](seep02_johnson_dam.md#the-three-unsaturated-models).

The last two columns are the storage properties: sand values for the shell and clay
values for the core, from the
[tables on the transient page](../seep/transient.md#storage). The clay is more
compressible, so its *S<sub>s</sub>* is larger, but it holds its water, so its
*S<sub>y</sub>* is far smaller.

That sets how fast each zone drains. A falling water table drains downward, at a
rate of about the vertical conductivity over *S<sub>y</sub>*: 0.5 / 0.22 = 2.3 m/day
for the shell, 0.005 / 0.03 = 0.17 m/day for the core. The pool falls 0.36 m/day.
The shell keeps up; the core can't.

Click **OK**.

---

## Building the boundary conditions

We first build and solve a **steady** model at full pool, then make it transient.
Click **Seep BC**. A boundary is drawn along the model's outline: click its two ends,
and the outline's corners between them are added; press `Enter` to finish. Or paste
its points into the blank row
([SEEP-2](seep02_johnson_dam.md#4-boundary-conditions) explains each type).

**Head 1 — the reservoir.** Click **Add boundary**, leave **Type:** at `head`, set
**Head value (m):** to `18`, click the heel at (0, 0) and then (42, 18), where the
pool meets the upstream face, and press `Enter`. Its points:

| x | y |
| :---: | :---: |
| 0 | 0 |
| 42 | 18 |

It becomes a `reservoir` boundary when the drawdown is added.

**Head 2 — the tailwater.** Click **Add boundary** again, leave **Type:** at
`head`, set **Head value (m):** to `2`, click (105, 2) and then the downstream toe at
(110, 0), and press `Enter`. Its points:

| x | y |
| :---: | :---: |
| 105 | 2 |
| 110 | 0 |

**Exit face.** Click **Add boundary**, set **Type:** to `exit face`, and draw it over
the whole downstream slope: click the crest corner at (59, 22) and then (105, 2), and
press `Enter`. Its points:

| x | y |
| :---: | :---: |
| 59 | 22 |
| 105 | 2 |

![The three boundaries on Set 1](images/seep03_studio_seep_bc.png)

Everything else is no-flow. **Set 2 (rapid drawdown)** stays empty. Click **OK**,
and save the model with **File → Save As**.

---

## Building the mesh

Click **Run → Build Mesh…**. Set **Element type** to **Linear triangles (tri3)**;
if a finite element stability analysis will use this solution, build
**Quadratic triangles (tri6)** instead. Leave **Auto-size from geometry** ticked,
and set **Size divisions** to `64`, so the size is the one the Log states when the
mesh is built, `Auto element size: 1.719 (slope width / 64 divisions)`.

Click **Build**. The mesh comes out at **614 nodes and 1,089 triangles**:

![The mesh, its two zones, and the boundary nodes](images/seep03_mesh.png){width=1000}

The blue squares are the **33 specified-head nodes** and the red circles the
**30 exit-face nodes**. Check that the markers trace the boundaries you entered.

---

## The steady solution at full pool

The full-pool steady state is where the transient run starts. Click
**Run → Run Seep…**, leave the defaults, and click **Run**. (On the completed
download, choose **Run type** = **Steady**; the answer is the same.)

The Log pane opens with the path the solver took. The head and the tail of it:

```text
Solving UNCONFINED seep problem...
Number of fixed-head nodes: 33
Number of exit face nodes: 30
Starting unsaturated flow iteration...
Convergence tolerance: 2.200000e-03
Iteration 1: residual = 1.354351e+01, closure = 2.473e+02, relax = 1.000, 12/30 exit face active
Iteration 2: residual = 7.229218e+00, closure = 5.609e+00, relax = 1.000, 7/30 exit face active
Iteration 3: residual = 4.334327e+00, closure = 1.460e+01, relax = 1.000, 3/30 exit face active
Iteration 4: residual = 4.159624e+00, closure = 9.860e+00, relax = 1.000, 1/30 exit face active
Iteration 5: residual = 3.232851e+00, closure = 5.411e+00, relax = 1.000, 0/30 exit face active
...
Iteration 15: exit face unchanged for 10 iterations — Newton steps from here
Iteration 16: Newton step, residual = 6.761394e-01, step shortened to 0.5
...
Iteration 22: Newton step, residual = 5.121776e-11
Iteration 22: Newton steps settled; the next iteration tests the exit face
Converged in 23 iterations (residual = 5.329e-14, closure = 1.025e-11, exit face stable)
```

The last column is the number of wet exit-face nodes, and it ends at **zero**: the
core drops the head far enough that the phreatic surface stays inside the dam. You
can't know that before solving, so the exit face is still the right boundary.
(Residuals this small can differ in their last digits between computers.)

In the **Display** panel, tick **Filled contours**. **Base material** reads
`2: core`, the zone that takes the head drop
([SEEP-2](seep02_johnson_dam.md#scaling-the-flow-net-on-a-zoned-section)):

![The full-pool steady solution](images/seep03_steady.png){width=1000}

**The total discharge is 0.165 m³/day per m** of dam. The head ranges from
**2.000 m to 18.000 m**, the two boundary values. The pore pressure runs from
**−78.2 kPa to 176.6 kPa**; the negative end is above the phreatic surface.

<!-- test: file=files/xslope_earth_dam_drawdown.xlsx, type=seep, element_type=tri3, size_divisions=64, expected_flowrate=0.16531, tolerance=0.005 -->

The heavy black line is the phreatic surface. Across the core, the surface stands at
**17.90 m at x = 50**, in its upstream half, and at **3.52 m at x = 63**, at its
downstream toe: the core takes 14.4 m of the 16 m drop.

---

## Building the transient schedule

Click **Transient** in the Inputs dock (it reads `off` until filled in):

![The whole schedule for this drawdown](images/seep03_studio_transient.png)

**Series names.** Up to five named series share one time column. Type `pool` over
`t1`; a boundary follows a series when its value cell holds the series' name.

**The breakpoints.** Fill the first three rows of the table, one time and one pool
elevation each:

| time | pool |
| :---: | :---: |
| 0 | 18 |
| 2 | 18 |
| 47 | 2 |

A series runs **linearly between its entries** and is **held constant** before the
first and after the last. The two-day hold is a check: the frame on day 2 should
not have moved ([time series](../seep/transient.md#time-series)).

**Duration (day).** Set it to `360`, long enough for the dam to settle after the
drawdown ends on day 47.

**Save interval (day).** Set it to `60`, for frames at 60, 120, … 360.

**Extra save times.** Click **Add** under the list and enter `2`, `15`, `30`, `47`
and `80`. These are the instants of interest during the drawdown. A time that isn't
saved can't be read later, only run again: frames are never interpolated.

Leave the three stage times blank; they belong to
[rapid-drawdown staging](../seep/transient.md#rapid-drawdown-staging)
([COMBO-3](combo03_fs_vs_time.md)). Click **OK**.

### Binding the reservoir boundary to the series

Reopen **Seep BC** and select **Head 1**. Set **Type:** to `reservoir`: it holds a
node at the pool's head only while the node is under water, and turns it into an
exit face once the pool drops below it
([Head types](../seep/transient.md#head-types-head-and-reservoir)). Then type `pool`
in **Head value (m):** in place of 18. Click **OK**.

### The finished inputs

The Inputs plot now shows the pool at its start and end levels, 18 and 2:

![The finished model](images/seep03_inputs.png){width=1000}

Save the model. The completed file calls it `xslope_earth_dam_drawdown.xlsx`.

---

## Running the transient seepage analysis

Click **Run → Run Seep…** again and set **Run type** to
**Transient (time-dependent)**:

![The Run Seepage dialog with a transient run selected](images/seep03_studio_run_seep.png)

**Convergence tol** grays out, and **Max iterations** rises to `2000` for the
initial steady solve; leave it. **Model checks** reads **No problems found for this
run.**, with **2 notes** confirming that `k1` lies along x on both materials.

Click **Run**. The run solves its initial condition and then prints a line per saved frame:

```text
Building seepage data (transient, BC set 1)…
Running transient seepage analysis… (initial condition: up to 2000 iterations)
…
  t=2: frame saved (steps so far=6, mass-balance closure=1.38e-07)
  t=15: frame saved (steps so far=53, mass-balance closure=7.12e-05)
  t=30: frame saved (steps so far=136, mass-balance closure=6.37e-05)
  t=47: frame saved (steps so far=261, mass-balance closure=4.87e-05)
  t=60: frame saved (steps so far=349, mass-balance closure=4.53e-05)
  t=80: frame saved (steps so far=464, mass-balance closure=4.06e-05)
  t=120: frame saved (steps so far=553, mass-balance closure=3.75e-05)
  t=180: frame saved (steps so far=573, mass-balance closure=3.89e-05)
  t=240: frame saved (steps so far=584, mass-balance closure=3.88e-05)
  t=300: frame saved (steps so far=589, mass-balance closure=3.86e-05)
  t=360: frame saved (steps so far=594, mass-balance closure=3.83e-05)
Transient seepage complete — 12 saved frame(s).
```

**The run saved twelve frames**: t = 0, the save-interval grid, the extra times, and
the breakpoints. Overlaps are dropped, leaving 0, 2, 15, 30, 47, 60, 80, 120, 180,
240, 300 and 360. [Saved-frame schedule](../seep/transient.md#saved-frame-schedule)
gives the rule.

**The run took 594 steps to produce those 12 frames.** It reaches day 47 on step 261:
**the first 47 days are 13% of the run's duration but take 44% of its steps**, and it
covers the last 180 days in **21 steps**. The solver takes small steps while the
field changes fast.

---

## Reading the frames

The run opens in a **Seep · Transient** tab with a play bar under the plot. In its
**Display** panel, tick **Velocity vectors** and set **Contour levels** to `12`:

![The play bar at day 30, mid drawdown](images/seep03_studio_playbar.png)

The play bar steps through the frames, or jumps to a typed time. The subtitle reads
**Inflow 0 / Outflow 1.668 m³/day per m**: water in and water out differ, because the
soil is releasing water.

On day 30 the pool is at elevation 8, but the phreatic surface over the core still
stands at 13.3. The arrows in the upstream shell point back toward the reservoir:
the shell drains out through the face it filled through. Flow lines aren't drawn on
a transient frame, because storage breaks the stream function
([outputs](../seep/transient.md#outputs)).

The figure below shows four frames on one color scale, so they can be compared:

![Four frames: the initial condition, mid drawdown, the end of drawdown, and recovery](images/seep03_frames.png){width=1000}

**t = 0** is the full-pool steady solution. **t = 15:** the pool is at 13.4, and the
surface in the upstream shell has followed it, but the core has hardly moved.

**t = 47, the end of drawdown.** The pool is at 2, but the water table inside the core
stands at **elevation 10.6** — a lag of **8.6 m, more than half the entire 16 m
drawdown**. This is the rapid-drawdown condition: the shell has lost the water
pressure holding it up from outside, while the core keeps its water pressure.

**t = 120, recovery.** Over the core the lag is down from 8.6 m on day 47 to 4.7 m on
day 80, 2.1 m on this frame, and 0.7 m on day 180. By day 360 the surface is within
**0.05 m** of the pool.

---

## The head history inside the core and the shell

Follow two points at the same elevation, one in the core at (54.5, 8.9) and one in
the upstream shell at (30.7, 8.9), with a third in the downstream shell at
(75.3, 6.8). Studio shows one frame at a time; the **assistant** can plot the saved
frames: *"Plot total head versus time at (54.5, 8.9) and (30.7, 8.9) from the saved
transient frames, with the pool schedule overlaid."*

![Total head against time at three points](images/seep03_history.png){width=1000}

The gray dashed line is the pool. The table gives the values at four instants:

| t (day) | pool (m) | core *h* (m) | shell *h* (m) | core ψ (m) | shell ψ (m) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 18.00 | 13.58 | 17.98 | +4.68 | +9.08 |
| 30 | 8.04 | 10.51 | 9.85 | +1.61 | +0.95 |
| 47 | 2.00 | 9.33 | 6.59 | +0.43 | −2.31 |
| 120 | 2.00 | 3.06 | 2.71 | −5.84 | −6.19 |

<!-- test: file=files/xslope_earth_dam_drawdown.xlsx, type=tseep_head, element_type=tri3, size_divisions=64, time=47, points=54.5:8.9:9.329;30.7:8.9:6.591;75.3:6.8:3.150, tolerance=0.05 -->

At full pool the shell point is 4.40 m higher than the core point. During the
drawdown the shell loses **11.39 m** of head and the core only **4.25 m**; the traces
cross near day 25, and by day 47 the core stands 2.74 m above the shell. At day 47
the shell point is **unsaturated** (ψ = −2.31 m) while the core point at the same
elevation is **still saturated** (ψ = +0.43 m). The downstream point, never fed
directly by the reservoir, falls only about a meter.

---

## Inflow, outflow, and the water released from storage

Each saved frame reports the flow across the boundary in each direction:

| t (day) | pool (m) | inflow (m³/day per m) | outflow (m³/day per m) |
| :---: | :---: | :---: | :---: |
| 0 | 18.00 | 0.16531 | 0.16531 |
| 2 | 18.00 | 0.16531 | 0.16531 |
| 15 | 13.38 | 0.00000 | 1.26953 |
| 30 | 8.04 | 0.00000 | 1.66821 |
| 47 | 2.00 | 0.00000 | 1.45921 |
| 60 | 2.00 | 0.00000 | 0.83959 |
| 80 | 2.00 | 0.00000 | 0.43714 |
| 120 | 2.00 | 0.00000 | 0.16491 |
| 180 | 2.00 | 0.00000 | 0.05392 |
| 240 | 2.00 | 0.00000 | 0.01937 |
| 300 | 2.00 | 0.00000 | 0.00757 |
| 360 | 2.00 | 0.00000 | 0.00298 |

The first two rows match the steady discharge, 0.16531: the run starts from a steady
state and holds it until the pool falls. Then the **inflow goes to zero** and stays
there.

**The outflow peaks at 1.6682 on day 30**, ten times the full-pool discharge, and all
of it is water released from storage. A steady solve at the lower pool would miss
it entirely. The outflow then decays and finishes at **0.18% of the peak**.

Over the run, the water that left and the water released from storage agree to
0.004%; the log's `mass-balance closure` is that running difference
([The ledger](../seep/transient.md#mass-balance-ledger)).

---

## Conclusion

This tutorial covered:

- The two storage properties a transient run reads — specific storage below the
  water table, specific yield in the band it crosses — and why clay has more of
  the first and far less of the second.
- A boundary set for a dam with water on both sides, including an exit face
  whose wet extent the solution decides.
- The initial condition: a steady solve at the schedule's t = 0 values.
- A schedule — a pool-level time series, a run duration, and the times at which frames are saved.
- Making a boundary time-varying by naming its series in the value cell, with
  the reservoir type freeing the nodes the water leaves.
- Three readings of the result: the frames, the head history, and the water
  budget.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Transient Seepage](../seep/transient.md) gives the formulation, the storage
tables, the time-stepping scheme and the boundary types in full;
[Sample Problem 6](../seep/samples.md#6-johnson-reservoir-zoned-drawdown-transient)
is the larger Johnson Reservoir dam from SEEP-2, taken through a drawdown of its
own. [Rapid Drawdown Analysis](../lem/rapid.md) is where the stage times left
blank here are used, taking a transient solution like this one into a stability
analysis. In [SEEP-2](seep02_johnson_dam.md) we build the unconfined steady
problem and its seepage face from scratch, and in
[SEEP-4](seep04_dam_infiltration.md) we add rain to a dam through the third
boundary type, a specified flux.

<!-- Transient regression on the same dam with the stage times set (xslope_earth_dam_tseep.xlsx): total head sampled at interior stations at three saved times (early drawdown / end of drawdown / quasi-equilibrium), re-solved through the run_tests tseep_head path (tri3, target_size=2.0). -->
<!-- test: file=../seep/files/xslope_earth_dam_tseep.xlsx, type=tseep_head, target_size=2.0, time=15, points=30:6:13.647;40:8:13.980;55:5:10.682, tolerance=0.05 -->
<!-- test: file=../seep/files/xslope_earth_dam_tseep.xlsx, type=tseep_head, target_size=2.0, time=47, points=30:6:6.437;40:8:7.042;55:5:7.187, tolerance=0.05 -->
<!-- test: file=../seep/files/xslope_earth_dam_tseep.xlsx, type=tseep_head, target_size=2.0, time=360, points=30:6:2.013;40:8:2.015;55:5:2.037, tolerance=0.05 -->
