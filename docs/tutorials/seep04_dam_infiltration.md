---
title: "Tutorial SEEP-4 — Infiltration and Flux Boundaries"
description: "Rain falling on a 12 m earth dam in XSLOPE — the specified-flux boundary that carries it, the projection that turns a vertical rain rate into the normal flux a boundary takes, the extent it covers and what happens where it meets a specified head, a run without rain read against a run with it on one pinned color scale, and a transient run in which the same boundaries are driven from a time series so the rain starts, holds and stops."
---

# Tutorial SEEP-4 — Infiltration and Flux Boundaries

The first three seepage tutorials put water into the ground through a boundary
where the **head** was known — a reservoir, a tailwater, a pool falling on a
schedule. This one puts water in where the head is not known and the **rate** is:
rain landing on the surface of a dam, soaking in at a rate the weather sets while
the water table it feeds finds its own position. That is what the third boundary
condition type, the **specified flux**, is for, and building one is the subject of
this page. Rain is this page's instance of the general case, **infiltration** —
water arriving at the ground surface at a known rate, which can just as well be
snowmelt or irrigation — and everything here applies to any of them.

The example is a 12 m earth dam holding 10 m of water, with a horizontal drain
at its downstream toe. We solve it twice. The first run is the dam in dry
weather, and it is the reference. The second is the same model with steady rain
falling on it at 1 × 10<sup>−8</sup> m/s, and nothing else changed — one input
added, the run repeated, the two answers compared. Most of what we measure
comes out of that comparison: where the water enters, where it leaves, how far the
phreatic surface climbs, and the result that the drain passes 75% more water while
the reservoir supplies a third less. We then sweep six rain rates, and finally
drive the same three boundaries from a schedule rather than a number, so the rain
starts and stops, in a transient run over 600 days of storm and recovery.

![The dam, the reservoir, the toe drain, and the rain falling on the exposed surface](images/seep04_problem_sketch.png){width=1000}

In [SEEP-2](seep02_johnson_dam.md) we built an unconfined dam from nothing, and
[SEEP-1](seep01_sheetpile.md) covers what a seepage analysis computes; we repeat
neither here. We start from a **starter file** that already contains the
section and the soil, so the build here is only the boundary set — the reservoir,
the drain, and the rain. (To skip the construction, download the completed file
below and pick the page back up at [Building the mesh](#building-the-mesh). That
file already has the rain, so the dry-weather run in between is one to read
rather than to repeat — running it on the completed file returns the wet answer.)

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Seepage</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~35 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model rainfall infiltration: how a vertical rain
rate becomes the normal flux a boundary takes, what happens where a flux boundary
runs into a specified head, how to read one run against another when a single
input is all that changed, how far a rain rate can be scaled before the soil
can no longer take what the boundary prescribes, and how to drive the same
boundaries from a time series so the rain can start and stop.
</div>
<p><span class="tg-pill">one material</span><span class="tg-pill">steady seepage</span><span class="tg-pill">specified flux</span><span class="tg-pill">infiltration</span><span class="tg-pill">normal flux</span><span class="tg-pill">specified head</span><span class="tg-pill">exit face</span><span class="tg-pill">toe drain</span><span class="tg-pill">van Genuchten</span><span class="tg-pill">phreatic surface</span><span class="tg-pill">water budget</span><span class="tg-pill">transient seepage</span><span class="tg-pill">time series</span><span class="tg-pill">storage</span></p>
<div class="tgm-model" markdown>
**Starter file** — [xslope_dam_infiltration_start.xlsx](files/xslope_dam_infiltration_start.xlsx),
the section, the material and the units, with no boundary conditions at all; this
is the file the build below starts from

**Completed model** — [xslope_dam_infiltration.xlsx](files/xslope_dam_infiltration.xlsx),
the same model with the reservoir, the drain and the three rain blocks filled in;
open it to skip the construction and start at [Building the mesh](#building-the-mesh),
then run it at [Running it again](#running-it-again) — the rain is already in it, so
the dry-weather run is described for reference and is not repeated on this file

**Time-varying model** — [xslope_dam_infiltration_storm.xlsx](files/xslope_dam_infiltration_storm.xlsx),
the same dam with its three rain blocks driven from a schedule rather than held at
a rate, built in [Rain that comes and goes](#rain-that-comes-and-goes) at the end
of the page; its mesh and its transient solution are in the same folder
</div>
</div>

---

## The problem

The dam is 12 m high with a 4 m crest and 2:1 faces, 52 m across the base, on rock at
elevation 0. Its surface runs from (0, 0) up to (24, 12), across to (28, 12), and
down to (52, 0). The reservoir stands at elevation 10, meeting the face at (20, 10).
A 12 m **toe drain** runs along the base from (40, 0) to (52, 0).

The dam is one soil, `Dam fill`, with a conductivity of 1 × 10<sup>−7</sup> m/s and a
van Genuchten curve above the phreatic surface. The rain is a vertical
1 × 10<sup>−8</sup> m/s, a tenth of the conductivity, over the whole exposed surface.
The problem is a published verification case
([GW6](../verification/rocscience_groundwater.md#gw6)).

---

## Opening the starter file

Download [xslope_dam_infiltration_start.xlsx](files/xslope_dam_infiltration_start.xlsx),
open it with **File → Open…**, and switch the toolbar's **Mode** to **Seepage**. It
holds the section and the material, but no boundary conditions. Its **Units** are
`SI` and its **Time** is `sec`, so rates are in m/s.

Click **Materials** and set the **Show parameters for:** toggles
to **Seepage** alone. One row:

| name | k1 (m/sec) | k2 (m/sec) | alpha | unsat | kr0 | h0 (m) | vg_a | vg_n |
| --- | :---: | :---: | :---: | --- | :---: | :---: | :---: | :---: |
| `Dam fill` | 1e-7 | 1e-7 | 0 | `vg` | 0 | 0 | 0.2452 | 2.5739 |

The soil is isotropic. `unsat` is `vg`, the
[van Genuchten](../seep/overview.md#van-genuchten-model) model: `vg_a` is α in 1/m,
the suction scale over which the soil drains, and `vg_n` sets how steeply the
conductivity falls. They are fitted to the source problem's conductivity table. The
curve matters here because the rain has to travel down through unsaturated soil.
Click **OK**.

---

## Building the boundary conditions

Before the rain, the dam takes two boundaries. Click **Seep BC**. A boundary is drawn
along the model's outline: click its two ends and press `Enter`, or paste its points
into the blank row. Some ends sit partway along an edge, so first tick **Grid** under
**Snap** and set the step beside it to `2`.

**Head 1 — the reservoir.** Click **Add boundary**, leave **Type:** at `head`,
set **Head value (m):** to `10`, click the heel at (0, 0) and then (20, 10), where
the pool meets the face, and press `Enter`. Its points:

| x | y |
| :---: | :---: |
| 0 | 0 |
| 20 | 10 |

**Exit face — the toe drain.** Click **Add boundary**, set **Type:** to
`exit face`, click (40, 0) and then the downstream toe at (52, 0), and press
`Enter`. That is the base under the drain. Its points:

| x | y |
| :---: | :---: |
| 40 | 0 |
| 52 | 0 |

A drain lets water out at atmospheric pressure. An exit face states that, but only
where water is actually leaving, so how much of the drain runs is an output. The
rest of the boundary, including the exposed surface for now, is no-flow. Click
**OK**, and save the model with **File → Save As…**.

---

## Building the mesh

Click **Run → Build Mesh…**

Set **Element type** to **Linear triangles (tri3)** (**tri6** if a finite element
stability analysis will use this solution). Untick **Auto-size from geometry**,
confirm **Target element size** reads `1.0`, and click **Build**.
The mesh comes out at **473 nodes and 833 triangles**:

![The mesh, with the boundary nodes marked on it](images/seep04_mesh.png){width=1000}

The blue squares are the specified-head nodes and the red circles the exit-face
nodes — thirteen of them.

---

## The dry-weather solution

The first run is the dam in dry weather, the reference for the rest. (The completed
download already has the rain; on it, read these numbers and resume at
[Running it again](#running-it-again).) Click **Run → Run Seep…**:

![The Run Seepage dialog](images/seep04_studio_run_seep.png)

Leave the defaults — this model closes in about eight sweeps — and click **Run**.

In the **Display** panel, tick **Filled contours**.

![The dam in dry weather](images/seep04_dry.png){width=1000}

**The discharge is 2.808 × 10<sup>−7</sup> m³/s per m**, all of it from the reservoir.
The head ranges from **0 to 10 m**, and all 13 drain nodes are draining. The
verification page checks this value
([GW6](../verification/rocscience_groundwater.md#gw6)).

The phreatic surface (the heavy black line) leaves the upstream face at elevation
10, passes under the crest at about elevation 7.6, and reaches the base at the
upstream end of the drain. Above it the pressure head is negative, and it reaches
−4.2 m at the crest itself.

Unlike an exit face on a slope, as in [SEEP-2](seep02_johnson_dam.md#the-seepage-face),
a drain along the base runs end to end: everything above it drains toward it, even
through unsaturated soil. That is why a flow line rides above the heavy line on its
way to the drain.

---

## Adding the rain

Rain is a **specified flux**: the rate water crosses the boundary is set, and the
head is solved for
([The flux boundary](../seep/overview.md#specified-flux-boundary-conditions-neumann)).

### A flux is a rate normal to the boundary

A flux value *q* is the flow per unit area of boundary, **normal** to it, into the
ground. Rain falls vertically, and a sloping face is longer than the ground it
covers, so the normal rate is the vertical rate times the cosine of the slope:

>>*q*<sub>n</sub> = *q*<sub>vertical</sub> cos θ

On a 2:1 face, cos θ = 2/√5 = 0.894427, so

>>*q*<sub>n</sub> = 1 × 10<sup>−8</sup> × 0.894427 = **8.94427 × 10<sup>−9</sup> m/s**

On the level crest *q*<sub>n</sub> is the **full 1 × 10<sup>−8</sup> m/s**. That makes
three blocks: the upstream face above the waterline, the crest, and the downstream
face.

Check it against the rain that fell. A block of length *L* takes in *qL*:

| block | from | to | length (m) | *q* (m/s) | *qL* (m³/s per m) | footprint (m) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| upstream face | (20, 10) | (24, 12) | 4.4721 | 8.94427 × 10<sup>−9</sup> | 4.0000 × 10<sup>−8</sup> | 4 |
| crest | (24, 12) | (28, 12) | 4.0000 | 1 × 10<sup>−8</sup> | 4.0000 × 10<sup>−8</sup> | 4 |
| downstream face | (28, 12) | (52, 0) | 26.8328 | 8.94427 × 10<sup>−9</sup> | 2.4000 × 10<sup>−7</sup> | 24 |
| **total** | | | | | **3.2000 × 10<sup>−7</sup>** | **32** |

The blocks take in 3.2000 × 10<sup>−7</sup> m³/s per m, exactly the rain on the 32 m
of ground the dam covers. Entering the vertical rate on the faces would add 10% too
much. On a real slope some rain runs off, so a net infiltration rate is often
lower; here we keep the full rate, as the source problem does.

### Entering the flux boundary conditions

In **Seep BC**, with **Grid** still on at step `2`, enter each block the same way:
click **Add boundary**, set **Type:** to `flux` and **Flux value (m/sec):**, click
the block's two ends, and press `Enter`. Or paste its points.

**Flux 1 — the upstream face above the waterline.** Flux value
`8.94427191e-09`; click (20, 10) and then (24, 12):

| x | y |
| :---: | :---: |
| 20 | 10 |
| 24 | 12 |

**Flux 2 — the crest.** Flux value `1e-08`; click (24, 12) and then (28, 12):

| x | y |
| :---: | :---: |
| 24 | 12 |
| 28 | 12 |

**Flux 3 — the downstream face.** Flux value `8.94427191e-09`; click (28, 12) and
then (52, 0):

| x | y |
| :---: | :---: |
| 28 | 12 |
| 52 | 0 |

![The boundary list with Flux 1 selected](images/seep04_studio_seep_bc.png)

The list now reads `Head 1 (h = 10)`, the three flux blocks with their rates, and
`Exit face 1`.

### Where the rain meets the reservoir and the drain {#where-the-rain-meets-the-reservoir-the-head-wins}

The rain shares a node with the reservoir at one end and with the drain at the
other. The head wins: on a shared node the flux is dropped, as rain landing on a
draining node just runs off. So cover the whole surface the rain falls on and let
the shared nodes take care of themselves; here they drop about 2.6% of the rain.

### The finished inputs

Click **OK**. The Inputs plot shows the whole boundary set, with the rain as the
heavy green line labeled with its rates:

![The completed model](images/seep04_inputs.png){width=1000}

Save the model. The completed file calls it `xslope_dam_infiltration.xlsx`.

---

## Running it again

Click **Run → Run Seep…** and **Run**. The mesh is kept, since the rain blocks end
on existing nodes. The solver finishes in the same eight sweeps it took in dry
weather:

![The dam under steady rain](images/seep04_wet.png){width=1000}

**The discharge is 4.916 × 10<sup>−7</sup> m³/s per m**, against
2.808 × 10<sup>−7</sup> in dry weather — the drain is passing **75% more water**.

<!-- test: file=files/xslope_dam_infiltration.xlsx, type=seep, element_type=tri3, target_size=1.0, expected_flowrate=4.916e-07, tolerance=0.005 -->

Both solution figures use the same color scale. Under rain the heads downstream of
the crest are higher, the phreatic surface is higher along its length, and new flow
lines enter through the downstream face.

---

## Where the water comes from

The rain didn't simply add to what the reservoir supplied. The water crossing each
boundary is:

| | dry weather | with infiltration |
| --- | :---: | :---: |
| in at the reservoir | +2.808 × 10<sup>−7</sup> | +1.800 × 10<sup>−7</sup> |
| in as rain, assembled | 0 | +3.2000 × 10<sup>−7</sup> |
| of that, discarded on head and draining nodes | 0 | −0.0844 × 10<sup>−7</sup> |
| out at the drain | −2.808 × 10<sup>−7</sup> | −4.916 × 10<sup>−7</sup> |

The inflows close on the outflow: 1.800 + 3.2000 − 0.0844 = 4.916 × 10<sup>−7</sup>.
**The reservoir supplies 36% less**: the rain raises the heads inside the dam, which
flattens the gradient from the reservoir, so less water crosses the upstream face.

---

## Scaling the rain

How the dam responds depends on the rain rate over the soil's conductivity, **q/k**.
Here **q/k = 0.1**: the soil can pass ten times the water landing on it.

### Doubling the rain rate {#run-it-at-twice-the-rain}

Click **Seep BC** in the Inputs dock and double all three flux values:

| block | at q/k = 0.1 | at q/k = 0.2 |
| --- | :---: | :---: |
| Flux 1 — upstream face | `8.94427191e-09` | `1.788854382e-08` |
| Flux 2 — crest | `1e-08` | `2e-08` |
| Flux 3 — downstream face | `8.94427191e-09` | `1.788854382e-08` |

Click **OK**, then **Run → Run Seep…** and **Run**. (Work on a copy, or set the
values back afterward.)

The discharge comes out at **6.949 × 10<sup>−7</sup> m³/s per m**, against
4.916 × 10<sup>−7</sup> at the file's rain rate, and the phreatic surface on
the crest centerline stands at **9.55 m**, up from 8.50 m. Doubling the rain
raised the phreatic surface by about a meter.

### Six rates on one section

Sweeping that experiment from dry weather to four times the file's rain draws the
whole family on one section:

![The phreatic surface at six rain rates, dry to four times the file's rain](images/seep04_rain_sweep.png){width=1000}

| q/k | q (m/s) | discharge Q (m³/s per m) | water table at x = 26 (m) |
| :---: | :---: | :---: | :---: |
| 0 | 0 | 2.808 × 10<sup>−7</sup> | 7.58 |
| 0.025 | 2.5 × 10<sup>−9</sup> | 3.340 × 10<sup>−7</sup> | 7.80 |
| 0.05 | 5 × 10<sup>−9</sup> | 3.869 × 10<sup>−7</sup> | 8.03 |
| 0.1 | 1 × 10<sup>−8</sup> | 4.916 × 10<sup>−7</sup> | 8.50 |
| 0.2 | 2 × 10<sup>−8</sup> | 6.949 × 10<sup>−7</sup> | 9.55 |
| 0.4 | 4 × 10<sup>−8</sup> | 1.246 × 10<sup>−6</sup> | none — saturated to the surface |

In every run all thirteen drain nodes drain. The water table rises faster than the
rain does, while the discharge grows nearly linearly; by q/k = 0.4 the dam pushes
water back out into the reservoir.

**Above q/k ≈ 0.26 the solution isn't physically valid.** A specified flux forces
the water in whatever the head does. If the soil can't carry it away, the surface
pressure goes positive; in the field the surface would pond and the water would run
off, which a flux boundary can't represent. At q/k = 0.4 the dam is saturated to its
surface, drawn dashed in the figure.

XSLOPE reports a warning on that run:

> 23 specified-flux node(s) finished with positive pore pressure (max u = 14.11):
> the specified inflow exceeds what the soil can accept there, so in reality the
> surface would pond and the boundary would become a specified head. **This
> solution is suspect.**

Check q/k before trusting a rain boundary, and read the run's warnings.

---

## Rain that comes and goes

A steady solve holds the rain forever. Real rain starts and stops, and a
**transient** run follows the dam through it. As in
[SEEP-3](seep03_reservoir_drawdown.md), a boundary follows a **time series** when its
value cell holds the series' name; here the series drives a flux instead of a head.
The finished model is
[xslope_dam_infiltration_storm.xlsx](files/xslope_dam_infiltration_storm.xlsx), with
its mesh and solution beside it.

### Storage properties {#storage-what-a-transient-run-needs-that-a-steady-one-does-not}

A transient run also tracks water the soil takes into or gives back out of storage.
The file leaves the two storage properties blank, since the source problem is
steady ([Storage](../seep/transient.md#storage)).

Click **Materials**, keep the **Show parameters for:** toggles on **Seepage**, and
fill the two columns at the right of the row:

| name | Ss (1/m) | Sy |
| --- | :---: | :---: |
| `Dam fill` | 0.0003 | 0.15 |

These are compacted-silt values, chosen rather than measured. A smaller `Sy` means
a quicker response. Click **OK**.

### The storm

The rain needs two series: `storm` for the crest and `storm_face`, the same curve
times 0.894427, for the two faces. Click **Transient** in the Inputs dock:

![The Transient editor with the storm defined](images/seep04_studio_transient.png)

Type `storm` over the default `t1` in the first **Series names:** box and
`storm_face` over `t2` in the second, then type the schedule into the series
table cell by cell (this table does not take a paste):

| time | storm | storm_face |
| :---: | :---: | :---: |
| 0 | 0 | 0 |
| 2592000 | 0 | 0 |
| 5184000 | 1e-08 | 8.94427191e-09 |
| 17280000 | 1e-08 | 8.94427191e-09 |
| 19872000 | 0 | 0 |

Set **Duration (sec)** to `51840000` and **Save interval (sec)** to `2160000`. Leave
the stage times and **Extra save times** empty. Click **OK**.

The times are in seconds, the model's time unit. In days they are 0, 30, 60, 200,
and 230, and the run lasts 600 days with a frame every 25: thirty dry days (which
should not change anything), a thirty-day ramp, 140 days at the full rate, a
thirty-day fall, and 370 days of draining.

### Binding the rain blocks to the schedule

Click **Seep BC** and replace each of the three flux values with the name of the
series that drives it:

| block | was | becomes |
| --- | :---: | :---: |
| Flux 1 — upstream face | `8.94427191e-09` | `storm_face` |
| Flux 2 — crest | `1e-08` | `storm` |
| Flux 3 — downstream face | `8.94427191e-09` | `storm_face` |

![The boundary list with the flux values bound to series](images/seep04_studio_seep_bc_series.png)

The list now reads `Flux 1  (q = storm_face)`, `Flux 2  (q = storm)` and
`Flux 3  (q = storm_face)`. Click **OK**, and save the model.

### Running the transient analysis

Click **Run → Run Seep…**, set **Run type** to **Transient (time-dependent)**, and
click **Run**. The run reports **28 saved frames**, reached in about **130 steps**.
(Step and sweep counts can differ by a few between computers; the results don't.)

### Reading the frames

The run opens in a **Seep · Transient** tab with a play bar
([SEEP-3](seep03_reservoir_drawdown.md#reading-the-frames)). Tick **Velocity
vectors** and set **Contour levels** to `12`:

![Day 200: the last day of full-rate rain, the wettest the dam gets](images/seep04_studio_playbar_day200.png)

**Day 200, the last day of full-rate rain.** The subtitle reads **Inflow 4.95 ×
10<sup>−7</sup> / Outflow 4.87 × 10<sup>−7</sup> m³/sec per m**; the difference is
going into storage. The outflow is 99% of the steady rain run's. On the crest, the
pressure head, −4.2 m dry, has eased to **−2.8 m** (set **Variable** to **Pore
pressure**: −41 kPa dry against −28 kPa here). The rain wets the soil and lifts the
water table, rather than saturating the surface.

![Day 300: seventy days after the rain stopped](images/seep04_studio_playbar_day300.png)

**Day 300, seventy days after the rain stopped.** The subtitle reads **Inflow
2.63 × 10<sup>−7</sup> / Outflow 3.08 × 10<sup>−7</sup>**: the mound the storm built
is draining.

The dam lags the rain by months. From the start of the rain, the drain takes
**104 days** to cover 90% of its rise, and two hundred days after the rain stops it
is still 1.6% above dry weather.

### Checking the run

The drain reads 2.808 × 10<sup>−7</sup> m³/s per m at day 0, the dry-weather
discharge, and by day 600 it is back within a fraction of a percent of it.

<!-- Transient regression: total head at three interior stations at the end of the storm's hold (day 200 = 1.728e7 sec), re-solved through the run_tests tseep_head path (tri3, target_size=1.0). Built by tools/build_seep04_transient.py, which asserts the same three values. -->
<!-- test: file=files/xslope_dam_infiltration_storm.xlsx, type=tseep_head, target_size=1.0, time=17280000, points=26:8:8.4071;26:4:8.0408;34:2:5.3351, tolerance=0.05 -->

---

## Conclusion

This tutorial covered:

- The specified flux — a boundary that prescribes the rate water crosses at and
  leaves the head to the solution, which is what rainfall infiltration needs.
- Turning a vertical rain rate into the normal flux a boundary takes, by the
  cosine of the face's slope, and checking it against the water that fell.
- Drawing a flux boundary on the section's own corners rather than on mesh nodes,
  and the collision rule where it overlaps a head or a draining exit face.
- A drain written as an exit face rather than as a head of zero, so the solution
  keeps a free surface to find.
- Reading one run against another and scaling the rain by q/k: the discharge up
  75%, the reservoir's share down 36%, and the rate above which the soil cannot
  take what the boundary prescribes.
- Rain on a schedule — a flux value naming a tseep series, the storage a
  transient run needs, and a dam that lags the weather by months.

**Where to go next:** the [tutorials index](index.md) lists the series.
[Seepage Analysis](../seep/overview.md#specified-flux-boundary-conditions-neumann)
gives the flux formulation, the nodal loads it assembles into, and the rest of
the boundary condition types, and
[Transient Seepage](../seep/transient.md) gives the storage laws, the series
semantics and the time stepping behind a transient run;
[GW6](../verification/rocscience_groundwater.md#gw6) lists five published cases
for this dam, among them the dry dam solved here, the same dam under rain, and
the same dam again with its drain replaced by a seepage face.
In [SEEP-2](seep02_johnson_dam.md) we build the unconfined steady problem
and its seepage face from scratch, and in
[SEEP-3](seep03_reservoir_drawdown.md) we drive a *head* boundary from a series
instead of a flux, on a zoned dam whose core controls the response. In
[FEM-1](fem01_strength_reduction.md) we mesh a slope for stability
instead of seepage and find its factor of safety by reducing the soil's
strength until it fails.
