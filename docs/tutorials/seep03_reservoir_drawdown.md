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

The dam is 110 m long and 22 m tall at the crest, sitting on rock at
elevation 0, with both faces sloping at about 2.3:1. Inside the embankment is a
clay **core**, a low-conductivity zone whose job is to carry the head drop so
the shell does not have to: it runs the full height of the section, from the
rock up to 4 m below the crest, about 17 m wide at its base and 8 m wide at its
top, and the rest of the section is the granular **shell**. The reservoir
stands at elevation 18 — 18 m of water against the upstream face and 4 m of
freeboard below the crest — and the tailwater stands at elevation 2 at the
downstream toe. The specific coordinates that define the geometric inputs to
this problem are shown here:

![The vertex coordinates of the section](../seep/images/earth_dam1_pts.png){width=650}

The reservoir level changes with time, which makes this problem
transient. The pool is held at elevation 18 for 2 days, drawn down 16 m to the
tailwater datum at elevation 2 over the next 45 days, and then held there for the
remaining 313 days of a 360-day run while the dam relaxes toward its new steady
state. Three breakpoints define that schedule — (0, 18), (2, 18) and (47, 2) — and
entering them is the main step on this page.

![The pool schedule the reservoir boundary follows](images/seep03_schedule.png){width=1000}

---

## What a transient analysis adds

A steady seepage analysis solves for the total head *h* at every point of the
ground — the elevation a column of water would stand to in a standpipe at that
point, in meters here — and everything else follows from that one field.
In [SEEP-1](seep01_sheetpile.md) we work through what total head is, and in
[SEEP-2](seep02_johnson_dam.md) through what an unconfined problem adds to it. A
transient analysis solves for the same field, but for *h*(*x*, *y*, *t*) rather
than for one answer, and it needs two things a steady analysis does not.

### The storage properties

A steady solution has water in equal to water out everywhere: nothing accumulates
and nothing is released. The moment the boundary moves, that stops being true.
Water leaves the dam faster than it enters because the soil itself is giving water
up, and how much it gives up per meter of head lost is a soil property. XSLOPE
takes it from two columns on the material table.

**Specific storage, *S<sub>s</sub>*** — the volume of water a unit volume of
*saturated* soil releases per unit decline in head, in units of 1/m here. It is
compressibility: the skeleton closes slightly and the water expands slightly as
the pressure in the pores comes off, and the small amount of water that displaces
has to go somewhere. It acts only below the phreatic surface.

**Specific yield, *S<sub>y</sub>*** — the drainable porosity, dimensionless: the
fraction of a unit volume that actually drains out when the water table passes
down through it. This is a far larger quantity than the elastic storage, and it
acts only in the band of soil the falling water table is crossing.

The two therefore work in different places at the same instant, and both are
needed on this problem: the water table falls through many meters of shell, so
*S<sub>y</sub>* is doing most of the work there, while deep saturated soil that
the water table never reaches still gives up its elastic storage.
[Storage properties](../seep/transient.md#storage) lists both with typical
values by soil type and the form the storage coefficient takes between them.

### The initial condition and the transient run

A field that changes with time has to start somewhere. XSLOPE computes the
starting field as a **steady solve at the t = 0 boundary configuration** — the
series are evaluated at time zero and the ordinary steady solver is run — so the
run begins from a genuine steady state rather than from a guess. The
[initial conditions](../seep/transient.md#initial-conditions) section states the
rule, and it is why we solve the full-pool steady problem before building
the schedule: that solution *is* the first frame.

From there the solver advances the head field step by step to the end of the run,
choosing its own step size and shortening it wherever the field is changing fast.
It does not keep every step. It keeps a selected set of **saved frames**, whose
times you control, and those frames are the solution you read and the solution a
later stability analysis can use.

---

## Opening the starter file

Download [xslope_earth_dam_drawdown_start.xlsx](files/xslope_earth_dam_drawdown_start.xlsx)
and open it with **File → Open…**. Then click the **Seepage** segment of the
toolbar's mode strip (it reads LEM | Seepage | FEM) so the Inputs tree and the Run
menu offer the seepage tables rather than the limit equilibrium ones.

The file contains the section — two profile lines, one per zone, with the maximum
depth at elevation 0 — and the material properties. It has no boundary
conditions and no schedule; we build those in the rest of this page.

Its global parameters are already set: **Units** `SI`, so the unit weight of
water is 9.81 kN/m³ and heads read in meters, and **Time** `day`, which puts
`k1 (m/day)` on the material form and makes every discharge on this page cubic
meters per day per meter of dam. Those two fields are explained in
[SEEP-1](seep01_sheetpile.md#1-global-parameters). On a transient model the time
unit does one more thing: it is the unit of every time on the schedule, so
`Duration (day)` and the breakpoint times below are all in days because of it.

Click **Materials**. On **Table view** — the view the editor opens on — set the
**Show parameters for:** toggles to **Seepage**
alone, and the table shows the seepage band of the `mat` worksheet — eleven
columns, the rightmost of which need a scroll to the right to reach:

| name | k1 (m/day) | k2 (m/day) | alpha | unsat | kr0 | h0 (m) | vg_a | vg_n | l | Ss (1/m) | Sy |
| --- | :---: | :---: | :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `shell` | 1.5 | 0.5 | 0 | `lf` | 0.01 | -0.3 | 0 | 0 | 0.5 | 0.0003 | 0.22 |
| `core` | 0.012 | 0.005 | 0 | `lf` | 0.01 | -0.3 | 0 | 0 | 0.5 | 0.003 | 0.03 |

Both zones are **anisotropic** — `k1` is three times `k2` on the shell and about
2.4 times on the core, which is what compacted horizontal lifts produce. `alpha`
is the angle the major conductivity is oriented at. Neither row sets one — the
worksheet cell is blank, which the table shows as 0 — so `k1` lies along +x.
That is the right reading for lifts placed horizontally, and the run's model
checks report it.

The `unsat` selector and the two parameters after it are the linear-front
relative-conductivity model, covered in full in
[SEEP-2](seep02_johnson_dam.md#the-three-unsaturated-models).
`vg_a` and `vg_n` hold the curve parameters the van Genuchten and Gardner models use, and
sit at zero here because this model uses neither; `l` is the pore-connectivity
exponent of the van Genuchten conductivity function, which stays at its
conventional 0.5 for the same reason.

The last two columns are the storage properties this page is about.
The shell's *S<sub>s</sub>* = 3 × 10<sup>−4</sup> /m and *S<sub>y</sub>* = 0.22 are
sand values, and the core's 3 × 10<sup>−3</sup> /m and 0.03 are clay values, in
both cases read straight off the
[tables on the transient page](../seep/transient.md#storage): the shell's pair
sits in the sand row and the clean-sand-and-gravel row, and the core's in the
plastic-clay row and the clay row. Those tables are quoted in 1/m and
*S<sub>s</sub>* is entered in the model's own length unit, so on a model in meters
the values go in as they stand. The two properties move in opposite directions
with soil type: the clay is the *more* compressible of the two and so has the
larger *S<sub>s</sub>*, but it holds nearly all of its pore water against gravity
and so has by far the smaller *S<sub>y</sub>*.

That difference sets how fast each zone drains. A falling water
table drains **downward**, so the rate it can fall through a zone goes as that
zone's *vertical* conductivity over its *S<sub>y</sub>* — the conductivity that
moves the water divided by the volume that has to be moved. For the shell that is
0.5 / 0.22 = 2.3 m/day. For the core it is 0.005 / 0.03 = 0.17 m/day, about
fourteen times slower, because the core's conductivity is a hundred times smaller
while its drainable porosity is only seven times smaller. The pool falls 16 m in
45 days, which is 0.36 m/day: the shell can keep up with that at six times over,
and the core, at half the pool's rate, cannot. The solution further down bears the
estimate out — inside the core the water table falls from 16.5 m to 10.6 m
between day 2 and day 47, 5.9 m in 45 days, which is 0.13 m/day.

Click **OK**.

---

## Building the boundary conditions

The build comes in two passes. In this section and the two after it we build
and solve an ordinary **steady** model of the dam at full pool — the same kind of
model we built in SEEP-2 — and only then convert it to transient, by adding the
schedule and pointing the reservoir boundary at it. The steady solution becomes
the transient run's starting state, as the steady-solution section explains.

The dam has water on both sides of it and a face that water may leave through, so
it takes three boundary condition entries. Their mechanics — what each type does,
why an exit face is drawn over the whole slope, and what the no-flow default
covers — are the subject of
[SEEP-2](seep02_johnson_dam.md#4-boundary-conditions), and we do not repeat them
here. The three entries this dam needs, and their points, are given below.

Click **Seep BC** in the Inputs dock. The editor opens on **Set 1**. Press **Add
boundary** for each of the three entries, set its **Type:**, and fill it in. Each
table below pastes straight into the points grid.

**Head 1 — the reservoir.** Leave **Type:** at `head` and set
**Head value (m):** to `18`. Its polyline runs along the foundation contact at
the heel and up the submerged part of the upstream face:

| x | y |
| :---: | :---: |
| 0 | 0 |
| 42 | 18 |

The upper end is the point where the reservoir surface meets the slope. Every
node on that polyline is under 18 m of water or at its surface, so holding the
total head at 18 along it is exact. The **Type:** list also offers `reservoir` —
the kind built for a moving pool, which this boundary will be
switched to when the drawdown is added. On a standing pool with the polyline
fully submerged the two behave identically, so the steady build keeps the plain
`head`.

**Head 2 — the tailwater.** Press **Add boundary** again, leave **Type:** at
`head`, set **Head value (m):** to `2`, and enter the two points of the downstream
boundary:

| x | y |
| :---: | :---: |
| 105 | 2 |
| 110 | 0 |

**Exit face.** An exit face is the boundary where water may discharge to the
atmosphere, and its wet extent is an output rather than an input; the active-set
rule is worked through in [SEEP-2](seep02_johnson_dam.md#the-seepage-face). Set its
**Type:** to `exit face` and draw it over the whole downstream slope, from the
crest to the tailwater:

| x | y |
| :---: | :---: |
| 59 | 22 |
| 105 | 2 |

![The three boundaries on Set 1](images/seep03_studio_seep_bc.png)

The preview draws the selected boundary in bold and the others dimmed, so the
reservoir polyline stands out against the section as you check it. Everything not
named in the list is no-flow: the rock at elevation 0 that closes the section
along its base, the crest, and the part of the upstream face standing above the
reservoir.

The **Set 2 (rapid drawdown)** tab beside Set 1 is a second, separate boundary set
that a rapid-drawdown stability analysis uses. It stays empty on this model, and
so do the stage fields you will meet on the Transient dialog for the same reason.

Click **OK**, and save the model with **File → Save As** under a name of your own.

---

## Building the mesh

The model has no mesh yet. Build the one every number on this page is computed
on. Click **Run → Build Mesh…**

Set **Element type** to **Linear triangles (tri3)**. Head is a scalar field, so
there is nothing for a linear element to lock up on, and unlike a stability
analysis a transient seepage run puts no restriction on element order. If a
finite-element stability analysis will read its pore pressures from this
solution, it runs on this same mesh, and the FEM side requires quadratic
elements; for that workflow, build the mesh as
**Quadratic triangles (tri6)** from the start. We stay with seepage here, so
tri3 is sufficient.

Leave **Auto-size from geometry** ticked, and set **Size divisions** to `64`. The
grayed **Target element size** box does not follow the divisions — it keeps
whatever value it held — so the size actually used is the one the Log states when
the mesh is built, `Auto element size: 1.719 (slope width / 64 divisions)`. The
section is 110 m long, and 110/64 is 1.72 m. Leave the rest of the dialog alone.

Click **Build**. The mesh comes out at **614 nodes and 1,089 triangles**:

![The mesh, its two zones, and the boundary nodes](images/seep03_mesh.png){width=1000}

The blue squares are the **33 specified-head nodes**: the long run up the upstream
face is Head 1, and the short group at the downstream toe is Head 2. The red
circles are the **30 exit-face nodes** down the downstream slope. Use this plot to
check the mesh and the boundary conditions: confirm the elements came out near the
size the Log reported, and that the marked nodes trace exactly the boundaries
entered above — a polyline that missed its face would show as a gap in its
markers.

---

## The steady solution at full pool

Before the pool moves, the dam is in steady state under 18 m of water, and that
state is the field the transient run will start from. It is also the reference
against which every transient number on this page is compared.

If you opened the completed download rather than the starter file, this section
works for you too, with two small differences. That file has the schedule, so
its Run Seepage dialog has a **Run type** selector — choose **Steady** for this
section. And its reservoir boundary is already bound to the time series built two
sections below, so the Log opens with
`Series 'pool' read at t = 0 for the steady solve: reservoir value 18` — a
series-bound boundary is read at its starting value for a steady run, which at
t = 0 is the full pool. The solution below comes out identical either way.

Built as above, the model's reservoir boundary is the plain 18 m head. Click
**Run → Run Seep…**. The dialog offers
**Convergence tol** and **Max iterations** and nothing else — there is no
run-type selector yet, because
the model has no schedule for a transient run to follow. Leave both fields at
their defaults, `0.00010000` and `400`, and click **Run**.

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

Residuals this small can differ in their last digits between computers; the
iteration count and the flow do not.

The last column is the number of active exit-face nodes, and on this dam it
ends at **zero**. The iteration starts by holding 12 of the 30 nodes wet,
sheds them over four iterations, and from iteration 5 to the end holds **0 of 30**.
Once that set has been unchanged for ten iterations the solver finishes with
[Newton steps](../seep/overview.md#newton-steps), seven of them here, each counted
as an iteration, and one ordinary iteration then confirms the result. The
downstream slope never develops a seepage face on this model: the core drops the
head far enough that the phreatic surface stays inside the dam, below the dry
face, and comes out at the tailwater. The exit face was still the right boundary
to draw, because whether it is wet is not something you can know before solving —
here the solution shows it dry, and on the same dam with a more conductive core
it would not be.

In the **Display** panel, tick **Filled contours**. **Base material** already
reads `2: core`: the selector supplies the conductivity the flow-net scaling
runs on, and it opens on the zone whose k draws the net as squares — in
[SEEP-2](seep02_johnson_dam.md#scaling-the-flow-net-on-a-zoned-section) we work
that rule through on a three-zone dam. Here that is the core: nearly the entire
head drop happens inside it, so the net is readable only there. Leave it.

![The full-pool steady solution](images/seep03_steady.png){width=1000}

**The total discharge is 0.165 m³/day per m** — per meter of dam measured along
its axis. The head ranges from **2.000 m to 18.000 m**, the two boundary values
and nothing outside them. The pore pressure runs from **−78.2 kPa to 176.6 kPa**;
the negative end is the unsaturated soil above the phreatic surface, where
the pressure head ψ = *h* − *z* (*z* the elevation) is negative.

<!-- test: file=files/xslope_earth_dam_drawdown.xlsx, type=seep, element_type=tri3, size_divisions=64, expected_flowrate=0.16531, tolerance=0.005 -->

The heavy black line is the phreatic surface, and the flow lines crowding into the
core show the same pattern. Read across the section, the surface stands at
**17.90 m at x = 50**, inside the core's upstream half, and at **3.52 m at
x = 63**, at the core's downstream toe. That is 14.4 m of the total 16 m head
drop taken across the core.
Downstream of it the surface runs low and nearly flat to the tailwater, which is
why the slope above it stays dry.

---

## Building the transient schedule

So far the pool level is constant. Here we define the pool's history and the
length of the run, and then make the reservoir boundary follow that history.

Click **Transient** in the Inputs dock — the row reads `off` before it is filled
in and `on` afterward.

![The whole schedule for this drawdown](images/seep03_studio_transient.png)

**Series names.** The left half of the dialog holds up to five named time series
sharing one time column, and the boxes across the top are their names. They start
with the input template's defaults, `t1` through `t5`. Type `pool` over `t1`.
The name is used later: a boundary becomes time-varying by having this exact
name typed into its value cell, which is the last step of this section, so choose
a name you will recognize there. A name column left blank is simply unused, which
is what `t2` through `t5` are on this model.

**The breakpoints.** Fill the first three rows of the table, one time and one pool
elevation each:

| time | pool |
| :---: | :---: |
| 0 | 18 |
| 2 | 18 |
| 47 | 2 |

A series runs **linearly between its entries** and is **held constant** before the
first and after the last, so those three rows are the entire schedule drawn at the top
of this page: flat at 18 from the start of the run through day 2, straight down to
2 by day 47, and flat at 2 from there to the end. The first row
also sets the starting state, because the initial condition is a steady solve at
the t = 0 value, so `0, 18` starts the run from the full-pool solution
computed above. The second row provides a check: with the pool still at 18 on day 2,
the frame saved there should show a field that has not moved. Repeating a *time*
on two rows instead, with two different values, would give a vertical step rather
than a ramp; [time series](../seep/transient.md#time-series) has the full set of
breakpoint rules.

**Duration (day).** Set it to `360`. This is how long the run lasts; choose a
value long enough to cover the period of interest. Here the
drawdown itself is over on day 47, but the dam goes on draining for months
afterward, and 360 days is long enough for the outflow to fall to two thousandths
of its peak — measured further down this page. A run that stops at day 47 shows
the dam at the end of drawdown, when the lag is largest; this one also shows the
state it settles to.

**Save interval (day).** Set it to `60`. The solver takes hundreds of steps but
stores only the frames you ask for, and this field lays down a regular grid of
them: 60, 120, 180, 240, 300 and 360. Left blank, it defaults to roughly fifty
frames spread over the duration. A coarse grid like this one is the right choice
when it is paired with the next field.

**Extra save times.** Press **Add** under the list and enter `2`, `15`, `30`, `47`
and `80`. These are the instants of interest during the drawdown that the regular
grid would miss: the end of the hold, the middle and the end of the ramp, and one
point just past it. Anything you will want to look at later has to be on this list,
because a time that is not a saved frame is served by running again with that time
added — never by interpolating between two frames, since a field blended from two
solutions does not satisfy the governing equation.

**Stage 1 time (day), Stage 2 time (day) and Stability time (day).** Leave all
three blank. They
belong to [rapid-drawdown staging](../seep/transient.md#rapid-drawdown-staging),
used when a stability analysis consumes a transient solution and needs particular
instants marked in it — the subject of [COMBO-3](combo03_fs_vs_time.md). This page
does not use them; the Set 2 boundary tab left empty earlier belongs to the same
procedure.

The plot on the right redraws as you type, so the schedule is visible before
anything is run: the pool held at elevation 18 for two days, the ramp down to
elevation 2 at day 47, and a dotted line holding it there to the end of the run.
Click **OK**.

### Binding the reservoir boundary to the series

The reservoir boundary does not yet follow the schedule. Reopen **Seep BC**, select
**Head 1**, and change two fields.

Set **Type:** to `reservoir`. A `head` boundary holds every node of its polyline at
the value at all times, which is correct for a boundary that stays submerged and
wrong for one the water is leaving. A `reservoir` boundary holds a node at the
pool's head only while that node is at or below the water level, and converts
any node the falling water has left standing above it to an exit face — which is
what an upstream face becomes once the pool has dropped past it. [Head types](../seep/transient.md#head-types-head-and-reservoir)
describes both. On a steady problem the choice makes no difference as long as the
polyline is drawn no higher than the level, as it is here: every node on it is
submerged either way. Drawn above its own level, a constant-value reservoir face
leaves the nodes standing above it no-flow: a level that never moves never covers
them, so it never uncovers them either.

Then clear the **Head value (m):** field and type `pool` in place of the number
18. That is all it takes to make a boundary condition time-varying: a value
cell holding the name of a series is driven by that series instead of by a
constant. Click **OK**.

### The finished inputs

The Inputs plot now shows the time-varying boundary:

![The finished model](images/seep03_inputs.png){width=1000}

The heavy dashed line up the upstream face is the **reservoir boundary**, and the
legend under the axes names the two waterlines the transient symbology adds:
**Reservoir Level (t = 0, t = end)**, drawn at elevation 18 and at elevation 2 with
their inverted triangles. Before the binding there was one upstream waterline and
it did not move; now the plot shows where the pool starts and where it ends. The
short dark dashed segment and pale line at the downstream toe are the tailwater
head of 2, and the heavy red dashed line down the downstream slope is the exit
face.

Save the model. The completed file calls it `xslope_earth_dam_drawdown.xlsx`.

---

## Running the transient seepage analysis

Click **Run → Run Seep…** again. The dialog now has one more control than it had
for the steady run:

![The Run Seepage dialog with a transient run selected](images/seep03_studio_run_seep.png)

**Run type** appears only on a file that has a schedule, and it offers the
choice between solving the model as it stands and stepping it through the
schedule. Set it to **Transient (time-dependent)**.

**Convergence tol** grays out the moment **Transient** is chosen. It belongs to
the steady solve — the nonlinear iteration we measured on the unconfined problem
in SEEP-2 — while the transient run has its own step-size control, set from how
fast the field is changing. **Max iterations** stays active and jumps
from `400` to `2000`, because the transient run still has one steady solve to make: the
initial condition, which is that same nonlinear iteration at full pool. Leave it
at 2000.

The **Model checks** panel reports **No problems found for this run.** with
**2 notes** collapsed beneath it. Opening them shows how the anisotropy in the
material table is read: both materials have `k1` ≠ `k2` with `alpha`
blank, so the major conductivity is taken along +x on each. That is what this
model intends, so the notes are confirmation rather than a problem.

Click **Run**. The run first solves its initial condition — the same unconfined
iteration as the steady run above, at the tighter tolerance it sets for itself —
and then prints a line per saved frame:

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

**The run saved twelve frames, from three lists.** The saved times are the union
of every source of save times: t = 0 always, the six times on the save-interval grid, the five
extra save times, and the three breakpoints of the `pool` series. Overlaps are
dropped, leaving 0, 2, 15, 30, 47, 60, 80, 120, 180, 240, 300 and 360.
[Saved-frame schedule](../seep/transient.md#saved-frame-schedule) states the rule
in full. Nothing on this file contributes stage times, since those fields were
left blank.

**The run took 594 steps to produce those 12 frames**, and the running count in
the log shows where they were spent. It reaches day 47 on step 261 — **the first 47 days are
13% of the run's duration but take 44% of its steps** — and it covers the last 180 days in
**21 steps**. The step size is chosen from how fast the field is moving, so the step
count shows how fast the field changes: the dam is changing quickly while the pool is falling
and barely at all by the end.

---

## Reading the frames

A transient run opens in a **Seep · Transient** tab holding all twelve frames,
with a play bar under the plot. The tab has a
Display panel of its own, so the **Filled contours** you ticked on the steady
view does not follow you here. The frames open as line contours at 20 levels with
no arrows. To see them as the figure below draws them, tick **Velocity vectors**
in that panel and set **Contour levels** to `12`:

![The play bar at day 30, mid drawdown](images/seep03_studio_playbar.png)

`|<` and `>|` jump to the first and last frame, `<` and `>` step one at a time,
**Play** animates through them at the **Speed** multiplier, and the **t =** box
takes a typed time and jumps to the nearest saved frame. The title shows the
frame's time, and the subtitle shows **Inflow 0 / Outflow 1.668 m³/day per m**
— two numbers where a steady solution reports one, because under storage exchange
the water entering and the water leaving are no longer the same.

The frame shown is day 30, in the middle of the drawdown, and it shows the main
features of the problem in one picture. The pool has fallen to elevation 8. The phreatic surface
inside the dam still stands at elevation 13.3 over the core, more than 5 m above
the water that used to hold it up.

The arrows are **velocity vectors**, which is how direction is read on a transient
frame. The flow-line display we used in SEEP-2 is offered only for steady
solutions: flow lines are contours of a stream function, and a stream function
exists only where the flow field is divergence-free, which storage exchange
breaks — water is appearing from and disappearing into the soil throughout the
section. The [outputs](../seep/transient.md#outputs) section states this. The
vectors in the upstream shell point back *toward* the reservoir: with the pool
down to elevation 8 and still falling, the shell drains out through the face it
was filled through.

The play bar shows one frame at a time, drawn as line contours with the
velocity vectors you ticked, each frame scaled to itself. The figure
below draws four of the saved frames differently, as one picture: filled
contours, no vectors, and a single color scale pinned across the panels — which
the play bar does not do — so the panels can be compared directly:

![Four frames: the initial condition, mid drawdown, the end of drawdown, and recovery](images/seep03_frames.png){width=1000}

**t = 0, the initial condition.** The full-pool steady solution, and the same one
we solved on its own in the previous section.

**t = 15, mid drawdown.** The pool has dropped to elevation 13.4. The phreatic
surface in the upstream shell has followed it down and largely flattened, but it
still climbs about 2 m on its way in — 13.4 m where it leaves the face against
15.5 m over the middle of the core at x = 54.5 — and the head field inside the
core has hardly moved.

**t = 47, the end of drawdown, and the largest lag.** The pool is at elevation 2
and the drawdown is complete, but the water table inside the core stands at
**elevation 10.6** — a lag of **8.6 m, more than half the entire 16 m drawdown**,
still in place at the instant the pool reaches its final level. The warm area over
the core is soil the drawdown has not drained yet: every node in it sits above the
water table, at negative pressure. The pore pressure that a rapid-drawdown
stability check accounts for is below that area, in the paler region — a water table at elevation 10.6 inside the dam against a pool at
elevation 2 outside it. The upstream shell has lost the water pressure that was
holding it up from outside while the core has kept the water pressure pushing
outward from within.

**t = 120, recovery.** The warm area is nearly gone — a faint rise over the core is
all that remains — and the surface is settling toward the new pool level. Measured
over the core at the same station, the lag is down from 8.6 m on day 47 to 4.7 m
on day 80, 2.1 m on this frame, and 0.7 m on day 180, and by day 360 the whole
surface is within **0.05 m** of the pool it stands over.

---

## The head history inside the core and the shell

The frames show the lag as a shape. Following two points through every frame shows
it as a history, and puts numbers on how far apart the two zones get. One point
sits in the middle of the core, at (54.5, 8.9), and one in the upstream shell at
the same elevation, (30.7, 8.9), so the comparison is like for like; a third at
(75.3, 6.8) in the downstream shell gives a control — a point the reservoir never
supplied.

The figure below is not from a Studio display option — the
solution views show one frame at a time. But the saved frames sit on disk beside
the model, and the **assistant** can plot them: ask it
*"Plot total head versus time at (54.5, 8.9) and (30.7, 8.9) from the saved
transient frames, with the pool schedule overlaid"* and it will build the same
kind of figure from the same data.

![Total head against time at three points](images/seep03_history.png){width=1000}

The gray dashed line is the pool, the shaded band is the drawdown window, and the
three solid traces are the points. The table gives the values at four instants:

| t (day) | pool (m) | core *h* (m) | shell *h* (m) | core ψ (m) | shell ψ (m) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 18.00 | 13.58 | 17.98 | +4.68 | +9.08 |
| 30 | 8.04 | 10.51 | 9.85 | +1.61 | +0.95 |
| 47 | 2.00 | 9.33 | 6.59 | +0.43 | −2.31 |
| 120 | 2.00 | 3.06 | 2.71 | −5.84 | −6.19 |

<!-- test: file=files/xslope_earth_dam_drawdown.xlsx, type=tseep_head, element_type=tri3, size_divisions=64, time=47, points=54.5:8.9:9.329;30.7:8.9:6.591;75.3:6.8:3.150, tolerance=0.05 -->

At full pool the shell point stands at **17.98 m** and the core point at
**13.58 m** — the shell is **4.40 m higher**, which is just the steady picture
again: the core is what the head drops across, so a point inside it is already
partway down.

Over the 45 days of drawdown the two exchange places. The shell point loses
**11.39 m** of head, nearly three quarters of the 16 m the pool itself dropped.
The core point loses **4.25 m**, little more than a quarter of it. The traces cross
at **t ≈ 25 day**, marked on the figure, and by
the end of the drawdown the core stands **2.74 m above** the shell it began 4.40 m
below. They do not come back together until about day 180.

The pressure head ψ in the last two columns shows what that means for the soil.
At day 47 the shell point has gone **unsaturated**, at ψ = −2.31 m, while
the core point 24 m away at the same elevation is **still saturated** at
ψ = +0.43 m. The water table has passed below one and not the other.

The downstream shell point changes little: its head falls just over a meter —
from 4.20 m to 3.15 m — over the whole drawdown. The core takes most of the head
drop, so this point was never supplied directly by the reservoir, and removing
the reservoir has little effect on it.

---

## Inflow, outflow, and the water released from storage

The frames and the histories both describe the field. The water budget shows
where the water in those frames came from. Each saved frame reports the flow across the boundary in each direction:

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

The first two rows are the check the two-day hold was entered for: inflow equals
outflow at **0.16531**, which is the steady discharge computed at full pool, and it
is unchanged on day 2. The run starts from a genuine steady state and stays in it
until the pool begins to fall.

**The inflow then goes to zero and stays there.** Once the level starts falling,
the upstream face stops being a source. The first frame to record that is t = 15,
and from there to the end of the run — 345 days — nothing enters the dam at all.

**The outflow peaks at 1.6682 on day 30**, which is **ten times** the steady
discharge the same dam passed under a full reservoir. Every bit of that is water
the soil is giving up: it cannot be water arriving from the reservoir, because
there is none. This water is released from storage, which is why a
drawdown cannot be modeled by rerunning the steady problem at the lower pool — a
steady solve at elevation 2 would report a small discharge and no lag at all.

**Late in the run the outflow decays toward the new steady state.** It drops by
roughly a factor of two and a half between successive frames at the end of the
run — 0.05392, 0.01937, 0.00757, 0.00298 — which is what a diffusive relaxation
looks like, and
finishes at **0.18% of the peak**. That decay and the 0.05 m of remaining lag from
the frames are the same statement made two ways: by day 360 there is almost
nothing left to drain.

The solver also keeps a running ledger of the whole run, which is the transient
counterpart of the steady solver's flow-closure check. Over the 360 days,
**106.946 m³ per m of dam crossed the boundary outward**, and the soil released
**106.950 m³ per m** from storage. Those two are the same volume counted two
ways, so their difference is a measure of how well the run conserved water: over
the whole run it comes to **0.004% of the volume transferred**. That difference is
the `mass-balance closure` printed on each frame line of the log — a running
figure, the imbalance accumulated up to that instant rather than the frame's own.
It stays below 0.01% for the whole run, largest at **0.007%** on day 15, while the
pool is still falling.
It is defined under [The ledger](../seep/transient.md#mass-balance-ledger).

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
