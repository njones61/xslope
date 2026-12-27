# Running Analyses

Studio runs the same limit equilibrium, seepage, and finite element analyses as the
`xslope` library. Choose the analysis with the **Mode** switch on the toolbar (**LEM**,
**Seepage**, or **FEM**), then click **Run**. The button's label follows the mode: **Run
LEM…**, **Run Seep…**, or **Run FEM…**. Each opens a dialog of run options. While an
analysis runs, its progress shows in the [Log pane](interface.md#the-log-pane), and
**Cancel** on the status bar stops it. A canceled or failed run leaves the model and its
earlier results as they were.

---

## Model checks before a run

Each Run dialog checks the model before the analysis starts. The **Model checks** column
lists what it finds, one line per finding, with the full text of the selected line below
the list. There are three kinds of finding:

- An **error** means the run would fail or give a wrong answer. **Run** is disabled until
  it is fixed.
- A **warning** means the model matches a pattern that has given wrong answers before. The
  run can still go ahead.
- A **note** records a default that was applied or an input that has no effect.

In this example the model has no failure surface, which is an error:

![Run LEM dialog with an error and a button that fixes it](images/analysis_run_lem_preflight.png)

Some findings have a button that fixes the problem, such as **Generate starting circles…**
here. The button shows the change and asks before applying it, and the change can be
undone like any other edit. The checks can generate starting circles from the slope
geometry, reverse a load or piezometric line entered right to left, and add standing
water to the model, either as a distributed load or by switching the model to
[automatic water loads](../usage/input_template.md#worksheet-main).

---

## Limit equilibrium (LEM)

In **LEM** mode, **Run LEM…** opens this dialog:

![Run LEM dialog](images/analysis_run_lem_dialog.png)

| Option | Description |
| --- | --- |
| **Method** | OMS, Bishop, Janbu, Corps of Engineers, Lowe & Karafiath, Spencer, or Morgenstern–Price. OMS and Bishop apply to circles only. |
| **Analysis** | **Single surface** analyzes the first circle, or the non-circular surface, as entered. **Auto search** starts there and searches for the critical surface. |
| **Surface** | Circular or non-circular, for a model that defines both. The choice is saved in the model. |
| **Number of slices** | The number of slices in each surface. |
| **Tension cutoff** | Ends a slip surface at a vertical dry crack where the soil at the crest would carry more tension than its `t_cut`. The choice is saved in the model. See [Tension Cutoff](../lem/overview.md#tension-cutoff). |
| **Rapid drawdown** | Runs the three-stage [rapid drawdown](../lem/rapid.md) analysis. |
| **Seismic** | **Find the yield coefficient k_y** finds the seismic coefficient at which the factor of safety is 1 (see [Yield Coefficient](../seismic/yield_coefficient.md)). **Two-stage seismic** runs the [two-stage pseudostatic analysis](../seismic/two_stage.md), and **Stage 2 strength** and **Strength factor** set how stage 2 takes the undrained strength. The two can be combined with each other, but not with **Rapid drawdown**. |
| **Composite surfaces** | Lets a circle that cuts below the base of the model follow the base between the two crossings. Use it when the base is bedrock or a weak seam on bedrock, not when it is simply where the model stops. See [Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces). |
| **Grid search** | Starts the circular search from a grid of centers and tangent elevations as well as from the circles sheet. Use it when you don't know where the critical circle is: a search from a single circle can settle on a local minimum 20% or more too high. See [Grid Seeding](../lem/search.md#grid-seeding-global-search). |
| **Diagnostic output** | Writes more detail to the Log pane. |
| **Ignore surficial (skin) failures** | Rejects surfaces shallower than **Min slip depth**. On a cohesionless face, the search otherwise finds a very shallow slide at the face instead of a deep mechanism. See [how to choose the depth](../fem/solver.md#surficial-skin-failures-and-the-minimum-slip-depth-filter). |
| **Search tolerances** | The search stops when the factor of safety changes by less than **FS tol** between refinements. **Geometric tol** and **Max iterations** are backstops. |
| **Seepage time** | For a model with transient seepage, the instant whose pore pressures the run uses. See [Seepage time](#seepage-time). |

A single-surface run opens **LEM · Solution**, which shows the surface with its slices,
base stresses, and line of thrust. A search also opens **LEM · Search**, which shows every
trial surface, the critical surface, and the path the search took:

![LEM Search view](images/analysis_lem_search.png)

![LEM Solution view](images/analysis_lem_solution.png)

If the solution has admissibility problems, such as tension at the base of a slice or a
line of thrust outside the slices, an amber strip at the top of **LEM · Solution** lists
them:

![LEM Solution with admissibility warnings](images/analysis_solution_warnings.png)

The warnings do not change the factor of safety, but they mean the forces behind it are
questionable. Some matter more than others; see [Interpreting the Admissibility
Warnings](../lem/spencer.md#interpreting-the-admissibility-warnings).

When a rapid drawdown surface crosses no material with d and ψ, a note above the plot
explains that drained strengths were used. See [Surfaces that cross no material with d and
ψ](../lem/rapid.md#drained-surfaces).

On a model with reinforcement, a table under the plot lists each place where the surface
crosses a line, with the force the line applies there and what limits it. See [Forces at
the Crossings](../reinforcement/lem.md#forces-at-the-crossings).

![LEM Solution with the reinforcement forces at the crossings](images/analysis_crossing_table.png){width=1500}

### Newmark displacement {#newmark}

**Newmark…**, on the toolbar in **LEM** mode, computes how far the sliding mass moves
during an earthquake. It treats the mass as a rigid block that slides whenever the ground
acceleration exceeds the yield coefficient k_y. Choose the acceleration record (a PEER
`.AT2` file, or two columns of time and acceleration), how to scale it, and k_y, which is
filled in from the last run that found one:

![Newmark dialog](images/analysis_newmark_dialog.png)

The results open in **LEM · Newmark**: the record, and the velocity and displacement of
the block relative to the ground in both directions. See [Newmark
Displacement](../seismic/newmark.md).

---

## Parametric study

**Parametric…**, on the toolbar, runs an analysis many times while it varies an input, and
plots how the result changes. It works in all three modes, and in Seepage and FEM mode it
needs a mesh. The **Mode** selector at the top of its dialog picks the study:

| Study | Description |
| --- | --- |
| **Sensitivity** | Varies several inputs one at a time and shows how much each one changes the factor of safety. |
| **Design** | Varies one input to find the value that gives a target factor of safety. |
| **Back-Analysis** | Varies one input to find the value at which the factor of safety is 1, for a slope that has failed. |
| **Factor of safety vs time** | Computes the factor of safety at the saved instants of a transient seepage solution. |

[Parametric Studies](../parametric/index.md) explains each study with a worked example.

In LEM mode, the dialog sets the **Method**, the **Number of slices**, and the input to
vary: a **Material** and one of its properties, or the seismic coefficient. **Re-search
the critical surface at each step** is on by default, because the critical surface moves
as the input changes. With it off, each step solves only the entered surface, which is
faster.

For a sensitivity study, pick each input and click **Add parameter** to add it to the
table, with the range to vary it over (**±%**):

![Sensitivity dialog](images/analysis_sensitivity_dialog.png)

The **σ** button on a row sets its range to plus and minus one standard deviation, taken
from the model's reliability inputs. **Plot type** chooses a tornado (the default),
scaled-sensitivity bars, or a spider plot. For an LEM model with standard deviations, it
also offers a variance Pareto and a Monte Carlo rank correlation, which use every input
that has a standard deviation. The [Sensitivity](../parametric/sensitivity.md#sensitivity-plots)
page shows each plot.

For a design study, set the range of the input (**From** and **To**), the number of
**Steps**, and the **Target FS**. A back-analysis study has the same controls, and its
target defaults to 1.0:

![Design dialog](images/analysis_sensitivity_dialog_design.png)

### Factor of safety vs time

This study computes the factor of safety at instants of a [transient
seepage](../seep/transient.md) solution, such as during a reservoir drawdown. It needs a
transient seepage solution and at least one material with `u = seep`, and it runs in LEM
and FEM mode. In place of the input to vary, the dialog lists the saved instants, all
ticked:

![Parametric dialog in Factor of safety vs time mode](images/analysis_sensitivity_fs_time_dialog.png)

Each instant is a full stability analysis, so untick some to shorten a long run. Tick
**Grid search** when the critical surface moves from one part of the section to another,
for example from the downstream face at full pool to the upstream face during drawdown.
In LEM mode, **Rapid drawdown at each time** runs a three-stage [rapid
drawdown](../lem/rapid.md) at each instant, with stage 1 at the tseep sheet's stage 1
time, normally full pool at the start. It needs materials with the drawdown strengths d
and ψ. See [Factor of safety versus
time](../parametric/sensitivity.md#factor-of-safety-versus-time).

### Results

Each study opens its result in a tab named for the mode, such as **LEM · Sensitivity**. A
sensitivity study opens on the tornado plot: one bar per input, the widest at the top,
with the base-case factor of safety as a vertical line:

![Sensitivity tornado](images/analysis_sensitivity_tornado.png)

Double-click a bar to see that input's full curve of factor of safety against value:

![Per-parameter FS curve](images/analysis_sensitivity_curve.png)

A design or back-analysis study plots the factor of safety against the input and marks
the value that reaches the target:

![Design curve with crossing](images/analysis_sensitivity_design_curve.png)

If the range never reaches the target, a note gives the factors of safety the range
covered and which way to widen it:

![Design curve that misses the target](images/analysis_sensitivity_design_miss.png)

A factor of safety vs time study plots the factor of safety at each instant, marks the
lowest, and draws the reservoir schedule faintly behind it:

![FS vs Time result tab](images/analysis_sensitivity_fs_time.png)

With **Rapid drawdown at each time**, the same plot opens in a tab named **Drawdown vs
Time**.

Each result has a **Table** tab with the numbers behind the plot, and **Save CSV…** writes
them to a file.

### FEM and Seepage mode

In **FEM** mode, each step is a full strength reduction (SSRM) search, which can take
minutes. In **Seepage** mode, the result is the total flow q through the section instead of
a factor of safety, and a design study targets a flow. The solver settings in the dialog
change with the mode:

![Parametric dialog in FEM mode](images/analysis_sensitivity_dialog_fem.png)

![Parametric dialog in Seepage mode](images/analysis_sensitivity_dialog_seep.png)

---

## Reliability analysis

**Reliability…**, on the toolbar, computes the reliability index β and the probability of
failure from the standard deviations of the material properties (the σ columns of the mat
sheet). It runs in LEM and FEM mode, and in FEM mode it needs a mesh. The **Method**
selector offers three methods:

| Method | Description |
| --- | --- |
| **Taylor series** | Solves at the most likely values, then once with each uncertain input raised and once with it lowered by one standard deviation: 1 + 2N solves for N inputs. LEM and FEM. |
| **Monte Carlo** | Samples the inputs at random and solves each sample on a fixed surface. It takes about 10,000 solves, so it is LEM only. |
| **Response surface** | Fits a quadratic to a few dozen solves, checks the fit against more solves, and samples it ten million times. This resolves a small probability of failure. LEM only. |

The dialog lists the standard deviations in the model, with each value's coefficient of
variation, so you can check what the run will vary:

![Reliability dialog (LEM)](images/analysis_reliability_dialog_lem.png)

For Monte Carlo, set the number of samples, the random seed, a normal or lognormal
distribution, and random or Latin hypercube sampling. **Stop when P_f converges** ends the
run early once the probability of failure is known to within the tolerance you set. See
[Monte Carlo](../reliability/monte_carlo.md).

In FEM mode only the Taylor series is available, and each factor of safety comes from an
SSRM search:

![Reliability dialog (FEM)](images/analysis_reliability_dialog_fem.png)

The run summary gives the factor of safety and its standard deviation, and β and the
probability of failure for both a normal and a lognormal distribution. The Log pane lists
the result for each input. The result view depends on the method:

| Method | Result tab |
| --- | --- |
| **Taylor series (LEM)** | **LEM · Reliability**: the critical surface at the most likely values, and the critical surfaces with each input raised (F⁺) or lowered (F⁻) by one standard deviation. |
| **Monte Carlo (LEM)** | **LEM · Reliability MC**: a histogram of the factor of safety, with the FS = 1 line and fitted normal and lognormal curves. Its **Convergence** tab plots the probability of failure against the number of samples. |
| **Response surface (LEM)** | **LEM · Reliability RS**: the same histogram, drawn from 10,000 of the samples. The fit and its accuracy check are in the Log pane. |
| **Taylor series (FEM)** | **FEM · Solution**: the deformation at the most likely values. |

![LEM Reliability view](images/analysis_lem_reliability.png)

![Monte Carlo reliability histogram](images/analysis_reliability_mc_histogram.png)

![Monte Carlo convergence tab: the running probability of failure with its 95% confidence band](images/analysis_reliability_mc_convergence.png)

Each view has a **Table** tab, and **Save CSV…** writes it to a file. [Reliability
Analysis](../reliability/index.md) explains the methods with worked examples.

---

## Building a mesh

Seepage and FEM analyses run on a finite element mesh. In **Seepage** or **FEM** mode,
click **Build Mesh**:

![Build Mesh dialog](images/analysis_build_mesh_dialog.png)

| Option | Description |
| --- | --- |
| **Element type** | `tri3`, `tri6`, `quad4`, `quad8`, or `quad9`. |
| **Target size** | The element size, entered directly or as the slope width divided by a number of divisions. |
| **1D element size** | A smaller size along reinforcement and pile lines. The soil elements next to the lines are refined too, and grow back to the target size away from them. Blank uses the target size. The value is saved in the model. |
| **Quadrilateral style** | **Free** (recommended), or **Structured where possible**, which fills grid-like zones with rows of quads. Quad elements only. See [Quadrilateral Meshing Styles](../fem/mesh.md#quadrilateral-meshing-styles). |
| **Refine near features** | Makes the elements smaller near reinforcement and pile lines, crack tips, and thin zones, down to the target size divided by the **Refinement factor**. Off by default. |
| **Refine thin zones** | Meshes each thin material zone with about four rows of elements across it. A zone only one element thick gives a factor of safety that is too high, because a shear band cannot form across it. On by default when every material has a Young's modulus. See [Thin material zones](../fem/mesh.md#thin-material-zones). |

The mesh is saved next to the model as `<model>_mesh.json`. It appears at once in the
**Seep · Mesh** and **FEM · Mesh** tabs, each with its boundary conditions, and both are
redrawn when an input they show changes. A change to the geometry clears the mesh and its
tabs, and the mesh must be built again before the next Seepage or FEM run.

![Seep · Mesh view](images/analysis_seep_mesh.png)

Meshing uses gmsh, which is installed with the `fem` extra:
`pip install "xslope[gui,fem]"`. See [Installation](index.md#installation).

---

## Seepage

In **Seepage** mode, **Run Seep…** opens this dialog:

![Run Seep dialog](images/analysis_run_seep_dialog.png)

Set the convergence tolerance and the maximum number of iterations. A steady run solves
each set of boundary conditions in the model: one for most models, and two for a rapid
drawdown.

The solution opens in **Seep · Solution**, beside **Seep · Mesh**. A second set of boundary
conditions gets its own pair of tabs, **Seep · Mesh 2** and **Seep · Solution 2**. The
solution is saved next to the model as `<model>_seep.csv`, or `<model>_seep2.csv` for the
second set. Choose what to draw, such as head contours, flow lines, or velocity vectors,
on the view's [Display panel](#display-options-per-view):

![Seep Solution view](images/analysis_seep_solution.png)

### Flow trace {#flow-trace}

Tick **Flow trace** on the Display panel of **Seep · Solution** to animate the flow.
Particles move along the flow paths, each with a short streak behind it. Streaks are long
where the water moves fast and short where it moves slowly, so flow through a filter or
under a cutoff stands out. Slow zones are sped up so that they still move visibly, but the
paths are unchanged. Particles start along the inflow boundaries and across the wetted
area, and stop where the water leaves the model.

**Trace particles** sets how many particles show at once. The streaks are easiest to see
over pale colors: lower **Fill opacity**, and turn off **Contour lines** and **Flow
lines**. The play bar under the plot pauses the animation, and **Save animation…** saves
one loop as an animated GIF, or as an MP4 if ffmpeg is installed. Flow trace is available
for a steady solution only.

![Seep · Solution view with the flow trace and its play bar](images/analysis_seep_flow_trace.png){width=683}

---

## Transient seepage

A model with a **tseep** sheet can also be run as transient seepage, for example to follow
the water in a dam as its reservoir is drawn down. In the Run Seep dialog, set **Run type**
to **Transient (time-dependent)**:

![Run Seep dialog in Transient mode](images/analysis_run_seep_transient.png)

The run steps through time and saves a series of frames, each a full seepage solution at
one instant. The duration, the save times, and the boundary condition time series are
model inputs, set under **Inputs → Transient** (see [Transient
seepage](editing.md#transient-seepage)). [Transient Seepage](../seep/transient.md)
explains the method.

The results open in **Seep · Transient**, which draws one frame at a time in the same way
as **Seep · Solution**. The title gives the time, and the inflow and outflow at that
time. The buttons under the plot step through the frames or play them, the slider moves
to any frame, and typing a time in **t =** jumps to the nearest saved frame. **Save
animation…** saves the frames as an animated GIF, or as an MP4 if ffmpeg is installed.

![Seep · Transient view with the play bar](images/analysis_seep_transient_playbar.png)

A transient frame has no flow net, so **Flow lines** and **Flow trace** are not offered;
use velocity vectors to see the direction of flow. The frames are saved next to the model
as `<model>_tseep.csv` and reload when the file is opened.

An LEM or FEM run on a transient model takes its pore pressures from one frame, chosen
under **Seepage time** in the Run dialog. A rapid drawdown LEM run takes two frames, one
for each stage; see [Rapid Drawdown from a Transient
Solution](../lem/rapid.md#transient-solution).

### Seepage time {#seepage-time}

When a transient solution is loaded, the **Run LEM** and **Run FEM** dialogs have a
**Seepage time** group. It picks the instant whose pore pressures the run uses:

- **Saved frame**: one of the times the solution saved.
- **Frame shown in the results viewer**: the frame **Seep · Transient** is showing.
- **Another time**: any time within the run. Pore pressures are never interpolated
  between frames, so the transient seepage analysis is run again with this time added to
  the saved times, and the stability analysis follows.

The group opens on the tseep sheet's stability time, or on the last saved frame if the
sheet gives none. Tick **Save as the model's stability time** to write the choice to the
tseep sheet. Until the transient seepage has been run, the group is disabled, and the
model checks block any run that needs its pore pressures.

### Rapid drawdown stage times {#stage-times}

With **Rapid drawdown** ticked, the group shows **Stage 1 time** and **Stage 2 time**
instead: the two instants the drawdown stages use. They are stored on the tseep sheet, and
can also be edited under [Inputs → Transient](editing.md#transient-seepage). Stage 2 must
come after stage 1 and within the run. A time the solution did not save is handled like
**Another time**.

---

## Finite element (FEM)

In **FEM** mode, start by building a mesh. **FEM · Mesh** then shows the mesh with its
supports (a fixed base, and the sides as **Side BC** sets them), the loads on its nodes,
and its reinforcement, piles, and joints. Use it to check the restraint and the loads
before you run:

![FEM · Mesh view](images/analysis_fem_mesh.png)

Tick **Pore pressure** on its Display panel to color each element by its pore pressure,
taken from the piezometric line, the seepage solution, or a pore pressure ratio. Ground
with no pore pressure is white, at the **Dry** end of the color bar. Choose the color ramp
and the **Contour interval**. A material whose water is not available yet, because there
is no seepage solution or no piezometric line, is named under the title. See [Pore
pressure](../fem/overview.md#pore-pressure).

![FEM · Mesh view with the pore pressure](images/analysis_fem_mesh_pore_pressure.png)

Then click **Run FEM…**:

![Run FEM dialog](images/analysis_run_fem_dialog.png){width=818}

**Analysis** chooses an **SSRM** search for the factor of safety, or a **Single** trial at a
strength reduction factor **F** that you set. A search starts from the bracket **F min**
to **F max** and narrows it until it is smaller than **Tolerance**. The other options
control how each trial is run and decided, and most can be left at their defaults. The
[Solver page](../fem/solver.md#run-settings) explains each one and when to change it.

**K0 initial stress** and **Tension SRF** are saved with the model. A change made here
goes into the model when the run finishes. How the sides of the model are held is part of
the model too, and is set by **Side BC** in [Global parameters](editing.md#global-parameters).

**SSR exclusions…** opens a list of the material zones. Untick a zone to keep it at full
strength during the search; see [SSR exclusion zones](../fem/solver.md#ssr-exclusion-zones).

![SSR exclusions dialog](images/analysis_ssr_exclude_dialog.png)

While the run goes, the Log pane shows each trial. The summary at the end gives the factor
of safety, the final bracket, and the run time. If it reports an [inconclusive
trial](../fem/solver.md#creep-trend), raise the **Iteration ceiling** or loosen the
**Tolerance**. If it reports that the factor of safety depends on the iteration limit,
raise **Max iterations per trial**. When the top trial of a search stopped at the
iteration limit undecided, or was counted as failed while it was still slowing, **Continue
with a higher limit…** on the **FEM · Solution** toolbar continues the run with a larger
limit (see [Continuation](../fem/solver.md#creep-trend)).

The run opens **FEM · Solution**:

![FEM · Solution view](images/analysis_fem_solution.png)

On its Display panel, **Plot type** chooses the deformed mesh, the viscoplastic shear
strain, the displacement vectors, or [the displacement against
F](../fem/overview.md#displacement-vs-f) for each trial. **Field state** chooses between
the mechanism captured at failure and the last converged solution. **Scale ×** sets how
much the displacements are magnified. On a model with joints, **Show joints** colors each
joint by its slip (see [What the results show](../fem/joints.md#what-the-results-show)).
The results are saved next to the model and reload when the file is opened; see [Exported
files](../fem/overview.md#exported-files).

**Strain min** and **Strain max** set the ends of the shear strain color scale. They are
Auto by default, which uses the smallest and largest strain in the field. Strains beyond a
limit are drawn in the end color, and the color bar shows an arrow at that end. The limits
change only the shading, not the results. Lower **Strain max** when one local
concentration takes the top of the scale and leaves the rest of the slip surface pale.
**Material boundaries** draws the boundaries between material zones over the plot, so you
can see which materials the mechanism passes through. In the figure below, Strain max is
0.06 and the boundaries are on:

![FEM · Solution with Strain max set and the material boundaries drawn](images/analysis_fem_solution_limits.png)

**1D Details…**, on the **FEM · Solution** toolbar, opens a panel for reinforcement and
piles. It plots the axial force along each reinforcement line against its capacity, and
the displacement, shear, moment, and soil reaction along each pile. **Export** saves the
plot and its data. Each line is labeled with its state, such as *within capacity*,
*pullout*, or *yielded*; see [The state of a line](../reinforcement/fem.md#the-state-of-a-line).
[FEM Reinforcement](../reinforcement/fem.md#inspecting-the-results) and [FEM
Piles](../piles/fem.md#inspecting-the-results) explain how to read the results.

---

## Display options per view

Each view has its own **Display** panel in the left dock, with the options for that plot,
such as slice numbers and the tension crack on **LEM · Solution**, contours and flow lines on **Seep ·
Solution**, and the plot type on **FEM · Solution**. Changing an option redraws the view
without running the analysis again. See [The Display dock](interface.md#the-display-dock).

![A Display panel](images/analysis_display_panel.png)

---

## Exporting views: images and DXF

To save a plot, right-click it and choose **Save image…**. Every plot has this menu,
including the previews in the input editors. Choose the file type in the save dialog:

- **Image**: PNG, PDF, or SVG.
- **DXF (rendered view)**: the picture as a layered DXF, to place in a CAD drawing. It is
  offered for views of the cross-section, not for charts. To exchange geometry with CAD,
  use the geometry export below instead.

---

## DXF import and export

**File → Export Geometry (DXF)…** writes the model geometry to a DXF, with each material
zone on its own layer, and the profile lines, circles, reinforcement, distributed loads,
and piezometric lines on layers of their own.

**File → Import DXF…** reads a DXF drawn in XSLOPE or any CAD program. It lists the layers
in the drawing and lets you choose what each one is: a material zone, a profile line, a
piezometric line, a distributed load, reinforcement, failure circles, or nothing:

![DXF import wizard](images/analysis_dxf_import_wizard.png)

The geometry comes in complete. Values the drawing does not hold, such as material
properties and load magnitudes, come in as placeholders to fill in. The import replaces
the open model. See [DXF Import/Export](../usage/dxf.md) for the layer names and how the
import sets the water loads.

---

## GeoStudio and Rocscience models

Studio imports complete models, with their materials, water, loads, and seismic
coefficients, from GeoStudio SLOPE/W (**File → Import GeoStudio (SLOPE/W)…**), Rocscience
Slide2 (**File → Import Slide2…**), and Rocscience RS2 (**File → Import RS2 (.fez)…**).
It also exports to SLOPE/W.

A GeoStudio file usually holds several analyses of the same geometry, and they can differ
in their materials as well as their slip surfaces. The import asks which one to bring in:

![GeoStudio import — choosing an analysis](images/analysis_gsz_import_dialog.png)

A Slide2 file can hold several scenarios, and the import asks which one in the same way.
An RS2 file holds one model.

Anything that does not come across is listed in a notes dialog and in the Log pane.
[GeoStudio Import/Export](../usage/geostudio.md) and [Rocscience
Import](../usage/rocscience.md) explain how each import converts the water, strengths, and
loads, and what it leaves out.

**File → Export to GeoStudio (SLOPE/W)…** writes the model as a `.gsz`. It needs a model
built from material zones (polygons), not profile lines.
