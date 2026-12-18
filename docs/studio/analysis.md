# Running Analyses

Studio runs the same LEM, seepage, and FEM analyses as the `xslope` library, each
behind a run-options dialog. Long solves run on a background thread, so the window
stays responsive, with live output in the [Log pane](interface.md#the-log-pane)
and a Cancel button.

Pick the analysis type on the toolbar's **Mode** switch — **LEM**, **Seepage** or
**FEM**, one click or `Ctrl+1` / `Ctrl+2` / `Ctrl+3` — then click **Run** (its label
follows the mode: **Run LEM…**, **Run Seep…**, **Run FEM…**).

---

## Model checks before a run

Every run dialog checks the model against what the analysis it is about to start
actually needs, and shows the result in a **Model checks** column beside the run
controls. The checks target inputs that give an answer that looks reasonable but is wrong:
a blank pore-pressure ratio, a hydraulic conductivity of zero, a material with no tensile cap,
a boundary set that drives no flow. Each of those runs to completion and returns a wrong
number. The checks report these before the solve rather than after the report.

The column is a **list**: one line per finding, marked with its severity, with the
full text of the selected line underneath it. The dialog opens on the first error,
or on the first line when there is none, so the most serious finding is always the one
on screen. A check that fires once per material — four materials with no
tensile cap, say — takes **one line, not four**: the line gives how many and which
(*"… — 4 materials: 1 ('Shell'), 2 ('Core'), 3 ('Clay'), 4 ('Sand')"*), and the
detail states the explanation they share once, with each material's own numbers
under it. Anything the checks offer to fix is offered once, on that one entry.

Findings come in three severities, and they behave differently:

- An **error** means the run would crash, or would produce a provably wrong
  answer. **Run** is disabled while one stands, and the message names the sheet
  and the field it is about.
- A **warning** means the run will proceed and the answer may well be fine, but
  the model matches a pattern that has produced wrong answers before. A warning
  **never blocks a run**. It is shown beside the button so that it can be weighed
  before the run starts.
- A **note** records a default that was applied or an input that is inert. Notes
  are collapsed behind a *n notes* line, available without being in the way.

Here the circles sheet is empty, so there is no surface to analyze — an error, and
**Run** is grayed out until it is resolved:

![Run LEM with an error and a remedy button](images/analysis_run_lem_preflight.png)

The button under the finding's text is a **remedy**: a fix the check can offer for
what it found. A remedy is always offered and never applied automatically, because an
unrequested change would make the model stop matching the file you entered. Pressing the button first shows exactly what the
change would be (*"Add 6 starting circles to the circles sheet: …"*); applying it
lands on the normal undo stack, is saved like any other edit, and re-runs the checks
so the list reflects the model that would now run. A remedy that cannot fully
succeed on this model — a piezometric line whose x values rise and then fall cannot
simply be reversed — shows its button dimmed, with the reason as its tooltip, rather
than failing when pressed.

The checks offer these fixes: reverse a load or piezometric line entered
right-to-left, generate a starting set of circles from the slope geometry, add
standing water as a distributed load (manual water-load models), and switch a model
to [automatic water loads](../usage/input_template.md#worksheet-main), which is the better of the
last two fixes, because a written-in load does not follow a change in the pool level and a
derived one does.

The same checks drive what the dialog lets you pick. OMS and Bishop take moments
about a circle center, so on a non-circular surface they are dimmed, with the reason
on the item itself; change the **Surface** selector and the method list re-filters on
the spot:

![Method list with OMS and Bishop dimmed](images/analysis_run_lem_methods.png)

A model that defines both a circular and a non-circular surface does not state in its
geometry which one it means, and the circular surface is then used. The **Surface**
selector makes that choice, and it is written back to the model
when you run — into the **main** sheet's **Surface family** cell, so it survives saving
and reopening the file — and the next run, the plots and the saved file all read the
same answer.

---

## Limit equilibrium (LEM)

In **LEM** mode, **Run LEM…** opens a dialog with:

![Run LEM dialog](images/analysis_run_lem_dialog.png)

- **Method** — OMS, Bishop, Janbu, Corps of Engineers, Lowe & Karafiath, Spencer,
  or Morgenstern–Price.
- **Analysis** — single surface or automated search. (Probabilistic
  **reliability** analysis has its own toolbar button — see
  [Reliability analysis](#reliability-analysis) below.)
- **Surface** — circular or non-circular. The selector appears when the file
  defines both, opens on the family the file states (the **main** sheet's
  **Surface family** cell, which the last run's choice was written into), and
  re-filters the **Method** list as you change it (see
  [Model checks](#model-checks-before-a-run)).
- **Number of slices**, the **rapid drawdown** flag, and a **diagnostic** toggle.
- **Composite surfaces** — lets a circle deeper than the bottom of the model be
  truncated at it and run along the base between the two crossings (see
  [Composite Failure Surfaces](../lem/overview.md#composite-failure-surfaces)).
  Off by default, and only available for circular surfaces. Turn it on when the
  base of the model is a real impenetrable boundary — bedrock, or a weak seam
  resting on it — because the critical mechanism there follows the base and no
  ordinary circle can reach it. Leave it off when the bottom of the model is
  simply how deep you chose to look.
- **Grid search** — seeds the circular search from an automatic
  grid-and-tangent sweep instead of (only) the circles sheet (see
  [Grid Seeding](../lem/search.md#grid-seeding-global-search)). Off by default,
  available for circular auto-search. Turn it on to protect
  against the local-minimum trap of a single starting circle — a seed in the
  wrong family can converge 20% or more too high with no warning — or when you
  have no idea where the critical circle is (the circles sheet may even be
  empty). It reports the most critical surface anywhere in the model; leave it
  off to examine a specific mechanism with your own circles.
- **Ignore surficial (skin) failures** — rejects trial surfaces shallower than the
  **Min slip depth** below the ground surface. Off by default, and available for the
  auto-search. On a cohesionless face the critical surface is an infinitely shallow
  skin slide, and without the filter the search finds it instead of the deep-seated
  mechanism a design wants; see [surficial failures and the minimum-slip-depth
  filter](../fem/solver.md#surficial-skin-failures-and-the-minimum-slip-depth-filter)
  for how to choose the depth.
- **Search tolerances** (`fs_tol`, `tol`, `max_iter`) — enabled for the
  search-driven analyses.
- **Seepage time** and the **rapid-drawdown stage times** — shown when the model
  carries transient seepage. See [Seepage time](#seepage-time).
- **Seismic** — **Find the yield coefficient k_y** finds the seismic coefficient at
  which the factor of safety is 1, in place of the model's own (see
  [Yield Coefficient](../seismic/yield_coefficient.md)). **Two-stage seismic** runs the two-stage
  pseudostatic analysis, and **Stage 2 strength** under it chooses how stage 2 takes
  the undrained strength: **Interpolated (as in rapid drawdown)** or **Kc = 1
  envelope** (see [Two-Stage Analysis](../seismic/two_stage.md)). **Strength factor**
  multiplies the stage 2 undrained strengths, including those of `cp` and `ratio` materials: 1
  leaves them as computed, and a screening
  method's reduction, such as 0.8, goes here (see
  [Stage 2 Strength Factor](../seismic/two_stage.md#factor)). The two can be
  combined. Neither runs with **Rapid drawdown**: checking one clears the other.

![Run LEM dialog with Two-stage seismic checked](images/analysis_run_lem_seismic.png)

The result depends on the analysis type:

| Analysis | Result tabs |
| --- | --- |
| **Single surface** | **LEM · Solution** — the surface with slices, base stresses, and thrust line. |
| **Automated search** | **LEM · Search** (all trial surfaces + critical + search path) *and* **LEM · Solution** (the critical surface). |

![LEM Search view](images/analysis_lem_search.png)

![LEM Solution view](images/analysis_lem_solution.png)

When the accepted solution carries admissibility defects — base tension on a
cohesionless slice, interslice tension, a line of thrust that leaves the
slices, or [tension on the base of the slices at the crest](../lem/search.md#tension-at-the-crest)
— an amber strip across the top of the **LEM · Solution** view lists them, so an
inadmissible FS is never mistaken for a clean success:

![LEM Solution with admissibility warnings](images/analysis_solution_warnings.png)

The warnings never change the factor of safety — they indicate that the internal force
distribution behind it is questionable, and some matter more than others —
see [Interpreting the Admissibility
Warnings](../lem/spencer.md#interpreting-the-admissibility-warnings). A clean
solution shows no strip.

A rapid drawdown whose surface crosses no material with d and ψ gets a blue
note above the plot saying so: stages 1 and 2 used drained strengths (c′, φ′),
and stage 3 was not required. The status bar repeats the first part of the note
when the run finishes. See
[Surfaces that cross no material with d and ψ](../lem/rapid.md#drained-surfaces).

When the model has reinforcement lines, a table under the plot lists each point
where the surface crosses one: the slice it falls on, the tension the line can
develop there, the force applied to the sliding mass, and what limits that
tension. The note above the table names any line the surface misses, and, when
a line is Passive, the factor of safety its force is divided by. The columns are
described in [Forces at the Crossings](../reinforcement/lem.md#forces-at-the-crossings).

![LEM Solution with the reinforcement forces at the crossings](images/analysis_crossing_table.png){width=1500}

Both circular and non-circular surfaces are supported for single solves and
searches. Search iteration progress streams to the Log pane, and a search can be
**cancelled** from the status bar.

### Newmark displacement {#newmark}

In **LEM** mode, **Newmark…** on the **Run** menu and the toolbar integrates an
acceleration record as a rigid sliding block at the yield coefficient. The dialog
takes the **Record** (a PEER `.AT2` file, or two columns of time and acceleration),
shows its header line, number of points, time step, and peak, and offers **As
recorded**, a **Scale factor**, or a **Target peak acceleration (g)** (see
[Scaling a Record](../seismic/newmark.md#scaling)). **Yield
coefficient k_y** is filled from the last run that found one, or typed.

![Newmark dialog](images/analysis_newmark_dialog.png)

The result opens in the **LEM · Newmark** view: the record, the block's velocity
relative to the ground, and its displacement, both directions, with a table. See
[Newmark Displacement](../seismic/newmark.md).

---

## Parametric study

A second entry point sits beside Run — **Parametric…** — on both the **Run menu**
and the main **toolbar**, in all three modes (LEM, Seepage, FEM). It is available whenever
a model is open — in Seepage and FEM mode it additionally needs a built mesh, exactly like
Run — and is disabled while another analysis is running. This section lists its controls;
[Parametric Studies](../parametric/index.md) explains what each study answers and walks
through a worked example of each. Every version of the dialog drives the same sweep engine
as the library and the [XSLOPE skill](../usage/agentic.md#claude-code-skill) for coding agents.

One dialog covers four study modes, chosen by its **Mode** selector — **Sensitivity**,
**Design**, **Back-Analysis**, and **Factor of safety vs time**. In **LEM** three controls
are shared by all of them:
**Method** (any of the seven LEM methods), **Number of slices**, and a **Parameter** picker —
a **Material** dropdown (each material plus a *k_seismic (global)* entry) and a **Property**
dropdown listing that material's option-aware sweepable fields (both drawn from the engine's
`list_params`). A **Re-search the critical surface at each step** checkbox applies throughout:
on by default, because the critical surface moves as the parameter changes; off re-solves the entered surface only (much faster, but right only for that prescribed
surface).

**Sensitivity** sweeps several parameters and visualizes how FS responds. A **Plot type**
selector chooses the view — a **tornado** (the default), **scaled-sensitivity bars** (with a
**Scaling** sub-choice: elasticity, per-1%, or per-σ), a **spider** plot, and — only when the
model carries reliability standard deviations — a **variance Pareto** and a **Monte Carlo rank
correlation** (with an **MC samples** count). The tornado, scaled, and spider plots sweep the
parameters listed in the table; the variance and rank plots instead use every σ-carrying
material automatically. The plots themselves are shown, with worked examples, on the
[Sensitivity](../parametric/sensitivity.md#sensitivity-plots) engine page.

![Sensitivity dialog](images/analysis_sensitivity_dialog.png)

- A **Default ±%** and a **Points** count (points per parameter's FS-vs-value curve; the
  tornado uses only the curve's two endpoints, the spider draws the whole curve).
- **Add parameter** appends the currently picked material/property to the table. Each row
  shows the parameter reference, an editable **±%** overriding the default for that row, a
  **σ** button, and a remove (✕) button.
- The **σ** preset swaps that row's ±% range for a ±one-standard-deviation range built from
  the model's reliability `sigma_*` columns — the same standard deviations the
  [reliability analysis](../reliability/index.md) uses — so a sweep can mirror a reliability
  input band with one click. The button is disabled for a property that carries no `sigma_*`.

**Design** sweeps the one picked parameter toward a target FS:

![Design dialog](images/analysis_sensitivity_dialog_design.png)

- **From** / **To** bound the swept value (seeded to ±50% of the current value the first time
  you pick a property), **Steps** sets the number of solves, and **Target FS** is the factor
  of safety to locate.

![Back-Analysis dialog](images/analysis_sensitivity_dialog_backanalysis.png)

**Back-Analysis** is the same single-parameter sweep as Design, framed for a failure
investigation: because a slide has occurred, the target defaults to **FS = 1.0**, and the
result is read as the parameter value consistent with the observed failure (the
back-calculated strength, most commonly). The controls are identical to Design.

### Factor of safety vs time

The fourth mode sweeps the saved instants of a
[transient seepage](../seep/transient.md) analysis instead of a parameter. Each point solves
the same model against that instant's pore pressures — no input changes between them, so
the axis is time — and the reservoir load is re-derived from the pool as it stood at that
moment. The parameter picker is replaced by a **Saved frames** checklist,
listing every instant the run stored with all of them ticked; **All** and **None** set the
whole list, and unticking samples a long one, each frame being a full stability run. The
**Method**, **Number of slices** and **Re-search the critical surface at each step**
controls apply as they do everywhere else, and the circles sheet's search window is
applied, which keeps the curve on one mechanism rather than letting it jump
families between instants. A **Grid search (auto-seed the circular search)** checkbox
under the frames list does here what it does in
[Limit equilibrium](#limit-equilibrium-lem): every instant is
searched from a geometry-derived sweep of centers and tangent elevations rather than from
the circles sheet alone, which a curve needs when the critical mechanism moves
between parts of the section — a dam whose downstream face governs at full pool and whose
upstream face governs during a drawdown, for instance:

![Parametric dialog in Factor of safety vs time mode](images/analysis_sensitivity_fs_time_dialog.png)

A **Rapid drawdown at each time** checkbox below the frames list turns every ticked instant
into a three-stage [rapid drawdown](../lem/rapid.md) instead of a single-stage
analysis: stage 1 is the transient run's initial state (the `tseep` sheet's `stage_1`, normally
t = 0 at full pool), stage 2 is that instant's drawn-down state, and stage 3 re-checks the
same section with drained strengths. The reported value is the drawdown's own — the lower of
stages 2 and 3 — so each point is the factor of safety of the slope if the pool falls to its
level at that instant. The box is available only on a model whose materials carry
the drawdown strengths `d` and ψ; without them it is grayed with the reason in its tooltip,
because all three stages would use the same strengths. A drawdown point is always searched from the starting
circle, so **Re-search** is held on and grayed while the box is ticked.

The mode is available in **LEM** and **FEM** mode on a model that carries a transient
seepage solution and at least one material reading `u = seep`. Without one of those it is
disabled and names the reason — *Run a transient seepage analysis first*, *No material takes
its pore pressure from the seepage solution*, or, in Seepage mode, that the seepage solution
is an input to this run. The drawdown option is LEM only: the three-stage
procedure is a limit-equilibrium construction with no SSRM equivalent. The engine page
[Factor of safety versus time](../parametric/sensitivity.md#factor-of-safety-versus-time)
describes the sweep itself.

### Running and cancelling

Clicking **Run** launches the sweep on a background thread, so the window stays responsive.
The progress bar tracks each solve (`done/total`, with the current swept value echoed in the
status bar), the sweep log streams to the [Log pane](interface.md#the-log-pane), and the
status-bar **Cancel** button aborts cooperatively — the in-flight solve finishes, then the
sweep stops and the app is left consistent, with no partial result stored.

### Results

**Sensitivity** opens a **Sensitivity** tab with the selected plot, named for the mode the
study ran in (**LEM · Sensitivity**, **Seep · Sensitivity** or **FEM · Sensitivity**); the
other result tabs below are named the same way. For the default
**tornado** — one horizontal bar per parameter, widest on top, with the base-case FS drawn as
a labeled vertical reference line:

![Sensitivity tornado](images/analysis_sensitivity_tornado.png)

On the tornado, **double-click a bar** to open a companion **Sensitivity Curve** tab
showing that parameter's full FS-vs-value curve (the base case marked, and any
critical-surface jump drawn as an open circle):

![Per-parameter FS curve](images/analysis_sensitivity_curve.png)

The other plot types render into the same **Sensitivity** tab — the scaled-sensitivity bars,
the spider plot, the variance-contribution Pareto, and the Monte Carlo rank-correlation bars
(the [Sensitivity](../parametric/sensitivity.md#sensitivity-plots) page shows each with a
worked example). The double-click click-through is a tornado affordance; the other plots do
not offer it.

**Design** opens a **Design** tab with the FS-vs-value curve, the FS = 1 and target-FS guide
lines, and — when the target is bracketed — the interpolated crossing marked with a green
diamond and annotated *property = value for FS = target* (a **Back-Analysis** run renders the
same tab, with the target at FS = 1.0):

![Design curve with crossing](images/analysis_sensitivity_design_curve.png)

**Factor of safety vs time** opens an **FS vs Time** tab: the factor of safety at each
evaluated instant as a line with a marker per point, the lowest of them ringed and
annotated with its own time, and the model's `tseep` time series — the drawdown schedule
that drives the curve — drawn faintly behind it on a second axis. Where that schedule falls,
the interval it falls over is shaded and labeled *drawdown*, the factor of safety measured
before the fall began is carried across as a dashed **full pool** reference, and — where the
instants come out on more than one face of the embankment — each marker is colored by the
face its critical circle sits on, with a legend entry per face. When the sweep is done the
per-instant table (time, factor of safety, the critical circle) is printed to the
[Log pane](interface.md#the-log-pane), and an instant that produced no result appears there
with its reason rather than as a gap in the line. A **rapid drawdown** run opens the same tab
under the name **Drawdown vs Time**: its table carries the three stage factors of safety and
which of stages 2 and 3 governed each instant, while the plot draws the reported curve alone —
the lower of stages 2 and 3:

![FS vs Time result tab](images/analysis_sensitivity_fs_time.png)

When the swept range never reaches the target, no crossing is drawn, and an amber note
reports the FS span and which way to widen the range, following the engine's rule of
[never extrapolating](../parametric/design.md#honest-about-misses):

![Design honest miss](images/analysis_sensitivity_design_miss.png)

Every result view above carries two sub-tabs: **Plot**, which it opens on, and **Table** — the
numbers the plot is drawn from, as a grid. Each mode shows its own: the low and high bound of
each tornado bar, the swept values and factors of safety of a design or back-analysis curve,
and, for a transient run, one row per instant with its factor of safety, the critical circle and the
face that circle sits on (plus the three stage values and the governing stage on a drawdown).
An instant that produced no result carries its reason in the row rather than leaving a gap.
**Save CSV…** writes the grid to a comma-separated file, offered as `<model>_<mode>.csv`
beside the project.

### Sweeps in FEM and Seepage mode

The Parametric dialog has a version for every mode. In **LEM** it sweeps the
limit-equilibrium analyses, and the swept output is the factor of safety. In **FEM**
each swept point is a full SSRM solve (output: factor of safety) — expect minutes per
step, so it runs in the background and is cancellable. In **Seepage** the output is
the **total discharge q** through the section. FEM and seepage sweeps run on the mesh,
so build one first. The variance Pareto and Monte Carlo rank plots reuse the LEM
Taylor-series and Monte-Carlo reliability, so they are offered only for an LEM study
that carries sigmas.

The dialog's solver rows follow the app mode: in **FEM** they become the SSRM settings
(`F_min` / `F_max`, tolerance, failure criterion), and in **Seepage** they become the BC
set and convergence tolerance, with the design target a discharge **q** rather than an FS:

![Parametric dialog in FEM mode](images/analysis_sensitivity_dialog_fem.png)

![Parametric dialog in Seepage mode](images/analysis_sensitivity_dialog_seep.png)

---

## Reliability analysis

A **Reliability…** button sits beside **Parametric…** on the **Run menu** and the
**toolbar**. The Parametric study varies inputs deterministically; Reliability turns
the material standard deviations (the σ columns of the mat sheet) into a reliability index **β** and a **probability
of failure**. It is available in **LEM** and **FEM** modes (not Seepage); the FEM run
needs a built mesh, like Run.

The dialog offers a **Method** selector with three engines:

![Reliability dialog (LEM)](images/analysis_reliability_dialog_lem.png)

- **Taylor series (TSPM)** — the mean-value factor of safety plus a ±σ perturbation
  of each uncertain parameter (`1 + 2N` solves). Available in both modes; in **FEM**
  each factor of safety comes from an SSRM solve.
- **Monte Carlo** — samples every uncertain parameter and evaluates the factor of
  safety of each realization on a fixed surface, reported as an FS histogram. Monte
  Carlo needs ~10⁴ solves, which is affordable with a limit-equilibrium solve but not
  with the finite-element SSRM, so it is **disabled in FEM mode** (a one-line note
  explains why, and FEM reliability stays on the Taylor series):
- **Response surface (RS)** — the same sampling with the factor of safety taken from
  a quadratic surrogate, fitted to a few dozen real solves and checked against
  held-out ones before it is used. It draws ten million realizations at no sampling
  cost, so a small probability of failure is resolved; a surrogate that fails its
  accuracy check stops the run without a result (the [Monte Carlo
  page](../reliability/monte_carlo.md#sampling-a-fitted-response-surface) gives the
  design, the check and the measured accuracy). Limit-equilibrium only, for the same
  reason as Monte Carlo:

![Reliability dialog (FEM)](images/analysis_reliability_dialog_fem.png)

Below the engine controls, a read-only **Standard deviations in this file** summary
lists every σ column with its value, σ, and COV, so you can confirm what the run
will vary. **LEM** adds the solver method, surface, slice count, rapid-drawdown flag,
and a *search the critical surface at the mean values* toggle; **Monte Carlo** adds an
**MC samples** count, a **seed** (fixed by default, so the result is reproducible),
a normal / lognormal **distribution** choice, an **MC sampling** choice (random,
or Latin hypercube, whose answers land closer together from one run to the
next), and an optional convergence stop —
**Stop when P_f converges** with a **P_f tolerance (±)** as a percentage *of P_f
itself* ends the campaign once the 95% confidence half-width on the empirical
probability of failure is inside that fraction, with the samples count as the cap
(the [Monte Carlo page](../reliability/monte_carlo.md) gives the rule, its
rare-event guard, and the convergence plot). The **Response surface** engine shares
the seed and distribution controls and ignores the sample count and the convergence
stop — its realization count is fixed at ten million, which costs seconds of
arithmetic rather than solves, and its accuracy is set by the fit rather than by the
count. **FEM** shows the SSRM `F_min` / `F_max` bracket and a tight reliability
tolerance. Settings are remembered for the session.

The run's summary reports the factor of safety (the most-likely value for the Taylor
series, the mean for a sampling run) and its σ, and β and the probability of failure by
both the normal and the lognormal conventions (see the
[Reliability Equation](../reliability/index.md#reliability-equation)). A Monte Carlo
or response-surface run adds the counted probability of failure. The per-parameter
table is in the Log pane. The result view follows the engine:

| Engine | Result tab |
| --- | --- |
| **Taylor series (LEM)** | **LEM · Reliability** — the most-likely-value surface with the F⁺/F⁻ perturbation surfaces. |
| **Monte Carlo (LEM)** | **LEM · Reliability MC** — the FS histogram with the FS = 1 line, the mean, and fitted normal / lognormal overlays (a display-panel toggle). β in both conventions and the probability of failure are in the title. The **Convergence** sub-tab plots the running probability of failure against the number of realizations, with its 95% confidence band and, when the run had one, the stop's target. |
| **Response surface (LEM)** | **LEM · Reliability RS** — the same FS histogram, drawn from a 10,000-realization subsample of the surrogate draws. The fit and accuracy-check summary — design solves, $R^2$, RMS error, the failure-region check — is in the Log pane and the run summary. |
| **Taylor series (FEM)** | **FEM · Solution** — the deformation at the most-likely values; β and the probability of failure, normal and lognormal, are in the run summary. |

![LEM Reliability view](images/analysis_lem_reliability.png)

![Monte Carlo reliability histogram](images/analysis_reliability_mc_histogram.png)

![Monte Carlo convergence sub-tab: the running probability of failure with its 95% confidence band](images/analysis_reliability_mc_convergence.png)

Those views carry the same **Table** sub-tab the Parametric ones do. The Taylor series lists
each parameter with its most-likely value, its σ, the factor of safety at plus and minus one
σ, and the swing ΔF the variance is built from; a sampling run lists the statistics behind
its histogram. **Save CSV…** writes either one to a file beside the model.

The engines are the same ones the library exposes — `reliability` (the general entry point),
`reliability_taylor`, `reliability_mc`, `reliability_rs`, and `reliability_fem`; see
[Reliability Analysis](../reliability/index.md) for the theory and worked examples.

---

## Building a mesh

Seepage and FEM run on a finite-element mesh, which you build explicitly. In
**Seepage** or **FEM** mode, **Build Mesh** opens a dialog with:

![Build Mesh dialog](images/analysis_build_mesh_dialog.png)

- **Element type** — `tri3`, `tri6`, `quad4`, `quad8`, or `quad9`.
- **Target size** — entered directly, or auto-sized as the slope width divided by a
  number of divisions.
- **1D element size** — the element size along the reinforcement and pile lines,
  blank by default, which meshes them at the target size like everything else. A
  value refines the beam and bar elements *and* the soil elements that share their
  nodes, growing back to the target size away from the lines, so a member can be
  discretized finely without paying for a finer mesh across the whole section. It is
  a model input — **1D element size** on the main sheet — so the box opens on
  whatever the file states and an entry is written back to the model, saved with the
  file and undone like any other edit. A value at or above the target size is
  ignored, since sizes compose by taking the smaller and a coarser request could
  never bind.
- **Quadrilateral style** — **Free (recommended)**, or **Structured where possible**,
  which sweeps rows and columns of quads through the grid-like zones and free-meshes
  the rest. Available for the quad element types only, and dimmed for the triangular
  ones. It is a per-run choice and is not saved with the model; see
  [Quadrilateral Meshing Styles](../fem/mesh.md#quadrilateral-meshing-styles) for what
  each style produces.
- **Refine near features** — off by default. When checked, elements shrink near model
  features (reinforcement/pile lines, crack tips, thin material zones) and grow back to
  the target size away from them; the **Refinement factor** spinbox (default 3.0) sets
  the local size to *target size ÷ factor*. Leaving it off meshes at the target size
  everywhere. Refinement is detected automatically from the geometry — there is nothing
  to place by hand. (Selecting individual feature classes is available in the Python API
  via `refine_features`; the dialog refines near all of them.)
- **Refine thin zones** — ticked by default when every material has a Young's modulus (a
  model set up for FEM), and unticked on a seepage-only model, where it adds elements without
  changing the answers. A material zone too thin for the mesh to
  resolve does not fail: it solves, and returns a factor of safety that is too high,
  because a shear band cannot form across a single element. Checked, every thin zone
  is meshed with about four element rows across its local width, down to a limit of one
  sixth of the target size; without the limit, a very thin band in a large section would
  multiply the node count. A zone the limit leaves under three element rows is named in
  the model checks, which measure the mesh that was built; to give it the size it needs,
  enter a **Size** on the zone, which is not capped, or use a finer target size. Thickness is measured on the **material**: a layer
  stored as several polygons because the ground surface steps through it is measured as
  the one layer it is, so a layer the global size already resolves is left alone. A
  section with no thin zone meshes exactly as it would with the box clear, and the Log
  names every zone that was refined, the local size it got and the number of rows that gives. The
  **Refinement factor** above does not enter — a thin zone is sized by its own
  thickness. See [Thin material zones](../fem/mesh.md#thin-material-zones).

The mesh is built on a background thread (it includes reinforcement and pile
constraint lines, so it serves FEM too) and written to a `{stem}_mesh.json` sidecar.
It is shown at once, before any run, in the **Seep · Mesh** and **FEM · Mesh** tabs,
each with that engine's boundary conditions on it, and both are redrawn when an input
they draw changes. Seep/FEM **Run** stays disabled until a mesh exists; a geometry
edit that invalidates the mesh clears it, with its Mesh tabs, and disables Run again.

![Seep · Mesh view](images/analysis_seep_mesh.png)

Mesh generation uses **gmsh**, which is installed by the `fem` extra
(`pip install "xslope[gui,fem]"`) — see [Installation](index.md#installation).

---

## Seepage

In **Seepage** mode, **Run Seep…** opens a dialog with the solve parameters —
the **convergence tolerance** and the iteration ceiling, **Max iterations** —
above the
[model checks](#model-checks-before-a-run). A steady run solves every boundary
set the file defines: set 1 alone for most files, and both sets for a
rapid-drawdown pair (a caption in the dialog says so when a second set is
present). Display choices — the
plotted variable, contour levels and lines, flow lines, vectors, fill, the phreatic
surface — are not run options; they live on the
[Display panel](#display-options-per-view) of the solution view and re-render
the cached solution without re-solving.

![Run Seep dialog](images/analysis_run_seep_dialog.png)

The run adds a **Seep · Solution** tab (the chosen variable, contours, phreatic
surface, flow lines / vectors) beside **Seep · Mesh**, which shows the mesh and its
boundary conditions from Build Mesh on, and writes the solution to `{stem}_seep.csv`
(`_seep2.csv` for BC 2). The convergence trace streams to the Log pane. A model with a
second boundary set has a second pair of tabs for it, **Seep · Mesh 2** and **Seep ·
Solution 2**, so rapid-drawdown problems show BC 1 and BC 2 together.

![Seep Solution view](images/analysis_seep_solution.png)

### Flow trace {#flow-trace}

Tick **Flow trace** on the Seep · Solution view's Display panel to animate the
flow. Particles follow the solved velocity field across the plot, each lit for a
moment with a short streak behind it. Streaks are long where the water moves fast
and short where it moves slowly, so the paths through a filter or under a cutoff
stand out at a glance. Slow zones are sped up so they still visibly move (the pace
follows the square root of the speed); the paths themselves are not changed. The
particles move at the Darcy velocity. About a third of them are released along the
inflow boundaries, spaced so that each carries an equal share of the inflow, as the
channels of a flow net do; the rest are dropped at random over the wetted area.
A particle's path ends where its water leaves the model: an exit face, a head
boundary, or a drain or well inside the mesh. If nothing flows (the total head is
the same everywhere), the play bar says so and nothing is animated.

The animation starts as soon as the box is ticked. It is drawn over whatever the
view shows (contours, flow lines, the phreatic surface) and loops every 8 seconds
without a visible seam. Zoom and pan work while it plays. It pauses while another
tab is shown or the window is minimized, and resumes where it left off. **Trace
particles** sets the streak density: about how many particles are lit at once
(1,500 by default). Unticking the box removes the streaks. The streaks stand out
best over pale zones: lower **Fill opacity** (0.3 in the figure below), and untick
**Contour lines** and **Flow lines** to show the streaks on their own.

While the trace is on, a play bar sits below the plot:

- **Pause** / **Play** stops and restarts the animation.
- **Save animation…** writes one loop to an animated GIF at 20 frames per second,
  drawn over the plot as shown, with the same layers at the same size. MP4 is
  offered too when ffmpeg is installed. A progress dialog tracks the export, and
  **Cancel** stops it.

Flow trace is offered only for a steady solution: each frame of a transient run
has its own velocity field.

![Seep · Solution view with the flow trace and its play bar](images/analysis_seep_flow_trace.png){width=683}

---

## Transient seepage

When the open file carries a **tseep** sheet (a transient-seepage time series —
see the [Input Template](../usage/input_template.md)), the **Run Seep…** dialog
shows a **Run type** selector with a **Transient (time-dependent)** choice
alongside **Steady**. A transient solve marches the variably-saturated flow
equation through time and saves a sequence of frames, each a full seepage
solution at one instant. The theory — the storage formulation, time-stepping, the
reservoir boundary rule, and the initial condition — is on the
[Transient Seepage](../seep/transient.md) page, whose
[Studio](../seep/transient.md#studio) section describes the same workflow from the
theory side.

A transient run drives the flow with BC set 1's time series. The run's other
parameters — the duration, save schedule,
rapid-drawdown stage times, and the time series themselves — are model inputs, edited
under **Inputs → Transient** (the [Transient editor](editing.md#transient-seepage)),
so the dialog carries no stage fields, only a caption pointing there.

![Run Seep dialog in Transient mode](images/analysis_run_seep_transient.png)

Because the run covers a known duration, it reports **determinate progress** —
the status bar's progress bar tracks the simulated-time fraction (`t / duration`) —
and a **Cancel** button beside it stops the run cleanly; a cancelled run stores no
partial result and returns the UI to idle.

The run produces a single **Seep · Transient** tab that shows one frame at a time
through the *same* solution renderer as the steady **Seep · Solution** view — so
contours, flow lines, velocity vectors, the phreatic surface, and the colorbar all
look identical. Each frame's title reads **Seepage Solution — t = … ** with a smaller
second line carrying the frame's boundary **Inflow / Outflow** (they differ under
transient storage exchange). A pure storage-release frame — a drawdown instant with no
through-flow — has no flow net, so its flow lines are omitted and the second line
reads *no through-flow — flow lines undefined* instead. Along the bottom of the plot
sits a **play bar**:

- **Transport buttons** — first, previous, play/pause, next, and last frame.
- A **frame slider** to scrub the saved frames.
- A **t =** readout that shows the current frame time and doubles as a
  **jump-to-time** entry — type a time, press Enter, and the view snaps to the
  nearest saved frame.
- A **Speed** selector (0.5× – 4×) for playback, which advances the frames in order.
- **Save animation…**, which writes every frame to an animated GIF (MP4 too when
  ffmpeg is installed), drawn with the current display options at the selected speed.

![Seep · Transient view with the play bar](images/analysis_seep_transient_playbar.png)

The frame bundle is written next to the model as a `{stem}_tseep.csv` (plus a
`{stem}_tseep_meta.json` ledger) and restored into the Seep · Transient tab on the
next Open, so a saved transient run reloads without re-solving. Its
[Display panel](#display-options-per-view) is the seep-solution panel tailored for a
frame series: **Water levels** default on (the pool visibly drops as it plays), and
the flow-net-only **Flow lines** and **Base material** controls are omitted — a
transient state has no flow net (see the note below) — and so is
[Flow trace](#flow-trace). Changing an option re-renders
the shown frame.

An **LEM** or **FEM** run uses one frame: with `u = seep`, the instant named in
the Run dialog's **Seepage time** group supplies the pore pressures. A
**rapid-drawdown** LEM run instead stages the `stage_1` and `stage_2` frames into the
drawdown analysis. See [Rapid Drawdown from a Transient
Solution](../lem/rapid.md#transient-solution) for how the staged frames enter the
three-stage calculation.

### Seepage time {#seepage-time}

A stability run against a transient seepage solution reports a factor of safety for a
single instant, so the **Run LEM** and **Run FEM** dialogs carry a **Seepage time**
group whenever a transient solution is loaded. It offers three ways to name the
instant:

- **Saved frame** — a dropdown of the times this solution actually saved. The pore
  pressures already exist, so the run starts at once.
- **Frame shown in the results viewer** — the time the Seep · Transient play bar is
  displaying. This also starts at once, and is offered only while that tab is open.
- **Another time** — any instant within the run duration. The pore pressures for it
  do not exist yet and are never interpolated between frames, so choosing it
  **reruns** the transient seepage analysis with that instant added to the save schedule,
  then starts the stability analysis. The dialog states this before the run starts, the rerun
  reports progress, and it can be cancelled — cancelling it abandons the analysis too.

The group opens on the model's own `stability_time` when the tseep sheet declares one,
and otherwise on the **last saved frame** — usually the drained end state, which is
what a blank `stability_time` means. The note under the controls states which instant
will be read either way.

The choice governs that run only. Tick **Save as the model's stability time** to write
it into the tseep sheet as well, so a scripted or headless re-run reads the same frame.

On a model with a tseep sheet but no solution loaded the group is present but
disabled, carrying the reason; a steady model has one pore-pressure field and no
group at all.

The [model checks](#model-checks-before-a-run) use the group. A material with
`u = seep` needs a solved pore-pressure field, and a transient model does not carry
one in the file — the chosen frame is written into the model when the run starts. So
while a solution is loaded, the checks accept the **Seepage time** choice and note
which instant it is (*Pore pressures come from the transient seepage solution, at
t = …*) rather than blocking a run for a field that is supplied when the run starts.
A **rapid drawdown** names both stage times the same way, and those two frames are
the stage-1 / stage-2 pair the drawdown check requires — one instant is not enough,
because it supplies stage 1 only. With no solution loaded there is nothing to stage,
and the checks block the run as they would on any other model until the seepage
analysis is run.

### Rapid-drawdown stage times {#stage-times}

Ticking **Rapid drawdown** in the Run LEM dialog replaces the single-instant selector
with **Stage 1 time** and **Stage 2 time**, pre-filled from the model. These are the
two instants the drawdown stages read out of the transient solution. They only select
instants, since the drawdown schedule itself is set in the boundary conditions, so they
are edited here, where they are used, as well as under
[Inputs → Transient](editing.md#transient-seepage). Both places write the same two
values on the tseep sheet, and an edit here lands in the model immediately.

Run rejects stage times it cannot use — one blank, stage 2 at or before stage 1, or a
stage beyond the run duration — and names the problem. Stage times the loaded solution never
saved trigger the same rerun as a free-entry seepage time.

---

## Finite element (FEM)

Build a mesh in **FEM** mode, then choose **Run FEM…**. The Run FEM dialog sets up either a
single trial at a strength reduction factor you choose, or a shear strength reduction (SSRM) search for the factor of
safety. Its options are listed below; the [Solver page](../fem/solver.md#run-settings) shows the
dialog and explains each option, with the Excel cell and the `solve_fem()` / `solve_ssrm()`
argument that set it.

- **Analysis** — single trial or SSRM search.
- **F (single)** — the trial's strength reduction factor.
- **F min / F max (SSRM)** — the starting search bracket.
- **Tolerance (SSRM)** — the final bracket width.
- **Max iterations per trial** — the trial's iteration limit.
- **Iteration ceiling** — the upper limit on trial extensions.
- **Accelerate convergence** — enable accelerated iteration steps.
- **K0 initial stress / K0** — enable at-rest initialization and set its coefficient.
- **Reduce the tensile cap with F (Tension SRF)** — reduce positive tensile caps; dimmed for single trials or no positive cap (tooltip gives the reason).
- **Failure criterion** — the rule used to classify trials.
- **Ignore surficial (skin) failures / Min slip depth** — enable the depth filter and set its depth.
- **SSR exclusions…** — select material zones kept at full strength (SSRM only).
- **Capture failure-state mechanism / Capture margin** — capture a mechanism above the reported factor (SSRM only).
- **Set capture iteration budget / Capture max iterations** — override the automatic capture budget (SSRM only).
- **Seepage time** — select the transient pore-pressure instant, when a solution is loaded; see [Seepage time](#seepage-time).

Options start from the open file and are remembered while it stays open, not written back to the file. How the sides of the model are held is part of the model, not a run option: it is **Side BC** in [Global parameters](editing.md#global-parameters).

Check the **Model checks** column for missing Poisson's ratio, zero modulus, undefined mesh materials and missing tensile caps; resolve errors before running (see [Model checks](#model-checks-before-a-run)).

The seismic note in the dialog explains the entered sign: **+k_h** pushes right and **−k_h** left; see [Seismic forces](../fem/overview.md#seismic-forces).

**SSR exclusions…** opens the picker below; uncheck a material zone to hold it at full strength. The button and selection summary appear only for SSRM, and the selection is not saved; see [SSR exclusions](../fem/solver.md#ssr-exclusion-zones).

![SSR exclusions dialog](images/analysis_ssr_exclude_dialog.png)

During a run, follow progress and the Log or press **Cancel**. The closing summary gives the factor of safety, bracket, evidence at both ends and wall time; if it reports an [inconclusive trial](../fem/solver.md#creep-trend), raise the ceiling or loosen SSRM tolerance, and if it reports that the factor of safety depends on the iteration limit, raise **Max iterations per trial**.

**Continue with a higher limit…** appears for an SSRM run made in this session when the top trial ended undecided at the iteration limit, or was counted failed while still slowing. Choose a new limit (initially five times the old one); progress, Cancel and the Log continue, results are replaced and the Run dialog keeps the new limit (see [Continuation](../fem/solver.md#creep-trend)). For sweeps, use [Parametric study](#sweeps-in-fem-and-seepage-mode).

**FEM · Mesh** shows the mesh from Build Mesh on, before any run: its supports (a fixed base, and the sides held as **Side BC** sets them), the loads on its nodes, and its reinforcement, piles and joints. It is redrawn when any of them changes, and it does not need the strength and stiffness inputs a run checks, so the restraint and the loads can be checked first.

![FEM · Mesh view](images/analysis_fem_mesh.png)

The **Pore pressure** box on its Display panel fills the elements with the pore pressure each one is given, from the piezometric line, the seepage solution or a pore pressure ratio, in place of the material colors, so you can check the water a run will rest on. Each material is contoured on its own, ground with no pore pressure is white (the **Dry** end of the color bar), and the piezometric line (blue) or the phreatic surface (black) is drawn over it. Pick the color ramp and a **Contour interval** (Auto draws twenty levels). A material whose water is not there yet, with no seepage solution or no piezometric line, is named under the title, and the box is dimmed on a model where no material takes a pore pressure. See [Pore pressure](../fem/overview.md#pore-pressure).

![FEM · Mesh view with the pore pressure](images/analysis_fem_mesh_pore_pressure.png)

The run opens **FEM · Solution**, which displays the solved field and its plot controls:

![FEM · Solution view](images/analysis_fem_solution.png)

Results, captured mechanisms and reinforcement/pile profiles are saved beside the model and restored on Open without re-solving; see [Exported files](../fem/overview.md#exported-files).

The FEM · Solution [Display panel](#display-options-per-view) redraws the saved solution without solving again, using the controls below; controls that do not apply to the selected plot are dimmed.

| Control | Description |
|---|---|
| Title | Show or hide the plot title. |
| Plot type | Choose Deformed mesh, Viscoplastic shear strain, Displacement vectors or Displacement vs F. |
| Color ramp | Choose the colors for the shear strain. |
| Field state | Choose At failure (default when captured) or Last converged for deformation, shear strain and vectors. |
| Original mesh | Draw the undeformed reference as a dashed Outline, Full mesh or Off. |
| Deformed color | Choose Black or Blue for the displaced grid. |
| Scale × | Set the displacement multiplier printed in the title, or Auto. |
| Auto size | Set Auto's largest displacement as a percent of mesh height; dimmed while Scale × is explicit. |
| Element edges | Toggle the grid; on jointed deformation plots it defaults off above eight jointed lines. |
| Reinforcement | Toggle the structural-member overlay. |
| Show joints | Draw joints colored by slip; remembered separately for deformation and shear strain, on by default. |
| Joint width (pt) | Set the joint-face line weight on the deformation plot. |
| Color by block | Give each block its own tint instead of a material tint; available with Show joints on a jointed deformation plot. |
| Element numbers | Label elements. |
| Boundary edges | Outline the domain in black on the vector plot. |
| Node dots | Mark vector-plot nodes. |
| Auto-scale vectors | Enlarge arrows for visibility while retaining relative magnitudes, or draw at true scale. |
| Vector cutoff | Hide arrows below the selected fraction of maximum displacement. |
| Color by magnitude | Color arrows by displacement magnitude with a colorbar, instead of solid black. |

**Displacement vs F** shows the run's trials, with filled markers for equilibrium, open markers for stopped trials, and the factor of safety over the shaded bracket; section controls are dimmed. A single trial or older results without displacement records show a note instead; see [Displacement vs F](../fem/overview.md#displacement-vs-f).

On a jointed model the deformation plot draws the blocks and their joints colored by slip. **Show joints**, **Joint width** and **Color by block** shape that drawing; see [What the results show](../fem/joints.md#what-the-results-show).

**1D Details…** opens a non-modal member panel:

- Lists reinforcement lines and piles with utilization badges, plus a section map locating the selected member.
- Plots reinforcement axial force against capacity and pile lateral displacement, shear, moment and soil reaction along the member.
- **Field state** switches between the captured mechanism and last converged solution.
- **Export** writes the current view as PNG and its series as CSV, named for the field state.
- The button is dimmed when there are no reinforcement lines or piles; its tooltip gives the reason.

Reinforcement rows and the plot label show *within capacity*, *near capacity*, *pullout*, *yielded*, *softened*, *ruptured* or *inactive*, with the meaning in the tooltip; see [The state of a line](../reinforcement/fem.md#the-state-of-a-line). Profile interpretation is on [FEM Reinforcement](../reinforcement/fem.md#inspecting-the-results) and [FEM Piles](../piles/fem.md#inspecting-the-results).

---

## Display options per view

Each result view has its own **Display** panel (in the left dock) exposing the
options the underlying plot accepts — slice numbers and seep contours on the LEM
solution; nodes, labels and boundary conditions on the Mesh tabs, and the pore
pressure on FEM · Mesh; variable, levels, vector scale,
contour-line and flow-line toggles, and a **Water levels** overlay (each head/reservoir boundary's
level for the shown frame) on the seep solution; plot type, deformation controls, and
the converged/at-failure **Field state** switch on FEM · Solution; legend column layout
on every view. Changing an option re-renders the
**cached** result instantly — there's no re-solve. See
[The Display dock](interface.md#the-display-dock).

Two options are steady-only: **Flow lines** and **Flow trace**. A flow net requires
divergence-free through-flow, so it exists only for a **steady** seepage solution; a
**transient** frame is a storage-release state with no stream function, so its
Display panel omits the **Flow lines** and **Base material** controls and turns
**Water levels** on by default. It omits **Flow trace** too, since each frame has its
own velocity field. Read a transient frame's flow direction with **velocity vectors** instead.
See [Transient outputs](../seep/transient.md#outputs).

![A Display panel](images/analysis_display_panel.png)

---

## Exporting views: images and DXF

To save a plot, right-click it and choose **Save image…**. Every plot has this
menu: the result views, the charts, and the previews in the input editors. The file
type is chosen in the save dialog:

- **Image** — PNG, PDF, or SVG. PNG prompts for a DPI; vector formats don't. The
  whole figure is saved at its true inch size, whatever the zoom on screen.
- **DXF (rendered view)** — the drawn picture as a layered DXF, good for dropping
  into a CAD document. It is offered for views of the cross-section, not for charts.
  This is *lossy* as a re-import source; for that, use the structured geometry export
  below.

---

## DXF import and export

Studio exchanges model geometry with CAD through DXF.

**Export geometry** — **File → Export Geometry (DXF)…** writes the structured,
layered DXF: material zones on per-material layers, and profile lines, circles,
reinforcement, distributed loads, and piezo lines on reserved feature layers. This
is the clean companion the importer reads (distinct from the per-view *rendered*
DXF above).

**Import** — **File → Import DXF…** opens a wizard that lists every layer in the
drawing and lets you map each one to an input feature — material zone, profile
line, piezo line, distributed load, reinforcement, failure circles, or *ignore* —
with a material column for zones and profiles.

![DXF import wizard](images/analysis_dxf_import_wizard.png)

Defaults are seeded from xslope's own export layer names and the geometry kind, but
you can override anything, so a DXF drawn in external CAD with arbitrary layer names
maps just as well. Geometry populates the features; non-geometric properties (load
magnitudes, reinforcement strengths, material properties, circle depth) come in as
editable **placeholders** to fill in afterward. The import replaces the current
project (you're prompted to discard first) and is left unsaved so you can complete
it and Save As.

The layer naming and entity conventions are shared with the library's `xslope.cad`
module — see [DXF Import/Export](../usage/dxf.md) for the full layer table and format
details. Reading and writing DXF uses the **ezdxf** package, installed with the `gui`
extra; if it's missing, the import/export actions show an actionable install message.

**Water loads.** A DXF can hold both a `DLOADS` layer
and a `PIEZO` layer, so the import decides the model's
[Water loads](../usage/input_template.md#worksheet-main) mode from the geometry rather
than assuming one. A load block lying along the stretch of ground the piezo line covers
represents ponded water that was drawn in, so the model imports **manual** and that block carries
the reservoir once you give it its pressures — switching to `auto` without deleting it
would count the water twice. A drawing whose only statement of the water is the piezo
line imports **auto**, and the engine derives the reservoir itself. A surcharge
elsewhere on the ground is user data: it is kept, and it does not make the model manual.
Either way, the post-import notes state which mode was set.

---

## GeoStudio (SLOPE/W) import and export

Studio also exchanges whole models — not just geometry — with other slope-stability
packages: GeoStudio SLOPE/W in both directions, and Rocscience Slide2 and RS2 as imports.

**Import** — **File → Import GeoStudio (SLOPE/W)…** reads a `.gsz`. Unlike DXF, there
is no mapping wizard to work through: a `.gsz` already identifies what its geometry represents, so
material zones, strengths, water conditions and the seismic coefficient all arrive
identified. The one prompt is **which analysis** to import, because a GeoStudio file
usually holds several over the same geometry — and they can differ in *materials*, not
just in slip surface, so the choice changes the model you get:

Standing water crosses as a **water definition**, not as a load. GeoStudio has no
ponded-water object — SLOPE/W carries the reservoir's weight from the water surface
itself — and so the import brings the piezometric surface across, sets
[Water loads](../usage/input_template.md#worksheet-main) to `auto`, and leaves the
dloads sheet to the model's real loads. The only exception is an analysis whose water is
a solved **SEEP/W field**: that states no water surface anywhere, so the reservoir is
recovered from the head field and written as a load, with the mode set to `manual`. Both
cases are named in the post-import notes. A SEEP/W analysis also comes across as XSLOPE's
seepage model, ready to solve again
([SEEP/W's seepage model](../usage/geostudio.md#seepw-model)). A piezometric line that stops short of the
model's edges imports as drawn. SLOPE/W applies no pore pressure past the end of a line,
where XSLOPE refuses a slice, so the notes say where the line stops and how to extend it
([GeoStudio import](../usage/geostudio.md#water-and-pore-pressure)).

![GeoStudio import — choosing an analysis](images/analysis_gsz_import_dialog.png)

The other two vendor importers follow the same shape. **File → Import Slide2…** reads a
Rocscience Slide2 model (`.sli` / `.slim` / `.slmd`) and asks the same one question with a
scenario chooser, since a `.slmd` routinely bundles several scenarios over the same
geometry. Slide2 holds its ponded water implicitly too, from the water table, so it
imports the same way GeoStudio's piezometric surface does: the water table is carried,
the mode is `auto`, and the reservoir is derived at solve time.

![Slide2 import — choosing a scenario](images/analysis_slide2_import_dialog.png)

**File → Import RS2 (.fez)…** reads a Rocscience RS2 finite-element model. A `.fez` holds
exactly one model, so the only prompt is the file picker. RS2's stability result is a
strength-reduction field rather than a slip surface, so the import brings no failure
surface: define circles afterward. What comes across:

- **Geometry and materials,** with each material's Young's modulus and Poisson's ratio
  for the FEM.
- **Water, material by material:** a piezometric line, an r<sub>u</sub> ratio, a pressure
  grid, or RS2's finite element groundwater analysis, steady or transient.
  [Rocscience Import](../usage/rocscience.md#water-and-loads) says what each
  becomes.
- **A groundwater analysis** arrives as XSLOPE's own seepage model: RS2's boundary
  conditions, conductivities, storage, and time functions, with the materials on
  `u = seep`. The file holds no solved pore pressures, so build a mesh and run the
  seepage before the stability analysis; its checks ask for it until then.
- **Ponded water stays a load.** RS2 stores it as explicit load objects, and its
  piezometric surface covers the whole domain rather than lying on the ground, so
  deriving a reservoir from the two would invent water the model never had. RS2 models
  therefore import with [Water loads](../usage/input_template.md#worksheet-main) on
  `manual`, carrying RS2's own loads, and the notes say why.
- **Distributed and line loads,** with the
  [Direction](../usage/input_template.md#worksheet-dloads) RS2 gave them: a *normal*
  load perpendicular to the loaded surface, a *vertical* one straight down. RS2 writes a
  load aimed straight down by *global angle* two contradictory ways, so it crosses only
  where the model's own solved forces confirm which way it points; a model that was never
  solved leaves it out rather than guessing. Line loads likewise cross where the solved
  nodal forces confirm their direction.
- **The seismic coefficients, a gravity field stress** (as K0), and whether the strength
  reduction also reduces the tensile strength.
- **The strength-reduction search and exclusion areas, joints, liners, and bolts.**

Whatever does not cross, among others a groundwater boundary condition with no XSLOPE
equivalent and a load at an arbitrary angle or pulling away from the boundary, is named
in the post-import notes dialog. [Rocscience Import](../usage/rocscience.md) lists what
each Rocscience import brings across and what it leaves out.

**Undrained strengths.** Each importer maps the vendor's undrained strength models onto
XSLOPE's own where the two give the same strength, and names the rest in the notes:

| Vendor model | XSLOPE | When it is not exact |
|---|---|---|
| SLOPE/W SHANSEP, constant ratio | [`ratio`](../lem/overview.md#undrained-strength-ratio), c = 0 | Under B-bar, XSLOPE's strength is higher (no B-bar in XSLOPE) |
| SLOPE/W SHANSEP, S × OCR<sup>m</sup> | `ratio` at the lowest OCR | OCR varies with elevation; the notes give the largest difference |
| SLOPE/W S=f(depth) | `cp` from the top of the layer | The layer's top is not level |
| SLOPE/W Spatial Mohr-Coulomb, cohesion a straight line in elevation, φ = 0 | `cp` with r_elev at the line's upper end | The zone reaches below the line's lower end |
| Slide2 Undrained, constant | `mc` with φ = 0 | — |
| Slide2 Undrained, F(Depth from Top of Layer) | `cp` from the top of the layer | The layer's top is not level |
| Slide2 SHANSEP | `ratio` with ratio = S and c = A, at an OCR of 1 | The clay is overconsolidated, or A > 0 (XSLOPE takes the larger of A and S σ′<sub>v</sub>, Slide2 their sum) |
| RS2 Mohr-Coulomb with cohesion changing below a datum (φ = 0) | `cp` with r_elev at the datum | The zone rises above the datum, or reaches RS2's cohesion cutoff |

A strength cutoff the zone never reaches changes nothing, so it crosses silently. Slide2's
F(Depth from Horizontal Datum) and Vertical Stress Ratio, SLOPE/W's S=f(datum) and its
SHANSEP strength curve, and any other Spatial Mohr-Coulomb function, are not mapped, and
the notes say so; a Spatial Mohr-Coulomb strength function imports as its lowest value.

**Tensile strength.** A Slide2 Mohr-Coulomb material with its Tensile Strength option on
imports with that strength as `t_cut`, which the FEM applies. Slide2's limit equilibrium
also uses it: where a slice base would be in tension, Slide2 sets that base's effective
normal stress to zero, which acts as a tension crack. XSLOPE's limit equilibrium methods
do not read `t_cut`, so on a slope that goes into tension XSLOPE's factor of safety is
higher than Slide2's, and the notes say so. Add a tension crack to model it in the limit
equilibrium analysis. [GeoStudio import](../usage/geostudio.md#materials)
gives the SLOPE/W definitions in full.

**Export** — **File → Export to GeoStudio (SLOPE/W)…** writes the current model out as a
`.gsz`. It needs a polygon-based model (material zones), since a profile-line model has
no regions to map onto.

In both directions nothing is dropped without notice: whatever does not cross the format
boundary, such as a strength model the other program does not have, is
listed in a notes dialog and in the Log pane, so you know exactly what to re-create by
hand.

A `.gsz` states its unit system, and the import reads it. Where a file leaves it out,
XSLOPE infers it from the unit weight of water and does not guess when that value is
neither metric nor imperial. See
[GeoStudio Import/Export](../usage/geostudio.md) for the full mapping table, the
per-analysis materials issue, and the limits of export.
