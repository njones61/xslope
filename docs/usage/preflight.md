# Preflight Input Checks

Before an analysis starts, XSLOPE checks that the model actually carries what that
analysis needs. The check lives in the `xslope.preflight` module, and every solver
entry point runs it.

Its main purpose is to catch inputs that let a run *complete* with a wrong answer,
which is more serious than a run that stops with an error. A blank pore pressure
ratio, a hydraulic conductivity of zero, a boundary-condition set with nothing
driving flow, a stored seepage field computed on a different mesh: each of these can
run to completion and return an answer. Preflight names them, in the vocabulary of
the input template, before the run starts.

## What it reports

Every finding carries one of three severities.

| Severity | Meaning | Effect |
|----------|---------|--------|
| **ERROR** | The run would crash, or its answer is provably wrong | The run is blocked |
| **WARNING** | The run proceeds, but the model matches a pattern that has produced wrong answers | Reported, never blocks |
| **INFO** | A default was applied, or an input is inert | Reported |

The bar for an ERROR is deliberately high: there has to be a measurement showing
the answer is wrong, not an opinion that the model is unusual. Anything short of
that is a warning, so that a legitimate but unusual model is never blocked.

Every message leads with the **parameter**, in the words the interface labels it
with — *"Material 3 ('Core') has no hydraulic conductivity: k1 is 0…"*, not an
internal key — and ends with a locator saying where to change it: the Studio editor
that owns the input, then the sheet cell for anyone working in the spreadsheet
instead. *"…(Materials table; mat sheet)"*, *"…(Global parameters; main D11)"*. Both
are given, because a Studio user does not see cell references and a spreadsheet user
does not see editor titles.

## Running it yourself

```python
from xslope.fileio import load_slope_data
from xslope.preflight import preflight

slope_data = load_slope_data("my_slope.xlsx")
report = preflight(slope_data, "lem", {"surface": "circular", "method": "bishop"})

print(report.format())
if not report.ok:
    for finding in report.errors:
        print(finding.message)
```

`preflight` takes the model, the analysis type, and an optional `selection`
describing what the run chose where the model alone does not say — the LEM method,
the surface family (`"circular"` or `"noncircular"`), whether the run is an
automated search. The analysis types are `lem`, `rapid`, `seep`, `tseep`, `fem`,
`ssrm`, `sensitivity` and `reliability`. Where the model *does* say — the
[**Surface family**](input_template.md#run-options) cell, for the rare file defining
both a circular and a non-circular surface — that statement stands in for a
`selection` the run omits, and a run that states a family of its own is taken instead.

Composite analyses inherit the rules of their base analysis. A rapid-drawdown run must satisfy every limit-equilibrium
rule plus its own; a transient seepage run must satisfy every steady-seepage rule; a
reliability run inherits whichever base analysis it is sweeping (`{"base": "fem"}`,
defaulting to `lem`).

One more `selection` key belongs to time-dependent models. With `u = seep` against a
[transient seepage](../seep/transient.md) analysis the pore pressures are not in the file
at all: one frame of the solution is written into the model immediately before the solver
starts. A script does that by calling `apply_transient_stability_frame` first, so the
entry point's own check already sees a model carrying the field. An interface has to
decide whether the run can start *before* the frame is staged, so it passes the frame
in the selection instead:

```python
preflight(slope_data, "lem", {"surface": "circular",
                              "seep_frame": {"times": [30.0]}})
```

The missing-field check then reports the instant it will read instead of blocking the
run, and both orders give the same result. Without the key, as in every ordinary run, a
model that needs a seepage field and carries none is blocked. Two instants indicate that
a rapid drawdown will stage both its frames, which satisfies the `{base}_seep2.csv`
requirement; one instant supplies stage 1 only and leaves that requirement in place.
A staged frame never stands in for a missing **mesh**: there would be nothing to read
it onto.

The report is a small object: `report.ok` is `True` when nothing would block the
run, `report.errors` / `.warnings` / `.infos` split the findings, `report.format()`
renders them as text, and `report.raise_for_errors()` turns an error into a
`PreflightError`.

## When the check runs

**At run time only, never when a file is opened.** Loading a file keeps its own
structural checks — the template version, a sheet or column the template must have,
a cell that cannot be read as a number, a word outside a column's vocabulary, a
polygon that cannot close — which catch a *corrupt* file rather than an *incomplete*
one. Every question about the values is a rule here. A half-built model must always
open, because that is how a model gets built: you draw the geometry, then the
materials, then the water, and the file must load at every point in between. Anything Studio can save reopens — a model with no geometry or no materials
yet, a zone whose Mat ID names a material still to be added, a Hoek-Brown material
with its GSI still blank, a piezometric line with its first point only. A material
with no unit weight yet is the plain case: the workbook opens, and
`mat.gamma_nonpositive` reports the empty cell when a run is checked.

The check runs at the solver entry points instead:

- `generate_slices` — every limit-equilibrium path, single-surface or search
- `build_seep_data` — every seepage analysis
- `sensitivity`, `design`, `back_analysis` — the parametric sweeps
- `reliability` (both engines) and `reliability_fem`

All of them take a `check_inputs` argument, `True` by default:

```python
from xslope.slice import generate_slices

success, result = generate_slices(slope_data, circle=circle)                    # checked
success, result = generate_slices(slope_data, circle=circle, check_inputs=False) # not checked
```

`check_inputs=False` turns the check off, for cases where blocking the run would be
wrong rather than helpful. The automated searches use it: they check once at their
own entry and then skip the check on each of the thousands of trial surfaces, since
the model does not change between them.

### Checks in sweeps and reliability runs {#sweeps-and-reliability-runs-check-twice}

A parametric sweep or a reliability analysis is the same model solved many times with
one number changed, so it checks the **base model once** at the start — a defect there
is a defect in every point, and naming it once is both cheaper and clearer than
failing identically nine times.

Then each substituted value is re-checked against **only the rules that read the field
being changed**, which keeps a tornado over eight parameters at nine points cheap. A
step whose value carries an error is **skipped with its reason stated** — a
`success=False` row carrying the rule's own sentence — and the sweep continues; the
surrounding points are unaffected. A reliability run, which cannot skip a perturbation
and still form an index, stops with an error instead, *before* the critical-surface
search rather than minutes into it.

The reliability engines add their own rules on top of the base analysis: a model with
no standard deviations at all, a standard deviation set on a column the material's
strength model does not read, a deviation larger than its own mean (which the Taylor
series cannot take below zero, though Monte Carlo can, by truncating at the physical
floor), and a standard deviation on an `elastic` material — which has no strength for
it to move, so the uncertainty could never reach the factor of safety. A deterministic
`elastic` zone carrying *no* deviation is an ordinary part of a probabilistic model and
is not reported.

The standard deviations `s(d)` and `s(ψ)` of the rapid drawdown envelope are read by
a rapid drawdown reliability run, on an `mc` material: every engine varies `d` and `ψ`
the way it varies `c` and `φ`, and solves each evaluation as a drawdown. Elsewhere
they are unread, and the report says so in proportion: an INFO on a run without
drawdown (the same model is often run both ways), a warning on a `cp` or `ratio`
material in a rapid drawdown run, and an error naming them when they are the only
deviations the run would read.

!!! warning "Turning the check off"

    Using `check_inputs=False` to get past an error skips a check that fired
    because something in the model would make the result incorrect. The message names
    the parameter and where to change it; fixing the input is nearly always faster
    than working around the check, and it is the only route that changes the answer.

## Which options a model can run

The same rules answer a second question: which analyses and which methods this
model *could* run, and why not, for each one it cannot.

```python
from xslope.preflight import capabilities

caps = capabilities(slope_data)
caps["lem_method"]["oms"].available        # False on a non-circular-only model
caps["lem_method"]["oms"].reason           # the sentence explaining why
caps["analysis"]["seep"].available         # False without a mesh
```

Each entry carries availability **together with a reason string**, so an interface
can show an option as unavailable *and say why* rather than accepting the choice and
rejecting the run afterwards. The reason comes from the rule itself, so the explanation
and the error message are the same sentence.

The clearest case is method against surface family. The Ordinary Method of Slices
and Bishop's Simplified Method sum moments about a circle center, so they cannot be
used on a non-circular surface — the center does not exist, and any value supplied
for it is arbitrary. Janbu, Spencer, Morgenstern-Price, Corps of Engineers and Lowe
& Karafiath take either family. (Composite surfaces — a circle truncated at bedrock
— belong to the circular family and remain valid for all seven.)

For the same reason, `solve_all` skips a method it cannot apply and states why,
rather than stopping the whole run: on a straight-plane problem, stopping everything
because one method is inapplicable would suppress the answers from the six methods
that are.

## What is checked

Rules are grouped by family. The list below summarizes the coverage rather than
listing every rule; `xslope.preflight.rules()` returns every rule with its id,
severity and one-line summary.

| Family | What it looks at |
|--------|------------------|
| **Model** | No geometry yet; no materials yet — both dim every analysis in the Run menu, with the reason; a zone whose Mat ID is blank or names a row the Materials table does not have; a profile line with one point; a profile line whose points turn back to the left, which builds zones that are not the layers drawn; material zones that overlap rather than meeting along a shared edge |
| **Water** | The unit weight of water; a material reading a piezometric line that does not exist or stops short of the section; a line no material reads — the `u` of an `elastic` material counts for none of these, since a failure surface never takes its base pore pressure from an elastic zone; a material reading a seepage field (`u = seep`) on a model that carries none, before a limit-equilibrium run and, once the mesh is built, before a finite element run, which reads `u` on every row the mesh carries, `elastic` rows included, and would otherwise give those elements zero pore pressure; a material still reading the piezometric line on a model where others read the seepage solution; standing water above the ground surface with no distributed load carrying its weight; and, on a model with [automatic water loads](#automatic-water-loads), a transcribed block the engine would derive a second time, a pool the derivation could not measure, and two water definitions that disagree; and, on a run fed by a staged seepage field, pore pressure standing on a free ground surface; a piezometric line with one point |
| **Materials** | The pore-pressure, unsaturated-model and strength-model vocabularies — an `unsat` word other than `lf`, `vg` or `gard` (in any case; blank is `lf`) is kept when the file opens and refused for a seepage run, the only one that reads it; a material inside the geometry with no unit weight or no strength at all; a blank strength option on a material a failure surface can cross, or, for a finite element run, on one the mesh carries; `u = ru` with no ratio; a φ = 0 (undrained) material given a pore-pressure option other than `none`, where the pore pressure cannot change its strength but is drawn on every slice; `option = cp` or `option = ratio` with no undrained strength; a strength ratio above 1, usually a c/p rate left behind by a switch from `cp`, or below 0, which never governs the strength; a Hoek-Brown material under the Corps of Engineers or Lowe & Karafiath method, which fix the interslice force inclination rather than solving for it and stop converging at the friction angles a curved envelope reaches near a slope face; a saturated unit weight `gsat` below the moist `g`; a power-curve material whose `pow_a` or `pow_b` is not positive; a Hoek-Brown material whose σci or mi is not positive, whose GSI is outside 0 to 100, or whose D is outside 0 to 1 |
| **Global parameters** | A blank horizontal seismic coefficient; a coefficient outside the plausible range, or entered with a sign the limit-equilibrium engine cannot use; a vertical seismic coefficient that is not a number, or at or below −1, where the soil would be lifted off the ground, and one above 0.5 in magnitude, probably a percentage entered as a fraction; water in the crack deeper than the crack that holds it; fewer than two slices; a K0 of zero or less; an SSRM F min at or above F max |
| **Surfaces** | A model with no failure surface at all; a circle that states no size — its **Option** blank or not one of Depth, Radius or Intercept (in any case), or the cell its Option names left blank — refused for every run that reads the circles sheet (the file still opens); a method that cannot use the selected surface family; a model carrying both families where the run did not say which; a circle whose **Depth** sits below the base of the model and that cuts no failure surface inside it; and a circle that meets the ground surface *above its own center*, whose arc between the two daylight points would be longer than a semicircle and whose end slices would overhang, so no failure surface can be built from it at all — both are reported against a search, whose refinement moves off its seeds and reaches the critical surface anyway, and raised to an error where that circle *is* the run's surface, so the Run dialog blocks it. A model that states a tension crack is not reported for the second: the crack resolves the uphill end, and the arc exits at it. Beneath those two sits a catch-all on the **first** circle: whatever the cause, a circle 1 that yields no slices is reported with the slicer's own reason quoted — an arc that never reaches the ground, or one that leaves through a vertical edge of a section too narrow to hold it. It follows the same pattern (an error where that circle is the run's surface, a warning where a search is only seeded from it) and drops to **INFO** where no stability analysis is selected: a seepage or finite element run never reads the Circles sheet, so nothing about that run is wrong — but the file still carries a circle no limit-equilibrium run could use. The question is asked with pore pressure set aside, so a model whose seepage field is built at run time is never reported for a circle that is sound. Before a search, a search-window range typed backwards, which leaves the search nowhere to look; and, before a non-circular search, a point whose **Movement** is not `Free`, `Horiz` or `Fixed` (in any case). A blank Movement means `Free`; any other word is refused rather than read as `Fixed` |
| **Model domain** | A domain whose boundary crosses or retraces itself, or encloses no area — the shape every analysis is bounded by, derived from the zones rather than typed, so a defect in it is invisible where you are looking. A **Max depth** left at the elevation of the toe produces one: the base of the model runs back along the ground surface, and slicing, meshing and searching all fail on it with a geometry error naming no field |
| **Ordering** | A load or piezometric polyline entered right to left, or one whose x values rise and then fall |
| **Loads** | A distributed load with one point; a distributed load off the ground surface, a warning before a limit-equilibrium run, which lays the load on the ground at its x values, and an error before a finite element run, which would leave that stretch of the load out; a line load with its y or P blank, a P of zero or less, or a point off the ground surface |
| **Units** | The unit weight of water and the soil unit weights against the declared system, and against each other when nothing is declared; a time unit other than the template's `sec`, `min`, `hr`, `day` or `yr` |
| **Mesh** | An element type the seepage solver does not support; a mesh referencing a material the Materials table does not define; a stored pore-pressure field whose node count does not match the mesh it is used with; a zone element size that is not finer than the global target — on a material zone, a refine region, a strength-reduction zone or a joint region, since each one's **Size** reaches the mesher; and, before a finite element run, a material zone too thin to fit three element rows across its width — which cannot develop a shear band, so the run returns a factor of safety that is too high rather than failing. The zone's own **Size** and the Build mesh dialog's **Refine thin zones** both resolve it, and where a mesh is attached the check measures that mesh rather than inferring anything. A zone whose material is `option = elastic` is not reported: it cannot yield at any element size, so there is no shear band for a coarse mesh to lose. A thin zone that is merely strong still is. A mesh size of zero or less anywhere the model states one (the target element size, the 1D element size, a zone's Size), and a refine polygon with no Size, which the mesh then ignores |
| **Seepage** | A conductivity of zero; `k2` greater than `k1`; missing unsaturated parameters on a model with an exit face, or an unsaturated law begun but left incomplete on any model; as an INFO, a material with no unsaturated law on a model with no exit face where another material has one, since the solve holds it saturated; a boundary set with no boundary conditions, no specified head, or no gradient (heads all at one level pass where an exit face reaches down to that level, a still water table); a flux line or an exit face with fewer than two points, in either boundary set (a head may be a single point, and is refused only where it holds no node: outside the model, or where the mesh was built before the point was added); a boundary block drawn with points but its value left blank — refused for every run that reads it: a seepage run (either boundary set), and a stability run whose **Water loads** is `auto`, which takes its pool from the head boundaries (set 1, and set 2 for a rapid drawdown on the two-steady route) and would otherwise leave that water out; a reservoir boundary or a time-series value on boundary set 2, the steady drawn-down state; a boundary value naming a time series the tseep sheet does not define; a reservoir line drawn above its starting level, noted as how a rising pool is modeled — the nodes above the water are no-flow until the water reaches them, held at the level once it does, and exit faces if it later falls below them; and, as a warning, a reservoir whose highest level over the run rises above the top of its line while ground beyond the line, on no head boundary, lies below that level — that ground is under water but stays no-flow rather than held at the reservoir level, so the line should be extended over it unless a no-flow barrier there is intended; and, as a warning, a plain `head` line whose part along the ground surface is under water at some time in the run and dry at another — the dry part is held at the water level in suction, which draws water out of the slope, so a pool face takes the `reservoir` type and any other head line ends at the water level (a model side running down through the soil — including a near-vertical segment steeper than 1H:20V at either end of the ground line, which is a model side folded into it — a line entirely above or entirely below every level, a steady model with nothing to desaturate (no exit face, no reservoir boundary, and no material with an unsaturated law), and differences within 1/1000 of the model height are not reported) |
| **Transient seepage** | A missing time unit; a specific storage or specific yield of zero; an `h0` left blank on a linear-front or Gardner material, where the pressure band the soil drains over is then invented as one length unit rather than entered, and an `h0` entered positive, which leaves that band empty at every pressure so the material drains on its residual storage floor alone; a missing or non-positive duration; stage times that are half-set or out of order; a save schedule that reaches past the end of the run; a driving series with no value at t = 0 |
| **Finite element** | A blank or non-positive Young's modulus, Poisson's ratio or unit weight — on every row of the Materials table, which is what the engine reads; a blank tensile cap; K0 with no zone geometry to integrate the overburden through; a strength-reduction zone that contains no mesh elements |
| **Rapid drawdown** | The stage-2 water source each pore-pressure option needs; the `d`/`psi` pair, which only an `mc` material's row is read for — a `cp` or `ratio` material keeps its own undrained strength through every stage, so a `d` or `psi` left in its grayed cells neither counts as the model's low-permeability material nor makes it free-draining, and is noted as an INFO; a post-drawdown pool standing higher than the full pool, or above the ground with no stage-2 load; a stage-2 load that repeats stage 1; a boundary set 2 left on a file whose drawdown takes both stages from a transient seepage analysis, where it supplies nothing and editing it changes nothing; and, on that same route, a pool that stands at the same level at both stage times — a reservoir head typed as a fixed number, or bound to a series that does not fall between them — so the run never lowers the water and the drawdown answer is the full-pool state read twice |
| **Two-stage seismic** | At least one `mc` material with the `d`/`psi` pair, without which stage 1 gives no slice an undrained strength to carry into stage 2; the pair complete; a `cp` or `ratio` material that also carries `d` and `psi`, which are then not read (an INFO); a power-curve or Hoek-Brown material, whose strength stage 2 cannot replace; and a horizontal seismic coefficient of 0, which leaves stage 2 a static analysis with undrained strengths. See [Two-Stage Analysis](../seismic/two_stage.md#requirements) |
| **Tension cracks** | A crack at or below the base of the slope; a crack where the whole slope is under water; a failure surface too shallow to reach the crack, which then gets no crack and no crack water; a depth more than three times the theoretical `2c/γ`; a crack in a model with no cohesive soil; water in the crack while the [tension cutoff](../lem/overview.md#tension-cutoff) is on; and the tension cutoff on while every `t_cut` is blank, which changes nothing |
| **Reinforcement and piles** | Pile spacing that is blank, zero or negative wherever the run divides by it; a pile or reinforcement line the finite element engine cannot build; a negative development length, or development lengths so long that a line never carries a tenth of its Tmax anywhere along it (one longer than the line is not reported: that is how a pullout-governed member is entered); a Tres above Tmax, a warning on a finite element run and an INFO on a limit-equilibrium run, which does not read Tres; an element that crosses no failure surface; and a **Type**, **Dir** or **Appl** that is not one of the values that column accepts — including a number typed into it, which reaches the engine as neither a direction nor an application; a blank Lp1 or Lp2 on a line using development lengths; a Spacing of zero or less; a negative Tend1 or Tend2. Each is checked only for a run whose engine reads that column: **Type**, **Dir**, **Appl** and a pile's **H** for a limit-equilibrium run, a member modulus for a finite element run, and **Tmax** for either, never for a seepage run; a development length is not checked on a jointed line in a finite element run, where the interface carries the pullout |
| **Interface (joint) elements** | A line set `Joint = Yes` that leaves `Adhesion` or `Delta` blank, which is an interface with no strength at all; and the three geometries the mesh split cannot represent, named before the build raises — two jointed lines that lie on one another, a reinforcement or pile line left bonded that ends on or crosses a jointed line, and a line load standing on one. Beside those, four readings of a line left BONDED that says the surface will run along it rather than across it: a sheet lying on a material boundary over most of its length, a long flat sheet spanning most of the zone above it, a `Delta` under 0.6 of the surrounding soil's friction angle, and the wall pattern — closely spaced near-horizontal sheets behind a steep face with their front ends in a facing column. Those four are warnings rather than errors: a bonded bar is the right model wherever the surface crosses the layer, and the question is about the mechanism, which preflight cannot determine. They apply only to a line the finite element engine could model at all. Another rule reports the bonded-bar inputs a jointed line no longer reads. One more is about the polygon-sheet region a generated joint network is clipped to, where a cell was filled in expecting it to do something the region cannot: a Material ID on a polygon that carries no material. A joint line with an endpoint coordinate left blank; on the joints sheet, a negative `c` or `t_cut`, or a `phi` outside 0 to 90 degrees; a `kn` or `ks` of zero or less, which the engine would otherwise replace with the stiffness derived from the adjacent soil without a word (blank is how to ask for that); and a **Joint** or **Jred** that is neither Yes nor No, in any case — a blank **Joint** is No and a blank **Jred** is Yes, and any other word would silently be read as the other answer. **Joint** is checked for a finite element run and **Jred** for a strength-reduction run, the only ones that read them |
| **Plausibility** | A modulus far outside the band for its own soil type; a Poisson's ratio below any real soil; a structural modulus outside the range from geosynthetic to steel; a Hoek-Brown $\sigma_{ci}$ too small, in the declared unit system, to be intact rock — the magnitude a strength quoted in MPa lands at when it is entered into a model whose stress unit is the kPa |

### The cross-analysis findings

Some findings are about a *difference between the engines* rather than a missing
input, and they are the ones easiest to miss by reading a single result:

- A **tension crack** is a limit-equilibrium construction. The finite element engine
  represents a crack constitutively, through tensile strength (`t_cut` on the
  Materials table), never geometrically, and its answer is provably independent of
  the **Tension crack depth**. One file with
  a crack depth therefore poses two different problems, and comparing its own LEM and
  SSRM numbers compares a cracked surface with an uncracked continuum.
- The **horizontal seismic coefficient** means different things to the two engines. The
  limit-equilibrium engine takes the magnitude of the **Horizontal seismic coefficient k_h** and
  applies it in the failure-driving direction, ignoring the sign; the finite element engine reads the
  sign as direction, `+k` pushing `+x`. Both are correct for their formulation —
  a continuum code analyzes both faces at once and cannot know which one you are
  checking — so a finite element run with a seismic force carries a note stating the direction it
  pushes. A limit equilibrium run says nothing about the sign, since it never changes the answer.
- A **seepage field** is handed to the stability and stress engines as computed, and a
  pressure the flow problem tolerates can be one the stress problem cannot hold.
  `water.seep_pressure_on_free_surface` — a **WARNING**, on `lem` and `fem` runs — checks the
  staged field and reports pore pressure on ground-surface nodes away from every specified
  head. That is the reach where the surface drains to the atmosphere, so a seepage face
  carries zero pressure and a dry surface carries suction; any positive pressure there requires
  the stress analysis to hold effective *tension* at a traction-free boundary. A Mohr-Coulomb apex
  carries a little of it, a tensile cutoff none, and a strength reduction under a cutoff then
  fails at every strength because no equilibrium exists on that reach. The threshold is a
  thousandth of the water column over the height of the model, so round-off on a seepage-face
  node is not reported. The finding is about the seepage run rather than the stability model:
  check the [exit face](../seep/overview.md#exit-face-seepage-face) over that reach, since a
  face that stops short of the discharge point leaves the head standing above the ground there.
- A **jointed reinforcement line** is a different model from a bonded one, and the difference is
  invisible in the inputs. A bonded bar shares the soil's nodes, so the soil above the sheet and
  the soil below it move together and the sheet can only be passed by the bar reaching its
  capacity; `Joint = Yes` splits the mesh along the line and lets the two sides slide on the
  sheet at the `Adhesion` / `Delta` interface. The right choice is about the mechanism — whether
  the slip surface cuts the layer or runs along it — and preflight can only read the geometry, so
  the `joint.likely_*` rules are **WARNING**s that name the line and state that a joint is the
  likelier model. The limit equilibrium engine ignores `Joint` altogether: a reinforcement line enters it
  as a force across the slip surface either way, so the same file poses one problem there and two
  different ones in the finite element engine.
- **Joints need many sweeps.** A joint reaches equilibrium by growing slip, a little per sweep, so a
  jointed model settles over tens of thousands of viscoplastic sweeps where a bonded one settles
  over hundreds. A strength-reduction trial that runs out of sweeps is recorded as undecided, the
  bracket treats that as not standing, and the factor of safety comes out low — a result of the
  iteration budget rather than of the slope. `joint.iteration_budget_low` is a **WARNING** on any model
  carrying a joint whose run allows fewer than 100,000 sweeps, and it costs almost nothing to
  allow them, because a trial stops as soon as it is decided.
- **Reinforcement** complete for one engine can be incomplete for the other. The
  limit-equilibrium engine applies the `Tmax`/`Lp` capacity envelope directly; the
  finite element engine models each line as a bar element and needs `E` and `Area`.
  A file with capacities but no stiffness runs in the LEM and is rejected by the FEM,
  and the warning reports this while the LEM answer is in view, not afterwards.

### A note on unit systems

XSLOPE never converts between unit systems — it reads the numbers as entered and
returns results in the same system — so a mislabeled system means every number in
the model is being read in the wrong one. Two signals separate the systems reliably:
the unit weight of water, which physics pins to about 9.81 or 62.4, and the soil
unit weights, whose plausible ranges sit far apart. Preflight warns when either
disagrees with the declared **Units**, or when the two disagree with each other on a
model that declares nothing.

Young's modulus is deliberately *not* used as a unit-system signal. Its plausible
ranges genuinely overlap between the systems — a rock modulus of 5,000,000 kPa is
ordinary SI and also a plausible Imperial value — so no threshold separates them
without flagging correct models. A blank or non-positive modulus is still reported,
because that is a real finite-element input fault rather than a units question.

### A note on the plausibility checks

The plausibility rules test something different from the unit-system rules. Those test
whether a value is in the system the file declares; these test whether, given that
system, a value is in the engineering band for its own field type. That test can
actually be made, because a material's expected modulus
depends on what kind of material it is. Preflight classifies each material by its own
strength and compares its modulus against that soil type's range.

Two properties keep these checks from flagging correct models. The bands are **deliberately loose**, calibrated so
that no correct, reproduced model in the verification corpus trips them: a real
model's modulus legitimately sits anywhere over about two orders of magnitude around
its soil type's midpoint. And a value that *matches* a typical default is never
evidence of anything — `E = 100,000` with `ν = 0.3` is both a common fallback pair and
a perfectly ordinary thing to specify deliberately. These rules report an implausible
magnitude. They never claim a value was left unset.

The Hoek-Brown $\sigma_{ci}$ check also reports some correct models, by design. A normalized study holds $\sigma_{ci}/\gamma H$ at a critical ratio
and lands in the sub-kPa range on purpose; a strength read off a lab report in MPa
and typed into a kPa model lands in the same range by mistake. Nothing in the number
separates them, so the check reports the value and leaves the judgment to the user,
which is why it is a warning rather than an error.

## Remedies

A rule may name a **remedy**: a fix it could offer for what it found. A remedy is
always offered and never applied automatically, because an unrequested fix would leave
the model differing from the file you entered, with no record of the change. Findings carry the remedy's name;
applying one is always an explicit act.

In a script, that act is naming the remedy:

```python
from xslope.preflight import preflight

report = preflight(slope_data, "lem", remedies=["add_ponded_water_load"])
report.applied      # ('add_ponded_water_load:stage1',)
report.model        # the remedied model -- `slope_data` itself is untouched
```

The model that comes back is a copy, and it is the copy that must be handed to the
solver. There is no blanket "fix everything" switch, and there is no mode in which
a remedy applies itself.

Five remedies are available:

| Remedy | Description |
|--------|--------------|
| `reverse_polyline` | Reverses a piezometric line or a distributed-load block entered right to left |
| `add_ponded_water_load` | Adds the standing water as a distributed load, derived from the model's own water definition |
| `switch_to_auto_water` | Sets **Water loads** to `auto` and removes the transcribed blocks the derivation reproduces, keeping every block that is not water |
| `generate_starting_circles` | Fills an empty **Circles** table with a starting set derived from the slope geometry |
| `generate_noncircular_surface` | Fills an empty **Non-circular surface** with a surface tracking the model's weak zone |

A fault can have more than one sensible repair. An empty surface sheet is one such
case: `surface.none_defined` offers both generators, because which one is right
depends on what controls the mechanism rather than on anything the rule can determine.
Where the slope's own geometry controls, the circles are appropriate; where a weak layer
controls, no circle can follow the seam. The weak-zone generator is offered only where
it picks a zone on its own — a model with two comparable candidate seams requires the
user to choose, which is done in a dialog rather than by a remedy (see
[Studio's zone picker](#a-non-circular-surface-tracking-a-weak-layer)).

A finding reports every remedy its rule offers, primary first, in `remedies`
(`remedy` is the first of them). Studio's model checks render one button per repair,
in that order, so a fault with two answers is presented as a choice rather than as
whichever one the rule happened to name first. A repair whose conditions are not met
produces no proposal and no button at all — the weak-zone generator on an ambiguous
model is an example — while the other repairs are still offered.

All remedies have four properties.

**The change is computed before it is applied.** A proposal states the change in
the words the interface uses — *"Add 1 block to Distributed loads, 4680 peak, over
x = -150 to 225, derived from the seepage head boundaries (head boundary #1 at
elevation 302) (Distributed loads; dloads sheet)"* — while you are still deciding. The same computation produces the change, so the
description and the result always match.

```python
from xslope.remedies import remedy_proposals, propose, apply_remedy

for p in remedy_proposals(slope_data):
    print(p.key, p.available, p.description or p.reason)

model, finding = apply_remedy(slope_data, "add_ponded_water_load", "stage1")
```

**Applying a remedy is recorded.** The error or warning it resolves is replaced by an
INFO recording what changed and which rule asked for it, and that INFO stays in the
report. A model that ran on a generated load reports this wherever its factor of
safety is reported.

**A remedy is applied in full or not at all.** Every proposal carries
`available` together with a `reason`, so an interface dims the button and explains
why instead of failing when it is pressed — the same behavior as `capabilities()`,
and `remedy_capabilities()` returns the same shape. The reasons are informative: a
piezometric line whose x values rise and then fall is not a reversed line, so the
reversal remedy is not offered for it rather than sorting it into a third shape; a
stage that already carries a load over the same reach is not given a second one,
because that would count the water twice.

**Remedies do not guess.** A remedy that depends on another rule already being
satisfied reports this and stops. The water derivation measures along lines whose x
values increase, so on a line entered backwards it names the reversal remedy rather
than quietly deriving nothing.

### Where the water load comes from

The `add_ponded_water_load` remedy does not invent a load: it derives it from the
model's own statement of where the water stands, in a fixed order of precedence.

1. **The seepage boundary conditions**, wherever a seepage analysis is defined —
   `seep bc` for stage 1, and for stage 2 whichever set the drawdown's own route
   reads. A reservoir or head boundary traced along the ground surface states the
   pool elevation directly, so no seepage solution has to be run first. Where the
   level is a `tseep` time series, it is evaluated through the transient run's
   own interpolation, at the instant that stage is solved at — so a derived load
   and the seepage field it accompanies always agree on the pool level.
2. **Otherwise the piezometric line** — Line 1, or Line 2 for stage 2.

A rapid drawdown's stage 2 has two possible sources because it has two possible
routes, and the water follows whichever one is supplying the pore pressures. Run
as **two steady analyses**, the drawn-down state is `seep bc (2)`, and the load is
read there. Run as **two instants of a transient seepage analysis** — Stage 1 time and Stage 2
time set on the `tseep` sheet — the drawn-down state is `seep bc` as the pool
schedule leaves it at the Stage 2 time, and `seep bc (2)` is not read at all.
`rapid.stage2_bc_ignored` reports a boundary set 2 left on a file being run that
way, since editing it would change nothing. `rapid.pool_static_between_stages`
reports a staged run whose reservoir stands at the same elevation at the two
stage times — a reservoir head typed as a constant instead of bound to a falling
series — because the run then never lowers the pool and the drawdown answer is
the full-pool state read twice.

Only a boundary drawn *on the ground surface* is read as a pool. A head boundary
along a deep aquifer or a model side is a groundwater condition, and reading its
level as a water surface would put a reservoir on the section that the model does not
contain.

A pool covers the stretch of ground its boundary is drawn along. It ends at a
shoreline where the ground rises out of it, or at the boundary's end, at full depth,
where the ground beyond is still lower. The inputs say nothing about water past a
boundary's end. Where water does stand there, as it does over the impervious clay
blanket in [SEEP-1](../tutorials/seep01_sheetpile.md), whose boundary stops at the
blanket's edge, `water.pool_cut_short` says so. Where one boundary starts at the
point where another ends, such as a river drawn as one boundary along the floodplain
and another up the slope, the water runs on from one to the other, and two at the
same level form one pool.

The load itself is the weight of the water between that surface and the ground,
tapering to zero where the two meet, which is the same operation the vendor
importers use to recover a reservoir the source program stored implicitly. On a
model that carries a hand-entered reservoir, the derivation reproduces it: on
`xslope_dam.xlsx` the derived and transcribed loads agree to better than a
thousandth of a percent, and the test suite checks this.

The load follows the ground's own shape, not a column of water measured at each
station. A **vertical face** — a stepped wall, a bench, the front of a gabion
stack — carries the hydrostatic pressure over its wetted height, and the pool ends
at the **shoreline**, the point where the ground actually crosses the water level,
rather than at whichever vertex comes next above it.

### Water surfaces that are not pools {#what-is-not-a-pool}

Two things a water line can do are read as geometry rather than as standing water.

A water surface that is meant to *meet* the ground rarely meets it exactly: a
phreatic surface exiting at a toe, a piezometric line drawn along a flat foreshore,
a line whose tail is carried a little past the edge of the section. What is left is
a wedge a few millimeters or centimeters deep, and it is the coordinates' own
precision rather than water. A block shallower than a **thousandth of the section's
vertical relief** is discarded, and the derivation reports what it discarded. The
margin is wide: across every water-carrying file in the verification corpus the
deepest such residual is eight ten-thousandths of its section's height, and the
shallowest real pool — 4.2 ft of tailwater on a 106 ft dam — is fifty times deeper.

A water surface is also a function of position along the section, so it can hold
only one elevation at a given station. Where a section carries **two pools at
different levels with a vertical face between them** — a dam apron with the
reservoir behind and the tailrace in front, a dewatered trench cut into a seabed —
the derivation cannot tell which pool wets the face. It loads the face from the
higher surface and reports this, and a model of that shape should keep its water loads
typed in.

### Automatic water loads

The same derivation can run at every solve instead of once at a button press. The
main sheet's **Water loads** cell decides:

| Mode | Who supplies the weight of standing water |
|------|-------------------------------------------|
| `auto` | The engine, derived from the water definition each time the model is solved. The dloads sheets carry **non-water** loads only — a surcharge, a footing, traffic |
| `manual` | You, on the dloads sheets |

Which rules apply follows the mode, because the two modes have opposite failure
conditions. In `manual` mode the risk is water with no load, so the ponded-water
warnings and the stage-2 load rules apply. In `auto` mode those cannot arise, and four
rules take their place:

| Rule | What it catches |
|------|-----------------|
| `water.auto_dload_double_count` | A block on a dloads sheet that **is** the derived water — the same load entered twice, once by you and once by the engine. Detected by the derivation itself: the block is compared against the derived load over the same reach |
| `water.auto_derivation_empty` | Water standing above the ground surface from which the engine derived nothing, and why — a line entered right to left, a blank unit weight of water. In automatic mode this is how a reservoir can go missing without notice |
| `water.sources_disagree` | Seepage head boundaries and a piezometric line that describe **different** pools. They should describe the same pool, so one of them is stale — and the boundary conditions are the one the run uses |
| `water.pool_cut_short` | Water that stops where its head boundary ends, with the ground beyond still below its level. The derived load stops there too. If the water goes on (over an impervious blanket, up to a sheetpile or a wall that is not part of the ground line), set Water loads to manual and type the load in |

Switching a model over is the `switch_to_auto_water` remedy, and it is the better of the
two water remedies wherever it applies, because blocks written into a sheet do not follow a
change in the pool, while the automatic load is recomputed at every solve.
It states what it will remove before it removes anything —

```
Set Water loads to auto and remove 1 block from Distributed loads (#1), which the
derivation from Piezometric Line 1 reproduces to within 0% (resultant 11886.4)
(the main sheet's Water loads row).
```

— it keeps every block that is *not* water verbatim, and it does not remove a block the
derivation does not reproduce. That mismatch is a finding about the file: either the
transcription or the water definition is wrong, and the user must decide which.

### What an imported model arrives as

Vendor formats hold standing water the way XSLOPE's automatic mode does — implicitly,
from the water surface — so an import carries the water definition rather than a load,
and the mode it arrives in is decided by what the vendor's file actually states:

| Import | Mode | Why |
|--------|------|-----|
| [GeoStudio `.gsz`](geostudio.md) with a **piezometric surface** | `auto` | SLOPE/W has no ponded-water object; it carries the reservoir from the surface, and so does XSLOPE |
| GeoStudio `.gsz` fed by a **SEEP/W analysis**, solved or not, or a SEEP/W analysis itself | `auto` | The import sets up SEEP/W's seepage model, and its head boundaries are the water definition, as for Slide2 and RS2 below |
| GeoStudio `.gsz` fed by a **SEEP/W field** with no head boundary that comes along | `manual` | The file states no water surface anywhere. The reservoir is recovered from the head field and written as a load, because nothing downstream can re-derive one from an imported field |
| **Slide2** (`.sli` / `.slim` / `.slmd`) | `auto` | Same implicit model as SLOPE/W: the water table is the water definition |
| **Slide2** or **RS2** with a finite element groundwater analysis | `auto` | The import sets up the seepage model, and its head boundaries are the water definition: the reservoir over a head boundary drawn along the ground surface is derived from its head, or from its time series at the stability time |
| **RS2** (`.fez`), any other water | `manual` | The opposite case. RS2 stores ponded water as an explicit load object, and its piezometric surface is a whole-domain surface — measuring ground against it would invent a plateau of water the model never had |
| **DXF** (Studio's wizard) | per drawing | A load block tracing the pool represents water that was drawn in, so the model is `manual`; a piezo line and nothing else is `auto` |

An imported model's caveat list names the mode and the reason in every case. Nothing
imports `auto` while also carrying the water on its dloads sheet, which is what the
`water.auto_dload_double_count` rule above would catch.

## Generating a starting surface

A limit-equilibrium search has to start somewhere, and where it starts decides what
it finds — the adaptive search refines whatever neighborhood its starting surface
puts it in. `xslope.generators` builds that starting surface from the geometry the
model already carries, in either family: a set of trial circles, or a non-circular
polyline tracking a weak layer.

### Circles

```python
from xslope.generators import generate_starting_circles, slope_geometry

geom = slope_geometry(slope_data)     # toe, crest, height, face segments
circles = generate_starting_circles(slope_data)
slope_data["circles"] = circles
```

The rules are standard practice, applied per slope face:

- **Center** — `Xo` halfway between toe and crest, `Yo` at the toe elevation plus
  twice the slope height.
- **A toe circle** — one passing *through* the toe, `R = dist(center, toe)`. This is
  not the same surface as a circle whose bottom sits at the toe *elevation*.
- **A circle tangent to the base of each distinct material layer**, with `Depth` set
  to that layer's base elevation. `Depth` is an elevation, not a depth below ground;
  the radius is `Yo - Depth`.
- **A skimming circle on a cohesionless face.** Where the material exposed on the
  face has `c = 0`, the critical surface is an arbitrarily shallow face-parallel
  slide whose factor of safety is `tan φ / tan β`, independent of depth. A set
  seeded only with toe and base circles cannot reach it and converges to a deep
  local minimum with a non-conservatively high answer. A large-radius circle
  approximates the plane; its center lands far outside the model, which is expected.
  The steepest face *segment* governs, not a crest-to-toe chord, which on a benched
  face averages the benches away.

A dam reports two faces sharing one crest and is seeded on both, since either can be
the critical one.

Every generated circle has to be one a search could actually be handed, so a
candidate is kept only if it daylights on the ground surface **inside** the model —
never at a vertical edge — and stays inside the domain polygon. Where a section is
transcribed too narrow for the standard center, the center is lowered until a circle
fits, and the result reports this: a section that needs it is cropped, and the real repair
is to widen the geometry by about twice the slope height beyond the toe and the
crest. Where nothing fits at all, the generator returns nothing and gives that
reason, rather than offering a surface the slicer would reject.

The generated set is a starting set for the search, with a seed in every family that
could be critical.

### A non-circular surface, tracking a weak layer

Some slopes fail along a weak layer rather than along their own geometry, and no
circle passes through that mechanism: the surface runs flat inside the seam for most
of its length and turns up sharply at each end. A circular search cannot find that
shape at all, so a model with a weak seam needs a non-circular starting surface, and
the generator provides one without reading it off a drawing by hand.

```python
from xslope.generators import generate_noncircular_surface, rank_weak_zones

result = generate_noncircular_surface(slope_data, report=True)
if result["surface"]:
    print(result["summary"])              # which zone, and why
    slope_data["non_circ"] = result["surface"]
else:
    for zone in result["candidates"]:     # no zone was clearly the weakest
        print(zone.name, zone.tau)
```

**Which layer is the weak one** is decided by ranking every material zone on the
shear strength it can mobilize *at the stress it actually carries*:

```
tau = c + sigma'_n · tan(phi)
```

with `sigma'_n` taken from the soil column above the zone, less pore pressure. That
is the only quantity that can be compared between materials. Cohesion or friction
angle alone cannot: a `c = 0, φ = 35°` sand ranks below a `c = 50 kPa, φ = 0` clay on
cohesion and above it on friction, and neither ranking means anything. It also spans every strength
option on the `mat` sheet, because each reduces to a strength at a normal stress —
undrained `cp` is already one, a Hoek-Brown rock mass is linearized at that stress by
`hoekbrown.hb_tangent`, and a power envelope is evaluated on it. An `elastic`
material cannot fail, so it is not a candidate.

**When one zone is clearly the weakest** — its strength at or below 0.60 of the next
weakest — the generator seeds on it and states the choice and the reason:
*"seeding on 'Weak Layer' — mobilizable strength 22.3 against 67.1 for the next
weakest ('Soil 1')"*. **When two are comparable it returns the ranked candidates
instead of guessing**, and the caller chooses. This reflects the sections themselves
rather than a weakness of the ranking. Guo & Griffiths' (2020) undrained embankment on an
undrained foundation ([VP103](../verification/rocscience.md#vp103)) fails deep on one set
of numbers and shallow on another with the *same* two zones, and both cases are in the
verification corpus. Passing `zone=` (a polygon index or a
material name) names the zone explicitly and skips the question, which is also how a
script overrides an automatic pick.

The 0.60 threshold comes from measurement. Every weak-seam problem in the verification
set was seeded on each of its ranked zones and searched, and the converged factor of
safety compared against the problem's verified value: every ranking at or under 0.56 picks a zone whose
seeded search reaches or beats it, and the first ranking that picks the *wrong* zone
is 0.63.

**The shape** is a track with a ramp at each end:

- **The track** runs at a tenth of the zone's local thickness above its base — not on
  the base, because a surface lying exactly on a material boundary is a slicing
  hazard, and not far above it, because the base is where the strength contrast the
  mechanism exploits actually is. On a thick zone the offset is capped, so "just
  above the base" means the same thing at any thickness.
- **Its ends** sit under the toe and under the crest, pulled in to where the zone
  actually exists. A zone is used over its longest *continuous* run: a seam that
  pinches out mid-section, or surfaces and re-enters, is two zones as far as a
  sliding mass is concerned, and the run that covers most of the slope is the one
  that carries a mechanism.
- **Where the zone reaches the ground**, the track simply runs out to it and that is
  the entry or exit point — the zone is its own ramp. The thin weak layer of Griffiths &
  Lane's (1999) Example 3 has this shape. It runs parallel to the face, horizontally
  through the foundation, and out at 45° beyond the toe
  ([verification](../verification/ssrm.md#verification-griffiths3)), so their published
  critical surface is nothing but the layer.
- **Where it does not**, a straight ramp at the Rankine wedge angle carries the
  surface to the ground: `45 + φ/2` for the scarp dropping in behind the crest and
  `45 − φ/2` for the wedge pushing out at the toe, using the `φ` of the *overburden*
  the ramp cuts rather than the seam's. The toe-side end daylights **at the toe**
  rather than out on the flat beyond it: a surface emerging past the toe has to shear
  a block of ground that resists it and drives nothing.
- **Every point carries an explicit Y and an explicit Movement** — `Horiz` on a
  level stretch of the seam and `Free` everywhere else, the two ends included. A blank
  Y reaches the slicer as a `TypeError`.

As with the circles, the generator returns no surface rather than one the slicer
would reject, and gives the reason: a model with one material zone has no weak layer to
track (its mechanism follows the slope's own geometry, which is what a circular
search finds), a vertical wall has no horizontal run for a track to follow, and a
section with no room beyond the slope has nowhere for a ramp to daylight.

Like the circles, the result is a *starting* surface. Hand it to
`noncircular_search`, which moves the points to the critical position from there.
