# Rocscience Slide2 and RS2 Import

XSLOPE reads models from two Rocscience programs: **Slide2**, a limit equilibrium
program (`.sli`, `.slim` and `.slmd` files), and **RS2**, a finite element program
(`.fez` files). The import goes one way: XSLOPE does not write Slide2 or RS2 files.

Each import builds a new project and returns notes on everything that did not come across
exactly. Read them before you solve: most imported models still need a failure surface,
and some need their water, loads, supports or strengths checked or set by hand.
[Tutorial W-2](../tutorials/w02_import.md) follows one Slide2 import from start to
finish. Rocscience publishes sample models on its
[Slide2 tutorials page](https://www.rocscience.com/help/slide2/tutorials) and
[RS2 verification manuals page](https://www.rocscience.com/help/rs2/verification-theory/verification-manuals).

## Importing a model

### In Studio

**File → Import Slide2…** opens `.slmd`, `.slim` and `.sli` files. A `.slmd` usually holds
several *scenarios* (variants of one model that can differ in geometry, water, materials
and loads), so Studio lists them and asks for one:

![The Slide2 scenario chooser, listing six scenarios that belong to two Slide2 models in one file](../studio/images/analysis_slide2_import_dialog.png){width=604}

Where a file holds more than one Slide2 model, each row reads *Model: Scenario*.

**File → Import RS2 (.fez)…** opens `.fez` files, which hold one model each.

The imported model opens unsaved. A dialog lists the notes, and each is also written to
the Log pane, beginning `Slide2 import note:` or `RS2 import note:`. Fill the gaps the
notes name, then **Save As**.

### In Python

```python
from xslope.slide2 import read_slide2, list_scenarios, slide2_to_slope_data
from xslope.rs2 import read_fez, fez_to_slope_data

d = read_slide2("Tutorial 28 Seismic.slmd")      # a .slmd, .slim or .sli
for s in list_scenarios(d):
    print(s["index"], s["name"])
slope_data, notes = slide2_to_slope_data(d, scenario=1)

slope_data, notes = fez_to_slope_data(read_fez("model.fez"))
```

`scenario` takes an index from `list_scenarios` or a name, and defaults to the first
scenario. To write an XSLOPE input file directly:

```python
from xslope.slide2 import import_slmd
from xslope.rs2 import import_fez

notes = import_slmd("Tutorial 28 Seismic.slmd", None, "t28.xlsx", scenario=1)
notes = import_fez("model.fez", None, "model.xlsx")
```

The second argument is the input template; `None` uses the current one.

## Standing water in the two programs

The two programs store water standing on the slope, such as a reservoir against a dam,
in different ways, and each import follows its own program:

| Import | Standing water arrives as | Water loads |
|---|---|---|
| Slide2 | The water table, as the piezometric line; XSLOPE derives the reservoir when it solves | `auto` |
| Slide2 or RS2 with a finite element groundwater analysis | The head boundaries on the seep bc sheet; XSLOPE derives the reservoir from them | `auto` |
| RS2, any other water | RS2's own ponded-water loads, on the dloads sheet | `manual` |

Either way the water is counted once. Leave **Water loads** as imported: a reservoir
added to the dloads sheet of an `auto` model counts the water twice, and a `manual` RS2
model left on `auto` would have none (see
[Automatic water loads](../lem/overview.md#automatic-water-loads)).

## Slide2

### What comes across

| Slide2 | XSLOPE |
|---|---|
| Material regions | Material zones |
| Materials, with their names and colors | `mat_id` in Slide2's order, with the same names and colors |
| Unit weight, and unit weight below the water table | `gamma` and `gamma_sat` |
| Mohr-Coulomb | `mc` |
| Undrained, constant cohesion | `mc` with c = S<sub>u</sub>, φ = 0 |
| Undrained, F(Depth from Top of Layer) | `cp`, see [Strength](#strength) |
| Generalized Hoek-Brown | `hb` |
| SHANSEP | `ratio`, approximately, see [Strength](#strength) |
| Shear/Normal function | `pow`, a power curve fitted to the function's points |
| Tensile Strength | `t_cut`, with the [tension cutoff](../lem/overview.md#tension-cutoff) on |
| Unsaturated φ<sup>b</sup> | `phi_b`, with `s_cap` blank |
| Water table | Piezometric line, see [Water](#water) |
| R<sub>u</sub> | `u = ru` |
| Finite element groundwater | XSLOPE's seepage model, see [Finite element groundwater](#finite-element-groundwater) |
| Rapid drawdown | XSLOPE's rapid drawdown, see [Rapid drawdown](#rapid-drawdown) |
| Seismic coefficients | k and k<sub>v</sub>, see [Seismic](#seismic) |
| End anchored supports, grouted tiebacks, soil nails, geosynthetics | Reinforcement lines, see [Supports](#supports) |
| RSPile piles | Pile rows, approximately, see [Supports](#supports) |
| Distributed loads, normal or vertical | Distributed loads with the same direction |
| Weak layers | Thin zones, approximately, see [Weak layers](#weak-layers) |
| A specified circle or non-circular surface | A trial circle or a non-circular surface |
| A search's slope limits and grid | The [search window](input_template.md#search-window-optional), approximately |
| Methods and number of slices | The main sheet's **LEM method** and **Number of slices** |
| Tension crack | Crack depth (at its deepest point) and crack water |
| Normal random variables of c, φ and γ | Standard deviations in the [sigma columns](input_template.md#standard-deviations) |
| Units | The **Units** setting, see [Unit systems](#unit-systems) |

### Water

The water table becomes XSLOPE's piezometric line, on every material Slide2 connects to
it. A material Slide2 does not connect imports with no pore pressure, with a note.

**Hu.** Slide2's Hu = 1 is XSLOPE's Type `piezo`; Hu Auto is Type `phreatic`. The line is
`phreatic` only when every material on it uses Hu Auto; otherwise it is `piezo`, and the
notes name the materials whose pore pressure is now higher than Slide2's. A custom Hu is
named too.

**R<sub>u</sub>** imports with the same value. A material that has both a water table and
an r<sub>u</sub> keeps the water table only.

**Other water.** A water pressure grid and other water methods import as zero pore
pressure, with a warning. B-bar excess pore pressure is not imported, so XSLOPE's factor
of safety is higher than Slide2's.

#### Finite element groundwater

Slide2's file holds the inputs of its groundwater analysis but not its solved pore
pressures. The import sets up XSLOPE's seepage model from those inputs, and every
material gets `u = seep`:

| Slide2 | XSLOPE |
|---|---|
| Total Head on boundary nodes | A head boundary on the [seep bc](input_template.md#worksheet-seep-bc) sheet |
| Zero Pressure (P = 0) | A head boundary at the nodes' elevation |
| Total Head with Time | A head boundary driven by a series on the tseep sheet |
| Unknown (P = 0 or Q = 0) on the slope surface | An exit face |
| Saturated conductivity and anisotropy | k1, k2 and alpha |
| m<sub>v</sub>; saturated less residual water content | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub>; S<sub>y</sub> |
| The built-in Simple curve | An approximation, since the file holds no parameters for it; see below |
| A user-defined conductivity table | The XSLOPE law that fits it best |
| Stage times | The tseep sheet; the stability analysis reads the last stage |

The seepage has not been run when the model arrives. Build a mesh, run the seepage
analysis, then run the stability analysis. In Python,
`slide2_to_slope_data(d, scenario, stage=k)` makes the stability analysis read stage k; on
the tseep sheet, **stability_time** does the same.

**The Simple curve.** Slide2 builds it from the soil type and saves no parameters for it,
so XSLOPE cannot reproduce it and the import approximates it. General and Silt take a van
Genuchten curve fitted to Rocscience's own published seepage results: General *a* =
0.07 m⁻¹, *n* = 1.3, and Silt *a* = 1 m⁻¹, *n* = 2. Sand, Clay and Loam have no published
result to fit, so they take the linear front, k<sub>r0</sub> = 0.1 at h<sub>0</sub> = −1 m.
In an Imperial model, *a* and h<sub>0</sub> are converted to feet. The curve matters where
much of the flow passes above the water table, and in a transient model, where it sets
how much water the soil gives up as the water table falls. Where the soil's curve is
known, enter it on the mat sheet.

A file saved without its groundwater file (`.slw`) cannot have its seepage set up. A
transient one then imports the water table Slide2 computed at the last stage, and a steady
one no pore pressure, each with a warning. Set up the seepage, or set a piezometric line,
before solving.

### Rapid drawdown

A Slide2 rapid drawdown by Duncan, Wright and Wong's method imports as XSLOPE's
[rapid drawdown](../lem/rapid.md), the same method. The water table becomes piezometric
line 1 and the drawdown line piezometric line 2. Each undrained material's R envelope
becomes d and ψ on the mat sheet, converted as Slide2 does
([When the lab reports an R envelope](../lem/rapid.md#r-envelope)). Run the model with
**Rapid drawdown** ticked in Run LEM; an ordinary run solves the full pool.

The notes name two differences. Slide2 interpolates the undrained strength by VandenBerge
and Wright's method by default, and XSLOPE linearly. Slide2's Lowe and Karafiath and Corps
of Engineers drawdown methods import too, but XSLOPE runs Duncan, Wright and Wong's three
stages for them. A B-bar drawdown has no counterpart and imports with its full-pool water
only.

### Strength

- **F(Depth from Top of Layer).** XSLOPE's `cp` measures depth from one elevation, the
  highest point of the layer's top. Where the top is not level, XSLOPE's strength is
  higher than Slide2's where the top is lower; the note gives the difference.
- **Hoek-Brown.** σ<sub>ci</sub>, GSI, m<sub>i</sub> and D import as they are. A D or GSI
  that Slide2 varies across a material imports at its base value; split the zone to
  follow it.
- **SHANSEP.** τ = A + S σ′<sub>v</sub> OCR<sup>m</sup> imports as `ratio` = S with c = A.
  The OCR is not read, so where the clay is overconsolidated XSLOPE's strength is lower.
- **Shear/Normal function.** The fitted power curve is given in the note; check it at low
  normal stress and past the table's last point.
- **Tensile strength.** It imports as `t_cut`, and the model's
  [tension cutoff](../lem/overview.md#tension-cutoff) is turned on. A slip surface then
  ends at a tension crack where the soil would carry more tension than that, as it does in
  Slide2.
- **Unsaturated strength.** Slide2's air-entry value is not a suction cap, so `s_cap` is
  blank; set one if the suction strength needs a limit.
- **Anisotropic strengths** have no XSLOPE equivalent and import with whatever c and φ the
  file lists, often zero. Set the strength by hand.

### Supports

| Slide2 support | XSLOPE reinforcement line |
|---|---|
| End anchored | `anchor`, along the bar |
| Grouted tieback | `tieback`, with its capacity limited by the bond over the bonded length |
| Soil nail | `nail`, with the plate capacity at the face and the bond strength along the bar |
| Geosynthetic | `geosynthetic`, with the connection strength at the face and pullout as Adhesion and Delta |
| RSPile pile | A pile row, with H blank |

Capacities stay per support, with Slide2's out-of-plane spacing as **Spacing**, and
Slide2's Active and Passive force application as **Appl**. Slide2 takes an RSPile pile's
resistance from a separate RSPile model, which the file does not hold, so enter H (or the
pile diameter, for Ito and Matsui's method) before a run. Other supports, such as
micro-piles, are not imported; without them XSLOPE's factor of safety is lower than
Slide2's.

### Loads

A constant distributed load, normal to the boundary or vertical, imports with the same
direction. Other distributed loads and line loads are not imported, with a note.

### Weak layers

A Slide2 weak layer is a line with no thickness. XSLOPE has no such layer, so it imports
as a zone of the weak material just below the line, 1% of the model's height thick. A
circular search can barely enter so thin a zone; start a non-circular search along it
([Generate non-circular surface](../studio/editing.md#non-circular-surface)). The factor
of safety depends on the zone's thickness, and can differ from Slide2's either way. To
change the thickness, move the zone's lower edge on the polygon sheet.

### Seismic

Slide2's horizontal coefficient acts in the slope's failure direction. It imports as k,
negative for a slope that fails toward −x and positive for one that fails toward +x, as
XSLOPE's finite element analysis reads it. The vertical coefficient imports as entered.
A critical seismic coefficient or Newmark analysis imports as a static model; XSLOPE runs
those itself.

### Failure surfaces and methods

Many Slide2 models define a *search* rather than a surface. A search does not come across,
so such a model imports with no failure surface. Its limits do come across as the search
window. Add a starting circle or non-circular surface
(Studio can build [circles](../studio/editing.md#circles) or a
[surface along a weak layer](../studio/editing.md#non-circular-surface)) and run
XSLOPE's search.

Slide2's methods fill the main sheet's **LEM method**: the method itself when there is
one, `all` when there are several. Sarma's method has no XSLOPE counterpart. A specified
non-circular surface carries no direction of sliding, so XSLOPE infers one; check it.

### Probabilistic inputs

Normal random variables of cohesion, friction angle and unit weight import as standard
deviations, for XSLOPE's [reliability analyses](../reliability/taylor.md), without Slide2's
relative minimum and maximum. Other distributions, correlations and sampling settings are
not imported.

### What does not come across

Besides the items above, the notes name:

- **Slide2's solved groundwater pore pressures**, which the file does not hold.
- **Sarma's method and non-vertical slices.**
- **Partial factors.** The factor of safety is unfactored.
- **Sensitivity, back analysis and spatial variability settings.**

## RS2

RS2 finds a slope's factor of safety by shear strength reduction. The imported model can
be solved in XSLOPE by limit equilibrium or by XSLOPE's own
[shear strength reduction](../fem/solver.md#shear-strength-reduction-method-ssrm).

### What comes across

| RS2 | XSLOPE |
|---|---|
| Boundaries and the materials RS2 assigns to the regions | Material zones and `mat_id` |
| A staged model | Its last stage; excavated regions are left out |
| Unit weight, Young's modulus, Poisson's ratio | `gamma`, `E`, `nu` |
| Mohr-Coulomb, and tensile strength | `mc`, and `t_cut` |
| No failure criterion (elastic) | `elastic` |
| Cohesion changing with depth, on φ = 0 | `cp` |
| Generalized Hoek-Brown | `hb` |
| Power curve | `pow` |
| Drucker-Prager | `mc`, approximately, see [Strength](#strength_1) |
| Unsaturated φ<sup>b</sup> | `phi_b`, with `s_cap` blank |
| Piezometric line, r<sub>u</sub>, pore pressure grid, finite element groundwater | See [Water and loads](#water-and-loads) |
| Ponded-water loads, distributed loads, line loads | See [Water and loads](#water-and-loads) |
| Seismic coefficients | k and k<sub>v</sub> |
| Gravity field stress ratio K | The main sheet's **K0** |
| Whether SSR reduces the tensile strength | **Tension SRF** |
| SSR search and exclusion areas | SSR zones, see [Failure surfaces and SSR settings](#failure-surfaces-and-ssr-settings) |
| Joint boundaries and joint networks | The joints sheet, see [Joints](#joints) |
| Geotextile liners and fully bonded bolts | The reinforce sheet, see [Liners and bolts](#liners-and-bolts) |
| How the model's sides are restrained | **Side BC**, `fixed` or `rollers` |
| Units and the unit weight of water | **Units** and `gamma_water`, see [Unit systems](#unit-systems) |

A material with no elastic constants gets typical values by its strength
([typical elastic parameters](../fem/overview.md#typical-elastic-parameters)), and the notes
name them. Only the finite element analysis uses them.

### Water and loads

Each material imports by its own pore-pressure source:

| RS2 source | XSLOPE |
|---|---|
| Piezometric line | Piezometric line, `u = piezo` |
| r<sub>u</sub> | `u = ru` |
| None | Dry |
| Pore pressure or total head grid | `u = seep`, on the field RS2 solved from the grid, on RS2's mesh |
| Finite element groundwater, steady or transient | `u = seep`, on XSLOPE's seepage model set up from RS2's |

XSLOPE carries one piezometric line; where materials use several, the first is imported.
The line is Type `phreatic` when every material on it reduces the pressure by cos²θ, and
`piezo` otherwise.

**Pore pressure grids.** A solved file holds the pore pressure RS2 interpolated from the
grid, and the import takes it on RS2's mesh. In Python, `import_fez` writes it beside the
input file as `<name>_mesh.json` and `<name>_seep.csv`; keep the three files together. An
unsolved file imports those materials dry, with a warning.

**Finite element groundwater.** RS2's file holds the groundwater analysis's inputs but
not its solved pore pressures. The import sets up XSLOPE's seepage model from them:

| RS2 | XSLOPE |
|---|---|
| Total head on nodes | A head boundary on the [seep bc](input_template.md#worksheet-seep-bc) sheet |
| A total head that changes with stage or time | A head boundary driven by a series on the tseep sheet |
| Unknown (P = 0 or Q = 0), RS2's seepage face | An exit face |
| Saturated conductivity and anisotropy | k1, k2 and alpha |
| m<sub>v</sub>; saturated less residual water content | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub>; S<sub>y</sub> |
| van Genuchten or Gardner | The same law and parameters |
| A user-defined conductivity table | The XSLOPE law that fits it best |
| The built-in Simple curve | An approximation, since the file holds no parameters for it; see below |
| Stage times | The tseep sheet; the stability analysis reads the last stage |

The seepage has not been run when the model arrives. Build a mesh, run the seepage
analysis (transient, for a transient model), then the stability analysis. Boundary
conditions with no XSLOPE equivalent, such as infiltration, come across as no-flow, with a
warning that begins *THE FACTOR OF SAFETY MAY BE WRONG*. Where you know the soil's
unsaturated curve, enter it in place of the Simple stand-in.

**The Simple curve.** RS2 builds it from the soil type and saves no parameters for it,
so the import approximates it as it does [Slide2's](#finite-element-groundwater). The
General curve was fitted to how fast the water drains. In a steady model where much of the
flow passes just above the water table, as it does at a toe drain, the free surface can
sit somewhat higher than RS2's.

**A still water table.** A model whose head boundaries all hold one level drives no
flow. Where a seepage face reaches down to that level, as on a slope fully drained to its
pool, the seepage solves to a flat water table at that level. Where none does, XSLOPE's
seepage checks refuse the boundary set, and a note says so.

**Ponded water.** RS2's ponded-water loads given by a piezometric line or a total head
import as distributed loads, with **Water loads** on `manual`. With a finite element
groundwater analysis, **Water loads** is `auto` instead, and XSLOPE derives the water over
each head boundary on the ground surface. A load priced from a grid is not imported.

**Other loads.** Normal and vertical distributed loads import with the same direction; a
staged load takes its first magnitude. A load aimed by global angle, and a line load,
import only when the file is solved and RS2's own solved forces confirm the direction.
The notes name every load left out.

### Seismic and initial stress

RS2's horizontal coefficient imports as entered. Its vertical coefficient is positive
upward and XSLOPE's positive downward, so its sign is changed. RS2's gravity field stress
ratio K becomes **K0**, and the restraint on the model's sides becomes **Side BC**; both
matter only for a finite element run.

### Strength

- **Cohesion changing with depth** on φ = 0 imports as `cp` with r_elev at RS2's datum.
  With φ above zero, the cohesion is constant.
- **Hoek-Brown.** RS2 gives m<sub>b</sub>, s and a; the import finds the GSI, m<sub>i</sub>
  and D that give them. A residual envelope is not carried.
- **Drucker-Prager** imports as the Mohr-Coulomb strength it equals in plane strain at
  constant volume; the two differ elsewhere.
- **A residual tensile strength** and **dilation** are not carried.
- **Unsaturated strength.** `s_cap` is blank; set it if the suction credit needs a limit.

### Failure surfaces and SSR settings

An RS2 file holds no limit equilibrium slip surface. Add one before a limit equilibrium run
(Studio can build [circles](../studio/editing.md#circles) or a
[surface along a weak layer](../studio/editing.md#non-circular-surface)).

RS2's tension and K settings carry over, so XSLOPE's shear strength reduction runs with
RS2's settings. RS2's search factors are listed in a note but not carried. An SSR search
area or exclusion area imports as [SSR zones](input_template.md#ssr-zones) on the polygon
sheet: an exclusion area as an `ssr elastic` zone, a search area as an `ssr reduce` zone
with the rest of the model `ssr elastic`. Only the shear strength reduction reads them.

### Joints

Joint boundaries and the traces of joint networks import on the
[joints](input_template.md#worksheet-joints) sheet, one row per straight segment, with
their cohesion, friction angle, tensile strength, stiffnesses, dilation and residual
strengths ([Joints and Interface Elements](../fem/joints.md)). A joint RS2 leaves out of
its strength reduction gets **Jred** = no. A joint law other than Mohr-Coulomb slip
imports with its peak c and φ. Only XSLOPE's finite element analysis reads joints.

### Liners and bolts

A geotextile liner imports on the [reinforce sheet](input_template.md#worksheet-reinforce)
as a `geosynthetic`, one row per straight run, with its tensile strength, residual
strength, axial stiffness, and interface joints and strength. A fully bonded bolt imports
approximately as a `nail`, with its yield force as **Tmax**; the note asks you to check its
spacing.

### What does not come across

- **Liners other than geotextiles, and bolts other than fully bonded ones.** Without them
  XSLOPE's factor of safety is lower than RS2's.
- **RS2's solved groundwater pore pressures**, which the file does not hold.
- **Load stages.** A staged load takes its first magnitude.
- **Axisymmetric models**, which import as a plane section and will not match RS2.

## Unit systems

XSLOPE does not convert the numbers in an imported model, with one exception. The import
records the unit system as the **Units** setting on the
[main sheet](input_template.md#worksheet-main) and takes the unit weight of water from the
file. A *Metric MPa* RS2 model is the exception: its stresses, moduli and unit weights are
multiplied by 1000, into kPa and kN/m³, and a note says so. A file with no unit setting
imports as metric.

## Notes and limitations

| A note that… | Means |
|---|---|
| Begins *THE FACTOR OF SAFETY WILL BE WRONG* or *MAY BE WRONG* | Water did not come across fully. Check it before solving |
| Begins *no failure surface was imported* | Add a circle or a non-circular surface before a limit equilibrium run |
| Says something was *NOT imported* | Add it by hand if the analysis needs it; the note says which way the factor of safety moves without it |
| Says a curve is a *STAND-IN* | The Simple unsaturated curve, which the file holds no parameters for; the note gives the curve that approximates it |
| Says something was imported *APPROXIMATELY* | It came across in a simpler form; the note says what differs |
| Says a strength is *NOT the same strength*, or *NO STRENGTH* | Set that material's strength by hand |

- Import replaces the current project. Studio asks about unsaved changes first and opens
  the imported model unsaved.
- Only one piezometric line is imported, two for a Slide2 rapid drawdown.
- XSLOPE does not export to Slide2 or RS2. It both reads and writes
  [GeoStudio](geostudio.md) and [DXF](dxf.md) files.
