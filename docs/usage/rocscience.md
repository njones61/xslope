# Rocscience Slide2 and RS2 Import

XSLOPE reads models from two Rocscience programs: **Slide2**, a limit equilibrium
program (`.sli`, `.slim` and `.slmd` files), and **RS2**, a finite element program
(`.fez` files). The import goes one way: XSLOPE does not write Slide2 or RS2 files.

Like a GeoStudio `.gsz` ([GeoStudio Import/Export](geostudio.md)) and unlike a DXF,
these files already identify their material zones, strengths and water, so the import
needs no layer-mapping wizard. Each import builds a new project and returns a list of
notes naming everything that did not come across exactly. Read them before you solve:
most imported models still need a failure surface, and some need their water, loads,
supports or strengths set by hand.

Rocscience publishes sample models on the
[Slide2 tutorials page](https://www.rocscience.com/help/slide2/tutorials) and the
[RS2 verification manuals page](https://www.rocscience.com/help/rs2/verification-theory/verification-manuals).
They belong to Rocscience and are not redistributed with XSLOPE.
[Tutorial W-2](../tutorials/w02_import.md) follows one Slide2 import from start to
finish.

## Importing a model

### In Studio

**File → Import Slide2…** opens a file picker for `.slmd`, `.slim` and `.sli` files. A
`.sli` or `.slim` holds one model and imports at once. A `.slmd` usually holds several
*scenarios*, a master scenario and variants of it that can differ in geometry, water,
materials and loads, so Studio lists them and asks for one:

![The Slide2 scenario chooser, listing six scenarios that belong to two Slide2 models in one file](../studio/images/analysis_slide2_import_dialog.png){width=633}

The list gives scenario names in the order the file stores them. A `.slmd` can also
hold more than one Slide2 *model*, each with its own scenarios; the chooser lists the
first model's scenarios, then the next model's, without naming the model, so names can
repeat. In the file shown, the first four rows belong to one model and the last two to
another, and each model has its own Master Scenario.

**File → Import RS2 (.fez)…** opens a file picker for `.fez` files. A `.fez` holds one
model, so there is nothing to choose.

Both commands first offer to discard unsaved changes, as **File → Open** does. The
imported model opens unsaved, and the status bar gives its number of materials, zones
and circles. A dialog lists the notes, and each is also written to the Log pane,
beginning `Slide2 import note:` or `RS2 import note:`. Review the model, fill the gaps
the notes name, then **Save As**.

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

`scenario` takes an index from `list_scenarios` or a scenario name, and defaults to the
first scenario. A name selects the first scenario that has it, so pass the index when
names repeat. To write an XSLOPE input file directly:

```python
from xslope.slide2 import import_slmd
from xslope.rs2 import import_fez

notes = import_slmd("Tutorial 28 Seismic.slmd", None, "t28.xlsx", scenario=1)
notes = import_fez("model.fez", None, "model.xlsx")
```

The second argument is the input template; `None` uses the current one, the same as
`xslope.fileio.default_template_path()`. Both functions return the notes, and
`import_slmd` reads all three Slide2 formats.

A file that is not a Slide2 or RS2 model raises a `ValueError` that names the file, as
does a Slide2 scenario that holds no geometry: *This scenario has no material cells —
there is no geometry to import.* Studio shows the same message in a "Could not import
Slide2 file" dialog.

## Standing water in the two programs

The two programs store water above the ground surface, such as a reservoir against a dam
face, in different ways, and each import follows its own program.

**Slide2** has no ponded-water object. Where the water table rises above the ground,
Slide2 applies the water's weight from the water table itself. XSLOPE's automatic water
loads work the same way, so the import carries the water table as the piezometric line,
sets **Water loads** on the [main sheet](input_template.md#worksheet-main) to `auto`,
and writes nothing on the dloads sheet. XSLOPE derives the reservoir load when it solves
([Automatic water loads](preflight.md#automatic-water-loads)).

**RS2** stores ponded water as explicit load objects along the submerged boundary, and
its piezometric line is a surface across the whole model rather than a water table drawn
on the ground. Measuring the ground against that line would put standing water where
the model has none, so the import writes RS2's own ponded-water loads to the dloads
sheet and sets **Water loads** to `manual`.

| Import | Standing water arrives as | Water loads |
|---|---|---|
| Slide2 | The water table, as the piezometric line | `auto` |
| RS2 | RS2's ponded-water loads, as distributed loads | `manual` |

Either way the water's weight is counted once. Leave the mode as imported: a reservoir
added to the dloads sheet of a Slide2 model counts the water twice, and the notes on an
RS2 model say to leave it on `manual` unless you rebuild the water definition.

## Slide2

### What comes across

| Slide2 | XSLOPE |
|---|---|
| Material cells (Slide2 fills each material region with triangles) | Material zones (`polygons`), one for each connected region of a material |
| Materials, in Slide2's numbering, with the names Slide2 shows | `mat_id` in the same order, with the same names |
| Unit weight, and the unit weight below the water table | `gamma`, and `gamma_sat` |
| Mohr-Coulomb (c, φ) | `option='mc'` with c and φ |
| Undrained, constant cohesion | `option='mc'` with c = S<sub>u</sub> and φ = 0 |
| Undrained, F(Depth from Top of Layer) | `option='cp'`, measured from the top of the layer |
| Shear/Normal function | `option='pow'`, a power curve fitted to the function's points |
| Tensile Strength option on a Mohr-Coulomb material | `t_cut` |
| Unsaturated φ<sup>b</sup> | `phi_b`, with `s_cap` left blank |
| Water table, on the materials Slide2 connects to it | Piezometric line, with `u = piezo` on those materials; Type `piezo` or `phreatic` from the materials' Hu setting |
| R<sub>u</sub> | `u = ru`, with the same value |
| Unit weight of water | `gamma_water` |
| Horizontal and vertical seismic coefficients | k, signed by Slide2's failure direction, and k<sub>v</sub> |
| A specified circle | A trial circle |
| A specified non-circular surface | A non-circular surface, with Movement blank so XSLOPE infers the direction of sliding |
| Number of slices | The main sheet's **Number of slices** |
| Tension crack | `tcrack_depth` at the crack's deepest point, and `tcrack_water` from Slide2's crack water setting |
| Units (Metric or Imperial) | The **Units** setting, see [Unit systems](#unit-systems) |

The ground surface and the model's outer boundary are derived from the zones. Only
materials that some zone uses are imported. A file with no material names, or with two
materials of the same name, keeps Slide2's internal identifiers (`soil1`, `soil2`, …)
for them. Material colors are not carried.

### Water

The water table becomes XSLOPE's piezometric line, and every material that Slide2
connects to it takes `u = piezo`. A material that Slide2 does not connect to the water
table imports with no pore pressure, and a note names it: *material(s) 'clay' are not
connected to the water table in Slide2 — imported with no pore pressure*. Where the
water table rises above the ground, a note reports the reservoir load XSLOPE will
derive, for example *1 load(s) up to 49.00 deep (480.7 pressure at the deepest point)*.

**Hu.** Slide2 sets how the water table makes pore pressure for each material with its
Hu setting; XSLOPE sets it once for the whole line, with the line's **Type** on the
[piezo sheet](input_template.md#worksheet-piezo). Slide2's default, Hu = 1, gives
γ<sub>w</sub> times the vertical depth below the water table, which is Type `piezo`.
Slide2's Hu Auto reduces that by cos²θ, where θ is the slope of the water table, which
is Type `phreatic`. The line imports as `phreatic` only when every material on it uses
Hu Auto. When the materials disagree, it imports as `piezo`, and a note names the Hu
Auto materials: where the water table slopes, their pore pressure is higher than
Slide2's and the factor of safety lower. A custom Hu other than 1 is also named, because
XSLOPE applies the full pressure.

**R<sub>u</sub>.** A material with a pore-pressure ratio imports with `u = ru` and the
same value. A material connected to the water table that also has an r<sub>u</sub>
keeps the water table only, and a note says so.

**Other water sources** import as zero pore pressure, with a warning that begins
*THE FACTOR OF SAFETY WILL BE WRONG* (or *MAY BE WRONG*): Slide2's finite element
groundwater analysis, a water pressure grid, and any other water method. Run the
seepage in XSLOPE or set a piezometric line before solving. A transient groundwater
model imports a single state, and the notes ask you to check the water condition.

**Excess pore pressure and rapid drawdown.** Slide2 can add excess pore pressure from
the weight placed over a material with a B-bar coefficient. XSLOPE has no B-bar, so
only the initial pore pressure is imported, and a note says XSLOPE's factor of safety
will be higher than Slide2's. A rapid drawdown scenario imports with its full-pool
water table only, without its drawdown line or method, so XSLOPE solves the full-pool
case and its factor of safety is much higher; the note says so. Set up
[rapid drawdown](../lem/rapid.md) in XSLOPE to analyze the drawdown.

### Strength

**Undrained strength that grows with depth.** Slide2's F(Depth from Top of Layer)
measures depth from the top of the material's own layer above each slice; XSLOPE's
`cp` option measures it from one elevation, r_elev. The import puts r_elev at the
highest point of the layer's top. Where that top is level the two strengths are the
same. Where it is not, XSLOPE measures a greater depth wherever the top is lower, so
its strength there is higher than Slide2's, on the unsafe side; the note gives the
top's range of elevation and the largest difference. An undrained material with any
other cohesion type imports with a constant c and φ = 0, and the notes say so.

**Shear/Normal function.** Slide2 defines this strength as a table of shear strength
against normal stress. XSLOPE has no tabulated strength, so the import fits its power
curve, τ = pow_a σ′<sup>pow_b</sup> + pow_c, to the table's points at zero or positive
normal stress by least squares. The note gives the fitted curve, how far it is from the
table on average and at most, and where. Check the curve at low normal stress and
beyond the table's last point.

**Tensile strength.** Slide2's Tensile Strength option imports as `t_cut`, which
XSLOPE's finite element analysis applies. Slide2's limit equilibrium also uses it:
where a slice base would be in tension, Slide2 sets its effective normal stress to zero,
which acts as a tension crack. XSLOPE's limit equilibrium methods do not read `t_cut`,
so where the slip surface puts the material in tension, XSLOPE's factor of safety is
higher than Slide2's, and the note says so. Add a
[tension crack](input_template.md#worksheet-main) to model it.

**Unsaturated strength.** Slide2's φ<sup>b</sup> imports as `phi_b`. XSLOPE credits
suction above the water table with no limit unless `s_cap` is set, and Slide2's
air-entry value is not a suction cap, so `s_cap` is left blank and the note asks you to
set it if the suction strength needs one.

**Other strength models.** Anisotropic and generalized anisotropic strengths have no
XSLOPE equivalent. Generalized Hoek-Brown and SHANSEP do (`hb`, and `ratio` for
SHANSEP at an overconsolidation ratio of 1), but the import does not read their
parameters. Each of these imports as Mohr-Coulomb with whatever c and φ the file lists
for it, often zero, and the note says this is *NOT the same strength* and, for
Hoek-Brown and SHANSEP, which XSLOPE option to enter the parameters in. A zero c and φ
add a note that the material *came across with NO STRENGTH*.

### Seismic

Slide2's horizontal seismic coefficient acts in the slope's failure direction. XSLOPE's
limit equilibrium applies the size of k toward the toe, and its finite element analysis
reads the sign of k as the direction, positive toward +x
([main sheet](input_template.md#worksheet-main)). So a slope that Slide2 says fails
right to left imports with k negative, and one that fails left to right with k
positive, and the note says which. The vertical coefficient imports as entered.

A scenario set to compute a critical seismic coefficient or Newmark displacements
imports as a static model with a note: those are analyses, which XSLOPE runs itself
(`xslope.seismic.yield_coefficient` and `newmark_displacement`, or in Studio).

### Failure surfaces

Most of Rocscience's tutorial models, and many other Slide2 models, define a *search*
for the critical surface rather than a single surface. A Slide2 search does not come
across, so such a scenario imports with no failure surface and a note that begins
*no failure surface was imported — this scenario defines a SEARCH*. Add a starting
circle or a non-circular surface
([Generating a starting surface](preflight.md#generating-a-starting-surface)), then run
XSLOPE's own search; the circles sheet can bound a circular search with a
[search window](input_template.md#search-window-optional).

A specified circle imports as a trial circle, with a note suggesting a search for
XSLOPE's own critical surface. A specified non-circular surface imports as drawn; Slide2
records no direction of sliding on it, so XSLOPE infers one from the geometry, and the
note asks you to check it. Slide2's number of slices for the kind of surface imported
fills the main sheet's **Number of slices**.

A tension crack imports at the depth of its deepest point, since XSLOPE's crack has one
depth. A crack Slide2 fills with water imports full; one set to Slide2's "Use Water
Table" fills to the water table's elevation at the crack, and is dry where the water
table is below the crack's base.

### What does not come across

The notes report each of these when a model has it:

- **The search definition**, as above.
- **Supports**: tiebacks, soil nails, geosynthetics, piles and the rest. XSLOPE's
  [reinforce sheet](input_template.md#worksheet-reinforce) can represent Slide2's
  tiebacks, nails and geosynthetics; until you enter them there, the factor of safety
  will be lower than Slide2's.
- **External loads**, distributed and line. Add them on the
  [dloads](input_template.md#worksheet-dloads) and
  [lloads](input_template.md#worksheet-lloads) sheets.
- **Weak layers**, the zero-thickness lines Slide2 gives their own material. Neither the
  line nor a material used only by it is imported. A weak layer usually controls the
  critical surface, so XSLOPE's factor of safety will be higher than Slide2's; model it
  as a thin polygon of the weak material.
- **B-bar excess pore pressure and rapid drawdown**, as described under
  [Water](#water).
- **Sarma's method and non-vertical slices.** XSLOPE cuts vertical slices and has no
  Sarma method, so its factor of safety on the same surface differs.
- **Partial factors.** XSLOPE applies none, so a model set up for a design standard such
  as Eurocode 7 gives an unfactored factor of safety.
- **Probabilistic, sensitivity and back analysis settings, and spatial variability.**
  None of these changes the deterministic factor of safety. Enter standard deviations
  in the mat sheet's [sigma columns](input_template.md#standard-deviations) for XSLOPE's
  reliability analyses. XSLOPE does not model spatial variability.

A note also lists the methods Slide2 was set to run, for example *Slide2 was set to run:
Spencer — solve with the matching xslope method for comparison*. When the list includes
Sarma's method, the note says XSLOPE does not have it.

## RS2

RS2 finds a slope's factor of safety by shear strength reduction (SSR): it reduces c and
tan φ by a factor until the finite element model fails, and that critical factor is the
factor of safety. In XSLOPE the imported model can be solved with a limit equilibrium
method or with XSLOPE's own
[shear strength reduction](../fem/solver.md#shear-strength-reduction-method-ssrm).

### What comes across

| RS2 | XSLOPE |
|---|---|
| External, material and excavation boundaries | Material zones (`polygons`); each enclosed region takes the material RS2 assigns to it |
| Materials, in RS2's numbering, with their names | `mat_id` in the same order, with the same names |
| A staged model | Its last stage: the zones and materials RS2 assigns there, with excavated regions left out |
| Unit weight | `gamma` |
| Mohr-Coulomb (c, φ) | `option='mc'` with c and φ |
| Tensile strength T | `t_cut` |
| Elastic Young's modulus and Poisson's ratio | `E` and `nu` |
| A material with no failure criterion (left elastic in RS2) | `option='elastic'`: a slip surface cannot pass through it |
| Mohr-Coulomb cohesion that changes with depth below a datum, on φ = 0 | `option='cp'` with r_elev at the datum |
| Unsaturated φ<sup>b</sup>, where RS2's unsaturated option is on | `phi_b`, with `s_cap` left blank |
| Piezometric line, on the materials that use it | Piezometric line, with `u = piezo` on those materials; Type `piezo` or `phreatic` from RS2's setting |
| r<sub>u</sub>, per material | `u = ru`, with the same value |
| Ponded-water loads, on a piezometric line or given as a total head | Distributed loads, see [Water and loads](#water-and-loads) |
| Normal and vertical distributed loads | Distributed loads with the same Direction |
| Line loads | Line loads (lloads), where RS2's solved forces confirm the direction |
| Horizontal and vertical seismic coefficients | k and k<sub>v</sub> |
| Gravity field stress with a horizontal-to-vertical ratio K | The main sheet's **K0** |
| Whether the SSR also reduces the tensile strength | The main sheet's **Tension SRF** |
| Units (Metric kPa, Metric MPa, or Imperial psf) and the unit weight of water | The **Units** setting and `gamma_water`, see [Unit systems](#unit-systems) |

The elastic constants are for XSLOPE's finite element analysis; the limit equilibrium
methods do not use them. A material that states none gets values from the
[typical elastic parameters](../fem/overview.md#typical-elastic-parameters) table, by
its strength, and the notes name them as assumptions.

A staged model imports its last stage, and a note gives the number of stages. A region
RS2 leaves with no material in that stage, such as a tunnel it excavates, is left out of
the model, and a zone around it is split into parts without holes, since an XSLOPE zone
has none.

### Water and loads

RS2 sets the source of pore pressure for each material separately, and each material
imports by its own source:

| RS2 source | Imports as |
|---|---|
| Piezometric line | XSLOPE's piezometric line, with `u = piezo` |
| r<sub>u</sub> | `u = ru`, with RS2's value |
| None | Dry |
| Pore pressure or total head grid | Zero pore pressure, with a warning |
| Finite element groundwater analysis, steady or transient | Zero pore pressure, with a warning |

XSLOPE carries one piezometric line; when materials use several, the first is imported
and the notes say so. RS2 can reduce the pressure below the line by cos²θ for each
material; the line imports as Type `phreatic` when every material on it does, and as
Type `piezo`, γ<sub>w</sub> times the vertical depth, otherwise, with a note when the
materials disagree. The warnings begin *THE FACTOR OF SAFETY WILL BE WRONG*, because
missing pore pressure makes the factor of safety too high: run the seepage in XSLOPE or
set a piezometric line before solving. The r<sub>u</sub> note asks you to check that
RS2's r<sub>u</sub> means what XSLOPE's does, r<sub>u</sub> times the total vertical
stress at the slice base.

**Ponded water.** RS2 gives each ponded-water load its pressure from a piezometric line,
from a total head, from a pore pressure grid, or from its computed pore pressure. The
first two import as distributed loads whose pressure at each point is γ<sub>w</sub>
times the depth below the line or below the head, zero above it, and **Water loads** is
set to `manual` ([Standing water in the two programs](#standing-water-in-the-two-programs)).
The note reads, for example, *2 RS2 ponded-water load(s) were imported as distributed
loads (the water pressure gamma_w*depth on the submerged boundary, up to 9.8 at the
deepest point; 2 of them given in RS2 as a total head, priced as gamma_w x (head - y))*.
A ponded-water load priced from a grid or from the computed pore pressure is not
imported, and the note names it.

**Other distributed loads.** A *normal* load imports with Direction `normal`,
perpendicular to the boundary, and a *vertical* load with Direction `vertical`. A
uniform load keeps its first magnitude along its length; a triangular one runs from the
first magnitude at its first vertex to the second at its last. A load RS2 aims straight
down by *global angle* imports as vertical only when the file has been solved and RS2's
own solved boundary tractions confirm its direction and size, because RS2 can store the
same downward load with contradictory angle settings. A load at any other angle, or one
reversed to pull away from the boundary, is not imported. A staged load, whose magnitude
changes from stage to stage, imports with its first magnitude, and a note says so. The
notes name every load left out.

**Line loads.** A line load RS2 aims by *global angle* imports on the
[lloads](input_template.md#worksheet-lloads) sheet with its magnitude and its angle
from +x, when the file has been solved and RS2's own solved force at the load's point
confirms them. Any other line load is not imported, and the note names it. A line load
must sit on the ground surface; the note asks you to check that it does.

### Seismic and initial stress

RS2's horizontal seismic coefficient is signed the way XSLOPE's finite element analysis
reads k, positive toward +x, so it imports as entered; XSLOPE's limit equilibrium
applies its size toward the toe. RS2's vertical coefficient is positive upward and
XSLOPE's positive downward, so it imports with its sign changed.

RS2's slope models start from a gravity field stress with a horizontal-to-vertical
ratio K, usually 1, which imports as the main sheet's **K0**
([K0 initial stress](../fem/overview.md#k0-initial-stress)). It matters only for a
finite element run. A constant field stress has no XSLOPE equivalent: K0 is left blank,
and a note says so.

### Strength

**Cohesion that changes with depth.** On a material with φ = 0, RS2's cohesion that
changes with depth below a datum is XSLOPE's `cp` option, with r_elev at the datum. The
note reads, for example, *imported as option cp with c = 200 at r_elev = 30 and c/p =
15 per unit depth*. Above r_elev XSLOPE holds the strength at c, and the notes say when
part of the material lies above the datum. They also report a cohesion cutoff the
material reaches, which XSLOPE does not have. With φ above zero, or with a datum
measured radially, the cohesion imports as a constant c, with a note.

**Other strength models.** Generalized Hoek-Brown and the power curve are XSLOPE's
`hb` and `pow` options, but the import does not read their parameters; Drucker-Prager
has no XSLOPE equivalent. Each imports as Mohr-Coulomb with the c and φ the file lists,
zero in Rocscience's verification models, with notes saying it is not the same strength
and, for Hoek-Brown and the power curve, which option to enter the parameters in.

**Tension, dilation and unsaturated strength.** RS2 can drop a material's tensile
strength to a lower residual value Tr once it cracks. XSLOPE keeps the peak, so where
Tr is below T a note says XSLOPE's finite element factor of safety will be higher where
tension governs. XSLOPE's finite element analysis holds dilation at zero, so a dilation
angle is not imported, with a note. RS2's air-entry value has no XSLOPE counterpart, so
`s_cap` is left blank; set it if the suction credit needs a ceiling.

### Failure surfaces and SSR settings

An RS2 file holds no limit equilibrium slip surface, so every RS2 import arrives without
one, and the note says so. Add circles or a non-circular surface before a limit
equilibrium run ([Generating a starting surface](preflight.md#generating-a-starting-surface)).

Whether RS2's strength reduction also reduces the tensile strength imports as the main
sheet's **Tension SRF**, and the gravity field stress as **K0**, so XSLOPE's shear
strength reduction runs with RS2's settings. The SSR range and tolerance (initial and
final factor, step and tolerance) are listed in a note and are not converted. RS2's SSR
search and exclusion areas are not imported; draw them as
[SSR zones](input_template.md#ssr-zones) on the polygon sheet if the analysis needs them.

### What does not come across

- **Structural support**: liners, geotextiles, piles and bolts. XSLOPE's
  [reinforce sheet](input_template.md#worksheet-reinforce) can represent RS2's
  geotextiles, with their interface joints, and bolts; until you enter them there, the
  factor of safety will be lower than RS2's.
- **Joints**, both joint networks and joints drawn as boundaries. Add them on the
  [joints](input_template.md#worksheet-joints) sheet
  ([Joints and Interface Elements](../fem/joints.md)). Without them XSLOPE's factor of
  safety will usually be higher than RS2's. A joint model's blocks can also arrive as one
  zone, because the import does not cut along joint boundaries; a note names the
  materials such a zone holds, and the zones need redrawing.
- **SSR search and exclusion areas**, as above.
- **Pore pressure from a grid or a groundwater analysis**, and the ponded-water loads
  priced from them, as described above.
- **Distributed loads with no XSLOPE equivalent**, and line loads whose direction RS2's
  solved forces do not confirm.
- **Load stages.** A staged load imports with its first magnitude.
- **A constant field stress, dilation, and the drop to a residual tensile strength**, as
  described above.
- **Axisymmetric models.** XSLOPE analyzes plane strain, so an axisymmetric model
  imports as a plane section, and its results will not match RS2's.

## Unit systems

XSLOPE never converts the numbers in an imported model, with one exception for RS2 below.
The import records the unit system as the **Units** setting on the
[main sheet](input_template.md#worksheet-main), SI or Imperial, and sets the unit weight
of water.

- **Slide2** states Metric or Imperial in each model, with its own unit weight of water,
  and the import takes both from the file.
- **RS2** states a setting such as *Metric kPa* or *Imperial psf*, and its own unit
  weight of water, which the import takes from the file: 9.81 kN/m³ in a metric model and
  62.4 pcf in an Imperial one, unless the model sets another value, which a note names.
  A *Metric MPa* model states stresses and moduli in MPa and unit weights in MN/m³. The
  import multiplies them by 1000, into kPa and kN/m³, so that the water weighs the same
  against the soil as it does in RS2, and a note says so; lengths are meters either way.
  A file with no unit setting imports as metric, with a note.

A note names the system, for example *this model is in metric units — xslope is
unit-agnostic and imports the numbers as they are*. Another note reports unit weights
that do not fit the system, for example *declared unit system is 'imperial', but the
material unit weights look 'si'*.

## Notes and limitations

The notes are the record of what the import changed or left out:

| A note that… | Means |
|---|---|
| Begins *THE FACTOR OF SAFETY WILL BE WRONG* or *MAY BE WRONG* | A water source did not cross and pore pressure was set to zero. Set the water before solving |
| Begins *no failure surface was imported* | Add circles or a non-circular surface before a limit equilibrium run |
| Says something was *NOT imported* | Supports, loads, joints, weak layers or analysis settings to add by hand if the analysis needs them; the note says which way the factor of safety moves without them |
| Says a strength is *NOT the same strength*, or came across with *NO STRENGTH* | Set that material's strength by hand |
| Names the water-load mode, the analysis methods, the SSR settings, the stages or the unit system | Information about the imported model |

- Import replaces the current project. Studio asks to discard unsaved changes first and
  leaves the imported model unsaved, so you can review it and **Save As**.
- Only one piezometric line is imported from either program.
- Material colors are not carried.
- XSLOPE does not export to Slide2 or RS2. The formats it both reads and writes are
  [GeoStudio](geostudio.md) and [DXF](dxf.md).
