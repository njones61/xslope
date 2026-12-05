# GeoStudio (SLOPE/W) Import/Export

XSLOPE reads and writes GeoStudio SLOPE/W project files (`.gsz`), so a model built in
GeoStudio can be brought into XSLOPE without redrawing it, and an XSLOPE model can be
handed to a GeoStudio user.

A `.gsz` is a ZIP holding the model as a single XML document. Unlike a DXF — which is
just lines on layers, and needs a person to state what each layer *means* — a `.gsz`
identifies its regions, materials, and water conditions, so the import needs no mapping
wizard. The only choice is **which analysis** to import.
[Tutorial W-2](../tutorials/w02_import.md) follows one GeoStudio import from start to
finish.

## Importing a GeoStudio model

### In Studio

**File → Import GeoStudio (SLOPE/W)…**, choose the `.gsz`, and pick an analysis. The
model lands on the canvas unsaved, with a list of anything that didn't come across;
each note is also written to the Log pane, beginning `GeoStudio import note:`. Review
the model, fill any gaps, then **Save As**.

### In Python

```python
from xslope.geostudio import read_gsz, list_analyses, gsz_to_slope_data

gsz = read_gsz("Cannon Dam.gsz")
for a in list_analyses(gsz):
    print(a["id"], a["name"], a["method"])

slope_data, caveats = gsz_to_slope_data(gsz, analysis_id=1)
for c in caveats:
    print("note:", c)
```

Or go straight to an XSLOPE input file:

```python
from xslope.geostudio import import_gsz
from xslope.fileio import default_template_path

caveats = import_gsz("Cannon Dam.gsz", default_template_path(), "cannon.xlsx")
```

### Choosing the analysis {#why-the-analysis-matters}

A `.gsz` usually holds several analyses over one geometry, and they differ in more than
the slip surface. GeoStudio assigns **materials per analysis**, not per region — so the
same slope can be one soil in the first analysis and a different soil in the second. The
choice changes the model, so XSLOPE asks for it rather than guessing. A
three-dimensional analysis cannot be imported, since XSLOPE is two-dimensional; the
import refuses it and says so.

### What comes across

| GeoStudio | XSLOPE |
|---|---|
| Regions | Material zones (`polygons`) |
| Floating regions: a lens, or a circular opening | Cut out of the zone they lie in, each a zone of its own material; one the analysis leaves empty is an opening in the model |
| Region→material assignment (per analysis) | `mat_id` |
| Mohr-Coulomb materials (c′, φ′) | `option='mc'` with c′, φ′ |
| **Undrained materials** (φ = 0, strength entered as cohesion) | `option='mc'` with c = Su, φ = 0 |
| **SHANSEP** with a constant ratio (its older name is S=f(overburden)) | `option='ratio'` with c/p = the ratio and c = 0, see below |
| **S=f(depth)** (undrained strength rising with depth below the top of its layer) | `option='cp'` measured from that top, see below |
| **Spatial Mohr-Coulomb** with a cohesion that is a straight line in elevation, on φ = 0 | `option='cp'`, see below |
| **Hoek-Brown**, entered as σ<sub>ci</sub>, m<sub>i</sub>, GSI, and D | `option='hb'` with the same four values, see below |
| **Shear-normal function** whose points lie on a Generalized Hoek-Brown envelope | `option='hb'` on that envelope, with D = 0, see below |
| **Shear-normal function** of any other shape | `option='pow'`, the power curve fitted to the function's points, see below |
| **Bedrock** (impenetrable) and **High Strength** | `option='elastic'` — an impenetrable material, see below |
| **Unsaturated friction angle** φ<sup>b</sup>, and the cap on the suction that counts | `phi_b`, and `s_cap`, see below |
| Material color | The zone color in Studio |
| Piezometric surface, and the materials assigned to use it | Piezo line, on the materials that use it; Type `phreatic` only where the analysis applies SLOPE/W's phreatic correction. A line that stops short of the model's edges imports as drawn, with a note, see below |
| **Ru**, per material | `u = ru`, with the same value |
| **Water above the ground surface** | **A distributed load** — see below |
| **A parent SEEP/W analysis's pore-pressure field** | The `seep` option, on SEEP/W's own mesh — see below |
| **The SEEP/W analysis itself**: its boundary conditions, conductivity and storage, and a transient analysis's times and functions | XSLOPE's seepage model, on the seep bc, mat and tseep sheets, ready to solve again — see below |
| **A spatial pore-pressure function** (pressure heads at points) | The `seep` option, on SLOPE/W's own interpolation mesh through the points — see below |
| **A staged rapid drawdown**: two piezometric surfaces and the drawdown strengths | XSLOPE's rapid drawdown: piezometric lines 1 and 2, and d and ψ — see below |
| **Surcharges** (a wedge of fill above the ground — the surcharge pressure is its *unit weight*), vertical or normal to the ground | `dloads`, varying with the depth of fill, with the same direction — see below |
| **Reinforcement** — nails, geosynthetics, anchors, and tiebacks | `reinforcement_lines` — see below |
| **Piles** | A shear force along the slip surface as a `(shear)` reinforcement line; a shear force perpendicular to the pile as a `pile_lines` row — see below |
| **Line loads** (magnitude + trend/plunge) | `line_loads` |
| **Tension crack line** (+ percent filled with water) | `tcrack_depth`, `tcrack_water` |
| **Unit weight above the water table**, where the material switches it on | `gamma` above the water table and `gamma_sat` below — see below |
| Unit weight of water | `gamma_water` |
| Horizontal and vertical seismic coefficients | `k_seismic`, `k_vertical` |
| Analysis method and number of slices | The main sheet's **LEM method** and **Number of slices**, see below |
| **SLOPE/W's critical surface**, if the file was solved | A single trial circle; the arc between SLOPE/W's entry and exit points; or, for any other surface, the surface itself from SLOPE/W's saved slices, as a non-circular surface — see below |
| **SLOPE/W's search**: entry and exit ranges, the grid of centers, the radius lines, the slip surface limits, and the minimum depth | The search window on the circles sheet, see below |

The ground surface and domain are derived from the zones, as for any polygon-based model.

### Materials

Mohr-Coulomb materials carry straight over as `option='mc'` with their c′ and φ′.
GeoStudio's undrained (φ = 0) materials store the undrained strength in the cohesion
field, and import as `option='mc'` with c = S<sub>u</sub> and φ = 0.

**Strength from the vertical effective stress.** SLOPE/W's SHANSEP model with a
constant ratio gives S<sub>u</sub> = (τ/σ′<sub>v</sub>) σ′<sub>v</sub>. It imports as the
[`ratio` option](../lem/overview.md#undrained-strength-ratio), with c/p set to the
ratio. SHANSEP has no minimum strength, so c is set to 0. A SHANSEP material often still
carries a cohesion and friction angle from an earlier model; SLOPE/W does not use them,
and neither does the import. Both programs take σ′<sub>v</sub> as the weight of the soil
column above the slice base, plus surcharges and ponded water, minus the pore pressure.
Neither counts point loads. On SLOPE/W's own long-term SHANSEP example, the two
strengths agree within 0.02 kPa at every column of SLOPE/W's critical surface.

Two other SHANSEP forms have no exact match:

- **A ratio of S × OCR<sup>m</sup>, with OCR varying with elevation.** XSLOPE has one
  ratio per material, so the import uses the lowest, at the smallest OCR. Its strength
  is then at or below SLOPE/W's, and the notes give the largest difference.
- **A strength read from a curve of σ′<sub>v</sub>.** No single ratio is that curve, so
  the material is imported with no strength, and the notes ask you to set one.

SLOPE/W often pairs SHANSEP with B-bar, to hold σ′<sub>v</sub> at its value before a
fill is placed. XSLOPE has no B-bar (see below), so it counts the fill's weight in
σ′<sub>v</sub>, and its strength there is higher than SLOPE/W's. The notes say so.

**Strength rising with depth.** SLOPE/W's S=f(depth) gives
S<sub>u</sub> = S<sub>top</sub> + r d, where d is the depth below the top of the
material's own layer, measured at each slice. It imports as the
[`cp` option](../lem/overview.md), with c = S<sub>top</sub>, c/p = r, and r_elev at the
top of the layer. Where that top is level, the strength is the same as SLOPE/W's.
Where it is not, r_elev is its highest point, so XSLOPE measures a greater depth
wherever the top is lower, and its strength there is higher than SLOPE/W's, which is on
the unsafe side. The notes give the largest difference. S=f(depth) can also cap the
strength at a maximum, which XSLOPE does not have. The import names any field on these
materials that it does not read.

**Strength that varies in space.** SLOPE/W's Spatial Mohr-Coulomb model lets the
cohesion, friction angle, and unit weight each follow a function of x, a function of y,
or a function over x and y. One case is exactly XSLOPE's `cp` option: a cohesion that is
a straight line in elevation, rising with depth, on a friction angle of zero. It imports
as `cp`, with c the cohesion at the line's upper point, r_elev that point's elevation and
c/p the rate of increase. SLOPE/W holds the strength at its end values beyond the line's
two ends, and so does `cp` above r_elev. Below the line's lower end `cp` keeps rising
while SLOPE/W's strength stays constant, and the notes say so when the material reaches
that deep. On SLOPE/W's own example (a foundation whose cohesion rises from 5.4 kPa at
y = 9 m to 27.52 kPa at y = 0), the imported model matches SLOPE/W's factor of safety to
within 0.2% on its critical circle.

XSLOPE has one value per material for every other case. A cohesion or friction angle
function imports as its lowest value, so XSLOPE's strength is at or below SLOPE/W's, and
a unit weight function imports as the average of its points. The notes name the
material, the function, its range, and the value used.

**Hoek-Brown.** SLOPE/W's Hoek-Brown model, entered as σ<sub>ci</sub>, m<sub>i</sub>,
GSI, and D, derives the rock mass constants from them as XSLOPE's
[`hb` option](../lem/overview.md#hoek-brown-strength) does, so the four values import as
they are. On SLOPE/W's Pit Slope Design example, the imported model reproduces SLOPE/W's
factor of safety to within 0.3% on each of its 9,268 slip surfaces. Where the file leaves
m<sub>i</sub> blank, SLOPE/W uses 10, and so does the import, with a note: SLOPE/W's
Hoek-Brown example is solved that way. SLOPE/W's original form, which gives
m<sub>b</sub> and s directly with a = 0.5, cannot be written in σ<sub>ci</sub>,
m<sub>i</sub>, GSI, and D, so such a material is imported with no strength and a note.

**A shear-normal function on a Hoek-Brown envelope.** SLOPE/W's shear-normal model reads
the strength off a curve of shear strength against normal stress. Where every point of
that curve lies on a Generalized Hoek-Brown envelope, to within a millionth of the
curve's peak strength, the material imports as XSLOPE's
[`hb` option](../lem/overview.md#hoek-brown-strength) on that envelope. SLOPE/W writes a Hoek-Brown
strength into a file this way: its Eurocode design Case 2 example stores the limestone
as such a curve, and the imported model reproduces SLOPE/W's slice strengths to within
0.01% and its factor of safety to within 1.1% on the critical circle. The points cannot
separate σ<sub>ci</sub>, m<sub>i</sub> and D, since other combinations give the same
envelope, so the import sets D = 0 and fits GSI, m<sub>i</sub> and σ<sub>ci</sub>. The
notes give the fitted values.

**Any other shear-normal function.** XSLOPE has no tabulated strength, so a shear-normal
curve of any other shape imports as the [power curve](../lem/overview.md),
`option='pow'`: τ = a (σ′ + d)<sup>b</sup> + c, fitted by least squares to the
function's points. The shift d keeps the curve's slope finite at zero normal stress. XSLOPE takes each slice's
strength from the curve's tangent at the slice's normal stress, and a curve through the
origin with d = 0 grows infinitely steep there. On SLOPE/W's Material Model Shear Normal
example, whose two curves start at the origin, the fitted curves bring XSLOPE from 10%
above SLOPE/W's factor of safety to within 0.1% on its 12 most critical circles (1.5% on
the critical one); fitted with d = 0, the same curves put XSLOPE 18% below. On SLOPE/W's
Rock Joint example the "Barton and Choubey" and "Power curve" functions fit to within
0.05% of their peak strength, and XSLOPE reproduces SLOPE/W's factor of safety on each
critical block surface to within 0.03%. The notes give the fitted curve and its largest
misfit. Between its points SLOPE/W follows a spline through them, and beyond the last
point the power curve keeps rising.

**Models XSLOPE does not have.** Three SLOPE/W models make the strength depend on the
inclination of the slice base, which XSLOPE has no form of, and the notes name each:

- **Anisotropic function**: c′ and φ′ scaled by a function of the base inclination. It
  imports as Mohr-Coulomb with the unscaled c′ and φ′. On SLOPE/W's Rock Joint example
  this puts XSLOPE's factor of safety 44% below SLOPE/W's.
- **Anisotropic strength**: a c and φ for a horizontal base and another pair for a
  vertical one. It imports with no strength; set the values that suit the slip surface.
- **Compound strength**: a rock mass whose strength on a slice base is its base
  material's, or a joint set's where the base lies within that set's range of dip. It
  imports with no strength; set the values that suit the slip surface.

SLOPE/W's S=f(datum), and every other strength model XSLOPE does not have, are imported
with whatever cohesion and friction angle they carry, and the notes say that this is not
the same strength.

SLOPE/W can also scale any strength by a function of the slice base's inclination (an
anisotropy function). XSLOPE has no such scaling, so the import uses the unscaled
strength and says so.

**Unit weight above the water table.** A SLOPE/W material's unit weight is its
saturated weight, and it applies everywhere unless the material switches on a
separate weight above the water table:

| SLOPE/W | XSLOPE |
|---|---|
| No switch (a weight above the water table may be stored, and is not used) | γ = the unit weight, throughout |
| A constant weight above the water table | γ = that weight, γ<sub>sat</sub> = the unit weight |
| A weight above the water table computed from the volumetric water content | γ = the unit weight, throughout, and the notes say so |

XSLOPE splits the two weights at its water table, the piezometric line or the top of a
seepage field's positive pressure, where SLOPE/W splits them where the pore pressure turns
negative; the two are the same water table unless it is perched. On SLOPE/W's own Unit
Weight Definition example (16 above, 20 below), the split puts the weight of the critical
slip surface's sliding mass within 0.1% of SLOPE/W's. XSLOPE has no weight that follows
the water content, so in the third case its slices above the water table are heavier than
SLOPE/W's.

**Impenetrable materials.** GeoStudio's **Bedrock** is impenetrable — slip surfaces
cannot enter it. XSLOPE's **`elastic`** option is the analog: an impenetrable zone that
cannot fail and that a slip surface may ride along but never cut into. So a bedrock
region is imported as an elastic material, keeping its unit weight; its c and φ are
dropped because it cannot fail, and the material round-trips back to Bedrock on export.
Importing bedrock as ordinary soil would let trial surfaces cut straight through it.
SLOPE/W's **High Strength** material, meant for a concrete wall or the like, keeps every
trial surface out of it: SLOPE/W discards a surface that passes through it. It also
imports as `elastic`, which XSLOPE treats the same way: it keeps its unit weight, and a
slip surface that cuts into it is refused, and dropped by a search.

**Unsaturated strength.** Above the water table, SLOPE/W can credit the suction with
strength. A Mohr-Coulomb material with an unsaturated friction angle φ<sup>b</sup> gains
(u<sub>a</sub> − u<sub>w</sub>) tan φ<sup>b</sup>, and XSLOPE's `phi_b` is the same term,
with the pore-air pressure u<sub>a</sub> taken as zero. So φ<sup>b</sup> imports as
`phi_b`. SLOPE/W can also cap the suction that counts, as a setting of the piezometric
surface; each material that reads a capped surface takes that cap as its `s_cap`. On
SLOPE/W's own Tutorial example this brings XSLOPE to within 0.1% of SLOPE/W's factor of
safety, where leaving φ<sup>b</sup> out was 3.3% low, and on its rainfall example, whose
water comes from a SEEP/W field, to within 0.1%, where leaving it out was 50% low.

Two other unsaturated settings have no XSLOPE equivalent, and the notes name the
materials:

- **Suction strength from the water-content function.** SLOPE/W can weight the suction
  by the effective degree of saturation, read from the material's volumetric water
  content function, in place of a constant φ<sup>b</sup>. XSLOPE has a constant
  φ<sup>b</sup> only, so no suction strength is imported, and XSLOPE's factor of safety
  is lower than SLOPE/W's: on SLOPE/W's own examples, by up to 50%. A φ<sup>b</sup>
  that matches the function over the suction range of the slip surface can be entered
  by hand.
- **Pore-air pressure.** SLOPE/W subtracts a material's pore-air pressure from the
  normal stress and adds it to the suction. XSLOPE takes the pore-air pressure as zero.
  On SLOPE/W's own pore-air example, XSLOPE's factor of safety is 8% above SLOPE/W's on
  a material without suction strength and 2% above it on one with suction strength.

### Water and pore pressure

A piezometric surface's points belong to the **analysis that owns it**, not to the
shared geometry table, and the import resolves them that way (export writes them back
under the same convention). Resolved against the wrong list, a water table can double
back on itself or land meters off, and the model still solves, with pore pressures that
change the factor of safety by several percent.

SLOPE/W's **phreatic correction** is a setting on the analysis. Where it is on, the head
under the line is reduced by cos² of the line's slope, and the line imports as Type
`phreatic`, which does the same. Where it is off, which is the default, SLOPE/W uses the
plain head under the line, and so does the import. One difference remains: SLOPE/W leaves
the head uncorrected where the line runs along the ground surface, and XSLOPE corrects it
there too. The caveats name that stretch when a model has one. Export writes a `phreatic`
line back as SLOPE/W's switch.

**A line that stops short of the model.** SLOPE/W applies no pore pressure outside a
piezometric line's x-range: a slice base past either end of the line has none. XSLOPE
refuses a slice there instead, and the input checks warn when a line does not cover the
whole section. Only you know where the water goes past the end of the line, so the
import brings the line across exactly as drawn. The notes give the line's x-range and
the model's, say that a file solved in SLOPE/W was solved with no water past the line's
ends, and say what to do at each short end, by where that end sits:

- **On the ground surface.** The water table comes out on the ground there. If the
  water continues, extend the line along the ground surface to the model's edge.
- **Above the ground surface.** The line ends over a pool. Extend the line level to the
  model's edge.
- **Below the ground surface.** Extend the line to the model's edge as the water
  continues.

Once you extend the line, XSLOPE's factor of safety includes water that SLOPE/W's saved
answer does not, so the two can differ.

**A different surface for some materials.** SLOPE/W can give each material its own
piezometric surface. XSLOPE has one piezometric line (a second is a rapid drawdown's
lowered water), so every material reads the first surface. The notes name each material
SLOPE/W gives another surface, and say whether that surface lies above or below the
first under the material, so which way XSLOPE's pore pressure, and factor of safety,
move there. On SLOPE/W's own levee example, whose aquifer reads a surface of its own,
XSLOPE's factor of safety on SLOPE/W's critical circle is 90% above SLOPE/W's.

**Ru** imports as XSLOPE's `ru` option, with each material's own value. Both programs
take the pore pressure as ru times the weight of the soil above the slice base. SLOPE/W
also counts a surcharge in that weight and XSLOPE does not, and the caveats report it
when a model has both.

Ponded water needs no conversion at all. GeoStudio stores no
ponded-water object: where the water rises **above** the ground surface, SLOPE/W simply
carries its weight implicitly, from the water surface itself. XSLOPE models it the same
way — with **Water loads** set to `auto` on the main sheet, the engine derives the
ponded-water load from the model's own water definition at solve time (see
[Automatic water loads](preflight.md#automatic-water-loads)). So the import carries the
**piezometric surface**, sets the mode to `auto`, and writes **no water load**: the two
programs hold the reservoir implicitly, and the dloads sheet of an imported model carries
non-water loads only.

The load itself is unchanged — γ_w × depth, normal to the ground and tapering to zero at
the waterline. Only the source of the load differs. The import caveats state this: *water
loads derive automatically from the imported water definition*. Do not add the reservoir
to the dloads sheet as well; that is the double count preflight warns about.

Where the water comes from a **SEEP/W field**, there is no water surface to carry,
and SLOPE/W still loads the submerged face. The import brings SEEP/W's seepage model
along, and the reservoir derives from its head boundaries, also on `auto` (described
next). Only where no such boundary comes along is the reservoir recovered from the head
field itself and written as a load, with **Water loads = `manual`**. The caveat names
the cell.

### Pore pressure from a SEEP/W analysis

A SLOPE/W analysis can take its pore pressure from a **parent SEEP/W run** rather than a
piezometric line — a whole finite-element head field, which is the point of using SEEP/W
at all (a piezo line *means* hydrostatic pressure beneath it, and a drawdown or a
transient seepage problem is where that assumption fails).

XSLOPE imports that field. A solved `.gsz` carries the transferred pore pressure in the
stability analysis's **own** result folder, on the mesh SEEP/W solved on, so nothing has
to be re-solved: the mesh becomes XSLOPE's mesh and the nodal pressures become its
`seep_u`, with every material set to the `seep` option. The same holds where the parent
is a SIGMA/W analysis that computes pore pressure. A file saved **unsolved** holds no
field; the import then brings the SEEP/W analysis across as XSLOPE's seepage model, to
solve in XSLOPE before the stability analysis
([SEEP/W's seepage model](#seepw-model), below). A solved file brings the model too, so
the seepage can be solved again or changed.

Such an analysis records **no water surface anywhere**, and yet SLOPE/W still puts the
weight of the reservoir on the submerged face. Where SEEP/W's seepage model comes along
with its head boundaries, the import sets **Water loads** to `auto`, and the engine
derives the reservoir from those boundaries, at the instant the stability analysis reads.
The load then follows the model when the seepage is changed and solved again. On
SLOPE/W's levee example the factors of safety on SLOPE/W's own circles are within 0.11% of
SLOPE/W's.

Where no head boundary comes along (SEEP/W's analysis is drawn on another geometry, or
holds no head boundary), the reservoir is recovered from the head field itself: at any
point on the ground surface, water stands to elevation `y + u/γ_w`.

That single rule reproduces both cases exactly. Under a reservoir the ground is a
specified-head boundary, so `u = γ_w (H − y)` and the implied level comes out at the
reservoir level *H*, to the millimeter, at every submerged point. On a drained or
seepage face `u = 0`, the implied level collapses onto the ground, and no load is
produced. On GeoStudio's own rapid-drawdown example this puts water on the face at the
full-reservoir step and none at any drawn-down step — which is exactly what SLOPE/W's
own per-slice surcharge forces do. In that example the load matters more than the
pressures: of the 13% of factor of safety lost without this treatment, most comes from
the missing reservoir rather than the missing pore pressures.

A reservoir recovered this way, and that of a spatial function (below), is written as a
water load, with **Water loads** set to `manual` so the engine does not derive a second
one. XSLOPE's automatic mode reads a piezometric line or seepage head boundaries; an
imported head field is neither, so such a model left on `auto` would simply have no
reservoir. Keep the mode on `manual` unless you replace the field with a water
definition the engine can read. A file saved unsolved, and a SEEP/W analysis imported
directly, import with **Water loads** set to `auto` as well, with the reservoir derived
from the imported head boundaries.

!!! warning "Importing a transient analysis"
    A SEEP/W run that marches in time saves a result set per time step, and SLOPE/W
    solves the slope at **every one** — the factor of safety in a drawdown problem can
    swing by 50% across them. An XSLOPE model is a single state in time, so the import
    selects one step.

    It selects the **governing** step: the one where SLOPE/W's own factor of safety is
    lowest. The choice, the
    full list of steps and their factors of safety are all reported, and `step='NNN'`
    takes any other.

### SEEP/W's seepage model {#seepw-model}

Choose a SEEP/W analysis in the import, or a SLOPE/W analysis whose pore pressure comes
from one, and the import also brings SEEP/W's seepage problem across as XSLOPE's own
seepage model, so it can be solved in XSLOPE, or changed and solved again. The
boundary conditions go on the [seep bc](input_template.md#worksheet-seep-bc) sheet,
each material's conductivity and storage on the mat sheet, and a transient analysis's
times and functions on the [tseep](input_template.md#worksheet-tseep) sheet. Every
material takes `u = seep`. Lines that hold the same condition and meet end to end come
across as one boundary, as SEEP/W often states one condition line by line.

| SEEP/W | XSLOPE |
|---|---|
| Total head, constant or a function of time | A head boundary; a function of time becomes a time series on the tseep sheet |
| Total head with the nodes above the water reviewed as a potential seepage face | A `reservoir` head boundary: held where the water stands above it, a seepage face once the water has left it |
| Pressure head at a point, or along a level line | A head boundary at the elevation plus the pressure head |
| Potential seepage face (a total flux of zero, reviewed) | An exit face for each separate stretch, a seepage face at a single point (a lysimeter's outlet) included |
| Unit flux, constant or a function of time | A flux boundary; an infiltration line SEEP/W reviews is also the exit face, so water that cannot soak in runs off |
| Saturated conductivity, the K<sub>y</sub>′/K<sub>x</sub>′ ratio and its direction | k1, k2 and alpha |
| A saturated-unsaturated conductivity function | The XSLOPE law that fits it best, by least squares in log<sub>10</sub> k<sub>r</sub> up to the model's height, with the function read between its points in log suction and log k, as GeoStudio draws it |
| A saturated-only material | k1 at every suction |
| m<sub>v</sub>, the slope of the water-content function | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub> |
| Saturated less residual water content | S<sub>y</sub>. The rest of the water-content function's shape does not come across: above the water table XSLOPE's storage follows the curve fitted to the conductivity function, and the notes give the suction head at which each gives up half of S<sub>y</sub> |
| The duration and the saved time steps | The tseep sheet: the run lasts SEEP/W's duration and saves a frame at each of SEEP/W's saved times. Where SEEP/W runs an analysis on from another, it counts time from the start of the first; XSLOPE counts from the start of the analysis imported, and its functions of time are cut there |
| A step function of time | A step on the tseep sheet (the time repeated); a spline function runs straight between its points |
| A transient analysis started from its steady-state parent | The parent's boundary values held until time 0, so XSLOPE's steady solve at time 0, which starts every transient run, is the parent's answer. A head the parent does not have, such as a pond filled at time 0 above a level water table, is held as a reservoir standing below its line until then |
| A transient analysis started from a level water table, at the head its head boundaries hold | Each flux held at zero until time 0, so the steady solve at time 0 is that water table |
| An interface material on a side of a line | A thin zone along that side, as thick as SEEP/W meshes it, with the interface material's seepage properties |
| An interface material with no seepage model, whose elements SEEP/W leaves out | A thin zone as thick as SEEP/W meshes it, with a conductivity a millionth of the lowest in the model |
| An impervious barrier on a line | A thin zone centered on the line, 0.002 of the model's width or height (the larger) thick, with a conductivity a millionth of the lowest in the model |

Each part of a thin zone keeps the strength and unit weight of the soil it lies in,
under a material of its own named after it, such as `Foundation Material (barrier)`,
so a stability analysis reads the same soil there. Where SEEP/W's own mesh comes
across with its field, it is cut along a barrier or an interface with no material,
and a seepage run on that mesh keeps the cut.

The rest of the boundary is no-flow, as it is in SEEP/W. GeoStudio stores
conductivity in length per second, so the model's **Time** unit is `sec`.

**Which pore pressure the stability analysis reads.** Where the file was saved
**solved**, SEEP/W's own pore pressures come across as before, on SEEP/W's mesh, and the
stability analysis reads them; the seepage model comes along to solve again or change,
and running the seepage analysis replaces SEEP/W's field with XSLOPE's. Where the file
was saved **unsolved**, the seepage model is what makes it runnable: build a mesh, run
the seepage analysis (transient, for a transient one), then the stability analysis. A
transient analysis's stability time on the tseep sheet is the step the SLOPE/W analysis
reads. Importing a SEEP/W analysis itself brings no failure surface, since it has none,
and its materials no strength or unit weight, which SEEP/W does not use; set them before
a stability analysis.

**How close XSLOPE's solve comes to SEEP/W's.** Solved again on SEEP/W's own mesh, the
steady analyses of SEEP/W's examples land on SEEP/W's total heads to within 0.7% of the
head drop across the model at every node, wherever everything in the analysis comes
across:

| Example | Largest difference in total head, % of the head drop |
|---|---|
| Seepage through an earth dam, four analyses | 0.34 to 0.65 |
| Rapid drawdown, the steady state before drawdown | 0.40 |
| Exit gradients | 0.45 |
| Foundation with anisotropy, four analyses | 0.00 |
| Anisotropy in embankments, isotropic and anisotropic | 0.09, 0.06 |
| Leakage from a pond with a clay liner | 0.45, 0.18 |
| Modeling drains, no drain, the drain as a boundary, and the drain opening | 0.41, 0.44, 0.46 |
| Lysimeter, four pans | 0.07 to 0.23 |
| Cutoff under a dam, a null interface and an impervious barrier, on SEEP/W's mesh | 0.00 |
| SEEP/W tutorial, two analyses | 0.32, 0.49 |
| Verification: lab sandbox | 0.10 |
| SLOPE/W's rainfall example, steady cases 5 and 6 | 0.45, 0.10 |
| SLOPE/W's levee, pseudostatic, earth dam, unit weight, spatial-function, and finite element pore-pressure examples | 0.15 to 0.66 |

Where something does not come across, the difference is what that something does there:

| Example | Largest difference, % of the head drop | Description |
|---|---|---|
| Transpiration, the starting condition | 7.5 | Zero pressure on a sloping line. Held at each node on the line, the difference is 0.00% |
| Anisotropy in embankments, with layers | 16, 11 | The layers are interface materials. Without them, the same embankment lands within 0.09% of SEEP/W's |

Three examples differ by more than this with nothing left out: SEEP/W's drainage-basin
example by 15 to 19% at four surface nodes at breaks in the slope, in dry ground (0.8%
root mean square over the model); the perched water table by 8.7%, where the perched water
reaches the slope face; and SLOPE/W's levee by 2.7% at the corners of its landside ditch,
in dry ground.

The fit of a conductivity function matters where water flows above the water table. On
the preferential-flow example, a coarse sand's conductivity function fitted to 0.33
decades leaves 2.9 to 4.2%; with the function itself it is 0.6%. Each note gives the
fit's error in decades of conductivity; where it is large, check the fitted curve
against the soil's.

A transient analysis follows SEEP/W's over time. On the rapid drawdown example, XSLOPE's
run lands within 2.1% of the head drop of SEEP/W's at every saved step from the third on.
Six hours after the instantaneous drawdown, at the first saved step, it is 10% away:
SEEP/W reaches that step in one six-hour increment, XSLOPE in many shorter ones, and the
pore pressure just after an abrupt change depends on the step. Shorter steps drain the
slope faster there, so six hours after the drawdown XSLOPE's factor of safety on
SLOPE/W's slip surface is 13% higher than SLOPE/W's, and 7% higher in SEEP/W's
increments. The pond-leakage example starts where SEEP/W's does and lands within 2.3% of
the head drop by the end of its 240 days.

Where water is soaking into dry ground, how fast it wets depends on how much water the
soil takes up as its suction falls, and that is where XSLOPE's run can differ most.
XSLOPE's storage above the water table follows the curve fitted to the conductivity
function and takes only the specific yield from SEEP/W's water-content function; the
notes give, for each material, the suction at which each curve has given up half its
specific yield. On SLOPE/W's levee example the clay's fitted curve gives up half of it
by 71 m (233 ft) of suction and SEEP/W's water-content function by 2.7 m (8.9 ft), so in
XSLOPE the clay takes up far less water to wet: two weeks into a flood, the row of nodes
0.34 m (1.1 ft) under the riverside slope stands close to the river's level in XSLOPE
and close to the levee's inside in SEEP/W, 60% of the head drop apart. With the clay's
storage following SEEP/W's water-content function instead, the largest difference is
23%. On SLOPE/W's rainfall example, where the two curves are the same, XSLOPE still
wets the surface faster: started from SEEP/W's own starting pore pressures, the slope's
surface is saturated two hours into the rain in XSLOPE and still at 51 kPa of suction in
SEEP/W, and the two come within
4.5% of the head drop by the end of the first day (by the fourth under heavier rain on
a more permeable slope).

**Factors of safety.** On SLOPE/W's own slip surfaces, by SLOPE/W's method, SEEP/W's
pore pressures give SLOPE/W's factor of safety within 0.3% on the examples whose strength
and water loads come across. XSLOPE's solve of the imported model gives the same within
about 1% where the boundaries and the starting pore pressures come across. Where they do not,
it can be far off, and on the unsafe side: on SLOPE/W's rainfall example, whose starting
suction is capped, the factor of safety with suction strength while the rain soaks in
comes out 35 to 41% higher than SLOPE/W's. Read the notes before relying on a factor of
safety from a re-solved model.

**What does not come across.** Each of these is named in the notes; on an unsolved file
the note begins *THE FACTOR OF SAFETY MAY BE WRONG*, since XSLOPE's solve is then the
pore pressure the stability analysis reads.

- A **pressure head held along a line that is not level**. Its total head changes with
  elevation along the line, and one XSLOPE head boundary holds one total head, so it is
  not imported and the line is no-flow.
- A **unit-gradient**, **head-versus-volume**, or **land-climate** boundary, and a total
  flux other than zero. XSLOPE has none of these.
- **Starting pore pressures** that are not a steady state. XSLOPE starts a transient run
  from the steady solve of its boundary conditions at time 0, so a cap on the suction
  above a starting water table, a water table that is not level or that the head
  boundaries do not hold, a pore pressure set on a material, and the end of a transient
  parent's run do not come across. A
  suction cap leaves XSLOPE's slope drier above the cap's height than SEEP/W's at the
  start, and slower to wet, so while rain wets it the factor of safety can come out
  higher than SEEP/W's. A small inflow on the ground surface at time 0 gives a wetter
  start (see [Initial conditions](../seep/transient.md#initial-conditions)).
- **Coupled heat, air, or solute transfer**. XSLOPE's seepage is water flow alone. A
  one-dimensional, plan-view, axisymmetric, or three-dimensional analysis is refused.

### Pore pressure from a spatial function

SLOPE/W can also take its pore pressure from a **spatial function**: a set of points,
each with a pressure head, which it interpolates between. XSLOPE holds such a field the
way it holds a SEEP/W field, on a mesh with a pore pressure at each node, so the import
brings it in as XSLOPE's `seep` option, with u = γ<sub>w</sub> × the pressure head at each
point. Where the file holds the mesh SLOPE/W interpolates the function on (quadrilaterals
and triangles through the points), that mesh is used, and XSLOPE's pore pressure is
SLOPE/W's own: on SLOPE/W's Spatial Function example and on Lanester's embankment it
matches SLOPE/W's saved pore pressure to 0.001 kPa at every slice of the critical slip
surface. A file without that mesh is triangulated through the points, which can differ
from SLOPE/W between the points (by up to 1.8 kPa on Lanester's critical slip surface).
A slice base outside the points gets no pore pressure, and the notes say where the points
do not cover the model.

SLOPE/W loads the ground with the water the function puts above it, as it does for a
SEEP/W field, and the import recovers that reservoir the same way, from the pressure at
the ground. On the Spatial Function example the recovered water, 4.1 kPa at its deepest,
is what SLOPE/W puts on its toe, and the import brings XSLOPE from 40% above SLOPE/W's
factor of safety (no water) to within 0.4% on its 12 most critical circles; without the
toe's water it would be 2.8% low.

### Staged rapid drawdown {#staged-rapid-drawdown}

SLOPE/W's staged rapid drawdown uses the three-stage method of Duncan, Wright, and Wong
(1990), the same method as XSLOPE's [rapid drawdown](../lem/rapid.md), and it states the
problem with the same three inputs, so it imports whole:

| SLOPE/W | XSLOPE |
|---|---|
| The higher of the analysis's two piezometric surfaces, the water before drawdown | Piezometric line 1 |
| The lower surface, the water after drawdown | Piezometric line 2 |
| Drawdown strengths c<sub>R</sub> and φ<sub>R</sub> on a Mohr-Coulomb soil that does not drain | d and ψ, the K<sub>c</sub> = 1 envelope |
| A soil with no drawdown strengths | A free-draining material, with d and ψ blank |

SLOPE/W's drawdown strengths are an R envelope drawn tangent to the Mohr circles. SLOPE/W
turns them into the K<sub>c</sub> = 1 envelope with Duncan, Wright, and Brandon's (2014)
equations, and the import uses the same ones (see
[When the lab reports an R envelope](../lem/rapid.md#r-envelope)):

>>$d = c_R \dfrac{\cos \phi_R \cos \phi'}{1 - \sin \phi_R} \qquad \psi = \arctan \dfrac{\sin \phi_R \cos \phi'}{1 - \sin \phi_R}$

An XSLOPE input file does not record which analysis to run, so there is no rapid drawdown
switch to carry. Run the imported model as a rapid drawdown: in Studio, **Run → Run LEM…**
with Rapid drawdown ticked; in a script, `rapid=True`. Run as an ordinary analysis, it is
the slope before drawdown. The critical circle imported from a solved file carries
SLOPE/W's rapid drawdown factor of safety, so the two programs can be compared on it; the
[verification page](../verification/geostudio.md#gs-2-40) does this for SLOPE/W's four
rapid drawdown examples.

The notes report anything that is not simply two surfaces, one above the other: a third
surface, two surfaces that cross, a soil assigned to the lowered surface, drawdown
strengths on a soil that is not Mohr-Coulomb, and a staged rapid drawdown whose water is
not two piezometric surfaces. XSLOPE needs both d and ψ, and reads a zero in either as a
blank, so a soil whose c<sub>R</sub> or φ<sub>R</sub> is zero is named too.

### Loads

A GeoStudio **surcharge** is a body of fill between the line drawn and the ground, and
its pressure is the fill's unit weight, so it imports as a distributed load that varies
with the depth of the fill. A vertical face under the surcharge line carries none of it,
as in SLOPE/W. A surcharge acts vertically unless it is set to act normal to the ground,
and it imports with the same direction. SLOPE/W's vertical force on a column is the
fill's unit weight times its depth times the column's width, while XSLOPE's vertical
load acts over the length of the slice top, so over sloping ground the import scales
each pressure by the cosine of the ground's inclination, and the notes say so. A normal
surcharge's force in SLOPE/W is the unit weight times the depth times the length of the
column top, which is XSLOPE's normal load as it stands: on SLOPE/W's own Mohr-Coulomb
example, a pond on a 26.6° slope, XSLOPE's factor of safety on SLOPE/W's critical circle
is within 0.1% of SLOPE/W's.

A **line load** imports with its magnitude and its direction (trend and plunge). A line
load whose value is zero carries nothing and is skipped; one whose value is negative is
not imported, since XSLOPE takes a line load's magnitude as positive with its direction
giving the sense. The notes name both.

### Method and number of slices

SLOPE/W's analysis method imports as the main sheet's **LEM method**, and its number of
slices as **Number of slices** (30, SLOPE/W's default, where the file states none). A
Studio run takes both as its defaults, and an input file saved from the import keeps
them, so the two programs are compared on the same method unless you choose another.

| SLOPE/W | XSLOPE LEM method |
|---|---|
| Morgenstern-Price | `mprice` (half-sine interslice function) |
| Spencer | `spencer` |
| Bishop | `bishop` |
| Janbu | `janbu` |
| Ordinary | `oms` |
| Corps of Engineers #2 | `corps` |
| Lowe-Karafiath | `lowe` |

SLOPE/W's Janbu is the simplified method's base value, before Janbu's correction factor
f<sub>o</sub>. XSLOPE's `janbu` multiplies that value by f<sub>o</sub>, so on the same
surface it comes out higher, by f<sub>o</sub>; in Python, its result's `FS_base` is the
value SLOPE/W reports ([Janbu's method](../lem/janbu.md)).

SLOPE/W's Morgenstern-Price can use an interslice function other than the half-sine;
XSLOPE's takes a constant or a half-sine, so the notes name any other, as the factor of
safety can differ. SLOPE/W's finite element stress methods solve the slope from a
parent SIGMA/W or QUAKE/W analysis's stresses, not from limit equilibrium. XSLOPE has no
such method, so the LEM method is left blank, and the notes say that an XSLOPE solve of
the imported model is not comparable with SLOPE/W's.

### Tension cracks

A tension crack line imports as `tcrack_depth`, with its percent filled with water as
`tcrack_water`. Some GeoStudio files name the crack line option `Line` rather than
`Surface`; it is the same crack, and it imports the same way. GeoStudio switches a crack **off by omitting the option**, while
keeping the crack line's geometry in the file. The import honors the option, not the
leftover geometry, so a crack the analysis no longer uses is not restored. If those
leftover points were read, they would put a water-filled crack into models that have
none — invisible in a φ = 0 undrained analysis, but worth a few percent in a c′ = 0 one.

SLOPE/W can also define the crack by an **angle**: it discards the columns at the top of a
slip surface whose base is steeper than that angle. XSLOPE's crack is a depth below the
ground, which an angle does not give, so no crack is imported and the notes say so; on
SLOPE/W's Tension cracks example, XSLOPE's factor of safety is 2.6% above SLOPE/W's.
Set a crack depth by hand to match.

### Reinforcement

A nail, anchor or tieback carries a capacity, a plate capacity, a pullout resistance and
an out-of-plane spacing, but **no direction**: GeoStudio applies its force along the
bar. A geosynthetic carries a load orientation from 0 (along the geosynthetic, the
default) to 1 (along the slice base). XSLOPE stores the direction explicitly, so the
import supplies it, and the mapping was chosen by comparison with *SLOPE/W's own factors
of safety*: reinforcement acts **along the bar** (`dir='axial'`). On the SLOPE/W
verification manual's geosynthetic-reinforced embankment
([§2.24](../verification/geostudio.md#gs-2-24)) this reproduces SLOPE/W to within 0.3%
for the clay fill and 0.6% for the sand fill. A geosynthetic with a load orientation of 1
imports with `dir='tangent'`, along the slip surface; one between 0 and 1 imports along
the bar, and the notes say so.

GeoStudio writes a setting only when it differs from the default, so a missing setting
takes GeoStudio's default:

| GeoStudio | XSLOPE |
|---|---|
| No type | An anchor, GeoStudio's default type |
| F of S Dependent: No (the default) | `appl='active'`, a known load |
| F of S Dependent: Yes | `appl='passive'`, the force divided by the factor of safety |
| Force distribution: Distributed (the default) | Applied where the bar crosses the slip surface, and the notes say so |

**Anchors.** An anchor develops its pullout resistance only over its **bond length**, the
grouted length at its buried end; the free length in front of it carries no bond. So an
anchor's capacity imports as the smaller of its tensile capacity and its pullout
resistance times its bond length, developed over the bond length from the buried end.
Where a slip surface crosses the free length, that is SLOPE/W's anchor force exactly. On
SLOPE/W's Reinforcement with Anchors example, a pullout resistance of 200 kN/m over a
3 m bond, with the anchors 2 m apart, gives 300 kN per meter of wall, the force in
SLOPE/W's own slice results, and the imported model matches SLOPE/W's factor of safety
to within 0.3% on its critical circles. A nail is
bonded over its whole length, so its bond length plays no part.

**Bond diameter.** An anchor or nail that states a **bond diameter** gives its pullout
resistance as a shear strength on the grout, per unit area, and SLOPE/W multiplies it by
the bonded perimeter, π times the diameter, to get the resistance per unit length of
bar. The import does the same, and the notes say so. On SLOPE/W's Eurocode design Case 2
example, 120 kPa on a 0.15 m bond over 7 m, with the anchors 3 m apart, is the 131.9 kN
per meter that SLOPE/W reports for its upper anchors. SLOPE/W's own examples that state
the resistance per unit length set the diameter to 1/π, which makes the perimeter 1. A
product with no bond diameter states its resistance per unit length.

**Shear force.** An anchor or nail can also carry a **shear force**, which SLOPE/W
applies parallel to the slip surface where the surface crosses the bar. That is an
XSLOPE reinforcement line with `dir='tangent'`, so each such bar imports as two lines:
the bar itself, and a second line on the same bar labeled `(shear)`, with the shear
force (divided by the spacing) as its `t_max`, no development length and no end
capacity, so the full force acts wherever a slip surface crosses it. On SLOPE/W's
Reinforcement with Anchors example, its analysis with shear then matches SLOPE/W's
factor of safety to within 0.3%, where leaving the shear out was 5.5% low. The
`(shear)` line is a limit-equilibrium load: delete it before a finite element run, which
would model it as a second bar. A shear force set to act **perpendicular** to a bar is
not imported, since a reinforcement line applies no such force, and the notes say so; an
XSLOPE pile row along the bar applies a force perpendicular to it, and can be added by
hand.

**Piles.** A GeoStudio pile carries only a shear force, applied where the slip surface
crosses the pile. Where SLOPE/W applies it along the slip surface, it imports as that
force alone: one `(shear)` line on the pile, with `dir='tangent'`, the shear force
(divided by the spacing) as its `t_max`, and no development length or end capacity. On
SLOPE/W's Yamagami stabilizing-pile example, this brings XSLOPE to within 0.2% of
SLOPE/W's factors of safety (the median over its trial circles), where leaving the pile
out was 8.5% low. Like a bar's `(shear)` line, it is a limit-equilibrium load: delete it
before a finite element run. Where SLOPE/W applies the shear perpendicular to the pile,
it imports as a row on the piles sheet, with H the shear force divided by the spacing:
XSLOPE applies a pile's H at the crossing, perpendicular to the pile. On SLOPE/W's
Snailz reinforced-slope example, with a vertical micropile, this brings XSLOPE's factor
of safety on SLOPE/W's critical surface from 8.0% below SLOPE/W's to 1.3% below it.

Everything is converted to XSLOPE's **per unit width** convention by dividing through by
the spacing, and GeoStudio's pullout resistance per unit length becomes the bond length
that develops full capacity (`lp = t_max / rate`), which is the same law written the
other way round. The plate capacity becomes the end capacity at whichever end sits at the
face. A file from an earlier GeoStudio 2025 build states the capacity as
`<TensileCapacity>` and gives no plate capacity; GeoStudio 2025.2 writes the same model
with both capacities equal to it, so the import reads it that way and says so.

Where a product takes its pullout from **interface adhesion and friction** on the
effective overburden rather than a constant resistance, XSLOPE has the same law, and the
product imports as the `Adhesion` and `Delta` columns, scaled by the length measure
GeoStudio multiplies the interface strength by. An interface with adhesion and no
friction angle cannot be written in XSLOPE's law, so its constant resistance is imported
instead, with a note.

A **reinforcement set** lays out a row of reinforcement lines from a start point, a
direction, a length, a count, and a spacing. GeoStudio stores every line a set lays out
with the other reinforcement lines, and those import as described above; the note on a
set says so, so that its lines are not entered a second time.

GeoStudio's **user-defined** reinforcement, whose pullout force is a function of distance
along the bar, and a **manufacturer's add-in** product, whose strength comes from the
manufacturer's own calculation, have no XSLOPE equivalent. Each imports as a line with
the capacities the file gives, which may be none, and the notes name it: on SLOPE/W's own
examples, XSLOPE's factor of safety is 4% to 12% below SLOPE/W's with user-defined
reinforcement and up to 26% below it with the add-in. Re-create them by hand.

### The failure surface

If the file was saved *solved*, XSLOPE imports **SLOPE/W's critical surface**, which makes
the model complete and lets you compare the two programs on identical geometry. Run a
search afterwards to find XSLOPE's own critical surface. A critical circle imports as one
trial circle.

SLOPE/W's entry and exit search makes each trial surface the arc of a circle between an
entry point and an exit point. Where the circle runs on below the ground past one of
them — through an exit given as a point at the toe of a slope, with level ground
beyond — the arc stops there, and the rest of the circle is not part of SLOPE/W's
surface. XSLOPE would slide the whole circle, a heavier mass, so the import brings in the
arc between the two points as a **non-circular surface** instead, and the notes give the
circle and its two points. On SLOPE/W's Tension cracks example, the arc reproduces
SLOPE/W's factor of safety to within 0.1%, where the full circle was 44% above it.

A search with a moment axis saves the axis in place of each circle's center; the import
then recovers the critical circle's center from SLOPE/W's saved slices, and the other
circles of that search are not used.

**Any other critical surface** imports from SLOPE/W's saved slices. SLOPE/W saves the
slices of its critical slip surface, and the corners of their bases are the surface it
solved, vertex for vertex. The import takes them as an XSLOPE non-circular surface,
keeping only the points where the surface bends, so a block surface arrives as its few
straight legs. This covers a block surface, a fully specified one, an optimized one, one
from SLOPE/W's automatic search, one taken from a parent analysis, and a critical circle
that will not build as a circle on the model (SLOPE/W may have truncated it along a
bedrock boundary into a *composite* surface). An end at the bottom of a tension crack is carried up to the
ground, where XSLOPE's own crack cuts it at the crack's depth. Over the 64 such analyses
in SLOPE/W's examples and verification files, the sliding mass weighs what SLOPE/W's
does to within 0.001%, except on SLOPE/W's Unit Weight Definition example, whose unit
weight changes at the water table (0.06%) or with the water content (5%; see
[Materials](#materials)). XSLOPE's method solves 53 of them, and on 43 its factor of
safety is within 0.5% of SLOPE/W's. Nine of the other ten differ where the notes say the
model differs: an interslice function XSLOPE does not have, distributed reinforcement,
an anisotropic or compound strength, a weak surface, a staged pseudo-static analysis, or
a unit weight from the water content. On the tenth, a block surface with water in its
toe wedge, XSLOPE's methods do not agree with each other. The 11 it cannot solve use a
finite element stress method, a strength XSLOPE does not have, or Bishop's method on a
surface that is not a circle, or do not converge.

Where an optimized search or a composite surface also has a circle XSLOPE can build, the
circles sheet holds the most critical such circle as a starting circle for a circular
search, and the main sheet's **Surface family** is set to non-circular, so a run solves
SLOPE/W's surface. XSLOPE's Bishop and Ordinary methods take moments about a circle's
center and cannot solve a non-circular surface; the notes say so when the analysis uses
one of them. If the file holds no slices for the critical surface, or XSLOPE's slicer
refuses it, the import falls back to the most critical circle that does build, or to no
surface, and the notes give the reason.

### The search window

SLOPE/W's search becomes the [search window](../lem/search.md#search-window-limits) on the
circles sheet, which XSLOPE's own circular search keeps to, so a search looks where
SLOPE/W looked:

| SLOPE/W | XSLOPE search window |
|---|---|
| Entry and exit ranges | The entry and exit ranges. XSLOPE's entry is the surface's higher end, so the range over the higher ground is the entry range |
| Grid of centers | The center box, the grid's bounding box |
| Radius (tangent) lines, in a grid and radius search or an entry and exit search that uses them | The maximum tangent depth, the elevation of the lowest line |
| Slip surface limits of a grid and radius search, where narrower than the ground | Both the entry and the exit range |
| Minimum depth | The minimum slip depth |

The ranges and a rectangular grid are exact. XSLOPE searches the whole box rather than
SLOPE/W's grid points, and the notes name what is approximate: a slanted grid, whose
bounding box is larger than the grid; an inclined lowest radius line, taken at its lowest
point across the search; the highest radius line, which the window does not carry, so
XSLOPE also tries shallower circles; and the minimum depth, which XSLOPE measures
vertically at the deepest slice. Two limits have no counterpart and are named instead: a
range given as a single point, and radius lines collapsed to a point that every circle
passes through. A block or automatic search has no counterpart in the window.

On SLOPE/W's Grid and Radius, Search Techniques Entry Exit, and Baker and Leshchinsky
examples, XSLOPE's own search, run with the imported window and the imported circle as
its start, lands inside every limit, at a factor of safety 0.3% to 0.6% below SLOPE/W's.

### What does not come across, and why

Import **reports every one of these** — it never drops something that changes the answer
without telling you. Read the caveats it returns.

- **Parts of the search.** A block or automatic search, a range given as a point,
  radius lines collapsed to a point, and the highest radius line have no counterpart in
  the search window, as above.
- **A critical surface without saved slices.** Where the file holds no slices for a
  non-circular critical surface, no surface is imported, and the notes say why.
  XSLOPE's non-circular surface can hold one, entered by hand.
- **Weak surfaces.** SLOPE/W bends a trial surface along a weak surface once it reaches
  one, with the strength of the material the weak surface names. XSLOPE has no weak
  surface, so it solves the circle with the strengths of the zones the circle crosses,
  and its factor of safety is likely higher than SLOPE/W's: on SLOPE/W's own example,
  by 6% to 68% on SLOPE/W's circles. A thin zone of that material along the line is the
  nearest XSLOPE model.
- **Partial factors.** SLOPE/W can solve an analysis with a set of partial factors (a
  Eurocode 7 design approach), dividing the strengths and multiplying the loads by them.
  XSLOPE applies none, so the model imports with the strengths and loads the file states,
  and its factor of safety is not SLOPE/W's factored one. The notes name the set and every
  factor in it that is not 1.
- **A staged pseudo-static analysis.** SLOPE/W can solve the slope first without the
  seismic load, then hold each column's strength at that value while the seismic load is
  applied. XSLOPE solves the imported model in one stage, where the seismic load also
  changes the strength through the normal stress, so its factor of safety is lower: on
  SLOPE/W's own example, by 1% at k<sub>h</sub> = 0.05 to 4% at k<sub>h</sub> = 0.15.
  XSLOPE's own two-stage seismic analysis is a different method, Duncan, Wright and
  Wong's, and a run option the import does not set.
- **Sensitivity settings.** A SLOPE/W sensitivity analysis solves the slope over a range
  of values of its chosen parameters. The import takes the values the file states,
  SLOPE/W's base case, and names the parameters; XSLOPE's own sweep
  (**Run → Parametric…** in Studio, `sensitivity()` in Python) is a run option.
- **Inclined tension cracks.** XSLOPE's crack is vertical, at one depth below the ground.
  Where GeoStudio's crack line sits at a varying depth, the deepest is taken and the note
  gives the range, so the factor of safety differs from SLOPE/W's. A crack defined by an
  angle is not imported, as above.
- **B-bar.** XSLOPE has no B-bar, so where SLOPE/W adds B-bar's excess pore pressure to
  a piezometric line, the line imports and the excess pressure does not. The caveats
  report it.
- **Parts of the SEEP/W analysis.** Its boundary conditions, conductivity, storage and
  time functions come across as XSLOPE's seepage model, but not every SEEP/W boundary
  has an XSLOPE equivalent; see [SEEP/W's seepage model](#seepw-model).
- **Anything XSLOPE does not recognize.** Unrecognized GeoStudio elements are reported
  by name rather than ignored, so a feature added in a later GeoStudio version cannot
  change a factor of safety without notice.

## Unit systems

The same `.gsz` schema holds both metric and imperial models, and GeoStudio declares
which in the project's coordinate settings. XSLOPE reads that and records it on the
imported project's **unit-system declaration** (the same `SI` / `Imperial` setting the
template carries) — but there is nothing to convert. XSLOPE never converts your numbers:
the declaration only fixes the unit weight of water, drives the unit labels on the Studio
forms and plot axes/colorbars, and keeps the model self-consistent (SI = m, kPa, kN/m³;
Imperial = ft, psf, pcf). An import builds a whole new project whose geometry, strengths
and unit weight of water all come from the same file, so they are consistent with each
other by construction; the declaration just names which system they are in. Where a file
omits the attribute, the system is inferred from the unit weight of water: ≈9.807 → SI;
≈62.4 → Imperial.

## Exporting to GeoStudio

### In Studio

**File → Export to GeoStudio (SLOPE/W)…** writes the current model to a `.gsz`. The
analysis is written with the LEM method and number of slices that **Run LEM** would use on
the model: the last choice made in that dialog, else the main sheet's, else Spencer with
40 slices.

### In Python

```python
from xslope.geostudio import export_gsz
from xslope.fileio import load_slope_data

slope_data = load_slope_data("my_model.xlsx")
caveats = export_gsz(slope_data, "my_model.gsz")
caveats = export_gsz(slope_data, "my_model_bishop.gsz", method="bishop", num_slices=30)
```

`method` takes XSLOPE's name for the method (`spencer`, `mprice`, `bishop`, `janbu`,
`oms`, `corps`, or `lowe`) or SLOPE/W's (`Spencer`, `Morgenstern-Price`, `Bishop`,
`Janbu`, `Ordinary`, `CorpsOfEng2`, or `Lowe-Karafiath`). Without it, the model's own LEM
method is written; a model that names none, or `all`, is written with Morgenstern-Price,
SLOPE/W's default, and the caveats say so. Without `num_slices`, the model's own number of
slices is written, or 40, XSLOPE's default.

### What is written

The result is a SLOPE/W project with one analysis. Export requires a **polygon-based**
model: a profile-line model has no regions to map onto, and is rejected rather than
approximated.

| XSLOPE | SLOPE/W |
|---|---|
| Material zones | Regions, with each region's material |
| Materials | SLOPE/W materials (see [Strength options on export](#strength-options-on-export)) |
| γ<sub>sat</sub> different from γ | The unit weight (γ<sub>sat</sub>) and the separate unit weight above the water table (γ) |
| φ<sup>b</sup> | The material's unsaturated friction angle |
| Piezo line | Piezometric surface; a `phreatic` line switches on SLOPE/W's phreatic correction |
| `s_cap` | The piezometric surface's maximum suction |
| `u = ru` | Ru, per material |
| Seepage field | Spatial pore-pressure function (see [Exporting a seepage field](#exporting-a-seepage-field)) |
| Rapid drawdown | Staged rapid drawdown (see [Exporting a rapid drawdown](#exporting-a-rapid-drawdown)) |
| Distributed loads | Surcharges, acting normal to the ground or vertically, as in the model |
| Line loads | Point loads, with their direction as a trend and plunge |
| k<sub>h</sub>, k<sub>v</sub> | The seismic coefficients |
| Tension crack | Tension crack line, with the fraction of it full of water |
| Reinforcement lines | Reinforcement, with the force applied where the slip surface crosses it |
| Piles | Piles whose shear force acts perpendicular to the pile |
| Standard deviations | A probabilistic analysis |
| LEM method, number of slices | The analysis's method and number of slices |
| Failure surface or search window | The slip surface or the search (see [The slip surface on export](#the-slip-surface-on-export)) |

What does not cross is reported in the caveats the export returns, and Studio shows them.

**Water.** SLOPE/W reads its pore pressure from one source per analysis. A seepage field
takes precedence over a piezometric line, and a piezometric line over ru, and the caveats
say which source was left out. Ru is the same definition in both
programs, u = ru × the weight of the soil column, except that SLOPE/W includes the weight of
surcharges and ponded water in that column; where a model with ru also carries distributed
loads, the caveats say so. φ<sup>b</sup> is written on Mohr-Coulomb materials, the only
model SLOPE/W's own files carry it on; on a `pow` or `hb` material it is reported. SLOPE/W
caps the suction on the piezometric surface rather than on each material, so `s_cap` is
written once for the surface. Where the materials that read the line have different caps,
the lowest is written and the caveats say so, and an `s_cap` on a material that reads no
piezometric line is reported.

**Distributed loads.** A GeoStudio surcharge is a wedge of fill between a drawn line and
the ground, and its pressure is the fill's unit weight, so each XSLOPE pressure profile is
written as fill whose depth reproduces the pressure exactly. A `normal` load is written
normal to the ground. A `vertical` load is written in SLOPE/W's default direction, whose
force on a column is the unit weight × the depth × the column's width, where XSLOPE's acts
over the length of the slice top; over sloping ground each depth is therefore divided by
the cosine of the ground's inclination.

!!! warning "Do not re-create the ponded water"
    Ponded water is the one distributed load that is deliberately **not** written, and it
    must not be added by hand. GeoStudio has no ponded-water object: it *derives* the
    reservoir, and the pressure it puts on the slope, from the **piezometric surface** or
    the **spatial function**, whichever the analysis reads, and that is written.
    Re-creating it as a surcharge would count the water twice. The caveats report this
    when it happens.

    This is the mirror image of the import, and of XSLOPE's own automatic mode. A model
    with **Water loads** on `auto` has no water load to leave out in the first place: its
    piezometric line or seepage field goes across, and GeoStudio derives the reservoir from
    it just as XSLOPE's engine does. A `manual` model's water load is recognized and
    skipped.

**Reinforcement.** Reinforcement lines become GeoStudio reinforcement, per unit width (an
out-of-plane spacing of 1), each with SLOPE/W's **Concentrated** force distribution:
XSLOPE applies a line's force where the slip surface crosses it, and GeoStudio's default,
Distributed, spreads it over the columns between the end of the bar and the crossing.
`appl = passive` is written as F of S Dependent. An anchor's development length, where it is
shorter than the bar, is written as its bond length, and an end with no development length
at the face holds the full T<sub>max</sub> there, which is written as a plate capacity of
T<sub>max</sub>. A `(shear)` line lying on an anchor or nail, as the import creates, is
written as that bar's shear force. A geosynthetic with `dir = tangent` is written with
SLOPE/W's load orientation of 1, which applies its force parallel to the slice base.
Pullout from the effective overburden (Adhesion and Delta) is written as SLOPE/W's
calculated pullout on a geosynthetic, with a surface area factor of 2, and on an anchor,
with a bond diameter of 2/π; on either, SLOPE/W's pullout law is XSLOPE's. GeoStudio has no
tieback type, so a tieback is written as an anchor. These are reported rather than written
exactly:

- A nail or an anchor with `dir = tangent`: SLOPE/W applies their force along the bar.
- A nail with Adhesion and Delta: SLOPE/W calculates pullout from the interface only for an
  anchor or a geosynthetic, so the constant pullout rate is written.
- A line with no type: written as a nail.
- Different development lengths at the two ends, or an end capacity at both: SLOPE/W has one
  pullout resistance and one plate capacity per product.

**Piles.** A pile with a stated H is written as a SLOPE/W pile whose shear force, H per
unit width, acts perpendicular to the pile where the slip surface crosses it, which is
where and how XSLOPE applies it. A pile whose force XSLOPE computes by Ito and Matsui (H
blank, D and S given) is not written, and neither is a pile with no force. SLOPE/W's pile
has no structural capacity and no F of S dependence, so a `V_cap` or `M_cap`, or
`appl = passive`, is reported.

**Tension crack.** XSLOPE's crack is a depth below the ground, and a slip surface ends where
it first meets the ground lowered by that depth on its crest side. SLOPE/W's crack is a line
drawn in the soil, and it discards every column above that line, at the toe as well as at
the crest. So the crack is written as the ground lowered by the crack's depth under the
crest only, from the crest-side end of the ground to where the ground starts down the slope,
with the water in the crack as a fraction of the depth and the model's own unit weight of
water. A slip surface that enters the ground behind the crest meets the crack where XSLOPE's
does; one that enters on the slope face below the crest has no crack in SLOPE/W. The export
checks the model's own surface and reports it when SLOPE/W's crack would not reproduce
XSLOPE's on it.

### The slip surface on export

The analysis's slip surface follows the model's surface family:

- A **non-circular** model is written as SLOPE/W's **fully specified** slip surface through
  the model's points. SLOPE/W finds where a fully specified surface meets the ground from
  points outside the soil, so each end is carried a short way past the ground. The points'
  Movement settings, which steer XSLOPE's non-circular search, are not written.
- A **circular** model with a **search window** is written as SLOPE/W's search over the same
  limits. Entry and exit ranges become an entry and exit search. A center box without entry
  and exit ranges becomes a grid and radius search whose grid is the center box. A maximum
  tangent depth becomes a pair of radius lines, the lower at that depth and the upper at the
  top of the ground, which is the band XSLOPE's search keeps to; a grid and radius search
  with no maximum tangent depth gets its lower line at the bottom of the model. An entry and
  exit search has no grid, so a center box beside entry and exit ranges is reported.
- A **circular** model without a search window is written as its first circle, in SLOPE/W's
  way of analyzing one slip surface: a grid collapsed to the circle's center and radius lines
  collapsed to the circle's lowest point. Any further circles are reported.

In every case the number of slices and the direction of slip go across, the direction read
from the model's surface (or the search window, or the ends of the ground). A minimum slip
depth is written as SLOPE/W's minimum depth, and reported: XSLOPE measures it vertically at
the deepest slice, and SLOPE/W's manual does not say how it measures its own.

### Strength options on export

| XSLOPE | GeoStudio |
|---|---|
| `mc` | Mohr-Coulomb, with c′ and φ′ |
| `elastic` | Bedrock (impenetrable) |
| `ratio` | SHANSEP with a constant ratio, c/p |
| `cp` | Spatial Mohr-Coulomb, with the cohesion a function of elevation |
| `hb` | Hoek-Brown, with σ<sub>ci</sub>, m<sub>i</sub>, GSI, and D |
| `pow` | Mohr-Coulomb, with the material's c and φ, which is not the same strength |

SHANSEP has no minimum strength, so a `ratio` material's c is not written. Where
c/p × σ′<sub>v</sub> is below c, SLOPE/W's strength is lower than XSLOPE's, and the
caveats say so.

A `cp` material's cohesion is written as a function of elevation with two points: c at
r_elev, and c + c/p × (r_elev − y) at the bottom of the material. SLOPE/W follows a
two-point cohesion function as a straight line between them and holds the end values beyond
them, so the strength is XSLOPE's throughout the material, including above r_elev, where
both hold it at c.

SLOPE/W's Hoek-Brown model derives m<sub>b</sub>, s and a from σ<sub>ci</sub>, m<sub>i</sub>,
GSI and D by the same equations as XSLOPE's `hb`. SLOPE/W builds its strength curve up to a
maximum confining stress, which is written as its default, half of σ<sub>ci</sub>.

SLOPE/W has no power-curve model. Its shear-normal function could hold the curve as a table
of points, between which SLOPE/W fits a spline, which would only approximate it, so the
export does not write it that way.

### Exporting a rapid drawdown

A model with both piezometric lines and a d and ψ on a Mohr-Coulomb material is written
as SLOPE/W's staged rapid drawdown, the way SLOPE/W's own examples write one: the rapid
drawdown switch on the analysis, line 1 and line 2 as its two piezometric surfaces, and
each d and ψ as the drawdown strengths c<sub>R</sub> and φ<sub>R</sub> that SLOPE/W turns
back into the same d and ψ. The XSLOPE file does not say whether a model is to be run as
a rapid drawdown, so a model that carries both is always exported as one. To solve it in
GeoStudio as an ordinary analysis, turn its rapid drawdown off there.

SLOPE/W checks that a soil's c<sub>R</sub> is above its c′ and its φ<sub>R</sub> below its
φ′. XSLOPE has no such rule, so an envelope that fails the check is written as it is, and
the notes name the soil. Distributed loads after drawdown (the `dloads (2)` sheet) are not
written, because SLOPE/W applies one set of surcharges in every stage; the lowered pool
needs no load of its own, since GeoStudio derives it from the lower surface. A model whose
water is a seepage field cannot become a staged rapid drawdown, which takes its water as
two piezometric surfaces, so its d and ψ are left out, and the notes say so.

### Exporting a seepage field

Where the model's pore pressure is a finite-element **seepage field**, the *pressures*
cross and the *seepage model* does not.

SLOPE/W accepts pore pressure as a **spatial function**: a set of discrete points, each
carrying a pressure head, which it interpolates between. That is a data input rather than
a seepage analysis, and it matches what XSLOPE has. So the export writes
one point per node of XSLOPE's seepage mesh, at full resolution, carrying `u / γ_w`, and
points the analysis at it, so that a GeoStudio user opening the file solves the slope on
the same pore pressures XSLOPE solved on. Every tag XSLOPE writes is
taken from GeoStudio's own sample and verification files, including models that carry a
spatial function, and the export is checked against that schema; it has not
been tested in a GeoStudio installation, so check an exported coupled model carefully the
first time it is opened in GeoStudio.

What does **not** cross is the seepage problem: there is no SEEP/W analysis in the file,
no mesh, no conductivity functions, and no boundary conditions, so the field cannot be
re-solved or altered on the GeoStudio side, only used. Re-creating the seepage analysis
in SEEP/W is the way to get that back. XSLOPE writes no SEEP/W analysis rather than a
plausible-looking one: an invented mesh with invented properties and a solution it never
computed would be indistinguishable, in the file, from a real one.

A piezometric line is still *not* offered as a substitute. It **means** hydrostatic
pressure beneath it, which is the very assumption a seepage analysis is run to avoid, so
XSLOPE does not substitute one for the other. Where a model defines both, the seepage
field takes precedence and the export reports this.

GeoStudio applies a spatial function to **every material in the analysis**, so a model where
only some materials draw from the seepage field arrives with all of them doing so.

SLOPE/W stands water on the ground from a spatial function, as it does from a piezometric
surface: on its own Spatial Function example, whose analysis has no surcharge, the surcharge
its saved results put on each column at the toe is the function's pressure at the ground
there. So ponded water is **not** written as a surcharge on a model with a seepage field
either (see the warning above), and adding it by hand would count the water twice.

Suction (negative pore pressure above the phreatic surface) is written as it stands.
Neither program counts suction in the effective normal stress; both credit it only through
φ<sup>b</sup>, which is written. The count of negative points is reported.

### How export is checked

Export is checked against GeoStudio's own files, in both directions, and by solving what
comes back:

- **Every tag XSLOPE writes is one GeoStudio writes.** This catches an invented tag.
- **Every value XSLOPE writes in a tag that names a kind of thing** (the method, a
  reinforcement's type and force distribution, a pile's shear option, the water option, the
  crack option, the slip surface option and direction, and the strength model) **is one
  GeoStudio's files give that tag.** A wrong value passes both tag checks: a tieback written
  with a type GeoStudio does not have, or a Bishop model written as Morgenstern-Price.
- **Every tag GeoStudio *always* writes, XSLOPE writes too**, unless it is on an explicit
  list of things XSLOPE deliberately omits, each with a reason. The first check cannot
  catch an **omission**, and an omission is worse, because the file still opens and still
  looks right. A file missing its `ComputedPhysics` block, for instance, draws perfectly
  and names and colors its materials correctly while leaving their strengths unreachable,
  with no warning.
- **An exported model, read back, solves the same.** Shipped models covering every feature
  above are exported, read back with XSLOPE's own reader, and solved, the model and its
  copy, on the model's own surface with its own method and number of slices; the factors
  of safety must agree within 0.1%. What the reader does not read back, such as a fully
  specified slip surface, is checked in the written file instead.

The last check goes through XSLOPE's own reader, so it cannot see an error that the reader
and the writer share; the checks against GeoStudio's own files are the ones that can. All
four run in the test suite, so a regression fails locally rather than in GeoStudio.
`tools/gsz_export_diff.py` regenerates the first three on a folder of GeoStudio files: it
imports each `.gsz`, exports it straight back out, and compares XSLOPE's XML with the
vendor's.

## Notes and limitations

- **Stability and seepage analyses.** A `.gsz` can hold SEEP/W, SIGMA/W and other
  GeoStudio analyses. XSLOPE imports the SLOPE/W and two-dimensional SEEP/W ones: a
  SEEP/W analysis comes across as XSLOPE's seepage model, with its solved pore-pressure
  field where the file holds one. Export writes no analysis but SLOPE/W.
- Only one piezometric surface is imported, except from a staged rapid drawdown, which
  takes two; any other analysis that defines several uses the first, for every material
  that uses one. SLOPE/W can assign a different surface to each material, and the notes
  say when a file defines more than one.
- Import replaces the current project. In Studio you are prompted to discard unsaved
  changes first, exactly as when opening a file; the imported model is then left unsaved
  so you can review it and **Save As**.
- No third-party package is needed — `.gsz` is a ZIP of XML and a binary PLY mesh, both
  handled by the standard library.
