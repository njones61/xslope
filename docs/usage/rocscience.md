# Rocscience Slide2 and RS2 Import

XSLOPE reads models from two Rocscience programs: **Slide2**, a limit equilibrium
program (`.sli`, `.slim` and `.slmd` files), and **RS2**, a finite element program
(`.fez` files). The import goes one way: XSLOPE does not write Slide2 or RS2 files.

Like a GeoStudio `.gsz` ([GeoStudio Import/Export](geostudio.md)) and unlike a DXF,
these files already identify their material zones, strengths and water, so the import
needs no layer-mapping wizard. Each import builds a new project and returns a list of
notes naming everything that did not come across exactly. Read them before you solve:
most imported models still need a failure surface, and some need their water, loads,
supports or strengths checked or set by hand.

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

![The Slide2 scenario chooser, listing six scenarios that belong to two Slide2 models in one file](../studio/images/analysis_slide2_import_dialog.png){width=604}

The list gives scenario names in the order the file stores them. A `.slmd` can also
hold more than one Slide2 *model*, each with its own scenarios and often its own Master
Scenario. In such a file each row reads *Model: Scenario*, for example *Drawdown -
Duncan Wright Wong: Master Scenario*, so no two rows read the same.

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

`scenario` takes an index from `list_scenarios`, or a name, and defaults to the first
scenario. A name can be the one `list_scenarios` gives (*Model: Scenario* in a file with
several models) or the scenario's own name, which selects the first scenario that has
it. `slide2_style(d, scenario)` returns the scenario's material colors in the form
Studio's style file uses. To write an XSLOPE input file directly:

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

Where Slide2 takes its pore pressure from its finite element groundwater analysis, it
treats the water standing over a total-head boundary on the slope surface as ponded
water. The import sets up XSLOPE's seepage model with those boundaries
([Finite element groundwater](#finite-element-groundwater)), and XSLOPE derives the
water from the head boundaries the same way.

**RS2** stores ponded water as explicit load objects along the submerged boundary, and
its piezometric line is a surface across the whole model rather than a water table drawn
on the ground. Measuring the ground against that line would put standing water where
the model has none, so the import writes RS2's own ponded-water loads to the dloads
sheet and sets **Water loads** to `manual`.

The exception is an RS2 model that takes its pore pressure from its finite element
groundwater analysis. Its head boundaries state where the water stands, and in a
transient analysis they follow time series, so the import sets **Water loads** to
`auto`. XSLOPE derives the water over each head boundary drawn along the ground
surface, at the instant the stability analysis reads. RS2's ponded-water loads on those
boundaries are not carried, since a carried load would stay where it was when the file
was saved while the water moves.

| Import | Standing water arrives as | Water loads |
|---|---|---|
| Slide2 | The water table, as the piezometric line | `auto` |
| Slide2 or RS2, finite element groundwater with head boundaries | The head boundaries on the seep bc sheet | `auto` |
| RS2, any other water | RS2's ponded-water loads, as distributed loads | `manual` |

Either way the water's weight is counted once. Leave the mode as imported: a reservoir
added to the dloads sheet of an `auto` model counts the water twice, and the notes on a
`manual` RS2 model say to leave it on `manual` unless you rebuild the water definition.

## Slide2

### What comes across

| Slide2 | XSLOPE |
|---|---|
| Material cells (Slide2 fills each material region with triangles) | Material zones (`polygons`), one for each connected region of a material |
| Materials, in Slide2's numbering, with the names and colors Slide2 shows | `mat_id` in the same order, with the same names; Studio takes the colors |
| Unit weight, and the unit weight below the water table | `gamma`, and `gamma_sat` |
| Mohr-Coulomb (c, φ) | `option='mc'` with c and φ |
| Undrained, constant cohesion | `option='mc'` with c = S<sub>u</sub> and φ = 0 |
| Undrained, F(Depth from Top of Layer) | `option='cp'`, measured from the top of the layer |
| Generalized Hoek-Brown | `option='hb'` with σ<sub>ci</sub>, GSI, m<sub>i</sub> and D |
| SHANSEP | `option='ratio'`, approximately, see [Strength](#strength) |
| Shear/Normal function | `option='pow'`, a power curve fitted to the function's points |
| Tensile Strength option on a Mohr-Coulomb material | `t_cut` |
| Unsaturated φ<sup>b</sup> | `phi_b`, with `s_cap` left blank |
| Water table, on the materials Slide2 connects to it | Piezometric line, with `u = piezo` on those materials; Type `piezo` or `phreatic` from the materials' Hu setting |
| A finite element groundwater analysis, steady or transient | XSLOPE's own seepage model, with `u = seep`, see [Finite element groundwater](#finite-element-groundwater) |
| R<sub>u</sub> | `u = ru`, with the same value |
| Rapid drawdown: the drawdown line and the undrained R envelope | Piezometric line 2, and d and ψ on the mat sheet, see [Rapid drawdown](#rapid-drawdown) |
| Unit weight of water | `gamma_water` |
| Horizontal and vertical seismic coefficients | k, signed by Slide2's failure direction, and k<sub>v</sub> |
| End anchored supports, grouted tiebacks and geosynthetics | Lines on the [reinforce sheet](input_template.md#worksheet-reinforce), see [Supports](#supports) |
| RSPile piles | Lines on the [piles sheet](input_template.md#worksheet-piles), approximately, see [Supports](#supports) |
| Distributed loads, normal to the boundary or vertical | [dloads](input_template.md#worksheet-dloads) blocks with the same Direction |
| A weak layer | A thin zone of the weak material, approximately, see [Weak layers](#weak-layers) |
| A specified circle | A trial circle |
| A specified non-circular surface | A non-circular surface, with Movement blank so XSLOPE infers the direction of sliding |
| A search's slope limits and grid of slip centers | The circles sheet's [search window](input_template.md#search-window-optional), approximately |
| The methods Slide2 runs | The main sheet's **LEM method** |
| Number of slices | The main sheet's **Number of slices** |
| Tension crack | `tcrack_depth` at the crack's deepest point, and `tcrack_water` from Slide2's crack water setting |
| Normal random variables of cohesion, friction angle and unit weight | Standard deviations in the mat sheet's [sigma columns](input_template.md#standard-deviations) |
| Units (Metric or Imperial) | The **Units** setting, see [Unit systems](#unit-systems) |

The ground surface and the model's outer boundary are derived from the zones. Only
materials that some zone or weak layer uses are imported. A file with no material
names, or with two materials of the same name, keeps Slide2's internal identifiers
(`soil1`, `soil2`, …) for them.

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

#### Finite element groundwater

Slide2 solves its own groundwater analysis, steady or transient, and its file holds the
analysis's inputs but not its solved pore pressures. Slide2 saves the mesh nodes and
boundary conditions of that analysis in a groundwater file (`.slw`), inside a `.slmd`
or `.slim`, or beside a `.sli` under the same name. The import sets up XSLOPE's
seepage model from those inputs, by the same route as an
[RS2 model](#water-and-loads), and every material gets `u = seep`:

| Slide2 | XSLOPE |
|---|---|
| Total Head on boundary nodes | A head boundary on the [seep bc](input_template.md#worksheet-seep-bc) sheet, drawn along the model's boundary over the nodes that carry it |
| Zero Pressure (P = 0) | A head boundary at the elevation of its nodes, where the pressure is zero |
| Total Head with Time, in a transient analysis | A head boundary whose value names a time series on the tseep sheet; a reservoir boundary when the function checks node elevation |
| Unknown (P = 0 or Q = 0), the seepage face Slide2 puts on the slope surface | The exit face, reaching to the next node held at a head |
| Unknown (P = 0 or Q = 0) on a zone edge inside the model, or on a single node | Not imported; a note names it, and the boundary there is no-flow |
| A condition on nodes of a zone edge inside the model, such as a drain's top | A head boundary drawn along that edge |
| Saturated conductivity (Ks), K2/K1 and K1 angle | k1, k2 and alpha, in the model's length per time unit |
| m<sub>v</sub> | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub> |
| Saturated water content less the residual | S<sub>y</sub> |
| The built-in Simple curve | A stand-in: the linear front with k<sub>r0</sub> = 0.1 at h<sub>0</sub> = −1 m (−3.28 ft) |
| A user-defined conductivity table | The XSLOPE law that fits it best, by least squares in log<sub>10</sub> k<sub>r</sub> |
| Stage times | The tseep sheet: the run starts from the steady state at time 0, lasts to the last stage, saves a frame at each stage, and the stability analysis reads the last stage |

The rest of the boundary is no-flow, as it is in Slide2. The model's **Time** unit is
Slide2's, and the conductivities are converted into it. Where a total-head boundary
lies on the slope surface, XSLOPE derives the ponded water from it
([Standing water in the two programs](#standing-water-in-the-two-programs)), at the
stability time in a transient model.

The seepage has not been run when the model arrives. Build a mesh, run the seepage
analysis, then run the stability analysis, as described for
[RS2](#water-and-loads). In Python, `slide2_to_slope_data(d, scenario, stage=k)` makes
the stability analysis read stage k (0 for Slide2's first stage after the start) instead
of the last; on the tseep sheet, **stability_time** does the same.

On Rocscience's steady tutorial models, solved on XSLOPE's default mesh, the factors of
safety land within 1% of Slide2's:

| Tutorial | Slide2 (Bishop) | XSLOPE (Bishop search) |
|---|---|---|
| Tutorial 7, φ<sup>b</sup> = 0 | 1.514 | 1.508 |
| Tutorial 7, φ<sup>b</sup> = 15° | 1.560 | 1.553 |
| Tutorial 21, before partial factors | 1.37 | 1.366 |

On the cofferdam tutorial (Tutorial 14), the seepage into the cofferdam comes to
1.98 × 10<sup>−6</sup> m³/s per meter, against Slide2's 2.01 × 10<sup>−6</sup> and the
2.0 × 10<sup>−6</sup> of Craig's flow net.

In a transient model, the Simple curve also sets how much water the soil gives up as the
water table falls, and Slide2's file holds none of that either. The stand-in gives up
the whole drainable water content, S<sub>y</sub> (the saturated water content less the
residual), within the first meter of suction. Slide2's curve gives up far less over the
first meters, so a falling water table falls more slowly in the imported model, the
soil keeps more pore pressure, and a drawdown's factor of safety comes out lower than
Slide2's. A rising water table rises more slowly, and its factor of safety comes out
higher. On Rocscience's transient tutorial (Tutorial 19), a dam whose reservoir falls
6 m over 6 days, XSLOPE's Bishop search gives 1.21 at 6 days where Slide2 reports
1.450, and 1.93 at 50 days against 1.998. With S<sub>y</sub> = 0.03 in place of 0.4,
XSLOPE's water tables fall with Slide2's, within 0.25 m at every stage. Where the
soil's water-content curve is known, enter it on the mat sheet.

The notes name what does not come across, with a warning that begins *THE FACTOR OF
SAFETY MAY BE WRONG*: a conductivity model other than Simple or a user-defined table, a
material whose storage Slide2 takes from its water-content curve (m<sub>v</sub>
unchecked) in a transient analysis, a zero-pressure boundary along a stretch that is
not level (each of its nodes comes across as a head at that one point, with no-flow
between them), a seepage face along a zone edge inside the model or on a node inside a
zone, and the conditions listed for RS2. A seepage face on a single node comes across as
a piece of the exit face one point long.

A model saved without its groundwater file cannot have its seepage set up. A transient
one holds the water table Slide2 computed at each stage, and the import uses the last
stage's (or stage k's) as a piezometric line for every material, with a warning that
begins *THE FACTOR OF SAFETY MAY BE WRONG*: a water table does not carry the transient
flow's pore pressure. A steady one imports as zero pore pressure, with a warning that
begins *THE FACTOR OF SAFETY WILL BE WRONG*. Set up the seepage on the seep bc sheet,
or set a piezometric line, before solving.

**Other water sources** import as zero pore pressure, with a warning that begins
*THE FACTOR OF SAFETY WILL BE WRONG* (or *MAY BE WRONG*): a water pressure grid, and any
other water method. Run the seepage in XSLOPE or set a piezometric line before solving.

**Excess pore pressure.** Slide2 can add excess pore pressure from the weight placed
over a material with a B-bar coefficient, and from loads marked as causing it. XSLOPE
has no B-bar, so only the initial pore pressure is imported, and a note says XSLOPE's
factor of safety will be higher than Slide2's.

### Rapid drawdown

A Slide2 rapid drawdown scenario by Duncan, Wright and Wong's method imports as
XSLOPE's [rapid drawdown](../lem/rapid.md) analysis, which is the same three-stage
method. The water table becomes piezometric line 1, the full pool, and the drawdown
line becomes piezometric line 2, read with the same Type. Each material that Slide2
treats as undrained gives its total stress R envelope (c<sub>R</sub>, φ<sub>R</sub>),
which the import converts to the K<sub>c</sub> = 1 envelope XSLOPE reads, d and ψ on
the mat sheet, by Duncan, Wright and Brandon's equations for an envelope drawn tangent
to the circles ([When the lab reports an R envelope](../lem/rapid.md#r-envelope)), as
Slide2 does. On Pilarcitos Dam, c<sub>R</sub> = 60 psf and φ<sub>R</sub> = 23° on
φ′ = 45° give d = 64.1 psf and ψ = 24.4°. The other materials keep their drained
strengths in every stage. Run the imported model with **Rapid drawdown** ticked in
Studio's Run LEM dialog; an ordinary run solves the full pool.

Two differences remain, and the notes name them:

- Slide2's default interpolation of the undrained strength is VandenBerge and Wright's
  (2016); XSLOPE interpolates linearly on the consolidation stress ratio, as Duncan,
  Wright and Wong (1990) did, so the two factors of safety can differ slightly.
- Slide2's Lowe and Karafiath method and its Army Corps of Engineers method take the
  same inputs and import the same way, but XSLOPE runs Duncan, Wright and Wong's three
  stages for both. Its factor of safety is at most Lowe and Karafiath's, which stops
  after two stages, and usually higher than the Corps method's.

| Rocscience's Pilarcitos Dam model | Slide2 | XSLOPE, imported, Bishop search |
|---|---|---|
| Full pool | 2.5 | 2.500 |
| Duncan, Wright and Wong | 1.047 | 1.042 |
| Lowe and Karafiath | 1.051 | 1.042 (Duncan, Wright and Wong) |
| Army Corps of Engineers | 0.822 | 1.042 (Duncan, Wright and Wong) |

Slide2's B-bar drawdown method has no counterpart. Such a scenario, and one with no
drawdown line, imports with its full-pool water table only, and a note says XSLOPE's
factor of safety will be higher than Slide2's, usually much higher.

### Strength

**Undrained strength that grows with depth.** Slide2's F(Depth from Top of Layer)
measures depth from the top of the material's own layer above each slice; XSLOPE's
`cp` option measures it from one elevation, r_elev. The import puts r_elev at the
highest point of the layer's top. Where that top is level the two strengths are the
same. Where it is not, XSLOPE measures a greater depth wherever the top is lower, so
its strength there is higher than Slide2's, on the unsafe side; the note gives the
top's range of elevation and the largest difference. An undrained material with any
other cohesion type imports with a constant c and φ = 0, and the notes say so.

**Generalized Hoek-Brown.** Slide2 gives the uniaxial compressive strength
σ<sub>ci</sub>, GSI, m<sub>i</sub> and the disturbance factor D, which are XSLOPE's
`hb` inputs, and stores the m<sub>b</sub>, s and a it derives from them; the import
checks that XSLOPE derives the same three, and a note names any difference. A material
given m<sub>b</sub>, s and a directly imports with the GSI, m<sub>i</sub> and D that
reproduce them. Slide2 can also vary D or GSI across a material, for example with
distance from a damage polyline; XSLOPE's `hb` holds them constant, so the material
imports with its base values throughout, and the note says where Slide2's rock mass is
weaker. Split the zone and give each part its own D or GSI to follow it.

**SHANSEP.** Slide2's SHANSEP strength is τ = A + S σ′<sub>v</sub> OCR<sup>m</sup>.
XSLOPE's [`ratio`](../lem/overview.md#undrained-strength-ratio) option is SHANSEP at an
overconsolidation ratio of 1, S<sub>u</sub> = max(c, ratio × σ′<sub>v</sub>), so the
material imports with ratio = S and c = A. The overconsolidation ratio and m are not
read: where the clay is overconsolidated, XSLOPE's strength and factor of safety are
lower than Slide2's, and the note says so. On Rocscience's staged-embankment model in
the long term (S = 0.5, m = 0.85, an OCR from 1 to 3), XSLOPE's Spencer search gives
1.36 against Slide2's 1.57; with the ratio raised to the OCR = 3 value everywhere it
gives 1.60. A SHANSEP material with Slide2's material-dependent vertical stress factors,
which count only part of a new lift's weight toward its effective stress, has no
XSLOPE counterpart and imports with no strength.

**Shear/Normal function.** Slide2 defines this strength as a table of shear strength
against normal stress. XSLOPE has no tabulated strength, so the import fits its power
curve, τ = pow_a (σ′ + pow_d)<sup>pow_b</sup> + pow_c, to the table's points at zero or
positive normal stress by least squares. The offset pow_d keeps the curve from turning
vertical at zero normal stress, which would give the slices with the least normal stress
an unrealistic friction angle. The note gives the fitted curve, how far it is from the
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

**Anisotropic strengths.** Slide2's anisotropic and generalized anisotropic strengths
have no XSLOPE equivalent. Each imports as Mohr-Coulomb with whatever c and φ the file
lists for it, often zero, and the note says this is *NOT the same strength*. A zero c
and φ add a note that the material *came across with NO STRENGTH*.

### Supports

Slide2 gives each support a force diagram: the force it can apply where a slip surface
crosses it, the smallest of its failure modes at that point. XSLOPE's reinforcement
gives each line a [capacity envelope](../reinforcement/overview.md#capacity-along-a-line)
in the same way, and the import maps each support type onto it. Capacities stay per
support, with Slide2's out-of-plane spacing as **Spacing**. Slide2's Active force
application is **Appl** `active`, and Passive is `passive`.

| Slide2 support | XSLOPE line |
|---|---|
| End anchored, tensile capacity T | Type `anchor`, Tmax = T, Lp1 = Lp2 = 0, along the bar |
| Grouted tieback: tensile capacity, plate capacity, bond strength and a bonded length measured from its far end | Type `tieback`, along the bar: Tmax = the smaller of the tensile capacity and the bond strength times the bonded length, Lp1 = 0 at the head, Lp2 = Tmax ÷ the bond strength at the far end |
| Geosynthetic: long-term strength, connection strength at the slope face, and pullout adhesion and friction angle | Type `geosynthetic`: Tmax = the long-term strength, Tend = the connection strength at the end at the face, and Adhesion and Delta with the coverage folded in |
| RSPile pile | A pile at the same place, with S = the spacing and H left blank |

**Tiebacks.** In its free length a tieback holds the smallest of its tensile capacity,
its plate capacity and the bond over the whole bonded length; in the bonded length the
bond behind the crossing and the plate plus the bond in front of it also limit it. With
the plate at least as strong as the tieback's other limits, as in every tieback in
Rocscience's tutorial models, the XSLOPE line above is the same diagram. A weaker plate
caps Tmax at the plate capacity, which is exact in the free length and slightly low in
the bonded length, and a note says so.

**Geosynthetics.** Slide2's pullout strength is the adhesion plus the vertical
effective stress times the tangent of the friction angle, on both faces, times the
strip coverage. That is XSLOPE's Adhesion and Delta law with
Adhesion = coverage × adhesion and tan Delta = coverage × tan φ. A geosynthetic set
**Parallel to Reinforcement** imports with **Dir** `axial`. Notes name a pullout
strength that Slide2 varies by material, a connection strength that varies with depth,
any other anchorage or orientation, and external loads that Slide2 adds to the
overburden, since XSLOPE's overburden is the soil's weight only.

**RSPile piles.** Slide2 takes each pile's resistance from a separate RSPile model,
which the Slide2 file does not hold. The pile's position, spacing and force application
come across, but H is left blank, and the model checks stop a limit equilibrium run
until H, or the pile diameter for Ito and Matsui's method, is entered on the piles
sheet.

Other support types, such as soil nails and micro-piles, are not imported. A note names
them and says that without them XSLOPE's factor of safety will be lower than Slide2's;
XSLOPE's [reinforce](input_template.md#worksheet-reinforce) and
[piles](input_template.md#worksheet-piles) sheets hold both.

On Rocscience's tieback tutorial model, Slide2's non-circular search with Bishop's
method gives 0.982 without its five tiebacks and 1.390 with them. XSLOPE's circular
Bishop search on the imported model gives 0.985 without and 1.461 with.

### Loads

A Slide2 distributed load runs along the boundary between two points. A constant load
normal to the boundary imports as a [dloads](input_template.md#worksheet-dloads) block
with Direction `normal`, and a vertical one with Direction `vertical`, following the
ground surface between the two points. The note lists each load: *1 Slide2 distributed
load(s) imported on the dloads sheet with the same Direction: 50 normal from x = 70 to
80*. On Rocscience's materials-and-loading model, the 50 kPa load takes XSLOPE's
Bishop search from 0.860 to 0.785, against Slide2's 0.798. A load at another
orientation or with another distribution, a reversed load, and a line load are not
imported, and the note names them.

Water loads stay **auto**: Slide2's loads are surcharges, and the water table still
supplies the ponded water ([Standing water in the two programs](#standing-water-in-the-two-programs)).

### Weak layers

A Slide2 weak layer is a line with its own material and no thickness, which Slide2's
search follows. XSLOPE has no zero-thickness layer, so each weak layer imports as a zone
of the weak material hanging below the line, 1% of the model's height thick, cut out of
the zones it crosses. The note gives the thickness. A circular search can only graze so
thin a zone; a non-circular search started along it, with
[Generate non-circular surface](preflight.md#generating-a-starting-surface), can follow
it. The factor of safety depends on the thickness and can differ from Slide2's in
either direction:

- On Rocscience's first weak-layer model, a non-circular Spencer search along the
  0.4 m zone gives 0.894, and 0.798 with the zone 2 m thick. Slide2 gives 0.798 by
  Bishop's method for the same material drawn as a 2 m layer, and reports a slightly
  different value for the weak layer line.
- On its landfill model with three liners, Slide2's surface follows the lowest liner,
  with a factor of safety of about 1.31. XSLOPE's circular Spencer search gives 1.37,
  and a non-circular search started along the middle liner slides down that liner's
  steep side, at 0.82.

To use another thickness, move the zone's lower edge on the polygon sheet.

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

### Failure surfaces and methods

Most of Rocscience's tutorial models, and many other Slide2 models, define a *search*
for the critical surface rather than a single surface. A Slide2 search does not come
across, so such a scenario imports with no failure surface and a note that begins
*no failure surface was imported — this scenario defines a SEARCH*. Add a starting
circle or a non-circular surface
([Generating a starting surface](preflight.md#generating-a-starting-surface)), then run
XSLOPE's own search.

The search's limits do come across, as the circles sheet's
[search window](input_template.md#search-window-optional), and a note lists them.
Slide2's slope limits bound where a surface may meet the ground: with one set of
limits, both ends lie between them, and with a second set, one end lies in each. The
end on the toe side is XSLOPE's exit and the end on the crest side its entry, as
Slide2's failure direction says. A grid search's grid of slip centers becomes the
center box. The window bounds XSLOPE's circular search, which refines its own grid
rather than Slide2's, and XSLOPE's non-circular search does not read it.

Slide2's methods fill the main sheet's **LEM method**, which Studio's Run LEM dialog
opens on: the one method when Slide2 runs one that XSLOPE has, and `all` when it runs
several, since the dialog solves one method at a time and leaves its own default in
place for `all`. Slide2's Janbu simplified is XSLOPE's `janbu`, which reports the
simplified factor of safety beside its corrected one. Sarma's method has no XSLOPE
counterpart; a scenario that runs only Sarma's method leaves the cell blank, and the
note says so.

A specified circle imports as a trial circle, with a note suggesting a search for
XSLOPE's own critical surface. A specified non-circular surface imports as drawn; Slide2
records no direction of sliding on it, so XSLOPE infers one from the geometry, and the
note asks you to check it. Slide2's number of slices for the kind of surface imported
fills the main sheet's **Number of slices**.

A tension crack imports at the depth of its deepest point, since XSLOPE's crack has one
depth. A crack Slide2 fills with water imports full; one set to Slide2's "Use Water
Table" fills to the water table's elevation at the crack, and is dry where the water
table is below the crack's base.

### Probabilistic inputs

Slide2's Normal random variables of cohesion, friction angle and unit weight import as
standard deviations in the mat sheet's
[sigma columns](input_template.md#standard-deviations), for XSLOPE's
[reliability analyses](../reliability/taylor.md). XSLOPE samples a Normal variable
without Slide2's relative minimum and maximum, and the note gives them where they cut
the distribution short. Other distributions and other properties, the sampling settings,
correlations between variables, and random seismic, water table or support variables are
not imported, and the notes name them. On Rocscience's probabilistic tutorial model,
Slide2's Monte Carlo analysis of its critical circle gives a reliability index of 1.2
and a probability of failure of 10.2%; XSLOPE's Taylor series method on its own
critical circle gives 1.15 and 12.6% (normal).

### What does not come across

The notes report each of these when a model has it:

- **The search itself**, as above.
- **Supports other than end anchored supports, grouted tiebacks and geosynthetics**,
  and the resistance of RSPile piles.
- **Loads other than constant distributed loads normal to the boundary or vertical.**
- **Anisotropic strengths**, and the parts of Hoek-Brown and SHANSEP strengths described
  under [Strength](#strength).
- **B-bar excess pore pressure, a B-bar rapid drawdown, and pore pressure from a water
  pressure grid**, as described under [Water](#water).
- **Slide2's solved groundwater pore pressures**, which the file does not hold. XSLOPE
  solves its own seepage model instead, as described under
  [Finite element groundwater](#finite-element-groundwater).
- **Sarma's method and non-vertical slices.** XSLOPE cuts vertical slices and has no
  Sarma method, so its factor of safety on the same surface differs.
- **Partial factors.** XSLOPE applies none, so a model set up for a design standard such
  as Eurocode 7 gives an unfactored factor of safety.
- **Sensitivity and back analysis settings, spatial variability, and the probabilistic
  settings named above.** None of these changes the deterministic factor of safety.
  XSLOPE does not model spatial variability.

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
| Generalized Hoek-Brown | `option='hb'`, with the GSI, m<sub>i</sub> and D that give RS2's constants |
| Power curve | `option='pow'`, term for term |
| Drucker-Prager | `option='mc'`, approximately, as described under Strength below |
| Unsaturated φ<sup>b</sup>, where RS2's unsaturated option is on | `phi_b`, with `s_cap` left blank |
| Piezometric line, on the materials that use it | Piezometric line, with `u = piezo` on those materials; Type `piezo` or `phreatic` from RS2's setting |
| r<sub>u</sub>, per material | `u = ru`, with the same value |
| A finite element groundwater analysis, steady or transient | XSLOPE's own seepage model, with `u = seep`, see [Water and loads](#water-and-loads) |
| Ponded-water loads, on a piezometric line or given as a total head | Distributed loads, see [Water and loads](#water-and-loads) |
| Normal and vertical distributed loads | Distributed loads with the same Direction |
| Line loads | Line loads (lloads), where RS2's solved forces confirm the direction |
| Horizontal and vertical seismic coefficients | k and k<sub>v</sub> |
| Gravity field stress with a horizontal-to-vertical ratio K | The main sheet's **K0** |
| Whether the SSR also reduces the tensile strength | The main sheet's **Tension SRF** |
| SSR search and exclusion areas | SSR zones on the polygon sheet, see [Failure surfaces and SSR settings](#failure-surfaces-and-ssr-settings) |
| Joint boundaries and joint networks | Rows of the joints sheet, see [Joints](#joints) |
| Geotextile liners, with their interface joints, and fully bonded bolts | Rows of the reinforce sheet, see [Liners and bolts](#liners-and-bolts) |
| How RS2 restrains the model's sides | The main sheet's **Side BC**, `fixed` or `rollers` |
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
| Pore pressure or total head grid | `u = seep`, on the pore pressure RS2 solved from the grid, see below |
| Finite element groundwater analysis, steady or transient | `u = seep`, on XSLOPE's own seepage model set up from RS2's, see below |

XSLOPE carries one piezometric line; when materials use several, the first is imported
and the notes say so. RS2 can reduce the pressure below the line by cos²θ for each
material; the line imports as Type `phreatic` when every material on it does, and as
Type `piezo`, γ<sub>w</sub> times the vertical depth, otherwise, with a note when the
materials disagree.

**Pore pressure grids.** RS2 interpolates a pore pressure or total head grid onto its
mesh and solves with the nodal pore pressure it gets, and a solved file holds that
field. The import takes it on RS2's own mesh, with `u = seep` on the materials that use
the grid, and XSLOPE interpolates within RS2's elements. In Python, `import_fez` writes
the field beside the input file as `<name>_mesh.json` and `<name>_seep.csv`, which XSLOPE
reads it from; keep the three files together. A finite element run uses RS2's mesh, since
the field belongs to it. A file that holds no solved field imports the grid's materials
dry, with a warning.

**Finite element groundwater.** RS2 solves its own groundwater analysis, and its file
holds the analysis's inputs but not its solved pore pressures. The import sets up
XSLOPE's seepage model from those inputs, and the materials that take their pore
pressure from the analysis get `u = seep`:

| RS2 | XSLOPE |
|---|---|
| Total head on boundary nodes | A head boundary on the [seep bc](input_template.md#worksheet-seep-bc) sheet, drawn along the model's boundary over the nodes that carry it; a head on a single node is a head at that one point, which the mesh holds at one node, as RS2 does |
| Total head on nodes of a zone edge inside the model, such as a drain's top | A head boundary drawn along that edge |
| A total head that changes between stages, or follows a time function, in a transient analysis | A head boundary whose value names a time series on the tseep sheet; a reservoir boundary when the function checks node elevation |
| Unknown (P = 0 or Q = 0) on boundary edges, RS2's seepage face | The exit face |
| Saturated conductivity, K2/K1 and K1 angle | k1, k2 and alpha, in the model's length per time unit |
| Coefficient of volume compressibility m<sub>v</sub> | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub> |
| Saturated water content less the residual | S<sub>y</sub> |
| van Genuchten or Gardner conductivity | The same law with the same parameters; a Gardner material's drainage band h<sub>0</sub> comes from its water-content table, or is a named stand-in where it has none |
| A user-defined conductivity table | The XSLOPE law that fits it best, by least squares in log<sub>10</sub> k<sub>r</sub>, over the table up to the model's height |
| The built-in Simple curve | A stand-in: the linear front with k<sub>r0</sub> = 0.1 at h<sub>0</sub> = −1 m (−3.28 ft) |
| Stage times | The tseep sheet: the run lasts to the last stage, saves a frame at each stage, and the stability analysis reads the last stage |

The rest of the boundary is no-flow, as it is in RS2. The model's **Time** unit is RS2's
stage time unit, and the conductivities are converted into it. A steady analysis takes
the boundary conditions of the last stage, the stage the import takes the model from.

The seepage has not been run when the model arrives. In Studio, build a mesh
(six-noded triangles, the default) and run the seepage analysis, then run the stability
analysis; until the seepage has run, the stability run's checks stop it with *takes
pore pressure from a seepage solution (u = seep), but this model carries no mesh*. In
Python, mesh the model and call `run_seepage_analysis`, or `run_transient_seepage` for
a transient model, and stage the field before the stability run.

RS2 builds its Simple unsaturated curve from the soil type and saves no parameters for
it. Rocscience describes only its General soil type, as falling about one order of
magnitude over the first suctions and constant beyond, so the curve imports as a
stand-in, and the note says so. The stand-in matters where much of the flow passes
above the water table, and to how fast a transient model drains; if you know the curve,
enter it on the mat sheet.

A note that begins *THE FACTOR OF SAFETY MAY BE WRONG* names each of these:

- a boundary condition type with no XSLOPE equivalent, such as an infiltration, and a
  nodal condition a later stage adds or removes. That part of the boundary comes
  across as no-flow;
- a condition on a node inside a zone, away from every zone edge, which is not
  imported;
- a seepage face that a later stage removes while no head holds its nodes, or that
  appears only in a later stage. The exit face lasts the whole run, so it can let
  water out where RS2 does not;
- a conductivity model the import does not read, and an RS2 setting it does not read
  (a boundary condition's seepage or pressure limits, an m<sub>v</sub> option) that
  differs from RS2's default.

A seepage face that a later stage removes where a head holds its nodes from then on
changes nothing, since the head takes precedence there, and a plain note says so. A
model whose head boundaries all hold one level, with no seepage face below that
level, is a still water table; XSLOPE's seepage checks refuse a boundary set that
drives no flow, and a note says so.

The warnings begin *THE FACTOR OF SAFETY WILL BE WRONG*, because missing pore pressure
makes the factor of safety too high: run the seepage in XSLOPE or set a piezometric
line before solving. The r<sub>u</sub> note asks you to check that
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
A ponded-water load priced from a grid is not imported, and the note names it.

In a model with a finite element groundwater analysis, **Water loads** is `auto`, and
XSLOPE derives the water standing over each head boundary drawn along a stretch of the
ground surface, from its head or its time series at the stability time. A head held at
a single node, or a boundary that meets the ground at one point, puts no water on the
slope. The part of a ponded-water load that lies over such a stretch is not carried,
and a note names it; where RS2 gives that part a water level other than the
boundary's, its own total head or the height of its piezometric line, a note gives
both, and the derived water stands at the boundary's level, the one the seepage is
solved with. The rest of a load imports as before. A part given its own total head or
piezometric line becomes a distributed load, and a part of a triangular load keeps the
magnitudes of its own stretch of the load. A staged load keeps its note for the part
that is kept. A part priced from RS2's computed pore pressure takes the head of the
boundary under it, such as a head boundary on a model side below the ground surface,
read at the stability time; on the seepage face it carries nothing, since the computed
pressure is zero there, and on no head boundary and no seepage face it is not imported,
with a loud note, since RS2 would load it where the boundary is under water.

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

RS2 lists each restrained node of its mesh. Where every node on the model's two sides is
held in both directions, as in most of RS2's slope models, the main sheet's **Side BC**
is set to `fixed`; where every one is held horizontally only, to `rollers`. Any other
pattern leaves the cell blank, which is rollers, with a note. This also matters only
for a finite element run.

### Strength

**Cohesion that changes with depth.** On a material with φ = 0, RS2's cohesion that
changes with depth below a datum is XSLOPE's `cp` option, with r_elev at the datum. The
note reads, for example, *imported as option cp with c = 200 at r_elev = 30 and c/p =
15 per unit depth*. Above r_elev XSLOPE holds the strength at c, and the notes say when
part of the material lies above the datum. They also report a cohesion cutoff the
material reaches, which XSLOPE does not have. With φ above zero, or with a datum
measured radially, the cohesion imports as a constant c, with a note.

**Generalized Hoek-Brown.** RS2 states the rock mass by σ<sub>ci</sub> and the
constants m<sub>b</sub>, s and a; XSLOPE's `hb` option takes σ<sub>ci</sub>, GSI,
m<sub>i</sub> and D. The import finds the GSI, m<sub>i</sub> and D that give RS2's
constants and checks that they give them back. A residual envelope below the peak is
not carried, with a note.

**Power curve.** RS2's power curve, τ = a(σ<sub>n</sub> + d)<sup>b</sup> + c, is
XSLOPE's `pow` option term for term.

**Drucker-Prager.** XSLOPE has no Drucker-Prager strength. RS2 states the cone by a
cohesion term K<sub>c</sub> and a slope; the import takes the Mohr-Coulomb strength the
cone equals in plane strain when the material flows at constant volume, φ = arcsin of
the slope and c = K<sub>c</sub> / cos φ, with a note that the two differ elsewhere. On
Rocscience's Drucker-Prager models this is the Mohr-Coulomb strength of the companion
model each one ships with.

**A discrete function.** A file that names a discrete-function strength without its
points imports as Mohr-Coulomb with the placeholder c and φ the file lists, and a note
asks you to set the strength.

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
strength reduction runs with RS2's settings. RS2's own search settings, its initial and
final factor, step and tolerance, are listed in a note and are not carried. RS2 finds the
factor automatically, starting from the initial factor as an estimate and not bounded by
the final one, so neither is the bracket of the main sheet's **SSRM F min** and
**SSRM F max**, which are left blank.

**SSR search and exclusion areas.** RS2 can confine its strength reduction to a search
area, or keep it out of an exclusion area. Either way, RS2 holds the elements it may not
weaken linear elastic: they neither weaken nor yield. Each area imports as an
[SSR zone](input_template.md#ssr-zones) on the polygon sheet that does the same. An
exclusion area becomes an `ssr elastic` zone of the same outline. A search area becomes
an `ssr reduce` zone of its outline, and the rest of the model becomes `ssr elastic`
zones, cut into parts without holes where the search area lies inside the model. The
zones govern XSLOPE's shear strength reduction only; the limit equilibrium methods
ignore them.

### Joints

RS2 draws a joint either as a boundary or as a joint network, a set of traces it
generates from a spacing and a dip. Both import on the
[joints](input_template.md#worksheet-joints) sheet
([Joints and Interface Elements](../fem/joints.md)), one row per straight segment: each
segment of a joint boundary, and each network trace as RS2 generated it and clipped it to
the model. Each row takes its joint property's cohesion, friction angle, tensile strength
(as t_cut), normal and shear stiffness, and dilation angle. A residual cohesion or
friction angle below the peak is carried; a residual equal to the peak is left blank,
which the sheet reads as no drop. A joint RS2 leaves out of its strength reduction gets
**Jred** = no. In a model in MPa, stresses and stiffnesses are multiplied by 1000.

Joint boundaries also divide the model into zones. A joint model often closes off the
air above a stack of blocks with its joint boundaries, and RS2 gives that region no
material. The import cuts the model along joint boundaries too, leaves out regions with
no material, and joins the blocks of one material back into one zone, since a joint is a
line on the joints sheet rather than a zone boundary. A joint segment that runs along the
model's outline, or through a region with no material, has material on one side only and
is left out, with a note.

Two things do not come across, each with a note: a joint law other than Mohr-Coulomb
slip, which imports with its peak c and φ, and a drop in a joint's tensile strength
once it opens, since the sheet keeps the peak. XSLOPE's limit equilibrium methods do
not read joints; only its finite element analysis does.

### Liners and bolts

A geotextile liner imports on the
[reinforce sheet](input_template.md#worksheet-reinforce) as Type `geosynthetic`, one
row for each straight run of the liner:

| RS2 | Reinforce sheet |
|---|---|
| Tensile strength | **Tmax** |
| Residual tensile strength, where lower | **Tres** (blank where it equals the peak: no drop) |
| Axial stiffness EA | **E** = EA, with **Area** = 1 |
| Interface joints on the liner | **Joint** = yes, with their normal and shear stiffness as **kn** and **ks** |
| The interface's cohesion and friction angle | **Adhesion** and **Delta**, which also give the limit equilibrium methods their pullout |

The liner imports with **Dir** axial and **Appl** passive, no anchorage at either end,
and no spacing: an RS2 liner carries force along itself, per unit width.

A fully bonded bolt imports approximately as Type `nail`, axial and passive. **Tmax**
is the bar's yield force, its yield stress times its area, which equals the capacity
RS2 states; **E** and **Area** are the bar's; **Spacing** is RS2's out-of-plane
spacing; and **Lp1** and **Lp2** are 0, since a fully bonded bolt cannot pull out. The
spacing is read from a part of the file RS2 does not label, so the note asks you to
check it.

### What does not come across

- **Liners other than geotextiles** (beams, cables and composite liners), and bolts
  other than fully bonded ones. Until you enter them by hand, the factor of safety will
  be lower than RS2's.
- **RS2's solved groundwater pore pressures**, which the file does not hold. XSLOPE
  solves its own seepage model instead, as described above. Groundwater boundary
  conditions with no XSLOPE equivalent, and ponded-water loads priced from a grid, do
  not come across.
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
| Begins *THE FACTOR OF SAFETY WILL BE WRONG* or *MAY BE WRONG* | A water source did not cross, or crossed only in part: pore pressure was set to zero, it crossed only as a water table, or part of a groundwater boundary came across as no-flow. Check the water before solving |
| Begins *no failure surface was imported* | Add circles or a non-circular surface before a limit equilibrium run |
| Says something was *NOT imported* | Supports, loads, joints or analysis settings to add by hand if the analysis needs them; the note says which way the factor of safety moves without them |
| Says a curve is a *STAND-IN* | The Simple unsaturated curve of RS2 or Slide2, which the file holds no parameters for; the note gives the curve used |
| Says something was imported *APPROXIMATELY* | A Slide2 weak layer, RSPile pile or search window, or an RS2 pore pressure grid, Drucker-Prager strength or bolt, that came across in a simpler form; the note says what differs |
| Says a strength is *NOT the same strength*, or came across with *NO STRENGTH* | Set that material's strength by hand |
| Names the water-load mode, the analysis methods, the SSR settings, the stages or the unit system | Information about the imported model |

- Import replaces the current project. Studio asks to discard unsaved changes first and
  leaves the imported model unsaved, so you can review it and **Save As**.
- Only one piezometric line is imported from either program, two for a Slide2 rapid
  drawdown.
- Studio keeps the material colors of both programs.
- XSLOPE does not export to Slide2 or RS2. The formats it both reads and writes are
  [GeoStudio](geostudio.md) and [DXF](dxf.md).
