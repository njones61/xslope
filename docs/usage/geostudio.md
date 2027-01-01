# GeoStudio (SLOPE/W) Import/Export

XSLOPE reads and writes GeoStudio project files (`.gsz`). A model built in SLOPE/W or
SEEP/W comes into XSLOPE without redrawing, and an XSLOPE model can be handed to a
GeoStudio user. [Tutorial W-2](../tutorials/w02_import.md) follows one import from start to
finish. How closely imported models reproduce GeoStudio's own answers is on the
[GeoStudio verification page](../verification/geostudio.md).

## Importing a GeoStudio model

### In Studio

**File → Import GeoStudio (SLOPE/W)…**, choose the `.gsz`, and pick an analysis. The
model opens unsaved, with a list of notes on anything that did not come across exactly;
each note is also written to the Log pane, beginning `GeoStudio import note:`. Read the
notes, fill any gaps, then **Save As**.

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

A `.gsz` usually holds several analyses of one geometry. GeoStudio assigns materials to
regions separately in each analysis, so two analyses of the same slope can have different
soils. The import brings in one analysis, the one you choose. A three-dimensional analysis
cannot be imported.

### What comes across

| GeoStudio | XSLOPE |
|---|---|
| Regions, and the material each analysis gives them | Material zones and `mat_id` |
| Floating regions (a lens, an opening) | Zones of their own; an empty one is an opening |
| Materials | See [Materials](#materials) |
| Piezometric surface | Piezometric line, see [Water and pore pressure](#water-and-pore-pressure) |
| Ru | `u = ru`, per material |
| Pore pressure from a SEEP/W analysis | The `seep` option, see [below](#pore-pressure-from-a-seepw-analysis) |
| A SEEP/W analysis itself | XSLOPE's seepage model, see [SEEP/W's seepage model](#seepw-model) |
| Pore pressure from a spatial function | The `seep` option, see [below](#pore-pressure-from-a-spatial-function) |
| Staged rapid drawdown | XSLOPE's rapid drawdown, see [below](#staged-rapid-drawdown) |
| Surcharges | Distributed loads |
| Point loads | Line loads |
| Reinforcement and piles | Reinforcement lines and pile rows, see [Reinforcement](#reinforcement) |
| Tension crack line | Tension crack depth and water |
| Seismic coefficients | `k_seismic`, `k_vertical` |
| Analysis method and number of slices | The main sheet's **LEM method** and **Number of slices** |
| SLOPE/W's critical surface, if the file was solved | A trial circle or a non-circular surface, see [The failure surface](#the-failure-surface) |
| SLOPE/W's search limits | The search window, see [below](#the-search-window) |
| Unit weight of water | `gamma_water` |
| Material colors | Zone colors in Studio |

### Materials

| SLOPE/W | XSLOPE |
|---|---|
| Mohr-Coulomb | `mc` |
| Undrained (φ = 0) | `mc` with c = S<sub>u</sub>, φ = 0 |
| SHANSEP with a constant ratio | [`ratio`](../lem/overview.md#undrained-strength-ratio), c = 0 |
| S=f(depth) | [`cp`](../lem/overview.md), measured from the top of the layer |
| Spatial Mohr-Coulomb, cohesion linear in elevation, φ = 0 | `cp` |
| Hoek-Brown (σ<sub>ci</sub>, m<sub>i</sub>, GSI, D) | [`hb`](../lem/overview.md#hoek-brown-strength), the same four values |
| Shear-normal function on a Hoek-Brown envelope | `hb`, with D = 0 and the other three fitted |
| Any other shear-normal function | [`pow`](../lem/overview.md), fitted to the function's points |
| Bedrock, High Strength | `elastic`: impenetrable, keeps its unit weight |
| Unsaturated friction angle φ<sup>b</sup>, and the suction cap | `phi_b` and `s_cap` |
| Unit weight above the water table | `gamma` above, `gamma_sat` below |

Some SLOPE/W models have no XSLOPE match. These import as follows, and the notes name
each material:

- **SHANSEP with a ratio varying with OCR:** the lowest ratio, so XSLOPE's strength is at
  or below SLOPE/W's.
- **SHANSEP read from a curve, Hoek-Brown given as m<sub>b</sub> and s, Anisotropic
  strength, Compound strength:** no strength. Set one that suits the slip surface.
- **S=f(depth) on a layer whose top is not level:** depth is measured from the highest
  point of the top, so XSLOPE's strength is higher than SLOPE/W's where the top is lower.
- **Spatial Mohr-Coulomb of any other form:** the lowest cohesion and friction angle, and
  the average unit weight.
- **An anisotropy function on the strength:** the unscaled strength.
- **S=f(datum) and any other model:** the cohesion and friction angle the file carries,
  which is not the same strength.
- **Suction strength from the water-content function:** none, so XSLOPE's factor of safety
  is lower. A φ<sup>b</sup> can be entered by hand.
- **Pore-air pressure:** taken as zero.
- **Unit weight from the water content:** the unit weight throughout.
- **B-bar:** not imported. XSLOPE counts a new fill's weight in σ′<sub>v</sub>, so a SHANSEP
  strength under it is higher than SLOPE/W's.

### Water and pore pressure

A piezometric surface imports as XSLOPE's piezometric line. Where the analysis switches on
SLOPE/W's phreatic correction, the line's Type is `phreatic`.

**A line that stops short of the model.** SLOPE/W applies no pore pressure past the ends
of a piezometric line; XSLOPE refuses a slice there. The line imports as drawn, and the
notes say which end is short. Extend it to the model's edge as the water continues: along
the ground where it ends on the ground, level where it ends above the ground over a pool.

**A different surface for some materials.** XSLOPE has one piezometric line, so every
material reads the analysis's first surface. The notes name each material that SLOPE/W
gives another surface.

**Ru** imports with each material's value. SLOPE/W counts surcharges in the weight that ru
multiplies, and XSLOPE does not; the notes say so when a model has both.

**Ponded water.** GeoStudio has no ponded-water object; SLOPE/W loads the slope from the
water surface itself. The import does the same: **Water loads** is set to `auto` on the
main sheet, and XSLOPE derives the reservoir from the piezometric line when it solves
(see [Automatic water loads](../lem/overview.md#automatic-water-loads)). Do not add the reservoir
to the dloads sheet as well; that counts it twice.

### Pore pressure from a SEEP/W analysis

A SLOPE/W analysis can take its pore pressure from a SEEP/W analysis.

- **A file saved solved** carries SEEP/W's pore pressures. They import on SEEP/W's own
  mesh, every material takes the `seep` option, and nothing needs to be solved again. The
  same holds where the pore pressure comes from SIGMA/W.
- **A file saved unsolved** holds no pore pressures. Build a mesh and run the seepage
  analysis (below) before the stability analysis.

**Ponded water.** Where SEEP/W's head boundaries come across, **Water loads** is `auto`
and the reservoir comes from those boundaries. Where none come across, the reservoir is
worked out from the pore pressure at the ground and written as a water load, with
**Water loads** set to `manual`. Keep it on `manual`, or the model has no reservoir.

!!! warning "Importing a transient analysis"
    SLOPE/W solves the slope at every saved step of a transient SEEP/W run, and the factor
    of safety can change a lot from step to step. An XSLOPE model is one instant, so the
    import takes the step with SLOPE/W's lowest factor of safety. The notes list every
    step with its factor of safety; `step='NNN'` takes another.

### SEEP/W's seepage model {#seepw-model}

Importing a SEEP/W analysis, or a SLOPE/W analysis that reads one, also brings SEEP/W's
seepage problem across as XSLOPE's seepage model, so it can be solved in XSLOPE, or
changed and solved again.

| SEEP/W | XSLOPE |
|---|---|
| Total head | A head boundary; a function of time becomes a series on the [tseep](input_template.md#worksheet-tseep) sheet |
| Total head, with a potential seepage face above the water | A `reservoir` boundary |
| Pressure head at a point or along a level line | A head boundary |
| Potential seepage face | An exit face |
| Unit flux | A flux boundary; an infiltration line SEEP/W reviews is also an exit face |
| Saturated conductivity and anisotropy | k1, k2 and alpha |
| Conductivity function | The XSLOPE unsaturated law that fits it best; the notes give the fit |
| m<sub>v</sub>; saturated less residual water content | S<sub>s</sub> = γ<sub>w</sub> m<sub>v</sub>; S<sub>y</sub> |
| Duration and saved times | The tseep sheet |
| A transient analysis started from a steady one | The steady one's boundary values held until time 0 |
| An interface material on a side of a line | A thin zone of that material along that side |
| An impervious barrier | A thin zone of almost no conductivity along the line |

Boundaries go on the [seep bc](input_template.md#worksheet-seep-bc) sheet, and conductivity
and storage on the mat sheet. A thin zone keeps the strength and unit weight of the soil
it lies in. The model's **Time** unit is `sec`, as GeoStudio's.

**Which pore pressure the stability analysis reads.** From a solved file, SEEP/W's own,
until you run the seepage analysis, which replaces it with XSLOPE's. Importing a SEEP/W
analysis on its own brings no strength and no unit weight, which SEEP/W does not use; set
them before a stability analysis.

**Where XSLOPE's answer can differ.** XSLOPE's storage above the water table follows the
fitted conductivity law, not SEEP/W's water-content function. Where water soaks into dry
ground, XSLOPE's slope can wet at a different rate from SEEP/W's. The notes give the fit of
each conductivity function and compare the two storage curves; check them before relying
on a transient run.

These do not come across, and the notes name each; on a file saved unsolved, the note
begins *THE FACTOR OF SAFETY MAY BE WRONG*:

- A pressure head held along a line that is not level.
- Unit-gradient, head-versus-volume, and land-climate boundaries, and a total flux other
  than zero.
- **Starting pore pressures that are not a steady state.** XSLOPE starts a transient run
  from steady seepage under the boundary values at time 0. SEEP/W's suction cap above a
  starting water table therefore does not come across: XSLOPE's slope starts drier and
  wets more slowly, so while rain soaks in, its factor of safety can come out higher than
  SEEP/W's. A small inflow on the ground surface at time 0 gives a wetter start (see
  [Initial conditions](../seep/transient.md#initial-conditions)).
- Heat, air, and solute transfer. One-dimensional, plan-view, axisymmetric, and
  three-dimensional analyses are refused.

### Pore pressure from a spatial function

SLOPE/W can interpolate pore pressure from pressure heads given at points. This imports as
the `seep` option, on SLOPE/W's own interpolation mesh where the file holds it, and
otherwise triangulated through the points, which can differ from SLOPE/W between them. A
slice base outside the points gets no pore pressure, and the notes say where the points
do not cover the model. Water above the ground is loaded as for a SEEP/W field.

### Staged rapid drawdown {#staged-rapid-drawdown}

SLOPE/W's staged rapid drawdown is the same method as XSLOPE's
[rapid drawdown](../lem/rapid.md), and it imports whole:

| SLOPE/W | XSLOPE |
|---|---|
| The higher piezometric surface, before drawdown | Piezometric line 1 |
| The lower surface, after drawdown | Piezometric line 2 |
| Drawdown strengths c<sub>R</sub> and φ<sub>R</sub> | d and ψ, converted as SLOPE/W does (see [When the lab reports an R envelope](../lem/rapid.md#r-envelope)) |
| A soil with no drawdown strengths | A free-draining material |

Run the imported model as a rapid drawdown: in Studio, **Run → Run LEM…** with Rapid
drawdown ticked; in Python, `rapid=True`. Run as an ordinary analysis, it is the slope
before drawdown. The notes report anything that is not simply two surfaces, one above the
other, and a soil whose c<sub>R</sub> or φ<sub>R</sub> is zero, which XSLOPE reads as blank.

### Loads

A SLOPE/W surcharge is a wedge of fill whose pressure is its unit weight. It imports as a
distributed load that varies with the depth of fill, vertical or normal to the ground as
in SLOPE/W. A point load imports as a line load with the same direction; one of zero is
skipped and a negative one is not imported, with a note.

### Method and number of slices

| SLOPE/W | XSLOPE LEM method |
|---|---|
| Morgenstern-Price | `mprice` (half-sine interslice function) |
| Spencer | `spencer` |
| Bishop | `bishop` |
| Janbu | `janbu` |
| Ordinary | `oms` |
| Corps of Engineers #2 | `corps` |
| Lowe-Karafiath | `lowe` |

The number of slices comes across too (30 where the file states none). SLOPE/W's Janbu is
the value before Janbu's correction factor f<sub>o</sub>; XSLOPE's `janbu` applies it, so
it comes out higher (`FS_base` in Python is SLOPE/W's value, see
[Janbu's method](../lem/janbu.md)). A Morgenstern-Price interslice function other than
the half-sine is named in the notes. A finite element stress method has no XSLOPE
equivalent, so the LEM method is left blank.

### Tension cracks

A tension crack line imports as the crack depth, with the percent filled with water. A
crack line whose depth varies imports at its deepest, with a note. A crack the analysis has
switched off is not imported. A crack defined by an angle cannot be written as a depth, so
it is not imported; set a crack depth by hand.

### Reinforcement

GeoStudio gives nails, anchors and tiebacks no direction: their force acts along the bar,
and they import that way (`dir='axial'`). Everything is divided by the out-of-plane
spacing, to XSLOPE's per-unit-width values.

| GeoStudio | XSLOPE |
|---|---|
| No type given | An anchor, GeoStudio's default |
| F of S Dependent: No / Yes | `appl='active'` / `appl='passive'` |
| Geosynthetic load orientation 0 / 1 | Along the geosynthetic / along the slip surface (`dir='tangent'`) |
| Anchor bond length | Pullout only over the bond length |
| Bond diameter | Pullout resistance times the bonded perimeter |
| Pullout from adhesion and friction | The `Adhesion` and `Delta` columns |
| A shear force on an anchor or nail | A second line on the bar, labeled `(shear)` |
| A pile, shear along the slip surface | A `(shear)` line on the pile |
| A pile, shear perpendicular to it | A row on the piles sheet |

A `(shear)` line is a limit-equilibrium load. Delete it before a finite element run, which
would treat it as a second bar. A shear force perpendicular to an anchor or nail is not
imported; add a pile row along the bar by hand. User-defined reinforcement and
manufacturer's add-in products import with the capacities the file gives, which may be
none; re-create them by hand.

### The failure surface

From a solved file, XSLOPE imports SLOPE/W's critical surface, so the two programs can be
compared on the same surface. Run a search afterwards for XSLOPE's own.

- A critical circle imports as one trial circle.
- A circle that SLOPE/W's entry and exit search cuts short below the ground imports as the
  arc between the entry and exit points, as a non-circular surface.
- Any other surface (block, fully specified, optimized, composite) imports as a
  non-circular surface from SLOPE/W's saved slices.

XSLOPE's Bishop and Ordinary methods cannot solve a non-circular surface; the notes say so
when the analysis uses one of them. Where a surface cannot be built, the import falls back
to the most critical circle that can, or to none, and the notes say why.

### The search window

SLOPE/W's search limits become the [search window](../lem/search.md#search-window-limits)
on the circles sheet, so XSLOPE's search looks where SLOPE/W's did:

| SLOPE/W | XSLOPE search window |
|---|---|
| Entry and exit ranges | Entry and exit ranges |
| Grid of centers | The center box |
| Lowest radius line | The maximum tangent depth |
| Slip surface limits | Entry and exit ranges |
| Minimum depth | The minimum slip depth |

The notes name what is approximate (a slanted grid, an inclined radius line) and what has
no counterpart (a block or automatic search).

### What does not come across, and why

The import reports everything it leaves out that could change the answer. Besides the
items above:

- **Weak surfaces.** XSLOPE has none, so its factor of safety is likely higher. A thin zone
  of the weak material along the line is the nearest XSLOPE model.
- **Partial factors.** The strengths and loads import unfactored.
- **A staged pseudo-static analysis.** XSLOPE solves it in one stage, so its factor of
  safety is lower.
- **Sensitivity settings.** The base case imports; XSLOPE's own sweep is **Run →
  Parametric…**.
- **Anything unrecognized** is named in the notes rather than ignored.

## Unit systems

GeoStudio states whether a model is metric or imperial, and the import records it on the
XSLOPE model. Nothing is converted. Where a file does not say, the unit weight of water
decides: about 9.81 is metric, about 62.4 is imperial.

## Exporting to GeoStudio

### In Studio

**File → Export to GeoStudio (SLOPE/W)…** writes the current model to a `.gsz`, with the
LEM method and number of slices **Run LEM** would use.

### In Python

```python
from xslope.geostudio import export_gsz
from xslope.fileio import load_slope_data

slope_data = load_slope_data("my_model.xlsx")
caveats = export_gsz(slope_data, "my_model.gsz")
caveats = export_gsz(slope_data, "my_model_bishop.gsz", method="bishop", num_slices=30)
```

Without `method`, the model's own LEM method is written, or Morgenstern-Price, SLOPE/W's
default, where it names none.

### What is written

The export writes one SLOPE/W analysis. The model must be built from material zones; a
profile-line model is refused.

| XSLOPE | SLOPE/W |
|---|---|
| Material zones and materials | Regions and materials (see [Strength options on export](#strength-options-on-export)) |
| γ<sub>sat</sub> different from γ | Unit weight, and unit weight above the water table |
| φ<sup>b</sup>, `s_cap` | Unsaturated friction angle; the piezometric surface's maximum suction |
| Piezometric line | Piezometric surface |
| `u = ru` | Ru |
| Seepage field | A spatial pore-pressure function (see [Exporting a seepage field](#exporting-a-seepage-field)) |
| Rapid drawdown | Staged rapid drawdown (see [Exporting a rapid drawdown](#exporting-a-rapid-drawdown)) |
| Distributed loads | Surcharges |
| Line loads | Point loads |
| k<sub>h</sub>, k<sub>v</sub> | Seismic coefficients |
| Tension crack | Tension crack line |
| Reinforcement lines | Reinforcement, force applied where the slip surface crosses it |
| Piles with a given H | Piles |
| Standard deviations | A probabilistic analysis |
| Failure surface or search window | Slip surface or search (see [The slip surface on export](#the-slip-surface-on-export)) |

The export returns notes on anything that does not cross exactly; Studio shows them. Some
of them:

- **Water.** SLOPE/W reads one pore-pressure source per analysis: a seepage field before a
  piezometric line, and a piezometric line before ru.
- **Ponded water** is not written. GeoStudio derives it from the piezometric surface or the
  spatial function. Do not add it in GeoStudio as a surcharge; that counts it twice.
- **Reinforcement.** A tieback is written as an anchor. A pile whose force XSLOPE computes
  (H blank) is not written.

### The slip surface on export

- A **non-circular** surface is written as SLOPE/W's fully specified slip surface.
- A **circular** model with a search window is written as SLOPE/W's search over the same
  limits.
- A **circular** model without a search window is written as its first circle.

### Strength options on export

| XSLOPE | GeoStudio |
|---|---|
| `mc` | Mohr-Coulomb |
| `elastic` | Bedrock |
| `ratio` | SHANSEP with a constant ratio (c is not written) |
| `cp` | Spatial Mohr-Coulomb, cohesion a function of elevation |
| `hb` | Hoek-Brown |
| `pow` | Mohr-Coulomb with the material's c and φ, which is not the same strength |

### Exporting a rapid drawdown

A model with both piezometric lines and d and ψ on a Mohr-Coulomb material is written as
SLOPE/W's staged rapid drawdown. To solve it in GeoStudio as an ordinary analysis, turn
rapid drawdown off there. Distributed loads after drawdown (`dloads (2)`) are not written.

### Exporting a seepage field

A seepage field is written as a spatial pore-pressure function, one point per node of
XSLOPE's mesh, so SLOPE/W solves the slope on the same pore pressures. The seepage problem
itself (mesh, conductivity, boundaries) is not written, so the field cannot be solved again
in GeoStudio. GeoStudio applies the function to every material in the analysis. This export
has not been tested in a GeoStudio installation; check an exported model carefully the
first time you open it in GeoStudio.

## Notes and limitations

- The import reads SLOPE/W and two-dimensional SEEP/W analyses. The export writes SLOPE/W
  only.
- Import replaces the current project. In Studio you are asked about unsaved changes
  first, as when opening a file, and the imported model opens unsaved.
- No extra package is needed: a `.gsz` is a ZIP of XML and a binary mesh, both read with
  the standard library.
