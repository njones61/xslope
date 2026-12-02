# XSLOPE Input Template

## Overview

The XSLOPE input template is the primary means of defining slope stability problems in xslope. It is an Excel workbook that contains all necessary information about the slope geometry, material properties, loading conditions, boundary conditions, and analysis parameters. The template is designed to support three main types of analysis:

- **Limit Equilibrium Method (LEM)**: Classical slope stability analysis using methods like Bishop, Spencer, Janbu, and others
- **Seepage Analysis**: Finite element groundwater flow analysis for steady-state and transient conditions
- **Finite Element Method (FEM)**: Stress-deformation analysis including the Shear Strength Reduction Method (SSRM)

The template uses a structured format with multiple worksheets (tabs), each dedicated to a specific aspect of the problem definition. This organization makes it easy to prepare complex slope stability analyses while maintaining clarity and avoiding errors.

Once analyses have been run, a project is more than this workbook: meshes and solutions
are written to sidecar files named after it. See
[Project Packaging](packaging.md) for what the full set is and how to move it as one
file.

## Download

A template for the Excel file can be downloaded here:

[input_template.xlsx](../inputs/input_template.xlsx)

The input file can be modified using any spreadsheet software such as Microsoft Excel, LibreOffice Calc, or Google Sheets.

## Loading the Template

The template is loaded into xslope using the `load_slope_data()` function from the `fileio` module:

```python
from xslope.fileio import load_slope_data

# Load the input template
slope_data = load_slope_data("path/to/your/input_template.xlsx")
```

This function reads all worksheets, validates the data, and returns a dictionary containing all parsed information. The resulting `slope_data` dictionary is then used by various xslope modules for analysis.

Loading checks that the file is well formed, not that it is complete — a
half-built model must always open. Whether a model carries everything the analysis
you are about to run actually needs is checked separately, when the run starts; see
[Preflight Input Checks](preflight.md).

## Template Structure

The template consists of 14 worksheets, each serving a specific purpose. Different worksheets are used by different analysis types: Limit Equilibrium Method (LEM), seepage analysis (SEEP), and Finite Element Method (FEM).

| Sheet Name | Description | LEM | SEEP | FEM |
|------------|-------------|:---:|:----:|:---:|
| [**main**](#worksheet-main) | Global parameters and instructions | X   | X    | X   |
| [**mat**](#worksheet-mat) | Material properties including strength, permeability, and stiffness | X   | X    | X   |
| [**profile**](#worksheet-profile) | XY coordinates of profile lines defining slope geometry | X   | X    | X   |
| [**polygon**](#worksheet-polygon) | Material zones defined as closed polygons (alternative to **profile**) | X   | X    | X   |
| [**piezo**](#worksheet-piezo) | Piezometric lines for pore pressure calculations | X   |      | X   |
| [**circles**](#worksheet-circles) | Circular failure surface definitions | X   |      |     |
| [**non-circ**](#worksheet-non-circ) | Non-circular failure surface coordinates | X   |      |     |
| [**dloads**](#worksheet-dloads) | Distributed surface loads | X   |      | X   |
| [**reinforce**](#worksheet-reinforce) | Soil reinforcement elements (anchors, nails, geosynthetics) | X   |      | X   |
| [**joints**](#worksheet-joints) | Slip surfaces with no reinforcement in them (rock joints, block contacts) |     |      | X   |
| [**piles**](#worksheet-piles) | Pile and concrete pier support elements | X   |      | X   |
| [**lloads**](#worksheet-lloads) | Line loads (concentrated forces on the ground surface) | X   |      |     |
| [**seep bc**](#worksheet-seep-bc) | Seepage analysis boundary conditions |     | X    |     |
| [**tseep**](#worksheet-tseep) | Transient seepage time series and run controls |     | X    |     |

The following sections describe each worksheet in detail, including the data structure and how it is used in analysis.

To check your geometry visually before running an analysis, open the file in [XSLOPE Studio](../studio/index.md) or
call `plot_inputs()` from Python — both draw the profile lines, material zones, piezometric lines, loads,
reinforcement, and boundary conditions to scale.

---

## Worksheet: main

![sheet_main.png](images/sheet_main.png)

The **main** worksheet provides global parameters that apply to all analyses and serves as the instruction page for the template. This tab contains:

- **Template version**: Tracks the template format for compatibility. The current version is **28**. xslope rejects a file whose version is newer than the installed version supports, so an older install cannot misread a newer template — and older files load unchanged, with anything a previous template lacked simply staying at its default.
- **Units** (`SI` or `Imperial`): declares the unit system for the model. Selecting a system fixes the unit weight of water to its standard value (**9.81 kN/m³** for SI, **62.4 pcf** for Imperial) and records the system with the model. XSLOPE is unit-agnostic and never converts your numbers — the declaration simply keeps the model's units explicit and self-consistent (SI = m, kPa, kN/m³; Imperial = ft, psf, pcf). If you leave this blank, xslope **infers** the system from the unit weight of water you enter (≈9.81 → SI, ≈62.4 → Imperial).
- **Time** (`sec`, `min`, `hr`, `day`, or `yr`): declares the time unit for every time-bearing quantity — hydraulic conductivity (length/time), specified flux, and the transient-seepage series and durations on the **tseep** sheet. Because xslope never converts, this one declared time unit governs them all together. Unlike the unit system, the time unit is **never inferred or guessed** (a wrong time label is worse than none), so it applies only when you set it here. Leave it blank for a static model with no time-bearing inputs; the **tseep** sheet requires it to be set.
- **Unit weight of water** (γw) — **[F/L³]**: used in pore pressure calculations. When you select a unit system, this cell is auto-filled with the canonical value, but you may **override** it — a value you type takes precedence (e.g. ≈10.05 kN/m³ or 64 pcf for seawater), and xslope warns at load time if your value differs from the canonical one by more than about 2%. With the Units selector blank, the value you enter here is what determines the inferred system.
- **Tension crack parameters**: Depth **[L]** and water-surface elevation **[L]** within tension cracks at the top of the failure surface
- **Horizontal seismic coefficient** (kh) — **[–]**: the horizontal seismic acceleration, as a fraction of gravity, for a pseudo-static analysis. The limit-equilibrium engine takes its magnitude and applies it toward the toe of each failure surface. The finite element engine reads its sign as the direction: positive pushes toward +x, negative toward −x.
- **Vertical seismic coefficient** (kv) — **[–]**: the vertical seismic acceleration, as a fraction of gravity. It is signed in both engines: positive acts downward and adds k<sub>v</sub>·W to the weight, negative acts upward and takes it away. Each run applies it in the direction entered, so checking both directions, as Eurocode 8 asks, takes two runs. Its effect depends on the soil: on a frictional slope an upward k<sub>v</sub> lowers the factor of safety, and on a cohesive one a downward k<sub>v</sub> does. Blank or 0 means none. A yield coefficient search holds k<sub>v</sub> at the ratio k<sub>v</sub>/k<sub>h</sub> of the two values entered here.

**Dimensional notation.** The field descriptions on this page tag each quantity with its dimensions in
brackets, built from three base dimensions — **[L]** length, **[F]** force, **[t]** time — plus the derived
forms the page uses: stress **[F/L²]**, unit weight **[F/L³]**, strength gradient **[F/L²/L]** (stress per
unit change in depth — dimensionally the same as [F/L³], written this way because it means something
different), hydraulic conductivity and flux **[L/t]**, specific storage **[1/L]**, moment **[F·L]**,
angle **[deg]**, and dimensionless **[–]**. XSLOPE never
converts, so a bracket means the same in either system; under a declaration it resolves to concrete units —
SI with **Time = day** gives [L] = m, [F/L²] = kPa, [F/L³] = kN/m³, [L/t] = m/day, while Imperial gives ft,
psf, pcf, ft/day.

### Run options

The cells below the seismic coefficients record **how this model is meant to be
analyzed**, so the analysis travels with the file instead of living only in a dialog.
Every one of them is optional, and **blank always means unspecified** — the solver or
the Studio dialog uses its own default. A choice you make in a Studio dialog takes
precedence over the value in the file while that file stays open; opening a file starts
the dialogs again from the values it declares.

- **LEM method** (`oms`, `janbu`, `bishop`, `corps`, `lowe`, `spencer`, `mprice`, or `all`) — **[–]**: the limit-equilibrium method this model is built for. `all` means "run every method" and is used by the batch drivers; the Studio run dialog, which solves one method at a time, leaves its own default in place for it. An unrecognized value is an error at load time, never a silent fallback to some other method.
- **Number of slices** — **[–]**: the slice count for limit-equilibrium runs. Minimum 2; blank uses the solver default.
- **K0 initial stress (FEM)** — **[–]**: at-rest lateral earth pressure coefficient for the FEM's **initial stress state**. Blank starts from zero stress and switches gravity on in one step, so the initial lateral stress is whatever elasticity produces — σ<sub>h</sub> = ν/(1−ν)·σ<sub>v</sub>, about 0.43·σ<sub>v</sub> at ν = 0.3, a number set by the stiffness rather than by the soil. Enter a value and the initial stress is built from the overburden instead, σ<sub>h</sub> = K0·σ<sub>v</sub> both in-plane and out-of-plane, and then iterated to equilibrium — in an SSRM run as a separate full-strength step, so that establishing the in-situ state is not charged to the strength reduction. Normally consolidated sand sits near Jaky's 1 − sin φ′; compacted fills and overconsolidated clays run at 1.0 and above. Set **1.0** to reproduce an RS2 result, whose models are authored with an isotropic K = 1 field stress. The effect is small on a cohesive slope and worth several percent on a reinforced or near-cohesionless one, always in the direction of a higher factor of safety. A value here must be positive; leave the cell blank for the gravity turn-on. See [K0 initial stress](../fem/overview.md#k0-initial-stress) for the formulation, how to choose a value, and the measured sensitivity.
- **Tension SRF (FEM)** (`YES` or `NO`) — **[–]**: whether the tensile-strength cap (`t_cut`) is reduced along with c and tan φ during a strength reduction. `YES` (what the template ships with) makes the factor of safety the factor on the whole strength envelope, shear and tensile. `NO` holds each cap at its authored value through the bisection. The setting changes nothing unless some material, or some line on the [joints](#worksheet-joints) sheet, declares a cutoff **above zero**: a blank `t_cut` leaves the material its envelope's own apex, which strength reduction never moves, and a cutoff of `0` — a soil that carries no tension — is still `0` however it is divided. Studio's Run FEM dialog dims the matching checkbox on both kinds of model.
- **Mesh element type** (`tri3`, `tri6`, `quad4`, `quad8`, or `quad9`) — **[–]**: the element type the Build Mesh dialog opens on. Use quadratic elements (`tri6`, `quad8`, `quad9`) for every stress analysis; linear elements are for seepage only, because in plasticity they lock volumetrically and overestimate the factor of safety.
- **Mesh target size** — **[L]**: the target element size the Build Mesh dialog opens on. Setting it also turns auto-sizing off, because a size in the file is taken as the intended size.
- **1D element size** — **[L]**: the target element size along the model's 1D members — the pile and reinforcement lines — where it should differ from the mesh target size above. Blank means the members follow the mesh target size; a value here must be positive.
- **SSRM F min** / **SSRM F max** — **[–]**: the strength-reduction bracket the SSRM search starts from. F min must be less than F max.
- **Water loads** (`auto` or `manual`) — **[–]**: who supplies the weight of water standing on the slope. With `auto`, the default, XSLOPE derives it from the piezometric line, or from the seepage boundary conditions when the model has a seepage analysis, and draws it on the plots in its own color. The dloads sheets then hold only other loads, such as a surcharge or a footing. With `manual`, you enter the water load on the dloads sheets yourself; use it to reproduce another program's input exactly. See [Automatic water loads](preflight.md#automatic-water-loads).
- **Surface family** (`circular` or `non-circular`) — **[–]**: which failure-surface family a model that defines **both** a circular surface (the [circles](#worksheet-circles) sheet) and a non-circular one (the [non-circ](#worksheet-non-circ) sheet) actually means. Blank — what the template ships, and the normal state — means "whichever family the model defines", which is unambiguous for all but the rare file carrying both; there the circular surface is used and the non-circular one is ignored, and the [model checks](preflight.md) report this. Fill the cell (or answer the **Surface** selector in Studio's Run LEM dialog, which writes your choice here) and that answer travels with the file: the run, the plots and the next session all read the same one. A family named here is only honored when the model actually defines it, so a value left behind by a surface you later deleted can never select a surface that is not there.
- **Side BC** (`rollers` or `fixed`) — **[–]**: how the FEM restrains the left and right truncation boundaries of the model. `rollers` (the default, and what every file that leaves this blank gets) fixes horizontal movement and leaves the face free to settle vertically. `fixed` clamps both directions. Rollers are the usual choice: a truncation boundary is an artificial cut through ground that continues, and the ground on the other side of it does not hold the face up. `fixed` adds shear restraint that ground does not have, and stiffens a domain truncated close to the slope; use it to reproduce a program that fixes its side boundaries. The bottom boundary is fully fixed either way.

These global parameters are accessed throughout the analysis. For example, the unit weight of water is used in 
computing pore pressures from piezometric lines, and the seismic coefficients add horizontal and vertical inertial 
forces to each slice in limit equilibrium calculations. The tension crack parameters allow the simulation of a tension
crack at the top of the slope for cohesive soils to reduce the likelihood that negative normal forces develop along the 
face, which are unconservative in the limit equilibrium method. Filling the crack with water adds an extra level of 
conservatism as this applies a driving force to the failure surface.

The run options are read the same way everywhere: the Studio dialogs open on them, and a
library caller gets them on the loaded `slope_data` (`lem_method`, `num_slices`, `k0`,
`tension_srf`, `element_type`, `target_size`, `ssrm_f_min`, `ssrm_f_max`, `side_bc`) as
`None` wherever the file leaves a cell blank.

The declared **Units** and **Time** selectors are carried through to the display layer as well: they set the unit labels shown on generated plots and a
units-provenance line (for example `# units: SI, time: day`) written at the top of exported seepage and FEM result
files. When nothing is declared, those labels and the provenance line are omitted.

---

## Worksheet: mat

The **mat** worksheet has one row per material, starting in row 11. The number in
the **mat** column is the material ID that the **profile** and **polygon** sheets
refer to. Add rows below the last one for more materials.

The columns fall into three bands, each shown below. A color legend on the sheet
marks each column **LEM only**, **LEM & FEM**, or **FEM only**, and the cells a
material's options don't use are grayed out.

### Shear strength and stiffness

![sheet_mat1.png](images/sheet_mat1.png)

| Column | Units | What it is |
| --- | --- | --- |
| **γ** | F/L³ | Unit weight above the water table |
| **γsat** | F/L³ | Unit weight below the water table. Blank uses γ everywhere |
| **option** | | Strength model: `mc`, `cp`, `ratio`, `pow`, `hb`, or `elastic` (table below) |
| **c**, **φ** | F/L², deg | Cohesion and friction angle |
| **c/p**, **r-elev** | F/L²/L, L | Strength gain per unit depth, and the elevation it starts from (`cp`); with `ratio`, c/p is the strength ratio S<sub>u</sub>/σ′<sub>v</sub> (–) and r-elev is not read |
| **d**, **psi** | F/L², deg | Kc = 1 envelope for [rapid drawdown](../lem/rapid.md) and the [two-stage seismic analysis](../seismic/two_stage.md), read on `mc` materials only |
| **t_cut** | F/L² | Tensile strength cap (FEM only) |
| **E**, **nu** | F/L², – | Young's modulus and Poisson's ratio (FEM only) |
| **u** | | Pore pressure source: `piezo`, `seep`, `ru`, or `none` (blank means `none`) |
| **ru** | – | Pore pressure ratio, read when **u** = `ru` |
| **phi_b**, **s_cap** | deg, F/L² | Strength from suction above the water table, and its cap |
| **pow_a** … **pow_d** | | Power-curve envelope (`pow`) |
| **hb_sci** … **hb_d** | F/L², –, –, – | Hoek-Brown inputs (`hb`) |

**Unit weights.** Enter total unit weights, never buoyant ones. XSLOPE takes the
water off through the pore pressure, so a buoyant weight removes it twice. The
model has one water table, from the seepage solution if there is one and from the
piezometric line otherwise. Below it, a material with a γsat weighs γsat,
whatever its **u** option.

**Strength options.** Each option reads its own columns:

| option | Strength | Columns read |
| --- | --- | --- |
| `mc` | Mohr-Coulomb: τ = c + σ′ tan φ | c, φ |
| `cp` | Undrained strength increasing below an elevation: S<sub>u</sub> = c + c/p × (r-elev − y) | c, c/p, r-elev |
| `ratio` | Undrained strength ratio: S<sub>u</sub> = max(c, c/p × σ′<sub>v</sub>), with c the minimum ([details](../lem/overview.md#undrained-strength-ratio)) | c, c/p |
| `pow` | Power curve: τ = pow_a (σ′ + pow_d)<sup>pow_b</sup> + pow_c | pow_a, pow_b, pow_c, pow_d |
| `hb` | Generalized Hoek-Brown, for rock | hb_sci, hb_gsi, hb_mi, hb_d |
| `elastic` | Can't fail. Search surfaces may run along it but not through it | none |

`mc` with φ = 0 is a constant undrained strength. Enter **hb_sci** in the
model's stress units, not MPa (30 MPa is 30,000 kPa). The
[LEM overview](../lem/overview.md) explains each envelope, including
[Hoek-Brown](../lem/overview.md#hoek-brown-strength).

**Pore pressure (u).** Each material takes its pore pressure from its own **u**, in
the limit equilibrium and the finite element analysis alike:

- `piezo`: from the line on the **piezo** sheet.
- `seep`: from a seepage solution; see
  [Seepage and slope stability](../seep/seep_slope.md).
- `ru`: u = ru × the vertical stress of the soil column. The **ru** column is read
  only on a row whose **u** is `ru`.
- `none`, or a blank cell: no pore pressure. Use it with undrained (total-stress)
  strengths.

The materials of one model may use different sources: a dry fill (`none`) over a
foundation that reads the piezometric line (`piezo`), for example. A row that no
zone of the section uses is not read. Where a material with pore pressure meets one
without, the water presses on the face of the dry material; the
[FEM overview](../fem/overview.md#pore-pressure-options) explains how.

An `elastic` material, such as a wall, a sheet pile or bedrock, reads its own **u** in the
finite element analysis too. It cannot fail, so **u** sets how the water loads it, not its
strength. Use `none` for a sealed wall: it carries no pore pressure, and the water in the soil
beside it presses on its face. Use `seep` or `piezo` for a permeable wall or rock: it carries the
same pore pressure as its neighbors, with no push at its face. Its **phi_b** and **s_cap** are
not read.

Any other entry is rejected when the file loads. A model imported from RS2 gets
its **u** values from RS2's water settings; a pore-pressure grid or a groundwater
solution has no counterpart and arrives as zero pore pressure, flagged in the
import notes.

**Tensile cap (t_cut).** Only the FEM reads it; the LEM uses a
[tension crack](#worksheet-main) instead. `0` means no tension. Blank lets an `mc`
material carry the tension its envelope implies, c / tan φ, and leaves a `cp`
material with no limit at all, which can hold a steep crest together in a
strength reduction and raise the factor of safety. Set it for cohesive soils, and
always when matching an RS2 or Plaxis model. See
[Tensile strength in the SSRM](../fem/solver.md#tensile-strength-in-ssrm).

**Suction (phi_b, s_cap).** A positive **phi_b** adds strength s × tan φ<sup>b</sup>
from the suction s above the water table. Both engines read it, and only for `mc`,
`pow`, and `hb` materials with **u** = `piezo` or `seep`; a `cp` or `ratio`
material states an undrained strength and takes no suction credit. With `piezo`, the suction grows
without limit above the line, so **always set s_cap**. See
[Matric suction](../lem/overview.md#matric-suction-apparent-cohesion-above-the-water-table).

**Stiffness.** The FEM needs E > 0 and 0 < ν < 0.5 for every material.

### Standard deviations

![sheet_mat2.png](images/sheet_mat2.png)

**σ(γ)**, **σ(c)**, **σ(φ)**, **σ(c/p)**, **σ(d)**, and **σ(ψ)** are the standard
deviations used by the reliability analysis, each in the units of its property.
**σ(d)** and **σ(ψ)** are read only in a rapid drawdown analysis, where the
[Taylor series](../reliability/taylor.md) varies an `mc` material's d and ψ by them
along with its c and φ. Without rapid drawdown, d and ψ are not read, and neither
are their standard deviations.

### Seepage

![sheet_mat3.png](images/sheet_mat3.png)

| Column | Units | What it is |
| --- | --- | --- |
| **k1**, **k2** | L/t | Major and minor hydraulic conductivity. Equal values are isotropic |
| **alpha** | deg | Angle of the k1 direction from horizontal, usually 0 |
| **unsat** | | Unsaturated model: `lf`, `vg`, or `gard`, in any case. Blank means `lf`; any other word stops a seepage run |
| **kr0**, **h0** | –, L | Linear-front parameters (`lf`). A transient run also reads h0 for `gard` |
| **a**, **n** | | van Genuchten α and n (`vg`), or the Gardner parameters (`gard`) |
| **l** | – | van Genuchten pore-connectivity exponent. Blank is 0.5 |
| **Ss** | 1/L | Specific storage (transient only) |
| **Sy** | – | Specific yield (transient, unconfined only) |

Leave **Ss** and **Sy** blank for steady-state flow. With a
[**tseep** sheet](#worksheet-tseep), every material needs **Ss**, and **Sy** is
needed when the model has an exit face. The
[seepage overview](../seep/overview.md) defines all of these, with typical
[van Genuchten values](../seep/overview.md#van-genuchten-model) by soil type.

---

## Worksheet: profile

![sheet_profile.png](images/sheet_profile.png)

The **profile** worksheet defines the slope geometry using XY coordinates of profile lines are the primary input for 
all types of analysis (LEM, SEEP, and FEM). 
Each profile line the top of a soil layer or profile and all of the soil below that line and above all of the lower 
profile lines is assumed to consist of the material associated with the profile line. The material id listed for each profile line references one of the materials in the 
material properties table. The material name in row 6 is found by using the material ids in row 5 to look up the 
name in the second column of the materials table.

To illustrate how profile lines can be used to define the geometry of a slope, consider the following slope 
with three 
layers:

![profile_lines.png](images/profile_lines.png)

The profile lines should always be drawn in the order of increasing depth, from top to bottom and the XY coordinates 
defining the line should be listed from left to right. All profile-line coordinates are lengths **[L]**. In the example above, the top profile line has three points, 
the next line has three points, and the last line has two points. Each line should have at least two points. The 
bottom of the slope is defined by the Max Depth parameter **[L]** (an elevation) at the top of the **profile** worksheet. This defines a 
horizontal base to the problem. During a limit equilibrium analysis using an automated search algorithm, the failure 
surface is not allowed to go below this depth. Thus, it can be thought of as a bedrock surface.

A profile-line model needs the bottom elevation in cell B2. A workbook that leaves it blank still opens,
and the model checks stop a run until it is entered.

Each profile line also has an optional **Size** cell — a target finite-element size **[L]** for
the material zone that line builds, used only when a mesh is generated. Leave it blank and the
zone meshes at the global target size; set it and elements inside that zone are driven down to
the value given, growing smoothly back to the global size outside it. Use it to resolve a thin
or critical layer without refining the whole model. It has no effect on a limit-equilibrium run,
which does not mesh.

The template includes tables for 15 profile lines, organized horizontally. However, you can copy additional tables to the right as needed. There is no limit to the number of profile lines that can be defined. Furthermore, each table includes 20 rows of XY coordinates, but you can add as many rows as needed.

During analysis, xslope uses these lines to:

1. Construct the ground surface by finding the highest elevation at each x-coordinate
2. Determine slice geometry when a failure surface is intersected with the profile
3. Assign material properties to slices based on which layer they fall within
4. Build polygons for finite element meshing in seepage or FEM analysis

---

## Worksheet: polygon

The **polygon** worksheet is the alternative to the **profile** worksheet. Each material zone is
drawn as a closed polygon instead of a left-to-right line. Use one sheet or the other for the
geometry, never both.

![sheet_polygon.png](images/sheet_polygon.png)

Polygons suit geometry that stacked profile lines can't draw: dipping or irregular bedrock, a lens
of one soil inside another, a zoned dam, or a section drawn in CAD as closed regions.

Each polygon has its own block, side by side across the sheet:

| Cell | What it is |
| --- | --- |
| **Type** | `material` (blank means this), `ssr reduce`, `ssr hold`, `ssr elastic`, `refine`, or `joints`. Only `material` is soil; the others are described below |
| **Mat ID** | The material, from the **mat** sheet. The name below it fills in automatically. Grayed out unless Type is `material` |
| **Size** | Optional target mesh element size **[L]** inside the polygon. Blank uses the global size |
| **x, y** | Vertices **[L]**, one per row, at least three |

- List the vertices clockwise or counterclockwise, and don't repeat the first one at the end; the
  polygon closes itself.
- The material polygons should fill the section with no gaps or overlaps. One polygon entirely
  inside another (a sand lens in clay) overrides it where they overlap.
- There is no Max Depth. The model's extent is the union of the material polygons: its top edge is
  the ground surface, and an LEM search keeps the failure surface inside it, so a dipping base
  limits the search directly.

### SSR zones {#ssr-zones}

An `ssr` polygon tells the finite-element [strength reduction](../fem/solver.md#ssr-exclusion-zones)
which part of the model to weaken. It isn't meshed and doesn't change the model otherwise, and the
LEM ignores it.

| Type | Effect inside the polygon |
|:-----|:--------|
| `ssr reduce` | Strength is reduced only inside these polygons |
| `ssr hold` | Never reduced, but can still yield |
| `ssr elastic` | Never reduced, and linear elastic: can't yield |

The reduced region is the `ssr reduce` polygons (or the whole model, if there are none) minus the
`ssr hold` and `ssr elastic` polygons. SSR zones may overlap each other and cross material
boundaries. Use them when a competing mechanism would otherwise control, for example to hold a
stiff foundation at full strength so the failure forms in the fill. They correspond to RS2's SSR
Search Area and Exclusion Area. RS2 makes the elements it leaves unreduced elastic, which is
`ssr elastic`.

A model whose geometry is on the **profile** sheet can still have SSR zones on the **polygon**
sheet.

### Local mesh sizes and refine regions {#refine-regions}

A **Size** on a polygon of any Type, or on a [profile line](#worksheet-profile), makes the mesh
finer inside it, growing back to the global size outside. An `ssr` or `joints` polygon with a Size
refines the mesh the same way. A `refine` polygon does only that: it has no material and no effect
on any solver. Use it for something the geometry doesn't outline, such as the ground
under a footing or the tip of a cutoff wall. A `refine` polygon needs a Size.

A Size only refines; a value at or above the global size has no effect, and XSLOPE warns about it.
Where refine regions overlap, the smallest size applies. The LEM doesn't mesh, so sizes don't
affect it.

### Joint regions {#joint-regions}

A `joints` polygon marks where a [generated joint set](#joint-sets) exists, for ground that isn't a
material zone, such as one block of an outcrop. It isn't meshed as a zone, and apart from a Size,
which refines the mesh inside it, it does nothing unless a joint set names it. A set names it by the block header (`poly:North block`, after typing over the
`Polygon #3` header) or by its number among the joint regions (`poly:1`). A set confined to one
material can name the material instead and needs no polygon.

Leave its Mat ID blank; the [model checks](preflight.md) flag one.

---

## Worksheet: piezo

![sheet_piezo.png](images/sheet_piezo.png)

The **piezo** worksheet defines up to two water lines used to compute pore water pressures. A line is used by every
material on the **mat** sheet whose pore pressure option is set to "piezo", in the limit equilibrium and the finite
element analysis alike, so it applies to soils analyzed with effective-stress (drained) strengths. Below the line, pore pressures are positive;
above it, they are zero.

Each line has a **Type** cell that says how the head at a point below the line is read from the line. There are
two types, piezo and phreatic. The figure shows both at the same point on a slip surface:

![One water line read two ways at a point on a slip surface: piezo takes the vertical distance Δz up to the line; phreatic takes Δz cos²θ, the height a standpipe at the point rises to, where the equipotential through the point meets the line at a right angle](../lem/images/piezo_phreatic.png){width=760px}

- **Type piezo** (the default; a blank cell means the same): the head reaches the line directly above the point. The pore
  pressure is u = γ<sub>w</sub> Δz, where Δz is the vertical distance from the point up to the line.

- **Type phreatic**: the line is the water table in a slope with steady seepage along it. The equipotentials cross the
  line at a right angle, so a standpipe at the point rises only to Δz cos²θ, where θ is the inclination of the line
  segment directly above the point. The pore pressure is u = γ<sub>w</sub> Δz cos²θ. This is the same correction as
  Slide2's "Hu: Auto" and the phreatic-surface option in XSTABL.

In XSLOPE Studio, the **Piezometric lines** editor sets each line's Type in the box above its table.

On a flat or gentle line the Type hardly matters, so leave it at piezo. On a steep line with the water moving along
it, phreatic is more realistic, and piezo is the more conservative choice. A line plotted from piezometers with
their tips at the slip surface is exact as piezo. For the most accurate pore pressures, run a finite element seepage
analysis and set the material's pore pressure option to "seep"; no line is then needed. The
[LEM overview](../lem/overview.md#pore-pressures) explains the two types in more detail.

A line applies only over its own horizontal extent — its pressures are not extended past either end. That makes a
line that stops short of the section a legitimate model, for a water body that stops there too (a reservoir on one
side of a dam and no tailwater on the other). It does mean the line must reach everywhere it is *read*: if a slice
base, mesh node, or Gauss point in a material set to "piezo" falls beyond the end of the line, the analysis stops
with an error rather than treating that point as having no pore pressure. A material that reads no pore pressure
from the line does not need it to reach. To model dry ground past the end of a
line, carry the line on at an elevation below the section. For the same reason, a material set to "piezo" in a file
whose piezo worksheet is empty is an error too; a material with no water takes **none**.

The worksheet provides space for two lines, which supports rapid drawdown analysis:

- **Piezometric Line 1 (columns A–B)**: steady-state or initial condition
- **Piezometric Line 2 (columns D–E)**: post-drawdown condition. Only a rapid drawdown analysis reads it; every
  other analysis ignores it, wherever it is drawn

Each line has its own Type cell and requires at least two XY coordinate pairs **[L]**, ordered from left to right. The table
is formatted for 20 rows, but coordinates can be entered beyond the bottom of the table as needed.

A file with no Type cell treats its lines as **piezo**.

---

## Worksheet: circles

![sheet_circles.png](images/sheet_circles.png)

The **circles** worksheet defines circular failure surfaces for limit equilibrium analysis. Circular surfaces are 
the most common assumption in slope stability analysis and are required for methods like Bishop's Simplified Method 
and Spencer's Method. The sheet is formatted for 10 circular failure surfaces (rows 3-12), and more can be added
below. Each one can be analyzed 
individually or used as starting points when searching for a critical failure surface with a minimum factor of 
safety using an automated search algorithm. A seepage or finite element model can leave this sheet empty: only a limit equilibrium run needs a surface, here or on the **non-circ** sheet.

![circles.png](images/circles.png){width=1000px}

Each row in the circles table specifies one circular failure surface with the following 
parameters:

- **Xo, Yo** — **[L]**: Coordinates of the circle center
- **Option**: Method for defining circle size - "Depth", "Radius", or "Intercept", in any case
>>- **Depth**: The elevation of the circle's lowest point, so the radius is R = Yo − Depth (not a depth below the ground)
>>- **Radius**: Directly specify circle radius
>>- **Intercept**: Specify a point (Xi, Yi) where circle should pass through
- **Depth, R, Xi, Yi** — **[L]**: Associated values depending on option selected. The cells an Option does not
  read are grayed

A circle whose Option is blank or not one of the three, or whose Option names a cell left blank, has no size. The file still opens, and the
[model checks](preflight.md) refuse every limit equilibrium run that reads the circles sheet until the size is
entered.

During a limit equilibrium (LEM) analysis, XSLOPE performs the following steps:

1. Constructs the circular arc geometry from the parameters
2. Finds intersection points with the ground surface
3. Divides the arc into slices
4. Assigns material properties to each slice based on its position

A common problem in limit equilibrium analysis is finding the critical 
failure surface. The automated search algorithm sometimes converges to a location corresponding to a local minimum 
of the factor of safety, but this location may not correspond to the global minimum. To find the critical surface, 
it is common practice to start the search at multiple locations and then analyze the results to identify the 
critical surface. XSLOPE automates this process by testing each of the defined circle locations when performing an 
automated search and then continuing to iterate from the location with the lowest factor of safety. When defining multiple circles, a good strategy is to start define one circle passing through the toe of the slope 
(for steep slopes) and one circle at the base of each soil layer.

### Search window (optional)

The **Search window** block at the right of the sheet
confines the automated circular search to a chosen region of the geometry. This is the
counterpart to the "search limits" other programs offer, and its purpose is to make the
search settle on a particular **local** minimum rather than the global one — a benched
slope, for example, has several competing mechanisms and you may want the factor of
safety of one of them specifically.

Every limit is optional and independent. Leave a cell blank and that limit is not
applied; leave all ten blank and the search is exactly the unconstrained search
described above.

| Cell | Meaning |
|---|---|
| **Entry X min / max** — **[L]** | X range the failure surface's crest-side (higher-ground) endpoint must fall in. |
| **Exit X min / max** — **[L]** | X range the toe-side (lower-ground) endpoint must fall in. |
| **Center box X min / X max / Y min / Y max** — **[L]** | Rectangle the circle centers are confined to. The refining grid stays inside it, so the search cannot walk out. |
| **Max tangent depth** — **[L]** | The lowest **elevation** the circle's bottom (its tangent point) may reach. |
| **Min slip depth** — **[L]** | Minimum depth below the ground surface a surface must reach. Rejects shallow surficial "skin" mechanisms, whose factor of safety is depth-independent on a cohesionless face and would otherwise win. |

The same ten cells are edited in XSLOPE Studio by the **Search window** group under the
circles table (see [Editing inputs](../studio/editing.md)), which draws the entry and exit
ranges and the center box on its preview.

A range is applied only when **both** of its ends are filled; XSLOPE does not supply a
missing end. Entry and exit ranges and the tangent-depth limit **reject** a trial surface
that violates them rather than clamping it, so the reported minimum lies within the window; the center box confines the grid
itself. Both ends of every range must be increasing (min ≤ max), which is checked when the
file loads.

---

## Worksheet: non-circ

![sheet_noncirc.png](images/sheet_noncirc.png)

The **non-circ** worksheet allows definition of arbitrary non-circular failure surfaces. Some slopes include thin 
layers with especially weak soils. In such cases, a failure surface where much of the surface is confined to the 
weak layer can be more critical than a circular failure surface. A non-circular failure surface is defined by a set 
of XY points, listed from left to right. The table is formatted for 21 rows (rows 3-23), but extra rows can be added below the table if needed. Generally, the leftmost point is the entry point and the rightmost point is 
the exit point and both should correspond to the ground surface. 

![noncircular.png](images/noncircular.png)

The worksheet contains three columns:

- **X, Y** — **[L]**: Coordinates of points along the failure surface, defined sequentially from left to right
- **Movement**: Direction of movement constraint at each point (used in automated search) — a selector, not a numeric value

Non-circular surfaces can only be used with LEM methods that support non-circular failure surfaces. For the methods 
supported in XSLOPE, the following table defines which methods support non-circular failure surfaces:

| Method                                         |         Non-circular         |
|------------------------------------------------|:----------------------------:|
| Ordinary Method of Slices                      |              No              |
| Bishop's Simplified Method                     |              No              |
| Janbu Method                                   |             Yes              |
| Force Equilibrium - Corps of Engineer's Method |             Yes              |
| Force Equilibrium - Lowe & Karafiath Method    |             Yes              |
| Spencer's Method                               |             Yes              |
| Morgenstern–Price Method                       |             Yes              |

The Movement column reads three words, in any case:

- **Free**: An end point slides along the ground surface. An interior point moves perpendicular to the line
  joining its two neighbors.
- **Horiz**: An end point slides along the ground surface, as with Free. An interior point moves horizontally only.
- **Fixed**: The point does not move. A Fixed end point stays where it was entered.

A blank cell means Free for the first and last points and Fixed for the points between them. Any other word stops
the search with an error naming the point. The column is read only by the automated search; a single-surface run
analyzes the points as entered.

These moves are described in more detail in the [Automated Search Algorithms](../lem/search.md) section.

---

## Worksheet: dloads

![sheet_dloads.png](images/sheet_dloads.png)

The **dloads** and **dloads (2)** worksheets define distributed surface loads applied to the slope. These represent surcharge loads 
such as traffic, buildings, stockpiled materials, or other surface loading. They are also used with submerged slopes 
to represent the force of the water on the slope. During limit equilibrium analysis, distributed loads are applied to the top of each slice, which affects either or both of the driving and resisting forces depending on the slope angle and load orientation. The **dloads** sheet defines loads used in a normal slope stability analysis or the first stage of a rapid drawdown analysis. The **dloads (2)** sheet defines loads used in the second stage of a rapid drawdown analysis, and has the same layout:

![sheet_dloads2.png](images/sheet_dloads2.png)

Each worksheet is formatted for 6 distributed loads, but additional loads can be added by copying and pasting more tables to the right. Each table is formatted for up to 19 points (rows 7-25), but additional rows can be added below the end of table if necessary.

Each distributed load is defined by a **Direction** and a series of points with:

- **X, Y** — **[L]**: Coordinates of points along the load distribution line, ordered from left to right
- **Normal** — **[F/L²]**: Load intensity (force per unit area) along the line

At least two points are required to define each load block.

**Direction** (`normal` or `vertical`) sets which way the load pushes. `normal` — the default, and
what a blank cell means — applies it **perpendicular to the loaded line**. That is right for
anything that acts as a pressure on a surface, and it is what water does, so ponded water and
reservoir loads always use it. `vertical` applies the same intensity **straight down**, which is what
a dead-weight surcharge does: a stockpile, a fill, or an equipment load presses down under gravity
whatever the ground beneath it is doing.

The distinction matters only on an **inclined** loaded surface, where it can be large. On ground
falling at angle β the perpendicular reading carries a horizontal component of tan β times the load —
on a 6° crest that is 11% of the surcharge, pushed sideways into the hill, which is a real restraining
force the surcharge does not actually apply. Both readings carry the same total force; they differ
only in where it points. On level ground the two are identical. The direction is set per load block,
so a model may mix them — a pond on the face and a stockpile on the crest — and both sheets carry the
option independently, so the two stages of a rapid drawdown may differ.

The direction applies to limit-equilibrium slices and to the finite-element edge tractions alike. The load distribution typically follows the ground 
surface. The points should be listed in order from left to right. For example, consider the following load distribution:

![dist_loads.png](images/dist_loads.png){width=1000px}

**Point order.** Left to right is the convention, but a line entered right to left is not an error and does not
change the answer: a load line that runs monotonically in decreasing X is re-oriented to increasing X when the file
is read, and a `normal` load's push direction is taken from the **geometry** — perpendicular to the line, into the
material — rather than from the order the points were typed in. A line whose X genuinely turns back on itself (an
overhang, or a small backstep at a toe) has no increasing-X form and is kept exactly as authored.

The forces are defined using a unit width perpendicular to the plane of the slope. For the water load, 
the force at each point would be the unit weight of water multiplied by the height of water above the point in 
question. In the example shown above, each load is its own table with its own points. Distributed Load #1, the 
surcharge, has two points with a normal force at each. Distributed Load #2, the water load, has three points, with a 
normal force of zero at point 1, where the water surface meets the slope, and the full force at points 2 and 3.

---

## Worksheet: reinforce

![sheet_reinforce.png](images/sheet_reinforce.png)

The **reinforce** worksheet defines soil reinforcement elements such as soil nails, ground anchors, geosynthetic 
reinforcement, or tiebacks. These elements provide additional resistance to sliding by mobilizing tensile force
where the failure surface crosses them. Each reinforcement object is represented as a straight line defined by the XY coordinates of 
the endpoints. Each line also has a set of properties that define the type of support, the strength of the
reinforcement, and the anchorage at each end. The [Reinforcement Overview](../reinforcement/overview.md#the-columns)
describes every column, and [Reinforcement Types](../reinforcement/types.md) gives the entries for each kind of
support, with typical values.

![reinforce.png](images/reinforce.png)

The template is formatted for up to 30 reinforcement lines (rows 3-32), but additional rows can be added to the
table as needed.

---

## Worksheet: joints

![sheet_joints.png](images/sheet_joints.png)

The **joints** worksheet defines slip surfaces that carry no reinforcement: a rock joint, a bedding plane, the
contact between a facing block and the one beneath it, the back of a retaining wall against the soil behind it.
Each is a straight line between two points, and the finite element mesh is **split** along it, so the material on
one side is a separate body from the material on the other and the two can slide along it and part across it. The
reinforce sheet's `Joint` column does the same thing to a line that *does* carry a sheet; this worksheet is for the
lines that do not.

The template is formatted for up to 50 joint lines (rows 3-52), but additional rows can be added as needed. Every
column on this sheet is **FEM only** — the limit equilibrium engines do not read it, and a seepage analysis ignores
joints: water flows across a joint line as if it were not there.

Each joint line is defined by:

- **Geometry**:<br>
>>Label: Name used in error messages, summaries, and plots (optional). A [generated
set](#joint-sets) names its rows `bed-01`, `bed-02`, … after the set they came from<br>
>>x1, y1 **[L]**: Start point coordinates<br>
>>x2, y2 **[L]**: End point coordinates<br>
- **Strength**:<br>
>>c **[F/L²]**: Joint cohesion, zero or more. Blank is 0, which with a stated `phi` is the purely frictional contact
a dry joint usually is.<br>
>>phi **[degrees]**: Joint friction angle, at least 0 and less than 90. **Required** — `c` alone defaults to zero,
so a blank `phi` would be a frictionless surface the two sides slide along under any load at all.<br>
>>c_res **[F/L²]**, phi_res **[degrees]**: Residual cohesion and friction angle — what the joint keeps once it has
slipped. A rough surface shears through its asperities the first time it reaches its limit and does not rebuild
them, so the drop is instantaneous and permanent: the pair stays on the residual branch for the rest of the run
even where it later closes or unloads. Blank is the peak value, which is a joint with no residual branch at all.
Neither may exceed its peak.<br>
>>dil **[degrees]**: Dilation angle. A rough joint rides up on its asperities as it slides, so a unit of slip opens
it by $\tan$`dil`. Where the material around it holds it closed that opening builds normal traction against `kn`,
and with it shear strength; where the sliding block is free to lift, it lifts. Blank is 0, a joint that slides
without opening.<br>
>>t_cut **[F/L²]**: Tension cutoff, zero or more. The joint **opens** when the normal traction passes it — carrying
neither shear nor normal traction — and closes again when the two faces come back into contact. Blank is 0, which is
a contact that holds no tension at all.<br>
- **Stiffness**:<br>
>>kn **[F/L³]**: Normal stiffness of the interface. Leave blank to derive it from the softer adjacent soil,
$E_{adj}$ over a virtual thickness of 0.1 × the 1D element size. A stated value must be greater than zero.<br>
>>ks **[F/L³]**: Shear stiffness of the interface. Leave blank to derive it the same way, from $G_{adj}$. A stated
value must be greater than zero.<br>
>>Jred: **No** holds the joint at full strength through a strength reduction — for a construction detail rather
than the design question. Blank or **Yes** reduces `c` and $\tan$`phi` by the trial factor along with the soil's,
which is the usual choice, and `t_cut` with them unless **Tension SRF** on the [main](#worksheet-main) sheet is
`NO`. Yes and No are read in any case; any other word stops a strength reduction run.<br>

Joint lines may **meet** — at a T, at a crossing, at a corner, end to end — and where they do the split copies the
shared node once per wedge of material around it, so each element keeps the material on its own side of every line
through the point. That is what lets a facing column with a joint on its back face, a joint under its base and a
joint between every course of blocks slide and tip the way a stack of blocks does, instead of behaving as one solid.
What two joint lines may not do is lie **on** one another along part of their length, or run along the outer
boundary of the section, where there is material on one side only and nothing for the other face of the joint to be;
preflight reports both as errors, naming the lines.

The interface element, its constitutive law, the derived stiffnesses and what the results show are the same as for a
jointed reinforcement line: see
[Joints without reinforcement](../reinforcement/fem.md#joints-without-reinforcement).

### Generated sets {#joint-sets}

A jointed rock mass is rarely described one line at a time, so a whole **set** of them can be generated at once —
from Studio's [Build network](../studio/editing.md#build-network) dialog, or from `xslope.joints` in a script. A
generated line is an ordinary row on this sheet: it can be read, edited by hand, saved and reloaded like a typed
one, and nothing downstream can tell the two apart.

What marks it is its **Label**, which is the set's name and the row's place in the set — `bed-01`, `bed-02`, … —
and that name is what the plots, the messages and the report show. The description the rows were generated from
is not stored: the joint lines are the input. To change a network, remove it (**Remove set** in Studio's joints
editor removes every row of the set the selected row belongs to) and build another. A label of any other
shape — `base joint` — is a name you chose, and it belongs to no set.

---

## Worksheet: piles

![sheet_piles.png](images/sheet_piles.png)

The **piles** worksheet defines piles, piers and walls that resist a slide in shear and bending. Each is a straight
line between its two end points, vertical or battered. The end points can be entered in either order, and the higher
end is the head. The [Piles and Walls Overview](../piles/overview.md#the-columns) describes every column, and
[Pile and Wall Types](../piles/types.md) gives the entries for each kind of pile and wall, with typical values.

![Pile Example](images/pile_example.png){width=800px}

The template is formatted for up to 10 piles (rows 3-12), but additional rows can be added to the table as needed.

---

## Worksheet: lloads

![sheet_lloads.png](images/sheet_lloads.png)

The **lloads** worksheet defines line loads — concentrated forces applied at a point on the ground surface, per
unit width of slope. A typical use is the weight of a soil nail wall's shotcrete facing in a limit equilibrium
model, applied on the crest just behind the top of the face; in a finite element model, draw the facing as a
polygon instead
([A soil nail and a shotcrete facing](../piles/types.md#a-soil-nail-and-a-shotcrete-facing)). (For loads spread
over an area of the surface, use the **dloads** worksheet instead.)

The template is formatted for up to 20 line loads (rows 3-22). Each line load is defined by:

- **Label**: Name used in error messages, summaries, and plots (optional)
- **x, y** — **[L]**: Coordinates of the point where the load acts. The point must lie on (or within a small tolerance of)
  the ground surface.
- **P** — **[F/L]** (per unit width of slope): Force magnitude
- **Angle** — **[deg]**: Direction of the force measured from horizontal in degrees. Leave blank for the default of **−90**
  (straight down — a weight).

During limit equilibrium analysis, the load is applied to the slice whose top boundary contains the point, entering
the equilibrium equations as force components with a real moment arm (analogous to the pile force terms, but applied
at the top of the slice rather than at the failure surface). The finite element analysis applies it as a force at
the nearest mesh node ([Loads](../fem/overview.md#distributed-loads)).

---

## Worksheet: seep bc

![sheet_seepbc.png](images/sheet_seepbc.png)

The **seep bc** and **seep bc (2)** worksheets define boundary conditions for finite element seepage analysis. 
Boundary conditions 
specify where water enters or exits the domain and the magnitude of hydraulic head on the boundary. There are three 
types of boundary conditions: specified head, specified flux, and exit face. **Specified head** boundaries correspond to free water on 
the face of the slope and the magnitude of the head is the height of water above the datum defined for the problem. 
**Exit face** boundaries conditions are used for unconfined problems are applied to the "downstream" side of the slope 
where water exits the slope. In the unconfined seepage solution, the phreatic surface intersects the exit face at 
some point (exit point) that is determined as part of an iterative solution process. For points on the exit face below 
the exit point, a head = elevation (zero pressure) condition is applied. For points on the exit face above the exit 
point, the head is determined by the pore pressure equation. 

Each of the five **Head/Flux BC** tables carries a **type** cell (a dropdown reading
`head`, `reservoir`, or `flux`) above its value cell. The type determines how the value
directly to its right is interpreted:

| type | value is | units |
|---|---|---|
| `head` | specified head — a **plain Dirichlet** total head held at every node of the polyline, at all times (may be a suction/negative-pressure head) | **[L]** |
| `reservoir` | a reservoir/tailwater **level**: nodes at or below the level are held at it; a node the water has covered and then uncovered by falling becomes a seepage (exit) face; a node the water has not reached is no-flow | **[L]** |
| `flux` | specified flux — the **normal Darcy velocity**, **positive into the domain** | **[L/t]** |

A block with points and a blank value cell opens as it was saved, and the blocks after it are read as usual. The
[model checks](preflight.md) refuse it for any run that reads it: a seepage run, and a stability run whose **Water
loads** is `auto`, which measures the pool from the head boundaries.

Both `head` and `reservoir` are total heads (height of water above the datum) and, for a
line drawn at or below the applied value, behave identically. They differ only in what happens
to a node of the line that stands above the water: a `head` holds it at the level, in suction;
a `reservoir` leaves it no-flow until the water reaches it, and makes it an exit face once the
water has covered it and fallen back below it. Use `reservoir` for a free-water face that rises
or falls (dam pool, tailwater, pond) and `head` for a drained face or an imposed head that must
be enforced regardless of elevation. Preflight warns about a `head` line along the ground
surface that the water leaves partly dry at some time in the run, because that dry part is held
in suction and draws water out of the slope: give a pool face the `reservoir` type, and end any
other head line at the water level. A model side held at a uniform head is not reported,
including a near-vertical side that starts or ends the ground line.

A **specified flux** (Neumann) boundary prescribes the *rate* at which water crosses the
boundary instead of the head on it. The usual use is rainfall infiltration or recharge applied
to the ground surface, where the water table position is a result of the analysis and so
cannot be entered as a head. Two points to be careful about:

- The flux is a flow per unit *area* of boundary, not a total discharge spread over the
  boundary — a rate of 1×10⁻⁶ m/s applied along a 40 m surface admits 4×10⁻⁵ m³/s per meter of
  slope, not 1×10⁻⁶.
- The sign matters and is easy to get backwards. **Positive is inflow** (infiltration,
  recharge). A negative value withdraws water.

Unlike a head boundary, whose points are simply pinned, a flux boundary's points define a
**polyline whose edges carry the load**, so it needs at least two points and they must run
along the boundary of the mesh. Zero flux is the default condition on any boundary that is not
otherwise specified, so a flux boundary only needs to be defined where the flux is non-zero. A
model with no specified-head boundary and no exit face anywhere is singular — head would be
determined only up to an additive constant — and xslope does not solve it.

**Time-varying boundaries (transient).** A head or flux **value** cell may hold the *name* of a
time series defined on the [**tseep** sheet](#worksheet-tseep) instead of a number. When it does,
that boundary becomes time-dependent — its head (for a `head` type) or its flux (for a `flux`
type) follows the named series through the run. A series is simply a curve of numbers versus time;
whether those numbers mean head or flux is decided by the block's own **type** cell, so one series
can drive several boundaries. The name must match a series header on the tseep sheet exactly —
xslope reports an error listing the available series names if it does not — and a name is only
valid when a tseep sheet is present. A constant boundary takes a plain number. A series on a `head` block is a plain Dirichlet held at $h(t)$ at every node of the
polyline at all times; a series on a `reservoir` block is the rising/falling level. For a
series-driven **reservoir** boundary, draw the polyline over the *full* face the water can ever
cover: at each time step only the currently submerged nodes are held at the series level; nodes
the water has covered and then uncovered become seepage-face (exit face) nodes, so the
still-saturated soil behind a freshly exposed face can drain through it; and nodes the water
has not yet reached are no-flow — see
[head types](../seep/transient.md#head-types-head-and-reservoir). Ground under the water that the
line does not cover has no boundary condition and is no-flow, and preflight warns when the
level rises above the top of the line onto such ground.

For a typical unconfined problem, there is one upstream specified head boundary condition and a single downstream 
exit face. For confined problems, there is typically one upstream and one downstream specified head boundary 
condition. Additional boundary conditions can be defined to represent the water level in an 
excavation, infiltration on the ground surface, etc. The sheet is formatted for one exit face and up to 5 head or flux boundaries. Additional 
boundary 
conditions can be added by copying and pasting more tables to the right. Each table is formatted for up to 20 rows, 
but additional rows can be added below the end of table if necessary.

For most analyses, only the main **seep bc** sheet is used. However, the **seep bc (2)** sheet is used for rapid drawdown 
analysis where a second seepage solution is used to calculate the pore pressures corresponding to the drawdown 
condition. It has the same layout as the main **seep bc** sheet:

![sheet_seepbc2.png](images/sheet_seepbc2.png)

During seepage analysis, xslope:

1. Builds a finite element mesh from the **profile** geometry
2. Applies specified head values at nodes on the specified head boundaries
3. Integrates any specified flux over the boundary edges it covers, into consistent nodal inflows
4. Applies exit face conditions where water exits
5. Solves the Laplace equation (∇·(k∇h) = 0) for hydraulic head at all nodes
6. Computes pore pressures (u = γw(h - y)) and flow velocities

For coupled seepage-LEM analysis, the computed pore pressures can be exported and later interpolated onto slice bases using the "seep" option in the **mat** worksheet.

See the [Seepage Analysis](../seep/overview.md) section for more details and the [samples](../seep/samples.md) 
section for sample input files illustrating various boundary conditions

---

## Worksheet: tseep

![sheet_tseep.png](images/sheet_tseep.png)

The **tseep** worksheet defines a **transient** (time-dependent) seepage analysis: a set of time
series that drive time-varying boundary conditions, together with the controls for the transient
run. It is used only for seepage. **A filled-in tseep sheet is what makes a seepage analysis
transient** — leave the sheet empty (as it is in the blank template) and seepage is the
steady-state analysis described in the [seep bc](#worksheet-seep-bc) section.

This section documents the tseep sheet as an *input*. How the transient analysis is formulated and
solved — the storage term, the time-stepping scheme, the initial and boundary conditions, and the
saved output frames — is described in [Transient Seepage](../seep/transient.md).

**Time-series table** (left side of the sheet). The first column, headed **time** **[t]**, lists times in
increasing order, in the model's declared [time unit](#worksheet-main). Each remaining column is a
**named series**: the column header is the series name (the template ships with the default names
`t1`…`t5`, but any short name works — in the image above two have been renamed `reservoir` and
`rain`), and the cells beneath hold that series' values at the listed times. A
[seep bc](#worksheet-seep-bc) value cell references a series by this name, and the referencing
block's **type** decides whether the numbers are read as heads **[L]** or as fluxes **[L/t]** (matching
the head/flux BC convention above) — so one series can drive several boundaries.

Each series is interpolated **linearly** between its values, and held constant before its first
time and after its last. A **blank cell** inside a series means "no breakpoint here" — the series
interpolates straight through it — so each series needs values only at its own breakpoints, and
independent series with different breakpoints can share the single time column (the `rain` series
in the image is blank at times where only `reservoir` changes). A **step change** is entered by
repeating a time on two consecutive rows with different values.

**Run controls** (right side of the sheet):

- **duration** — **[t]**: the total time to simulate. It may extend past the last time in the table; series
  values are held constant beyond their last breakpoint.
- **save_interval** — **[t]**: the spacing between saved output frames. Leave blank for an automatic default
  (roughly 50 frames over the duration).
- **save_times** — **[t]**: an optional list of extra individual times, entered down the column, at which a
  frame is additionally saved — useful for capturing specific instants, such as the times at which
  a published verification result reports its values.
- **stage_1**, **stage_2** — **[t]**: optional times that couple a transient run to a
  [rapid-drawdown](../lem/rapid.md#transient-solution) stability analysis — the two instants (for example the steady
  full-reservoir state at `stage_1` and the drawn-down state at `stage_2`) whose pore pressures
  supply the two stages of the drawdown calculation. Leave both blank when not doing rapid
  drawdown; if you set one you must set the other, with `stage_1` earlier than `stage_2`.
- **stability_time** — **[t]**: the optional instant that a single-time
  [LEM or FEM stability analysis](../seep/transient.md#stability-time) with `u = seep` reads its
  pore pressures from. Like the stage times it selects a frame out of the transient solution rather than
  changing it, and the stepper is forced to land on it. **Leave it blank and a stability
  run reads the last saved frame** — usually the drained end state. A run started from Studio can
  name a different instant for that run alone; storing it here makes a scripted or headless
  re-run read the same frame.

A tseep sheet requires the **Time** unit on the [main](#worksheet-main) sheet to be set, and every
material to carry a specific storage `Ss` (with `Sy` as well on unconfined models) — see
[Worksheet: mat](#worksheet-mat). Any save time, stage time, or series breakpoint that falls beyond
the run **duration** draws a load-time warning, since it would never be reached — and so does a
**stability_time** beyond it.

---

## Notes

- All variables must use one consistent unit system throughout the template. Declare it with the
  **Units** selector on the [main](#worksheet-main) sheet — **SI** (m, kPa, kN/m³) or **Imperial**
  (ft, psf, pcf). XSLOPE never converts your numbers; the declaration fixes the unit weight of
  water and keeps the model's units explicit. Time-bearing quantities (permeability, flux,
  transient series) additionally follow the single **Time** unit declared there.
- Angles are specified in degrees **[deg]**
- The template is designed to be flexible - you need not fill in all worksheets for every analysis
- Always check your geometry visually after entering data — open the file in XSLOPE Studio or call `plot_inputs()`
- Templates can be saved and reused for parametric studies or similar projects
