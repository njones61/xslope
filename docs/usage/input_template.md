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

Loading checks that the file is well formed, not that it is complete, so a
half-built model still opens. Whether the model has everything a particular analysis
needs is checked when that analysis starts; see
[Preflight Input Checks](preflight.md).

## Template Structure

The template consists of 16 worksheets, each serving a specific purpose. The table lists 14 of them: the second-stage sheets **dloads (2)** and **seep bc (2)** have the same layout as **dloads** and **seep bc** and are described with them. Different worksheets are used by different analysis types: Limit Equilibrium Method (LEM), seepage analysis (SEEP), and Finite Element Method (FEM).

| Sheet Name | Description | LEM | SEEP | FEM |
|------------|-------------|:---:|:----:|:---:|
| [**main**](#worksheet-main) | Global parameters and instructions | X   | X    | X   |
| [**mat**](#worksheet-mat) | Material properties including strength, permeability, and stiffness | X   | X    | X   |
| [**profile**](#worksheet-profile) | XY coordinates of profile lines defining slope geometry | X   | X    | X   |
| [**polygon**](#worksheet-polygon) | Material zones defined as closed polygons (alternative to **profile**), and SSR, refine, and joint regions | X   | X    | X   |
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

The **main** worksheet provides global parameters that apply to all analyses and serves as the instruction page for the template. Its cells fall in two groups: the model parameters in the table below, and the [run options](#run-options) further down the sheet.

![sheet_main.png](images/sheet_main.png)

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **Template version** | | The template format the file was made from. The current version is **30** |
| **Units** | | Unit system: `SI` or `Imperial`. Blank infers it from the unit weight of water |
| **Time** | | Time unit for every time-bearing quantity: `sec`, `min`, `hr`, `day`, or `yr`. The **tseep** sheet requires it |
| **Unit weight of water** (γw) | [F/L³] | Used in pore pressure calculations. With **Units** set, blank takes the standard value |
| **Tension crack depth** | [L] | Depth of a tension crack at the top of the failure surface |
| **Depth of water in crack** | [L] | Depth of the water standing in the tension crack |
| **Horizontal seismic coefficient** (kh) | | Horizontal seismic acceleration, as a fraction of gravity, for a pseudo-static analysis |
| **Vertical seismic coefficient** (kv) | | Vertical seismic acceleration, as a fraction of gravity. Positive acts downward; blank or 0 means none |

</div>

**Template version.** XSLOPE refuses a file from a newer template than the installed version supports, rather than misread it. Older files load unchanged; anything an older template lacks stays at its default.

**Units.** Selecting a system sets the unit weight of water to its standard value (**9.81 kN/m³** for SI, **62.4 pcf** for Imperial) unless you enter your own, and records the system with the model. XSLOPE is unit-agnostic and never converts your numbers — the declaration simply keeps the model's units explicit and self-consistent (SI = m, kPa, kN/m³; Imperial = ft, psf, pcf). If you leave this blank, xslope **infers** the system from the unit weight of water you enter (≈9.81 → SI, ≈62.4 → Imperial).

**Time.** The time-bearing quantities are hydraulic conductivity (length/time), specified flux, and the transient-seepage series and durations on the **tseep** sheet. Because xslope never converts, this one declared time unit governs them all together. Unlike the unit system, the time unit is **never inferred**: it applies only when you set it here. Leave it blank for a static model with no time-bearing inputs; the **tseep** sheet requires it to be set.

The declared **Units** and **Time** also set the unit labels on generated plots, and a units line (for
example `# units: SI, time: day`) at the top of exported seepage and FEM result files. When nothing is
declared, the labels and that line are left out.

**Unit weight of water.** Selecting a unit system fills in the standard value, and with a system selected a blank cell takes it too. A value you type takes precedence, for example about 10.05 kN/m³ or 64 pcf for seawater; XSLOPE warns when the file loads if it differs from the standard value by more than about 2%. With the **Units** selector blank, XSLOPE infers the system from this value.

**Horizontal seismic coefficient (kh).** The limit-equilibrium engine takes its magnitude and applies it toward the toe of each failure surface. The finite element engine reads its sign as the direction: positive pushes toward +x, negative toward −x.

**Vertical seismic coefficient (kv).** It is signed in both engines: positive acts downward and adds k<sub>v</sub>·W to the weight, negative acts upward and takes it away. Each run applies it in the direction entered, so checking both directions, as Eurocode 8 asks, takes two runs. Its effect depends on the soil: on a frictional slope an upward k<sub>v</sub> lowers the factor of safety, and on a cohesive one a downward k<sub>v</sub> does. A yield coefficient search holds k<sub>v</sub> at the ratio k<sub>v</sub>/k<sub>h</sub> of the two values entered here.

These global parameters are used throughout the analysis. The unit weight of water converts piezometric
heads to pore pressures, and the seismic coefficients add horizontal and vertical inertial forces to each
slice in a limit equilibrium analysis. A tension crack at the top of the slope, for cohesive soils, reduces the
chance that negative (tensile) normal forces develop on the upper part of the failure surface, where they
are unconservative in the limit equilibrium method. Filling the crack with water is more conservative still,
because the water in the crack pushes on the sliding mass. [Tension Cracks](../lem/overview.md#tension-cracks)
explains how to choose the depth, and the **Tension cutoff (LEM)** run option finds it for you.

**Dimensional notation.** The field descriptions on this page give each quantity's dimensions in
brackets, built from three base dimensions: **[L]** length, **[F]** force, and **[t]** time. The page
also uses these derived forms:

- stress **[F/L²]**
- unit weight **[F/L³]**
- strength gradient **[F/L²/L]**, the change in stress per unit depth. It has the same dimensions as
  [F/L³] but a different meaning, so it is written this way.
- hydraulic conductivity and flux **[L/t]**
- specific storage **[1/L]**
- moment **[F·L]**
- angle **[deg]**

A blank Units cell means the value has no units.

XSLOPE never converts, so a bracket means the same in either system. Under a declaration it resolves
to concrete units: SI with **Time** = day gives [L] = m, [F/L²] = kPa, [F/L³] = kN/m³, and
[L/t] = m/day; Imperial gives ft, psf, pcf, and ft/day.

### Run options

The cells below the seismic coefficients record **how this model is meant to be
analyzed**, so the analysis travels with the file instead of living only in a dialog.
Every one of them is optional, and **blank always means unspecified** — the solver or
the Studio dialog uses its own default. A choice you make in a Studio dialog takes
precedence over the value in the file while that file stays open; opening a file starts
the dialogs again from the values it declares.

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **LEM method** | | Limit-equilibrium method this model is built for: `oms`, `janbu`, `bishop`, `corps`, `lowe`, `spencer`, `mprice`, or `all` |
| **Number of slices** | | The slice count for limit-equilibrium runs. Minimum 2; blank uses the solver default |
| **Tension cutoff (LEM)** | | `YES` or `NO`: whether a limit-equilibrium run cracks the soil at the crest where the tension exceeds a material's `t_cut` |
| **K0 initial stress (FEM)** | | At-rest lateral earth pressure coefficient for the FEM's **initial stress state**. Blank uses gravity turn-on |
| **Tension SRF (FEM)** | | `YES` or `NO`: whether the tensile-strength cap (`t_cut`) is reduced along with c and tan φ during a strength reduction |
| **Mesh element type** | | `tri3`, `tri6`, `quad4`, `quad8`, or `quad9`: the element type the Build Mesh dialog opens on |
| **Mesh target size** | [L] | The target element size the Build Mesh dialog opens on. Setting it also turns auto-sizing off, because a size in the file is taken as the intended size |
| **1D element size** | [L] | The target element size along the pile and reinforcement lines, where it should differ from the mesh target size. Blank follows the mesh target size; a value must be positive |
| **SSRM F min** / **SSRM F max** | | The strength-reduction bracket the SSRM search starts from. F min must be less than F max |
| **Side BC** | | `rollers` or `fixed`: how the FEM restrains the left and right truncation boundaries of the model |
| **Water loads** | | `auto` or `manual`: who supplies the weight of water standing on the slope |
| **Surface family** | | `circular` or `non-circular`: which failure surface to analyze when the model defines both |

</div>

**LEM method.** `all` asks for every method, which a Python script can run in turn; the Studio run dialog solves one method at a time and opens on its own default instead. Any other value is an error when the file loads.

**Tension cutoff (LEM).** With `YES`, a slip surface whose upper slices are in more tension than the `t_cut` of their material ends at a vertical dry crack instead, just deep enough to relieve it. `NO`, or a blank cell, turns it off. It needs a `t_cut` on the materials that can crack, and it does not combine with water in a tension crack. See [Tension Cutoff](../lem/overview.md#tension-cutoff).

**K0 initial stress (FEM).** The cell decides how the initial stress is built:

- Blank: the analysis starts from zero stress and switches gravity on in one step. The initial lateral stress is then whatever elasticity gives, σ<sub>h</sub> = ν/(1−ν)·σ<sub>v</sub> (about 0.43·σ<sub>v</sub> at ν = 0.3), set by the stiffness rather than by the soil.
- A value, which must be positive: the initial stress is built from the overburden, σ<sub>h</sub> = K0·σ<sub>v</sub> both in-plane and out-of-plane, and then brought to equilibrium. In an SSRM run this is a separate step at full strength, so setting up the in-situ stress is not counted against the strength reduction.

Normally consolidated sand sits near Jaky's 1 − sin φ′; lightly overconsolidated clay at about 0.7–1.0, and heavily overconsolidated clay above 1.0; compacted fill at 1.0 or above. Set **1.0** to reproduce an RS2 result: RS2 models use an isotropic field stress, K = 1. The effect is small on a cohesive slope and several percent on a reinforced or nearly cohesionless one. In the six models measured, K0 = 1 gave a factor of safety equal to or higher than gravity turn-on; a K0 below the elastic value ν/(1−ν) lowers the confining stress and can lower the factor of safety. See [K0 initial stress](../fem/overview.md#k0-initial-stress) for the formulation, how to choose a value, and the measured sensitivity.

**Tension SRF (FEM).** `YES` (what the template ships with) makes the factor of safety the factor on the whole strength envelope, shear and tensile. `NO` holds each cap at its entered value throughout the strength reduction. The setting changes nothing unless some material, or some line on the [joints](#worksheet-joints) sheet, has a `t_cut` **above zero**: a blank `t_cut` sets no cap to reduce, and a `t_cut` of `0`, a soil that carries no tension, stays `0` however it is divided. On a model with no cutoff above zero, Studio's Run FEM dialog dims the checkbox.

**Mesh element type.** Use quadratic elements (`tri6`, `quad8`, `quad9`) for every stress analysis; linear elements are for seepage only, because in plasticity they lock volumetrically and overestimate the factor of safety.

**Side BC.** `rollers` (the default; a blank cell means the same) fixes horizontal movement and leaves the face free to settle vertically. `fixed` clamps both directions. Rollers are the usual choice: a truncation boundary is an artificial cut through ground that continues, and the ground on the other side of it does not hold the face up. `fixed` adds shear restraint that ground does not have, and stiffens a domain truncated close to the slope; use it to reproduce a program that fixes its side boundaries. The bottom boundary is fully fixed either way.

**Water loads.** With `auto`, the default, XSLOPE derives the water load from the piezometric line, or from the seepage boundary conditions when the model has a seepage analysis, and draws it on the plots in its own color. The dloads sheets then hold only other loads, such as a surcharge or a footing. With `manual`, you enter the water load on the dloads sheets yourself; use it to reproduce another program's input exactly. A file made from a template older than version 22 has no Water loads cell and is read as `manual`. See [Automatic water loads](preflight.md#automatic-water-loads).

**Surface family.** A model can define a circular surface on the [circles](#worksheet-circles) sheet and a non-circular one on the [non-circ](#worksheet-non-circ) sheet. When the model defines only one, the usual case, that one is used whatever this cell says, so leave it blank. If the model defines both and the cell is blank, the circular surface is used, the non-circular one is ignored, and the [model checks](preflight.md) report this. The **Surface** selector in Studio's Run LEM dialog writes its choice here, so the run, the plots, and the next session all use the same surface.

The run options are read the same way everywhere: the Studio dialogs open on them, and a
Python script gets them on the loaded `slope_data` (`lem_method`, `num_slices`, `k0`,
`tension_srf`, `element_type`, `target_size`, `element_size_1d`, `ssrm_f_min`, `ssrm_f_max`,
`side_bc`, `surface_family`) as `None` wherever the file leaves a cell blank.

---

## Worksheet: mat

The **mat** worksheet has one row per material, starting in row 11. The number in
the **mat** column is the material ID that the **profile** and **polygon** sheets
refer to. Add rows below the last one for more materials.

The columns fall into three bands, each shown below. A color legend on the sheet
marks each column **LEM only**, **LEM & FEM**, or **FEM only**, and the cells a
material's options don't use are grayed out.

### Shear strength and stiffness

These columns hold each material's unit weight, strength, and stiffness:

![sheet_mat1.png](images/sheet_mat1.png)

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **γ** | [F/L³] | Unit weight above the water table |
| **γsat** | [F/L³] | Unit weight below the water table. Blank uses γ everywhere |
| **option** | | Strength model: `mc`, `cp`, `ratio`, `pow`, `hb`, or `elastic` (table below) |
| **c**, **φ** | [F/L²], [deg] | Cohesion and friction angle |
| **c/p** | [F/L²/L] | With `cp`: strength gain per unit depth |
| **c/p** | | With `ratio`: strength ratio S<sub>u</sub>/σ′<sub>v</sub> |
| **r-elev** | [L] | Elevation the strength gain starts from (`cp`; not read with `ratio`) |
| **d**, **psi** | [F/L²], [deg] | Kc = 1 envelope for [rapid drawdown](../lem/rapid.md) and the [two-stage seismic analysis](../seismic/two_stage.md), read on `mc` materials only |
| **t_cut** | [F/L²] | Tensile strength |
| **E** | [F/L²] | Young's modulus (FEM only) |
| **nu** | | Poisson's ratio (FEM only) |
| **u** | | Pore pressure source: `piezo`, `seep`, `ru`, or `none` (blank means `none`) |
| **ru** | | Pore pressure ratio, read when **u** = `ru` |
| **phi_b**, **s_cap** | [deg], [F/L²] | Strength from suction above the water table, and its cap |
| **pow_a** | [F/L²]<sup>1−pow_b</sup> | Power-curve coefficient (`pow`): s = pow_a (σ′ + pow_d)<sup>pow_b</sup> + pow_c |
| **pow_b** | | Power-curve exponent |
| **pow_c**, **pow_d** | [F/L²] | Power-curve offsets: pow_c is added to the strength, pow_d to the normal stress |
| **hb_sci** | [F/L²] | Hoek-Brown uniaxial compressive strength of the intact rock (`hb`) |
| **hb_gsi**, **hb_mi**, **hb_d** | | Hoek-Brown Geological Strength Index, intact-rock constant m<sub>i</sub>, and disturbance factor D |

</div>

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

Any other **u** entry is rejected when the file loads.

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

**Tensile strength (t_cut).** The most tension the soil can carry. `0` means none, which
suits most soils.

- The LEM reads it when [Tension cutoff (LEM)](#run-options) is on: a slip surface cracks at
  the crest where the tension on its slices is larger. A blank cell sets no limit. See
  [Tension Cutoff](../lem/overview.md#tension-cutoff).
- The FEM always reads it. Blank lets an `mc` material carry the tension its envelope
  implies, c / tan φ, and leaves a `cp` material with no limit at all, which can hold a
  steep crest together in a strength reduction and raise the factor of safety. Set it for
  cohesive soils, and always when matching an RS2 or Plaxis model. See
  [Tensile strength in the SSRM](../fem/solver.md#tensile-strength-in-ssrm).

**Suction (phi_b, s_cap).** A positive **phi_b** adds strength s × tan φ<sup>b</sup>
from the suction s above the water table. Both engines read it, and only for `mc`,
`pow`, and `hb` materials with **u** = `piezo` or `seep`; a `cp` or `ratio`
material states an undrained strength and takes no suction credit. With `piezo`, the suction grows
without limit above the line, so **always set s_cap**. See
[Matric suction](../lem/overview.md#matric-suction-apparent-cohesion-above-the-water-table).

**Stiffness.** The FEM needs E > 0 and 0 < ν < 0.5 for every material.

### Standard deviations

**σ(γ)**, **σ(c)**, **σ(φ)**, **σ(c/p)**, **σ(d)**, and **σ(ψ)** are the standard
deviations used by the reliability analysis, each in the units of its property.
**σ(d)** and **σ(ψ)** are read only in a rapid drawdown analysis, where the
[Taylor series](../reliability/taylor.md) varies an `mc` material's d and ψ by them
along with its c and φ. Without rapid drawdown, d and ψ are not read, and neither
are their standard deviations.

![sheet_mat2.png](images/sheet_mat2.png)

### Seepage

These columns hold each material's hydraulic conductivity and unsaturated properties:

![sheet_mat3.png](images/sheet_mat3.png)

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **k1**, **k2** | [L/t] | Major and minor hydraulic conductivity. Equal values are isotropic |
| **alpha** | [deg] | Angle of the k1 direction from horizontal, usually 0 |
| **unsat** | | Unsaturated model: `lf`, `vg`, or `gard`, in any case. Blank means `lf`; any other word stops a seepage run |
| **kr0** | | Linear front (`lf`): the relative conductivity reached at suction head h0 |
| **h0** | [L] | Linear front (`lf`): the suction head, negative, at which the relative conductivity reaches kr0. A transient run also reads it for `gard` |
| **a** | [1/L] | With `vg`: van Genuchten α |
| **a** | [1/L]<sup>n</sup> | With `gard`: Gardner a |
| **n** | | Exponent of the van Genuchten or Gardner curve |
| **l** | | van Genuchten pore-connectivity exponent. Blank is 0.5 |
| **Ss** | [1/L] | Specific storage (transient only) |
| **Sy** | | Specific yield (transient; required where the water table can move through the material) |

</div>

Every seepage model is solved as saturated–unsaturated flow, so the water table finds its own
level whether or not the model has an exit face. A model with an exit face needs a complete
unsaturated law on every material. On a model without one, leave **unsat**, **kr0**, **h0**,
**a** and **n** all blank to hold a material saturated at any pressure; a law begun must be
complete. See
[Confined and unconfined problems](../seep/overview.md#confined-and-unconfined-problems).

Leave **Ss** and **Sy** blank for steady-state flow. With a
[**tseep** sheet](#worksheet-tseep), every material needs **Ss**. **Sy** is
needed on every material when the model has an exit face, and otherwise on each
material with an unsaturated law, since the water table can move through it. The
[seepage overview](../seep/overview.md) defines all of these, with typical
[van Genuchten values](../seep/overview.md#van-genuchten-model) by soil type.

---

## Worksheet: profile

The **profile** worksheet defines the slope geometry as a set of profile lines, for every type of analysis
(LEM, seepage, and FEM). Each line marks the top of a soil layer: the soil below it, down to the next line
beneath it or to the Max Depth, is the material assigned to that line. Enter the material ID from the **mat**
sheet in row 5 of each line's table; the material name in row 6 fills in from it.

![sheet_profile.png](images/sheet_profile.png)

To illustrate how profile lines define the geometry of a slope, consider the following slope with three
layers:

![profile_lines.png](images/profile_lines.png)

Enter the profile lines in order of increasing depth, from top to bottom, and list each line's points from
left to right. Each line needs at least two points; the coordinates are lengths **[L]**. In the example above,
the top profile line has three points, the next line has three points, and the last line has two points.

The **Max Depth** **[L]** in cell B2, at the top of the sheet, is an elevation: the horizontal base of the
model. An automated limit equilibrium search does not let the failure surface go below it, so it acts as a
bedrock surface. A profile-line model needs it. A workbook that leaves it blank still opens, and the model
checks stop a run until it is entered.

Each profile line also has an optional **Size** cell — a target finite-element size **[L]** for
the material zone that line builds, used only when a mesh is generated. Leave it blank and the
zone meshes at the global target size; set it and elements inside that zone are driven down to
the value given, growing smoothly back to the global size outside it. Use it to resolve a thin
or critical layer without refining the whole model. It has no effect on a limit-equilibrium run,
which does not mesh.

The template has tables for 15 profile lines, side by side. There is no limit on the number of lines: copy
more tables to the right as needed. Each table has 20 rows of XY coordinates, and you can add as many rows as
needed.

During analysis, xslope uses these lines to:

1. Construct the ground surface by finding the highest elevation at each x-coordinate
2. Determine slice geometry when a failure surface is intersected with the profile
3. Assign material properties to slices based on which layer they fall within
4. Build polygons for finite element meshing in seepage or FEM analysis

---

## Worksheet: polygon

The **polygon** worksheet is the alternative to the **profile** worksheet. Each material zone is
drawn as a closed polygon instead of a left-to-right line. Take the material zones from one sheet or
the other, never both. The polygon sheet also holds SSR zones, refine regions, and joint regions
(described below), and a model whose material zones are profile lines can have those too. In
Studio, the polygon row of such a model reads **Polygons (overlay)**.

![sheet_polygon.png](images/sheet_polygon.png)

Polygons suit geometry that stacked profile lines can't draw: dipping or irregular bedrock, a lens
of one soil inside another, a zoned dam, or a section drawn in CAD as closed regions.

Each polygon has its own block, side by side across the sheet:

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **Type** | | `material` (blank means this), `ssr reduce`, `ssr hold`, `ssr elastic`, `refine`, or `joints`. Only `material` is soil; the others are described below |
| **Mat ID** | | The material, from the **mat** sheet. The name below it fills in automatically. Grayed out unless Type is `material` |
| **Size** | [L] | Optional target mesh element size inside the polygon. Blank uses the global size |
| **x, y** | [L] | Vertices, one per row, at least three |

</div>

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

The soil around a search area holds the elements inside it, so a search area only one or two
elements thick gives a factor of safety that is too high. Give the `ssr reduce` polygon a Size
small enough that at least four elements span its narrowest width, then halve the Size and run
again; if the factor of safety moves by more than about 1%, refine further.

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

Leave its Mat ID blank; the [model checks](preflight.md) warn about a `joints` polygon that has one.

---

## Worksheet: piezo

The **piezo** worksheet defines up to two water lines used to compute pore water pressures. Every material on the
**mat** sheet whose pore pressure option is set to "piezo" takes its pore pressure from the line, in the limit
equilibrium and the finite element analysis alike. Use it for soils analyzed with effective-stress (drained)
strengths. Below the line, pore pressures are positive; above it, they are zero.

![sheet_piezo.png](images/sheet_piezo.png)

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

A line applies only between its two ends; XSLOPE does not extend it. Every slice base and mesh point in
a material set to "piezo" must lie between the line's ends, or the analysis stops with an error. So draw
the line across the whole section, along the water table as it actually lies: beyond a reservoir, the
water table carries on through the dam and under the ground downstream, below the surface. A material
that holds no water takes **none** instead, and a material set to "piezo" needs a line on this
worksheet.

The worksheet provides space for two lines, which supports rapid drawdown analysis:

- **Piezometric Line 1 (columns A–B)**: steady-state or initial condition
- **Piezometric Line 2 (columns D–E)**: post-drawdown condition. Only a rapid drawdown analysis reads it; every
  other analysis ignores it, wherever it is drawn

Each line has its own Type cell and requires at least two XY coordinate pairs **[L]**, ordered from left to right. The table
is formatted for 20 rows, but coordinates can be entered beyond the bottom of the table as needed.

A file with no Type cell treats its lines as **piezo**.

---

## Worksheet: circles

The **circles** worksheet defines circular failure surfaces for limit equilibrium analysis. Circular surfaces are
the most common assumption in slope stability analysis, and the only kind the Ordinary Method of Slices and
Bishop's Simplified Method can analyze. The sheet is formatted for 10 circular failure surfaces (rows 3-12), and
more can be added below. Each circle can be analyzed on its own, or used as a starting point for an automated
search for the critical failure surface, the one with the lowest factor of safety. A seepage or finite element
model can leave this sheet empty: only a limit equilibrium run needs a surface, here or on the **non-circ** sheet.

![sheet_circles.png](images/sheet_circles.png)

![circles.png](images/circles.png){width=1000px}

Each row in the circles table specifies one circular failure surface with the following
parameters:

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **Xo, Yo** | [L] | Coordinates of the circle center |
| **Option** | | Method for defining circle size: "Depth", "Radius", or "Intercept", in any case |
| **Depth** | [L] | Read when Option is "Depth": the elevation of the circle's lowest point, so the radius is R = Yo − Depth (not a depth below the ground) |
| **Xi, Yi** | [L] | Read when Option is "Intercept": a point the circle should pass through |
| **R** | [L] | Read when Option is "Radius": the circle radius, specified directly |

</div>

The cells an Option does not read are grayed.

A circle whose Option is blank or not one of the three, or whose Option names a cell left blank, has no size. The file still opens, and the
[model checks](preflight.md) refuse every limit equilibrium run that reads the circles sheet until the size is
entered.

During a limit equilibrium (LEM) analysis, XSLOPE performs the following steps:

1. Constructs the circular arc geometry from the parameters
2. Finds intersection points with the ground surface
3. Divides the arc into slices
4. Assigns material properties to each slice based on its position

An automated search can converge on a local minimum of the factor of safety that is not the global minimum.
The usual practice is to start the search from several locations and compare the results. XSLOPE does this
with the circles on this sheet: an automated search evaluates every circle, then continues from the one with
the lowest factor of safety. A good set of starting circles is one through the toe of the slope (for a steep
slope) and one at the base of each soil layer.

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

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **Entry X min / max** | [L] | X range the failure surface's crest-side (higher-ground) endpoint must fall in. |
| **Exit X min / max** | [L] | X range the toe-side (lower-ground) endpoint must fall in. |
| **Center box X min / max** | [L] | Left and right sides of the rectangle the circle centers are confined to. |
| **Center box Y min / max** | [L] | Bottom and top of that rectangle. The refining grid stays inside it, so the search cannot walk out. |
| **Max tangent depth** | [L] | The lowest **elevation** the circle's bottom (its tangent point) may reach. |
| **Min slip depth** | [L] | Minimum depth below the ground surface a surface must reach. Rejects shallow surficial "skin" mechanisms, whose factor of safety is depth-independent on a cohesionless face and would otherwise win. |

</div>

The same ten cells are edited in XSLOPE Studio by the **Search window** group under the
circles table (see [Editing inputs](../studio/editing.md)), which draws the entry and exit
ranges and the center box on its preview.

A range applies only when **both** of its ends are filled, and the center box only when all
four of its cells are; XSLOPE does not supply a missing end. A trial circle with one end
outside its entry or exit range is moved onto that range's nearer end, keeping its center, so
a surface whose critical position is on a limit is found there. A trial that misses both
ranges, or the tangent-depth limit, is rejected, so the reported minimum lies within the
window; the center box confines the search grid itself. Enter each range with
its smaller value first: the model checks stop a search on a range entered the other way round.

---

## Worksheet: non-circ

The **non-circ** worksheet defines a non-circular failure surface of any shape. Some slopes include thin layers
of especially weak soil, and a failure surface that runs largely along the weak layer can be more critical than
any circle. A non-circular failure surface is defined by a set of XY points, listed from left to right. The table
is formatted for 21 rows (rows 3-23), and extra rows can be added below it. The first and last points are the
ends of the surface and should lie on the ground surface.

![sheet_noncirc.png](images/sheet_noncirc.png)

![noncircular.png](images/noncircular.png)

The worksheet contains three columns:

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **X, Y** | [L] | Coordinates of points along the failure surface, defined sequentially from left to right |
| **Movement** | | Direction of movement constraint at each point (used in automated search) — a selector, not a numeric value |

</div>

Not every limit equilibrium method can analyze a non-circular surface:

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

A blank cell means Free. Any other word stops
the search with an error naming the point. The column is read only by the automated search; a single-surface run
analyzes the points as entered.

These moves are described in more detail in the [Automated Search Algorithms](../lem/search.md) section.

---

## Worksheet: dloads

The **dloads** and **dloads (2)** worksheets define distributed loads on the ground surface: traffic,
buildings, stockpiled material, or any other surcharge. In a limit equilibrium analysis, a distributed load
acts on the top of each slice beneath it, and adds to the driving force, the resisting force, or both,
depending on the slope of the ground and the direction of the load.

![sheet_dloads.png](images/sheet_dloads.png)

With **Water loads** on the [main](#worksheet-main) sheet set to `auto`, the default, XSLOPE supplies the
weight of water standing on the slope, and these sheets hold only other loads. With `manual`, the water on a
submerged slope is entered here as a distributed load too.

The **dloads** sheet holds the loads for an ordinary analysis, or for the first stage of a rapid drawdown
analysis. The **dloads (2)** sheet holds the loads for the second stage of a rapid drawdown analysis, and has
the same layout:

![sheet_dloads2.png](images/sheet_dloads2.png)

Each worksheet is formatted for 6 distributed loads, but additional loads can be added by copying and pasting more tables to the right. Each table is formatted for up to 19 points (rows 7-25), but additional rows can be added below the end of table if necessary.

Each distributed load is defined by a **Direction** and a series of points:

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **Direction** | | `normal` or `vertical`: which way the load pushes (below) |
| **X, Y** | [L] | Coordinates of points along the load distribution line, ordered from left to right |
| **N** | [F/L²] | Load intensity (force per unit area) along the line |

</div>

At least two points are required to define each load block.

**Direction** (`normal` or `vertical`) sets which way the load pushes:

- `normal`, the default (a blank cell means the same), applies it **perpendicular to the loaded line**.
  That is right for anything that acts as a pressure on a surface. Water does, so ponded water and
  reservoir loads always use `normal`.
- `vertical` applies the same intensity **straight down**. That is what a dead-weight surcharge does: a
  stockpile, a fill, or an equipment load presses down under gravity whatever the slope of the ground
  beneath it.

The choice matters only on an **inclined** loaded surface, where it can be large. On ground falling at
angle β, a `normal` load has a horizontal component of tan β times the load. On a 6° crest that is 11% of
the surcharge, pushed sideways into the hill: a restraining force that a surcharge does not apply. Both
readings carry the same total force and differ only in its direction. On level ground they are identical.

The direction is set per load block, so one model may mix them, such as a pond on the face and a stockpile
on the crest. The two sheets set it independently, so the two stages of a rapid drawdown may differ. The
direction applies to the limit equilibrium slices and to the finite element edge loads alike.

The load line usually follows the ground surface, with its points listed from left to right. For example,
consider the following load distribution:

![dist_loads.png](images/dist_loads.png){width=1000px}

The loads are per unit width of slope, perpendicular to the section. For a water load, the intensity at
each point is the unit weight of water times the depth of water above that point. In the example, each load
is its own table with its own points. Distributed Load #1, the surcharge, has two points with a normal force
at each. Distributed Load #2, the water load, has three points, with a normal force of zero at point 1, where
the water surface meets the slope, and the full force at points 2 and 3. A water load is entered this way
only with **Water loads** set to `manual`.

**Point order.** A line entered right to left gives the same answer as one entered left to right. XSLOPE
reverses a line whose X decreases throughout when it reads the file, and a `normal` load pushes
perpendicular to the line and into the ground, whatever the order of its points. A line whose X turns back
on itself, such as one around an overhang or a small backstep at a toe, cannot be reversed this way and is
used as entered.

---

## Worksheet: reinforce

The **reinforce** worksheet defines soil reinforcement elements such as soil nails, ground anchors, geosynthetic 
reinforcement, or tiebacks. These elements provide additional resistance to sliding by mobilizing tensile force
where the failure surface crosses them. Each reinforcement object is represented as a straight line defined by the XY coordinates of 
the endpoints. Each line also has a set of properties that define the type of support, the strength of the
reinforcement, and the anchorage at each end. The [Reinforcement Overview](../reinforcement/overview.md#the-columns)
describes every column, and [Reinforcement Types](../reinforcement/types.md) gives the entries for each kind of
support, with typical values.

![sheet_reinforce.png](images/sheet_reinforce.png)

![reinforce.png](images/reinforce.png)

The template is formatted for up to 30 reinforcement lines (rows 3-32), but additional rows can be added to the
table as needed.

---

## Worksheet: joints

The **joints** worksheet defines slip surfaces that carry no reinforcement: a rock joint, a bedding plane, the
contact between a facing block and the one beneath it, the back of a retaining wall against the soil behind it.
Each is a straight line between two points, and the finite element mesh is **split** along it, so the material on
one side is a separate body from the material on the other and the two can slide along it and part across it. The
reinforce sheet's `Joint` column does the same thing to a line that *does* carry a sheet; this worksheet is for the
lines that do not.

![sheet_joints.png](images/sheet_joints.png)

The template is formatted for up to 50 joint lines (rows 3-52), but additional rows can be added as needed. Every
column on this sheet is **FEM only** — the limit equilibrium engines do not read it, and a seepage analysis ignores
joints: water flows across a joint line as if it were not there.

Each joint line is defined by:

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **Label** | | Name used in error messages, summaries, and plots (optional). A [generated set](#joint-sets) names its rows `bed-01`, `bed-02`, … after the set they came from |
| **x1, y1** | [L] | Start point coordinates |
| **x2, y2** | [L] | End point coordinates |
| **c** | [F/L²] | Joint cohesion, zero or more. Blank is 0, which with a stated `phi` is the purely frictional contact a dry joint usually is |
| **phi** | [deg] | Joint friction angle, at least 0 and less than 90. **Required** |
| **c_res**, **phi_res** | [F/L²], [deg] | Residual cohesion and friction angle: what the joint keeps once it has slipped. Blank is the peak value; neither may exceed its peak |
| **dil** | [deg] | Dilation angle. Blank is 0, a joint that slides without opening |
| **t_cut** | [F/L²] | Tension cutoff, zero or more. Blank is 0, a contact that holds no tension at all |
| **kn** | [F/L³] | Normal stiffness of the interface. Blank derives it from the adjacent soil; a stated value must be greater than zero |
| **ks** | [F/L³] | Shear stiffness of the interface. Blank derives it from the adjacent soil; a stated value must be greater than zero |
| **Jred** | | Yes or No: whether a strength reduction reduces the joint's strength. Blank means Yes |

</div>

**phi.** It is required because `c` alone defaults to zero, so a blank `phi` would be a frictionless surface the two
sides slide along under any load at all.

**c_res, phi_res.** A rough surface shears through its asperities the first time it reaches its limit and does not
rebuild them, so the drop is instantaneous and permanent: the pair stays on the residual branch for the rest of the
run even where it later closes or unloads. A blank pair, at the peak value, is a joint with no residual branch at all.

**dil.** A rough joint rides up on its asperities as it slides, so a unit of slip opens it by $\tan$`dil`. Where the
material around it holds it closed that opening builds normal traction against `kn`, and with it shear strength;
where the sliding block is free to lift, it lifts.

**t_cut.** The joint **opens** when the normal traction passes it — carrying neither shear nor normal traction — and
closes again when the two faces come back into contact.

**kn, ks.** A blank `kn` is derived from the softer adjacent soil, $E_{adj}$ over a virtual thickness of 0.1 × the 1D
element size; a blank `ks` is derived the same way, from $G_{adj}$.

**Jred.** **No** holds the joint at full strength through a strength reduction — for a construction detail rather
than the design question. Blank or **Yes** reduces `c` and $\tan$`phi` by the trial factor along with the soil's,
which is the usual choice, and `t_cut` with them unless **Tension SRF** on the [main](#worksheet-main) sheet is
`NO`. Yes and No are read in any case; any other word stops a strength reduction run.

Joint lines may **meet**: at a T, at a crossing, at a corner, or end to end. Where they meet, each piece of
material around the meeting point stays a separate body. So a facing column with a joint on its back face, a joint
under its base, and a joint between each course of blocks can slide and tip the way a stack of blocks does, instead
of behaving as one solid.

Two joint lines may not lie **on** one another along part of their length. A joint line may not run along the outer
boundary of the section either, where there is material on one side only. The [model checks](preflight.md) report
both as errors, naming the lines.

The interface element, its constitutive law, the derived stiffnesses and what the results show are the same as for a
jointed reinforcement line: see
[Joints without reinforcement](../reinforcement/fem.md#joints-without-reinforcement).

### Generated sets {#joint-sets}

A jointed rock mass is rarely described one line at a time, so a whole **set** of them can be generated at once —
from Studio's [Build network](../studio/editing.md#build-network) dialog, or from `xslope.joints` in a script. A
generated line is an ordinary row on this sheet: it can be read, edited by hand, saved, and reloaded like a typed
one, and every analysis treats the two alike.

A generated row is marked only by its **Label**: the set's name and the row's place in the set, such as `bed-01`,
`bed-02`, …. The plots, messages, and report show that name. The settings the set was generated from are not
stored; the joint lines themselves are the input. To change a network, remove it (**Remove set** in Studio's joints
editor removes every row of the set the selected row belongs to) and build another. A label of any other form,
such as `base joint`, is a name you chose and belongs to no set.

---

## Worksheet: piles

The **piles** worksheet defines piles, piers and walls that resist a slide in shear and bending. Each is a straight
line between its two end points, vertical or battered. The end points can be entered in either order, and the higher
end is the head. The [Piles and Walls Overview](../piles/overview.md#the-columns) describes every column, and
[Pile and Wall Types](../piles/types.md) gives the entries for each kind of pile and wall, with typical values.

![sheet_piles.png](images/sheet_piles.png)

![Pile Example](images/pile_example.png){width=800px}

The template is formatted for up to 10 piles (rows 3-12), but additional rows can be added to the table as needed.

---

## Worksheet: lloads

The **lloads** worksheet defines line loads — concentrated forces applied at a point on the ground surface, per
unit width of slope. A typical use is the weight of a soil nail wall's shotcrete facing in a limit equilibrium
model, applied on the crest just behind the top of the face; in a finite element model, draw the facing as a
polygon instead
([A soil nail and a shotcrete facing](../piles/types.md#a-soil-nail-and-a-shotcrete-facing)). (For loads spread
over an area of the surface, use the **dloads** worksheet instead.)

![sheet_lloads.png](images/sheet_lloads.png)

The template is formatted for up to 20 line loads (rows 3-22). Each line load is defined by:

<div class="cell-table" markdown>

| Column | Units | Description |
| --- | --- | --- |
| **Label** | | Name used in error messages, summaries, and plots (optional) |
| **x, y** | [L] | Coordinates of the point where the load acts. The point must lie on (or within a small tolerance of) the ground surface |
| **P** | [F/L] | Force magnitude, per unit width of slope |
| **Angle** | [deg] | Direction of the force measured from horizontal in degrees. Leave blank for the default of **−90** (straight down — a weight) |

</div>

During limit equilibrium analysis, the load is applied to the slice whose top boundary contains the point, entering
the equilibrium equations as force components with a real moment arm (analogous to the pile force terms, but applied
at the top of the slice rather than at the failure surface). The finite element analysis applies it as a force at
the nearest mesh node ([Loads](../fem/overview.md#distributed-loads)).

---

## Worksheet: seep bc

The **seep bc** and **seep bc (2)** worksheets define boundary conditions for finite element seepage analysis. 
Boundary conditions 
specify where water enters or exits the domain and the magnitude of hydraulic head on the boundary. There are four 
types of boundary conditions: specified head, reservoir, specified flux, and exit face. **Specified head** boundaries correspond to free water on 
the face of the slope and the magnitude of the head is the height of water above the datum defined for the problem. 
**Exit face** boundaries are applied to the "downstream" side of the slope 
where water exits the slope. In the seepage solution, the phreatic surface intersects the exit face at 
some point (exit point) that is determined as part of an iterative solution process. For points on the exit face below 
the exit point, a head = elevation (zero pressure) condition is applied. For points on the exit face above the exit 
point, the head is determined by the pore pressure equation. 

![sheet_seepbc.png](images/sheet_seepbc.png)

The sheet holds ten tables, **Seep BC #1** to **Seep BC #10**, and each table is one
boundary. Its **type** cell in row 3 is a dropdown reading `head`, `flux`, `reservoir`, or
`exit face`; its value cell is directly to the right; and its points go in the **x** and
**y** columns below, from row 5 down to the first blank row. A table with no value and no
points is skipped, so the unused tables can be left as they are. The type determines how
the value is interpreted:

<div class="cell-table" markdown>

| Type | Units | Value |
|---|---|---|
| `head` | [L] | Specified head: a total head held at every node of the line at all times, even where that holds a node in suction |
| `reservoir` | [L] | A reservoir or tailwater **level**: nodes at or below the level are held at it; a node the water has covered and then uncovered by falling becomes a seepage (exit) face; a node the water has not reached is no-flow |
| `flux` | [L/t] | Specified flux: the **normal Darcy velocity**, **positive into the domain** |
| `exit face` | — | None: leave the value cell blank. Water may leave through the face at atmospheric pressure |

</div>

A `head`, `reservoir`, or `flux` table with points but a blank value cell still opens. The [model checks](preflight.md) refuse it for any run
that reads it: a seepage run, or a stability run with **Water loads** set to `auto`, which takes the pool from the
head boundaries.

Both `head` and `reservoir` values are total heads (the height of water above the datum). On a
line drawn at or below the value, the two behave identically. They differ only at a node of the
line that stands above the water:

- a `head` holds it at the level, in suction;
- a `reservoir` leaves it no-flow until the water reaches it, and makes it an exit face once the
  water has covered it and fallen back below it.

Use `reservoir` for a free-water face that rises or falls (a dam pool, tailwater, or a pond) and
`head` for a drained face or an imposed head that must hold whatever the elevation.

The model checks warn about a `head` line along the ground surface that is partly above the water
at some time in the run, because that part is held in suction and draws water out of the slope.
Give a pool face the `reservoir` type, and end any other head line at the water level. A side of
the model held at a uniform head is not reported, even where the ground line runs down that side.

A **specified flux** (Neumann) boundary prescribes the *rate* at which water crosses the
boundary instead of the head on it. The usual use is rainfall infiltration or recharge applied
to the ground surface, where the water table position is a result of the analysis and so
cannot be entered as a head. Two points to be careful about:

- The flux is a flow per unit *area* of boundary, not a total discharge spread over the
  boundary — a rate of 1×10⁻⁶ m/s applied along a 40 m surface admits 4×10⁻⁵ m³/s per meter of
  slope, not 1×10⁻⁶.
- The sign matters and is easy to get backwards. **Positive is inflow** (infiltration,
  recharge). A negative value withdraws water.

A flux is carried by the **edges** of its line, so a flux table needs at least two points, and
the line must run along the boundary of the mesh. Zero flux is the default condition on any boundary that is not
otherwise specified, so a flux boundary only needs to be defined where the flux is non-zero. A
model with no specified-head boundary and no exit face anywhere is singular — head would be
determined only up to an additive constant — and xslope does not solve it.

**A head held at a single point.** A `head` or `reservoir` table may have just one row of
coordinates. The head is then held at that one point: the mesher puts a node there, on a zone
edge or inside a zone, and the seepage analysis holds that node alone. This is how a toe drain,
a pipe drain, or a well point is entered. Points closer together than 1/10,000 of the model's
width or height, whichever is larger, count as one point, so two rows typed a hair apart are
also a single point rather than a very short line. A flux table needs at least two points: a
single point has no length to carry a flux. If the point is added after the mesh was built,
rebuild the mesh. The [model checks](preflight.md) refuse a single point that has no node under
it.

**Exit faces.** An exit face is optional, and a sheet may have several, each in its own
table, such as the seepage face on the downstream slope and the outlet of a drain. An exit face
may be a single point, such as the outlet of a lysimeter pan. The seepage analysis holds that
node at zero pressure while water flows out through it, and leaves it no-flow otherwise.

**Time-varying boundaries (transient).** A head or flux **value** cell may hold the *name* of a
time series defined on the [**tseep** sheet](#worksheet-tseep) instead of a number. The boundary
then follows that series through the run. A series is just a curve of numbers against time; the
table's own **type** cell decides whether they are heads or fluxes, so one series can drive several
boundaries. The name must match a series header on the tseep sheet exactly (if it does not, the
error lists the series names available), and a name is valid only when the file has a tseep
sheet. A constant boundary takes a plain number.

On a `head` table, the series is a head $h(t)$ held at every node of the line at all times. On a
`reservoir` table it is the rising and falling water level. Draw a series-driven `reservoir` line
over the *full* face the water can ever cover. At each time step:

- nodes under the water are held at the series level;
- nodes the water has covered and then uncovered become exit-face nodes, so the soil behind a
  newly exposed face, still saturated, can drain through it;
- nodes the water has not yet reached are no-flow.

See [head types](../seep/transient.md#head-types-head-and-reservoir). Ground under the water that the
line does not cover has no boundary condition and is no-flow, and the model checks warn when the
level rises above the top of the line onto such ground.

For a typical dam or levee, there is one upstream specified head boundary condition and a single downstream 
exit face. For flow beneath a sheet pile or a concrete dam, there is typically one upstream and one downstream
specified head boundary condition. Additional boundary conditions can be defined to represent the water level in an 
excavation, infiltration on the ground surface, etc. A sheet holds up to ten boundaries, in any mix of the four types. 
Each table is formatted for 20 points, but additional rows can be added below the end of the table if necessary.

For most analyses, only the main **seep bc** sheet is used. However, the **seep bc (2)** sheet is used for rapid drawdown 
analysis where a second seepage solution is used to calculate the pore pressures corresponding to the drawdown 
condition. It has the same layout as the main **seep bc** sheet:

![sheet_seepbc2.png](images/sheet_seepbc2.png)

During seepage analysis, xslope:

1. Builds a finite element mesh from the **profile** or **polygon** geometry
2. Applies specified head values at nodes on the specified head boundaries
3. Integrates any specified flux over the boundary edges it covers, into consistent nodal inflows
4. Applies exit face conditions where water exits
5. Solves the Laplace equation (∇·(k∇h) = 0) for hydraulic head at all nodes
6. Computes pore pressures (u = γw(h - y)) and flow velocities

For coupled seepage-LEM analysis, the computed pore pressures can be exported and later interpolated onto slice bases using the "seep" option in the **mat** worksheet.

See the [Seepage Analysis](../seep/overview.md) section for more details and the [samples](../seep/samples.md) 
section for sample input files illustrating various boundary conditions.

---

## Worksheet: tseep

The **tseep** worksheet defines a **transient** (time-dependent) seepage analysis: a set of time
series that drive time-varying boundary conditions, together with the controls for the transient
run. It is used only for seepage. **A filled-in tseep sheet is what makes a seepage analysis
transient** — leave the sheet empty (as it is in the blank template) and seepage is the
steady-state analysis described in the [seep bc](#worksheet-seep-bc) section.

![sheet_tseep.png](images/sheet_tseep.png)

This section documents the tseep sheet as an *input*. How the transient analysis is formulated and
solved — the storage term, the time-stepping scheme, the initial and boundary conditions, and the
saved output frames — is described in [Transient Seepage](../seep/transient.md).

**Time-series table** (left side of the sheet). The first column, headed **time** **[t]**, lists times in
increasing order, in the model's declared [time unit](#worksheet-main). Each remaining column is a
**named series**: the column header is the series name (the template ships with the default names
`t1`…`t5`, but any short name works — in the image above two have been renamed `reservoir` and
`rain`), and the cells beneath hold that series' values at the listed times. A
[seep bc](#worksheet-seep-bc) value cell references a series by this name, and the referencing
table's **type** decides whether the numbers are read as heads **[L]** or as fluxes **[L/t]** (matching
the seep bc type convention above) — so one series can drive several boundaries.

Each series is interpolated **linearly** between its values, and held constant before its first
time and after its last. A **blank cell** inside a series means "no breakpoint here" — the series
interpolates straight through it — so each series needs values only at its own breakpoints, and
independent series with different breakpoints can share the single time column (the `rain` series
in the image is blank at times where only `reservoir` changes). A **step change** is entered by
repeating a time on two consecutive rows with different values.

**Run controls** (right side of the sheet):

<div class="cell-table" markdown>

| Cell | Units | Description |
| --- | --- | --- |
| **duration** | [t] | The total time to simulate. It may extend past the last time in the table; series values are held constant beyond their last breakpoint |
| **save_interval** | [t] | The spacing between saved output frames. Leave blank for an automatic default (roughly 50 frames over the duration) |
| **stage_1**, **stage_2** | [t] | Optional times that couple a transient run to a rapid-drawdown stability analysis |
| **stability_time** | [t] | The optional instant at which a single-time LEM or FEM stability analysis with `u = seep` reads its pore pressures |
| **save_times** | [t] | An optional list of extra individual times, entered down the column, at which a frame is additionally saved — useful for capturing specific instants, such as the times at which a published verification result reports its values |

</div>

**stage_1, stage_2.** These are the two instants (for example the steady full-reservoir state at `stage_1` and the
drawn-down state at `stage_2`) whose pore pressures supply the two stages of the
[rapid-drawdown](../lem/rapid.md#transient-solution) calculation. Leave both blank when not doing rapid drawdown; if
you set one you must set the other, with `stage_1` earlier than `stage_2`.

**stability_time.** It serves a single-time [LEM or FEM stability analysis](../seep/transient.md#stability-time). Like
the stage times, it picks a frame out of the transient solution without changing the solution, and the run takes a
time step that ends exactly at it. **Leave it blank and a stability run reads the last saved frame**, usually the
drained end state. A run started from Studio can name a different instant for that run alone; storing it here makes
a script that reruns the model read the same frame.

A tseep sheet requires the **Time** unit on the [main](#worksheet-main) sheet to be set, and every
material to carry a specific storage `Ss` (with `Sy` as well wherever the water table can move through the material) — see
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
