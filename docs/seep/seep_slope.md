# Seepage and Slope Stability

This page shows how to connect a finite element seepage analysis to a slope stability analysis. The
seepage analysis calculates the pore pressure throughout the slope. The stability analysis then uses
those pore pressures to calculate the effective stress and the strength of the soil, so the factor of
safety accounts for the water flowing through the slope.

You can use the seepage results in either type of stability analysis: limit equilibrium, such as
Spencer's method, or finite element strength reduction. The sections below go through the steps in
XSLOPE Studio and then explain how each type of analysis uses the pore pressures, with an earth dam
as the example.

If the flow changes with time, you can use the results of a [transient seepage
analysis](#transient-seepage), either at one time or at every saved time to see how the factor of
safety changes. For a [rapid drawdown](#rapid-drawdown) analysis, you can use two seepage solutions,
one for before the reservoir drops and one for after.

## Running the analyses

Run the seepage analysis first, because the stability analysis reads its pore pressures. In XSLOPE
Studio:

1. Click **Materials** and set **u** to `seep` for each material that takes its pore pressure from
   the seepage analysis:

    ![The Materials editor with u set to seep for all three materials](../tutorials/images/combo01_studio_materials.png)

    A clay analyzed with its undrained strength takes `none` instead.
    [Pore pressures](../lem/overview.md#pore-pressures) describes the four choices.

2. In **Seepage** mode, click **Build Mesh**. Keep the quadratic triangles (`tri6`) if you will also
   run a finite element stability analysis. It uses the same mesh, and linear elements give a factor
   of safety that is [too high](../fem/overview.md#element-type-selection-and-volumetric-locking).

3. Click **Run Seep…**, then **Run**. Check the water table, the heavy black line, before you go on:

    ![The seepage solution for the Johnson Reservoir dam](../tutorials/images/combo01_seepage.png){width=1000}

4. Switch to **LEM** mode and click **Run LEM…** for limit equilibrium, or switch to **FEM** mode and
   click **Run FEM…** for strength reduction. Both read the pore pressures from the seepage solution.

[COMBO-1](../tutorials/combo01_seepage_stability.md) works through these steps for the Johnson
Reservoir dam.

Studio saves the mesh and the seepage solution next to the model, and loads them with it the next
time. For `dam.xlsx` they are `dam_mesh.json` and `dam_seep.csv`. You can change a strength or a slip
surface without running the seepage analysis again. If you change a conductivity or a boundary
condition, Studio clears the seepage solution, and you need to run it again.

A reservoir also presses on the face of the slope. XSLOPE adds that load for you; see
[Automatic water loads](../lem/overview.md#automatic-water-loads).

## Limit equilibrium {#worked-example}

Each slice takes the pore pressure at the middle of its base from the seepage solution:

![Pore pressure on the slice bases, from the seepage analysis](images/seep_sl_u_mapping.png){width=1000}

The pore pressure reduces the effective stress on the base of the slice, which reduces the friction
it can carry. A search with Spencer's method gives the Johnson Reservoir dam a factor of safety of
**1.277**. The blue band under the slip surface is the pore pressure on each slice:

![The critical circle from Spencer's method](images/seep_slope_lem_results.png){width=1000}

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, expected_fs=1.277, num_slices=50, tolerance=0.02 -->

<!-- test: file=files/xslope_rface_PIEZO_KEY.xlsx, type=single_circle, num_slices=40, fs_oms=1.338, fs_bishop=1.967, fs_janbu=1.754, fs_corps=2.686, fs_lowe=2.146, fs_spencer=1.981, fs_mprice=1.982 -->

<!-- test: file=files/xslope_rface_SEEP_KEY.xlsx, type=single_circle, num_slices=40, fs_oms=1.512, fs_bishop=2.111, fs_janbu=1.904, fs_corps=2.855, fs_lowe=2.306, fs_spencer=2.121, fs_mprice=2.122 -->

## Strength reduction

The finite element stability analysis runs on the same mesh as the seepage analysis, and every
element takes its [pore pressure](../fem/overview.md#pore-pressure-options) from the seepage
solution. That pressure stays the same while the soil strength is reduced. The factor of safety of
the dam is **1.277**, the same as with Spencer's method. The bright band is the soil that is shearing
at failure:

![Shear strain from the finite element analysis](images/seep_slope_fem_results.png){width=1000}

<!-- test: file=files/xslope_johnson_res.xlsx, type=fem_ssrm, expected_fs=1.277, tolerance=0.01, f_min=1.0, f_max=1.6, max_iter=16000, f_stand=1.271875, f_fail=1.28125, check=edges, expected_elements=1605, expected_nodes=3362 -->

The band closely follows the critical circle from Spencer's method. Both start high on the upstream face,
pass down through the core, and come out just beyond the downstream toe.

To run both analyses yourself, start from [xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx).
The download includes the mesh, the seepage solution, and the strength reduction results.

## Transient seepage

A [transient seepage analysis](transient.md) saves the pore pressures at a series of times,
and a stability analysis uses one of them.

### Analyzing one time step

Once the transient analysis has run, the **Run LEM…** and **Run FEM…** dialogs have a **Seepage
time** group at the bottom:

![The Run LEM dialog, with the Seepage time group at the bottom](../tutorials/images/combo03_studio_run_lem.png)

Under **Time**, choose one of these:

- **Saved frame**: one of the times the transient analysis saved, picked from the list below it.
- **Frame shown in the results viewer**: the time you are looking at in the **Seep · Transient** tab.
- **Another time**: any other time within the run. Studio repeats the transient analysis and saves
  that time as well.

The dialog starts on the last saved time unless the model names a different one. To store your
choice in the model, tick **Save as the model's stability time**. See
[Seepage time](../studio/analysis.md#seepage-time).

### Factor of safety versus time

To see how the factor of safety changes during the transient analysis, click **Run → Parametric…**
and set **Mode** to **Factor of safety vs time**. Studio runs a stability analysis at each saved
time, by limit equilibrium in LEM mode or strength reduction in FEM mode, and plots the results.
The dam in [COMBO-3](../tutorials/combo03_fs_vs_time.md) is weakest on day 35, before its reservoir
is fully drawn down:

![Factor of safety versus time during a reservoir drawdown](../studio/images/analysis_sensitivity_fs_time.png)

COMBO-3 works through that example, including the analysis of a single time step.
[Factor of safety versus time](../parametric/sensitivity.md#factor-of-safety-versus-time) describes
the options.

## Rapid drawdown

A rapid drawdown analysis needs the pore pressures before and after the reservoir drops, from one of
these:

- **Two steady solutions.** In **Seep BC**, enter the full reservoir in Set 1 and the lowered
  reservoir in Set 2. **Run Seep…** solves both. For `dam.xlsx`, Studio saves them as
  `dam_seep.csv` and `dam_seep2.csv`.
- **One transient solution.** Stage 1 uses a time when the reservoir is full, and Stage 2 a time
  after it drops.

In the **Run LEM…** dialog, tick **Rapid drawdown**. With a transient solution, two fields appear for
the **Stage 1 time** and the **Stage 2 time**. Strength reduction doesn't have a rapid drawdown
option.

[Rapid Drawdown Analysis](../lem/rapid.md#inputs-and-calculations) describes the method and the
strengths it needs, and [Rapid Drawdown from a Transient Solution](../lem/rapid.md#transient-solution)
covers the two times. [COMBO-2](../tutorials/combo02_rapid_drawdown.md) analyzes one dam both ways.

## Suction above the water table {#negative-pore-pressures}

Above the water table, the seepage analysis gives negative pore pressures, or suction. Both stability
analyses count suction as zero, because it disappears when the soil gets wet. To include the strength
it adds, see [Matric suction](../lem/overview.md#matric-suction-apparent-cohesion-above-the-water-table).

## From Python

Solve the seepage problem, add the mesh and the pore pressures to the model, and run either stability
analysis:

```python
from xslope.fem import build_fem_data, solve_ssrm
from xslope.fileio import load_slope_data
from xslope.mesh import build_polygons, build_mesh_from_polygons
from xslope.search import circular_search
from xslope.seep import build_seep_data, run_seepage_analysis

slope_data = load_slope_data("xslope_johnson_res.xlsx")

mesh = build_mesh_from_polygons(build_polygons(slope_data), 7.5, "tri6")
solution = run_seepage_analysis(build_seep_data(mesh, slope_data))

slope_data["mesh"] = mesh
slope_data["seep_u"] = solution["u"]

# Limit equilibrium
results, converged, path, circles = circular_search(slope_data, "spencer")
print(f"FS = {results[0]['FS']:.3f}")   # FS = 1.276

# Strength reduction
result = solve_ssrm(build_fem_data(slope_data, mesh))
print(f"FS = {result['FS']:.3f}")       # FS = 1.262
```

These factors of safety differ slightly from the ones above because this mesh is finer.

For a rapid drawdown, solve the second set of boundary conditions with
`build_seep_data(mesh, slope_data, seep_bc=2)` and store its pressures in `slope_data["seep_u2"]`.
For a transient analysis, [Stability time](transient.md#stability-time) shows how to choose the time.
[Seepage Analysis](overview.md#usage) shows how to save the mesh and the solution, so that
`load_slope_data` reads them the next time.
