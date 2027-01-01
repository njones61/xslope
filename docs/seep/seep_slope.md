# Seepage and Slope Stability

Water seeping through a dam, a levee, or a hillside raises the pore pressure on a slip surface and
lowers the factor of safety. A seepage analysis computes that pressure everywhere in the section,
and a stability analysis can use it directly. For simple groundwater, a piezometric line is enough.
Use a seepage analysis when water flows through the slope and you can't be sure where that line
should be.

## Running both analyses

Both analyses use the same model. The seepage analysis goes first, because the stability analysis
reads its pore pressures. In XSLOPE Studio:

1. Click **Materials** and set **u** to `seep` for each material that takes its pore pressure from
   the seepage analysis:

    ![The Materials editor with u set to seep for all three materials](../tutorials/images/combo01_studio_materials.png)

    Materials can differ. A clay analyzed with its undrained strength takes `none`, for example.
    [Pore pressures](../lem/overview.md#pore-pressures) describes the four choices.

2. In **Seepage** mode, click **Build Mesh**. Keep the quadratic triangles (`tri6`) if you will also
   run a finite element stability analysis. It uses the same mesh, and linear elements give a factor
   of safety that is [too high](../fem/overview.md#element-type-selection-and-volumetric-locking).

3. Click **Run Seep…**, then **Run**. Check the water table, the heavy black line, before you go on:

    ![The seepage solution for the Johnson Reservoir dam](../tutorials/images/combo01_seepage.png){width=1000}

4. Switch to **LEM** or **FEM** mode and run the stability analysis.

[COMBO-1](../tutorials/combo01_seepage_stability.md) works through these steps on the dam shown
here.

Studio saves the mesh and the seepage solution next to the model, and loads them with it the next
time. For `dam.xlsx` they are `dam_mesh.json` and `dam_seep.csv`. You can change a strength or a slip
surface without running the seepage analysis again. If you change a conductivity or a boundary
condition, Studio clears the seepage solution, and you need to run it again.

A reservoir also presses on the face of the slope. XSLOPE adds that load for you; see
[Automatic water loads](../lem/overview.md#automatic-water-loads). If the reservoir level changes,
see [Rapid Drawdown](../lem/rapid.md) and [Transient Seepage](transient.md).

## How the pressures are used

In a limit equilibrium analysis, each slice takes the pore pressure at the middle of its base:

![Pore pressure along a slip surface, from the seepage analysis](images/seep_sl_u_mapping.png){width=1000}

The higher the pressure, the lower the effective stress on the base and the less friction it can
carry. In a finite element analysis, the soil takes its pressure from the same seepage solution
[throughout the mesh](../fem/overview.md#pore-pressure-options).

Above the water table, the seepage analysis gives negative pore pressures, or suction. XSLOPE counts
suction as zero, because it disappears when the soil gets wet. To include the strength it adds, see
[Matric suction](../lem/overview.md#matric-suction-apparent-cohesion-above-the-water-table).
{: #negative-pore-pressures }

## Example: Johnson Reservoir dam {#worked-example}

All three materials in this dam take their pore pressure from the seepage analysis. A search with
Spencer's method gives a factor of safety of **1.277**:

![The critical circle from Spencer's method](images/seep_slope_lem_results.png){width=1000}

<!-- test: file=files/xslope_johnson_res.xlsx, type=circular_search, method=spencer, expected_fs=1.277, num_slices=50, tolerance=0.02 -->

A finite element analysis by strength reduction also gives **1.277**. The bright band is the soil
that is shearing at the last stable trial:

![Shear strain from the finite element analysis](images/seep_slope_fem_results.png){width=1000}

<!-- test: file=files/xslope_johnson_res.xlsx, type=fem_ssrm, expected_fs=1.277, tolerance=0.01, f_min=1.0, f_max=1.6, max_iter=16000, f_stand=1.271875, f_fail=1.28125, check=edges, expected_elements=1605, expected_nodes=3362 -->

Both surfaces start high on the upstream face, pass down through the core, and come out just beyond
the downstream toe.

To run it yourself, start from [xslope_johnson_res.xlsx](files/xslope_johnson_res.xlsx). The download
includes the mesh and the seepage solution.

## Piezometric line or seepage analysis

The slope below is analyzed twice, with Spencer's method on the same circle. One run uses a
piezometric line drawn by hand, and the other a seepage analysis.

| Source of pore pressure | Factor of safety | Input file |
|:--|:--:|:--|
| Piezometric line | 1.98 | [xslope_rface_PIEZO_KEY.xlsx](files/xslope_rface_PIEZO_KEY.xlsx) |
| Seepage analysis | 2.12 | [xslope_rface_SEEP_KEY.xlsx](files/xslope_rface_SEEP_KEY.xlsx) |

<!-- test: file=files/xslope_rface_PIEZO_KEY.xlsx, type=single_circle, num_slices=40, fs_oms=1.338, fs_bishop=1.967, fs_janbu=1.754, fs_corps=2.686, fs_lowe=2.146, fs_spencer=1.981, fs_mprice=1.982 -->

<!-- test: file=files/xslope_rface_SEEP_KEY.xlsx, type=single_circle, num_slices=40, fs_oms=1.512, fs_bishop=2.111, fs_janbu=1.904, fs_corps=2.855, fs_lowe=2.306, fs_spencer=2.121, fs_mprice=2.122 -->

![The two water tables, and the pore pressure each gives along the circle](images/seep_slope_two_waters.png){width=1000}

The drawn line is up to 10 ft above the water table from the seepage analysis. It puts more pressure
on the deep part of the circle, so its factor of safety is lower. Drawn along the computed water
table, the line would give nearly the same answer as the seepage analysis.

Here the mistake is on the safe side. A line drawn too low gives a factor of safety that is too
high. So does a line at the water table where water flows up toward the toe, as it can from a sand
layer under clay: the pressure at depth is then higher than the water table suggests. Use a seepage
analysis in those cases.

## From Python

Solve the seepage problem, add the mesh and the pore pressures to the model, and run the stability
analysis:

```python
from xslope.fileio import load_slope_data
from xslope.mesh import build_polygons, build_mesh_from_polygons
from xslope.search import circular_search
from xslope.seep import build_seep_data, run_seepage_analysis

slope_data = load_slope_data("xslope_johnson_res.xlsx")

mesh = build_mesh_from_polygons(build_polygons(slope_data), 7.5, "tri6")
solution = run_seepage_analysis(build_seep_data(mesh, slope_data))

slope_data["mesh"] = mesh
slope_data["seep_u"] = solution["u"]

results, converged, path, circles = circular_search(slope_data, "spencer")
print(f"FS = {results[0]['FS']:.3f}")   # FS = 1.276
```

For a rapid drawdown, solve the second set of boundary conditions with
`build_seep_data(mesh, slope_data, seep_bc=2)` and store its pressures in `slope_data["seep_u2"]`.
[Seepage Analysis](overview.md#usage) shows how to save the mesh and the solution, so that
`load_slope_data` reads them the next time.
