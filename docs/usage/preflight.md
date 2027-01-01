# Model Checks

A missing input can stop a run, or let it finish with the wrong answer. If the weight of a
reservoir is left out, for example, the run still gives a factor of safety. XSLOPE checks the
model before each run and lists what it finds.

## Checks Before a Run

In XSLOPE Studio, every Run dialog has a **Model checks** column. Click a line to read the
full message, which says what is wrong and where to change it:

![The Run LEM dialog with one error and one warning](../studio/images/model_checks.png){width=885}

In this earth dam, the core has no unit weight, and the weight of the reservoir is missing.

| Finding | Description |
|---------|-------------|
| **Error** | The run would stop, or its answer would be wrong. **Run** stays off until you fix it. |
| **Warning** | The input may be a mistake. Read the message and decide whether it applies to your slope. The run can go ahead. |
| **Note** | XSLOPE used a default value, or an input has no effect. |

The list changes with the method and the options you choose, because each run needs different
inputs. Opening and saving a file don't run the checks, so you can save a half-built model
and finish it later.

### Sensitivity and Reliability Runs {#sweeps-and-reliability-runs-check-twice}

These runs check the model once, then check each new value they try. A sensitivity run skips a
value that has an error and says why in its results. A reliability run stops instead, because
it needs every value.

## What Is Checked {#what-is-checked}

XSLOPE makes more than 200 checks. This table gives examples for each kind of input. When a
check finds a problem, its message in the Run dialog explains it.

| Input | Examples |
|-------|----------|
| **Geometry** | No profile lines or polygons; zones that overlap; a profile line that doubles back |
| **Materials** | No unit weight or strength; a saturated unit weight below the moist one; `u = ru` with no ratio |
| **Units** | Unit weights of soil or water that don't fit the model's units |
| **Unusual values** | A modulus, Poisson's ratio, or rock strength far outside the range for that kind of material |
| **Water** | Standing water with no load, or loaded twice; a missing piezometric line, or one that stops short of the section |
| **Loads** | A load that is off the ground surface, or has only one point |
| **Seismic** | A coefficient outside the usual range of 0.05 to 0.3 |
| **Slip surfaces** | No circle or non-circular surface; a circle that misses the ground; a method that can't use the surface, such as Bishop's method on a non-circular one |
| **Tension cracks** | A crack deeper than the slope; water deeper than the crack; a crack in a finite element run, which doesn't use it |
| **Rapid drawdown** | No water or loads for the lowered pool; no material with `d` and `psi`; a pool that rises |
| **Two-stage seismic** | No material with `d` and `psi`; a seismic coefficient of 0 |
| **Reinforcement and piles** | No capacity or spacing; a line or pile that no slip surface crosses; no `E` or `Area` for a finite element run |
| **Mesh** | No mesh; linear elements in a finite element stress run; a layer too thin for its elements |
| **Seepage** | A conductivity of 0; no boundary conditions, or no difference in head; no unsaturated properties where there is an exit face |
| **Transient seepage** | No time unit, duration, or storage; a reservoir that rises past the end of its boundary line |
| **Finite element** | No modulus or Poisson's ratio; no tensile strength `t_cut`, which leaves the soil able to carry tension |
| **Joints** | A joint with no strength; a joint outside the section, or on top of another; a liner or flat sheet that the slope could slide along, modeled without a joint |
| **Reliability** | No standard deviations; a standard deviation larger than its mean |

## Fixes Studio Can Make {#remedies}

Studio can fix four kinds of problem for you. The finding shows a button, and Studio shows you
the change and asks before making it. You can undo it. For anything else, the message says
where to make the change.

| Button | Description |
|--------|-------------|
| **Add the water load…** | Adds the weight of standing water to the distributed loads |
| **Reverse it…** | Reorders a load or piezometric line that was entered from right to left |
| **Generate starting circles…** | Builds [starting circles](#circles) from the shape of the slope |
| **Generate a surface along the weak zone…** | Builds a [non-circular surface](#a-non-circular-surface-tracking-a-weak-layer) along the weakest layer, when one layer is clearly the weakest |

## Automatic Water Loads {#automatic-water-loads}

Standing water presses on the ground beneath it, and a stability analysis needs that load.
Choose where it comes from with **Water loads** in **Global parameters**, or on the main sheet
of the workbook:

| Setting | Description |
|---------|-------------|
| `auto` | XSLOPE works out the load from the water level in the model. This is the setting in a new file. |
| `manual` | You enter the load with the other distributed loads. Use it to match the loads in another program. |

With `auto`, plots of the model show the load in blue:

![An earth dam with the load from its reservoir drawn on the upstream face](../lem/sample_images/earth_dam_up_inputs.png){width=1000}

Enter only the other loads yourself, such as a surcharge or a footing. If you change a model
from `manual` to `auto`, delete the water loads you entered, or the water counts twice.

A model imported from [GeoStudio](geostudio.md), [Slide2, or RS2](rocscience.md) comes in with
the setting that suits it, so leave it as it is.

### Where the Water Level Comes From {#where-the-water-load-comes-from}

XSLOPE uses the first of these that the model has:

1. **Seepage boundaries.** A head or reservoir boundary drawn along the ground surface gives
   the water level. If the level changes with time, XSLOPE uses the level at the time of the
   stability run.
2. **The piezometric line.** Where the line is above the ground, the water is standing.

For the lowered pool in a [rapid drawdown](../lem/rapid.md) analysis, XSLOPE uses:

| Pore pressures from | Lowered pool from |
|---------------------|-------------------|
| Piezometric lines | Line 2 |
| Two steady seepage analyses | The second set of seepage boundaries |
| A transient seepage analysis | The first set of seepage boundaries, at the **Stage 2 time** |

### When to Enter the Load Yourself {#what-is-not-a-pool}

Set **Water loads** to `manual` in two cases:

- **The water goes on past the end of its seepage boundary.** The load stops where the boundary
  stops. In [Tutorial SEEP-1](../tutorials/seep01_sheetpile.md), for example, the water also
  covers a clay blanket that has no boundary on it. A warning tells you when the ground past
  the end of a boundary is below the water level.
- **A vertical wall has a different water level on each side.** XSLOPE can use only one level
  there.

## Starting Surfaces {#generating-a-starting-surface}

An automatic search needs a surface to start from, and Studio can build one. Run an
[automatic search](../lem/search.md) from it to find the critical surface.

### Circles

Click **Circles** in the **Inputs** tree, then **Generate starting circles…**. Studio adds a
circle through the toe and one that reaches the base of each layer. A dam gets circles on both
faces. A face of sand with no cohesion also gets a shallow circle, because its critical slide
runs just below the surface.

A circle needs room to come out at the ground inside the model. If Studio can't fit one, extend
the section past the toe and the crest by about twice the height of the slope.

### A Surface Along a Weak Layer {#a-non-circular-surface-tracking-a-weak-layer}

A slope over a weak layer tends to slide along the layer, which a circle can't follow. Click
**Non-circular pts**, then **Generate from the weak zone…**:

![A generated surface that runs along a soft clay layer and rises to the ground at each end](../tutorials/images/lem05_studio_generate.png){width=1100}

Studio compares the shear strength of each layer under the weight of the soil above it and
picks the weakest. If two layers are close in strength, it asks you to choose. The surface runs
just above the base of the layer and rises to the ground at the toe and behind the crest.
[Tutorial LEM-5](../tutorials/lem05_weak_layer_noncircular.md) works through this example.

## From Python {#running-it-yourself}

A script gets the same checks. An error stops the run with the message that Studio shows. To see
the findings without running the analysis:

```python
from xslope.fileio import load_slope_data
from xslope.preflight import preflight

slope_data = load_slope_data("my_slope.xlsx")
report = preflight(slope_data, "lem", {"surface": "circular", "method": "spencer"})
print(report.format())
```

The [preflight reference](../api/preflight.md) lists the other analyses and options, and the
[remedies reference](../api/remedies.md) shows how to apply a fix from a script.
