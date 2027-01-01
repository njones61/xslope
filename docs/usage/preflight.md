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

## Opening the Input {#open-the-input}

Most errors and warnings have a button, such as **Open Materials…** or **Open Piles…**, that
opens the input they are about. The input opens on top of the Run dialog, with the cursor on
the value to change. Change it and click **OK**. You are then back in the Run dialog, with your
settings as you left them, and the checks have run again.

If several rows have the same problem, the button opens the first one. If you change the
geometry, the mesh no longer fits the model, and the checks tell you to build a new one.

There is no such button when the setting to change is in the Run dialog itself, or when the
model needs a new mesh or a seepage run.

## Fixes Studio Can Make {#remedies}

Studio can fix seven kinds of problem for you. The finding shows a button, and Studio shows you
the change and asks before making it. You can undo it.

| Button | Description |
|--------|-------------|
| **Add the water load…** | Adds the [weight of standing water](../lem/overview.md#automatic-water-loads) to the distributed loads |
| **Delete the duplicate load…** | Removes a distributed load that repeats the standing water, when [water loads are automatic](../lem/overview.md#automatic-water-loads) and the same water was also typed in |
| **Move it onto the ground…** | Moves a distributed load or line load straight up or down to the ground surface |
| **Move it onto the boundary…** | Moves a seepage boundary line that just misses the edge of the soil onto that edge |
| **Reverse it…** | Reorders a load or piezometric line that was entered from right to left |
| **Generate starting circles…** | Builds [starting circles](../studio/editing.md#circles) from the shape of the slope |
| **Generate a surface along the weak zone…** | Builds a [non-circular surface](../studio/editing.md#non-circular-surface) along the weakest layer, when one layer is clearly the weakest |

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
