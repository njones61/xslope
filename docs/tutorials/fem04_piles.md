---
title: "Tutorial FEM-4 — Piles: LEM vs FEM"
description: "Two rows of drilled shafts and a sheet pile wall on the same slope, each put through both of XSLOPE's engines — why a plane-strain finite element model turns a discrete pile row into a continuous wall, what the pile tip and the shafts' own moment capacity do to what the two engines say about the same shafts, and the moment, shear and deflection a wall carries, which no limit equilibrium analysis can report."
---

# Tutorial FEM-4 — Piles: LEM vs FEM

Here we look at which of XSLOPE's two engines models which kind of pile, and why
that is a question about the structural member itself — the pile row or the wall
— rather than a matter of preference.
Both engines read the same pile rows out of the same file, and they build
different things from them. The example is the slope of LEM-12: 20 ft of clay at
1:1, held by two rows of 2 ft drilled shafts at 6 ft centers.

![A 20 ft clay slope stabilized by two rows of 2 ft drilled shafts at 6 ft centers](images/fem04_piles_problem_sketch.png){width=1000}

A **limit equilibrium** method adds one force where a trial surface crosses a
pile. With the **Ito & Matsui (1975)** method that force is not entered: it is
computed from the pile diameter `D` and the center-to-center spacing `S`, from a
plasticity solution for soil squeezing *between* adjacent piles, and recomputed
for every trial surface.

A **finite element** method meshes the pile into a chain of beam elements
sharing nodes with the soil around it, and divides the beam's axial stiffness
*EA* and its bending stiffness *EI* by `S` so that both are stated per unit
width of section. Nothing is prescribed. The beam carries whatever the deforming
soil pushes onto it, over its whole length rather than at one point, and the run
reports the moment, shear, deflection and soil reaction down the member.

A two-dimensional analysis is **plane strain**: every member in it is
continuous out of plane, so a discrete row put into the finite element engine
is a wall with no gaps for soil to squeeze through. A beam model computes what
the limit equilibrium force assumes — whether the shaft can develop the moment
its capacity allows — which turns out to depend on what holds the pile at its
ends. We measure both below.

Work through [LEM-12](lem12_piles.md) first: that is where we build the pile
model used in the first half, and it covers the Ito & Matsui force, the
structural capacities that cap it, and what spacing does to a limit equilibrium
answer. Strength reduction, meshing for a stability run and the controls on the
Run FEM dialog are covered in [FEM-1](fem01_strength_reduction.md). Neither is
repeated here. [LEM-9](lem09_tieback_wall.md) is useful background for the second
half, where a wall appears: there the soldier pile is entered the other way, with
the force stated directly per foot of wall.

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Finite element (strength reduction)</p></div>
<div class="tgt-tile"><span class="tg-label">Build &amp; explore</span><p>~60 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn which engine models which kind of pile: why a plane-strain
model turns a discrete row into a wall, what the pile tip and the shafts'
capacity do to the finite element answer, what spacing does to both engines, and
how to model a continuous wall and read the moment, shear and deflection it
carries.
</div>
<p><span class="tg-pill">piles</span><span class="tg-pill">Ito &amp; Matsui</span><span class="tg-pill">pile spacing</span><span class="tg-pill">head and tip fixity</span><span class="tg-pill">beam elements</span><span class="tg-pill">smeared stiffness</span><span class="tg-pill">plane strain</span><span class="tg-pill">sheet pile wall</span><span class="tg-pill">continuous member</span><span class="tg-pill">strength reduction</span><span class="tg-pill">quadratic triangles</span><span class="tg-pill">1D element size</span><span class="tg-pill">shear strain</span><span class="tg-pill">moment and shear profiles</span></p>
<div class="tgm-model" markdown>
**Pile row model** — [xslope_piles.xlsx](../lem/files/xslope_piles.xlsx), the
completed model from [LEM-12](lem12_piles.md). It already has both engines'
inputs, so we enter nothing in the first half

**Bare slope** — [xslope_pile_wall_start.xlsx](files/xslope_pile_wall_start.xlsx),
the slope with no structural member in it; we run it first, as the baseline both
halves measure against, and build the wall on it

**Wall completed model** — [xslope_pile_wall.xlsx](files/xslope_pile_wall.xlsx),
the same file with the wall row entered; open it to skip to
[the wall's run](#re-meshing-and-running-again). Neither wall file has a
mesh, so both are meshed on the page

Each strength reduction run below takes from well under a minute to a few
minutes, depending on the machine; only the slow ones are called out below.
</div>
</div>

---

## The slope

The slope is a single medium-stiff clay — γ = 120 pcf, c = 200 psf, φ = 20° —
standing 20 ft at 1:1 over a rigid base 10 ft below the toe, with no water in
it. Two rows of 2 ft drilled shafts at 6 ft centers run down through the face to
the base, the lower at 5 ft from the toe and the upper at 10 ft. Each shaft is a
reinforced concrete section with 46,000 lb of shear capacity and 60,000 lb·ft of
moment capacity.

The clay's E and ν and the shafts' modulus are already in this model, so both
engines run on it as it stands.

### The slope on its own

First the slope with nothing in it, both ways. Download
[xslope_pile_wall_start.xlsx](files/xslope_pile_wall_start.xlsx) and open it with
**File → Open…**:

![The bare slope: the same section with nothing in it](images/fem04_inputs_wall.png){width=1000}

The mode strip opens on **LEM**. **Run → Run LEM…**, `Spencer`, `Auto search`,
40 slices, **Run**: **FS = 1.149**, the same search we run on this bare slope in
[LEM-12](lem12_piles.md#what-the-two-rows-are-worth).

![Spencer's critical circle on the bare slope](images/fem04_lem_solution_bare.png){width=1000}

<!-- test: file=files/xslope_pile_wall_start.xlsx, type=circular_search, method=spencer, num_slices=40, expected_fs=1.149, tolerance=0.005 -->

Switch the mode strip to **FEM**, click **Run → Build Mesh…** and **Build**: the
file declares **Quadratic triangles (tri6)** with **Auto-size from geometry** off
at `2`, and the mesh comes out at **3,154 nodes and 1,509 triangles** with no
beam elements. Then **Run → Run FEM…** — the file declares the bracket too, so
**F min (SSRM)** and **F max (SSRM)** open on `1.00` and `2.00` — and **Run**.
**FS = 1.137**.

![The strength-reduction mechanism at failure on the bare slope](images/fem04_fem_shear_bare.png){width=1000}

The band runs from the toe to the crest, the same surface Spencer found.

<!-- test: file=files/xslope_pile_wall_start.xlsx, type=fem_ssrm, expected_fs=1.137, element_type=tri6, target_size=2, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=FEM-4-bare-ssrm, f_stand=1.1328125, f_fail=1.140625, check=edges, expected_elements=1509, expected_nodes=3154 -->

The two engines are 0.012 apart on the bare slope, so the larger differences below
come from how each models the piles or the wall.

## The discrete pile row

Now the two rows of drilled shafts from [LEM-12](lem12_piles.md), through both
engines.

### Opening the model and reading the pile rows

Download [xslope_piles.xlsx](../lem/files/xslope_piles.xlsx) and open it with
**File → Open…**:

![The pile model as it opens: two rows through the face and the starting circle](images/fem04_inputs_piles.png){width=1000}

Open **Piles** in the **Inputs** dock and click **Table view**, with both **Show
parameters for:** toggles ticked:

![The two pile rows with both usage bands shown](images/fem04_studio_piles_table.png)

The header colors say which engine reads each column:

- **Green, limit equilibrium only**: `H` and `Appl`. `H` is blank, so the force is
  computed by Ito & Matsui from `D`, `S`, and the soil
  ([LEM-12](lem12_piles.md#the-pile-rows)).
- **Blue, finite element only**: `E`, `I`, `Area`, and `Head` and `Tip`, how each end is
  held. With `I` and `Area` blank, the engine derives a solid circular section from
  `D`; enter them for a pipe or H-pile.
- **Red, both**: `D`, `S`, `Vcap`, and `Mcap`. In the finite element run `S` divides the
  stiffness and capacities to per foot of slope, but it can't model soil arching
  between the piles.

Click **Cancel**.

### The limit equilibrium answer

Click **Run → Run LEM…**, set **Method** to `Spencer` and **Analysis** to
`Auto search`, and click **Run**:

![Spencer's critical circle, with the two pile crossings marked](images/fem04_lem_solution_piles.png){width=1000}

**FS = 1.845**, on a deep circle that crosses both rows (the red dots). The rows
deliver **4,382.5 lb/ft** — 15,307 lb from each shaft of the lower row and 10,987 lb
from each of the upper, both limited by the shafts' moment capacity
([LEM-12](lem12_piles.md#how-the-force-is-computed)).

<!-- Spencer's 1.845 on this same file at 40 slices is locked by the seven-method tag on docs/tutorials/lem12_piles.md (fs_spencer=1.845); not duplicated here. -->

### The finite element answer

Switch the mode to **FEM** and click **Run → Build Mesh…**. Leave **Quadratic
triangles (tri6)**. Untick **Auto-size from geometry** and set **Target element size**
to `2`, and click **Build**.

The mesh comes out at **3,180 nodes and 1,521 triangles**, with the two pile
rows carried in as constraints and discretized into **18 beam elements** — 8 on
the lower row and 10 on the upper one:

![The pile-row mesh: tri6 at 2 ft, the two rows as chains of beam elements on element edges](images/fem04_mesh_piles.png){width=1000}

Each shaft stands on the rigid base, held in place but free to rotate. Open
**Piles**, click **Table view**, set `Tip` to `pinned` on both rows, and click
**OK**. The mesh is unaffected.

Click **Run → Run FEM…**

![Run FEM on the meshed pile model](images/fem04_studio_run_fem_piles.png)

The one note says the engine is deriving the solid circular section. Set **F min
(SSRM)** to `1.00` and **F max (SSRM)** to `2.00`, the bracket every run on this page
uses, and click **Run**.

**FS = 1.363**. Spencer's method gave 1.845 on the same file.

<!-- test: file=../lem/files/xslope_piles.xlsx, type=fem_ssrm, expected_fs=1.363, element_type=tri6, target_size=2, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=FEM-4-piles-ssrm, f_stand=1.359375, f_fail=1.3671875, check=edges, expected_elements=1521, expected_nodes=3180 -->

![The mechanism at failure, with the pile rows colored by shear force](images/fem04_fem_shear_piles.png){width=1000}

The band starts beyond the toe, runs down to the base at the pile tips, and comes back
up behind the upper row to its head. It never passes *through* a row: in plane strain
each row is a continuous wall. The soil carries both rows with it, each rotating about
its pinned toe.

### Head and tip fixity

`Head` and `Tip` say how each end of the shaft is held:

| Setting | Translation | Rotation | Models |
| --- | --- | --- | --- |
| `free` | free | free | an end nothing holds |
| `pinned` | held | free | a tip bearing on a hard stratum |
| `unrotated` | free | held | an end that moves but can't rotate |
| `fixed` | held | held | a tip socketed into rock, or a head in a cap beam |

These shafts have no cap beam, so the head stays `free`. (A fixed head would give
1.496.) The tips sit on the base, which already holds them in place, so only
`fixed` changes anything there.

Click **1D Details…** and select the upper row:

![The upper row's 1D Details at failure with the tip pinned: a straight-line rotation about the toe, moment zero at both ends and peaking mid-shaft at 44% of capacity](images/fem04_piles_profile_pinned.png){width=1000}

The shaft swings about its pin as a rigid bar. The moment peaks 16 ft below the head at
4,427 lb·ft per foot of slope, 26,562 lb·ft per shaft, 44% of the 60,000 lb·ft
capacity.

Open **Piles**, set `Tip` to `fixed` on both rows, and **OK**. Run the same
bracket again.

**FS = 1.410**. Holding both toes adds 0.047, and the shafts' own capacity
limits the gain: six of the 18 beam elements now stand at their moment capacity.
The shearing has moved to a compact band under the rows:

![The pile rows with both tips fixed, at the captured mechanism: a compact band of shear strain around and below the two socketed toes](images/fem04_fem_shear_piles_fixed.png){width=1000}

In **1D Details…**, select the upper row and set **Field state** to **Last
converged**:

![The upper row's 1D Details with the tip fixed, at the last converged state: bending against the restraint, the moment at capacity from 16 ft down to the toe](images/fem04_piles_profile_fixed.png){width=1000}

The head moves 0.19 ft and the displacement profile is curved: the shaft bends. The
moment reaches the 10,000 lb·ft per foot that is M<sub>cap</sub> ÷ S about 16 ft below
the head and holds it to the toe, where the sections have hinged. The largest shear is
1,062 lb/ft at 9 ft. Held at its toe, the shaft develops the full capacity the limit
equilibrium method assumed.

Set `Tip` back to `pinned` on both rows before going on.

### What decides the finite element answer

Changing one thing at a time on both rows:

| Change | FS |
| --- | :---: |
| the file as it stands | 1.363 |
| shaft modulus `E` × 100 | 1.363 |
| shaft modulus `E` ÷ 100 | 1.363 |
| `Vcap` and `Mcap` cleared | 1.363 |
| `Head` set to `fixed`, tips still pinned | 1.496 |
| `Tip` set to `fixed` | 1.410 |

Neither the shafts' stiffness nor, as built, their capacity changes the answer.
Holding an end does.

### What spacing does to each engine

Spacing separates the two engines most. Sweeping `S` on both rows from 3 to 12 ft
(S/D 1.5 to 6; the 3 ft point is below Ito & Matsui's range and raises a warning,
[LEM-12](lem12_piles.md#what-the-spacing-is-worth)):

![Factor of safety against pile spacing: the limit equilibrium curve and the two strength reduction lines](images/fem04_spacing_sweep.png){width=800}

The limit equilibrium answer falls 36%, from 2.195 to 1.410. With pinned tips the
strength reduction answer barely moves; with fixed tips it falls once the widening
spacing thins the moment capacity per foot. The pinned model still responds to
spacing in what the shafts carry. Each row below is read at that spacing's captured mechanism:

| S (ft) | *EI*/S (lb·ft²) | Peak moment per unit width (lb·ft/ft) | Peak moment per shaft (lb·ft) | Fraction of M<sub>cap</sub> |
| :---: | :---: | :---: | :---: | :---: |
| 3 | 1.357 × 10<sup>8</sup> | 4,752 | 14,256 | 24% |
| 6 | 6.786 × 10<sup>7</sup> | 4,752 | 28,512 | 48% |
| 12 | 3.393 × 10<sup>7</sup> | 5,000 | 60,000 | 100% |

The moment per foot of slope holds steady, so the moment per shaft grows with the
spacing, until at 12 ft the shafts reach their full capacity.

### Comparing the two answers {#which-answer-is-right}

The limit equilibrium force assumes each shaft develops its full moment capacity. The
finite element run computes how much the end restraint actually lets it develop: 48%
with a pinned toe (1.363), all of it socketed (1.410). Both stay well under Spencer's
1.845. And only Ito & Matsui models the soil arching in the gaps, which a plane-strain
wall doesn't have.

### A benchmark with a three-dimensional answer {#the-one-problem-with-a-three-dimensional-answer}

One benchmark has a three-dimensional answer: Cai & Ugai (2000), a 10 m slope with a
row of 0.8 m piles at S/D = 3, modeled pile by pile
([VP106](../verification/rocscience.md#vp106),
[VP106 FEM](../verification/rocscience.md#vp106-fem)):

| Case | XSLOPE SSRM (2D beam) | Cai & Ugai 3D FE |
| --- | :---: | :---: |
| No pile | 1.136 | 1.14 (−0.4%) |
| Pile at S/D = 3, free head | 1.578 | 1.36 (+16.0%) |
| Pile, head rotation restrained | 1.594 | 1.45 (+9.9%) |

The strength reduction rows are
[vp106a_fem.xlsx](../verification/files/rocscience/vp106a_fem.xlsx),
[vp106c_fem.xlsx](../verification/files/rocscience/vp106c_fem.xlsx) and
[vp106c_fem_fix.xlsx](../verification/files/rocscience/vp106c_fem_fix.xlsx). With no
pile the two agree. With the row, the plane-strain model credits it ×1.389 against the
3D ×1.193. On the same slope
([vp106a.xlsx](../verification/files/rocscience/vp106a.xlsx),
[vp106c.xlsx](../verification/files/rocscience/vp106c.xlsx)) a Bishop search reads 1.143
with no pile and 1.450 with it, a credit of ×1.269. Both two-dimensional routes overstate the row, the
limit equilibrium one by less. For a discrete row, take the factor of safety from the
limit equilibrium engine, and use the finite element run to see what the shafts carry.

---

## The continuous wall

The second half is the case the finite element engine is right for: a member that is
continuous out of plane. The same slope, with the two rows replaced by one **sheet pile
wall** from (10, 10) down to the base at (10, −10):

![A 20 ft clay slope with a PZ-27 sheet pile wall at x = 10 from the face to the rigid base](images/fem04_wall_problem_sketch.png){width=1000}

It is a PZ-27 steel sheet pile, with properties per foot of wall:

| Property | Value | From |
| --- | :---: | :---: |
| E | 4.176 × 10<sup>9</sup> psf | 29,000 ksi |
| I | 0.00888 ft⁴/ft | 184.20 in⁴/ft |
| Area | 0.0551 ft²/ft | 7.94 in²/ft |
| M<sub>cap</sub> | 152,000 lb·ft/ft | F<sub>y</sub> 50,000 psi × Z 36.49 in³/ft |

M<sub>cap</sub> is the yield strength times the plastic section modulus
([Pile and Wall Types](../piles/types.md#sheet-pile-wall)). The beam stays elastic
up to it and then hinges.

### Adding the wall

Reopen [xslope_pile_wall_start.xlsx](files/xslope_pile_wall_start.xlsx), the bare
slope. Open **Piles**, click **Table view**, and click **Add pile**. Type
`sheet pile wall` over the new row's `Pile` label:

![The wall row: S = 1, no diameter, section constants entered directly](images/fem04_studio_wall_row.png)

Enter the geometry — `x1` 10, `y1` 10, `x2` 10, `y2` −10 — then `E`
`4176000000`, which the table shows as `4.176e+09` the next time it opens, `I` `0.00888` and `Area`
`0.0551` from the table above, `Mcap` `152000`, and `S` `1`. Leave `D` and
`Vcap` empty.

A wall has no gap, so its constants are already per foot and `S` is 1. `D` is blank
because `I` and `Area` are given. Set `Tip` to `fixed`, since a sheet pile is driven
into the base, and click **OK**.

### Re-meshing and running again

The wall is a mesh constraint, so rebuild the mesh: **Run → Build Mesh…** and
**Build**. The mesh comes out at **3,157 nodes and 1,510 triangles**, one triangle
more than the bare slope, with the wall discretized into **10 beam elements**:

![The wall mesh: tri6 at 2 ft, the wall as a chain of 10 beam elements](images/fem04_mesh_wall.png){width=1000}

Click **Run → Run FEM…**

![Run FEM on the meshed wall model](images/fem04_studio_run_fem_wall.png)

The bracket is already `1.00` to `2.00`. Click **Run**.

**FS = 1.730**. The wall takes the slope from 1.137 to 1.730.

<!-- test: file=files/xslope_pile_wall.xlsx, type=fem_ssrm, expected_fs=1.730, element_type=tri6, target_size=2, tolerance=0.01, f_min=1.0, f_max=2.0, benchmark=FEM-4-wall-ssrm, f_stand=1.7265625, f_fail=1.734375, check=edges, expected_elements=1510, expected_nodes=3157 -->

![The mechanism with the wall in place](images/fem04_wall_shear_fixed.png){width=1000}

The soil above the wall slides out over its top; below the head the soil barely
shears.

### What the wall carries

The finite element run also gives what the wall carries, which no limit equilibrium
analysis can. Click **1D Details…**, select the wall, and set **Field state** to
**Last converged**:

![Lateral displacement, shear, moment and soil reaction down the wall: a cantilever fixed at the base](images/fem04_wall_profiles_fixed.png){width=1000}

The **bending moment** is zero at the free head and largest at the fixed
toe — **83,939 lb·ft/ft**, 55% of what the section can carry: a cantilever. The
**shear** holds one sign, peaking at 6,060 lb/ft at 13 ft. The **soil reaction** pushes
the wall downslope above about 12 ft and back below it. The **lateral displacement** is
0.260 ft at the head.

Switch **Field state** to **At failure**, which is the state the panel opens on:

![The wall's profiles at failure: the moment at the toe at 82% of its capacity](images/fem04_wall_profiles_fixed_failure.png){width=1000}

The extra movement raises the toe moment to 124,919 lb·ft/ft, 82% of the capacity,
and the shear from 6,060 to 9,032 lb/ft, and its peak moves down 2 ft. Even at
collapse the wall has strength to spare: the soil above it fails first.

### A finer beam

Ten beam elements make the shear and soil-reaction curves kinked. **1D element size**
on the Build Mesh dialog refines the wall without refining the whole model:

![Build Mesh with a 1D element size of 0.5 ft](images/fem04_studio_build_mesh_1d.png)

Enter `0.5` in **1D element size** and **Build**: **40 beam elements**, with the soil
mesh refined along the wall to **2,418 triangles**. Run again (it takes longer):
**FS = 1.684**, with the toe moment at 76,055 lb·ft/ft, 50% of capacity. The curves
are now smooth:

![The same profiles on 40 beam elements](images/fem04_wall_profiles_refined.png){width=1000}

Refine the 1D size when the profiles are the deliverable, and read the factor of
safety from the refined run too: here it moved 0.046.

---

## Which engine for which member

| Member | Engine | What it gives |
| --- | --- | --- |
| Continuous wall (sheet pile, diaphragm, secant) | FEM, `S` = 1 | FS plus the wall's moment, shear, deflection, soil reaction |
| Contiguous or very close row | FEM, smear stated | the same, gap unrepresented |
| Discrete row at spacing | LEM, Ito & Matsui | FS per spacing, force per row, capacity checks |

Ito & Matsui holds for S/D between about 2 and 8, and the **Model checks** warn
outside it. For a discrete row, take the factor of safety from limit equilibrium,
and use the finite element run for what the shafts carry. Don't add Ito & Matsui's
pressure to the beam: that counts the same resistance twice. Either way, say how the
pile ends are held and enter the section's capacities.

---

## Conclusion

This tutorial covered:

- How each engine models a pile row: one computed force at the crossing in the
  limit equilibrium method, a chain of beam elements in the finite element
  method.
- Why a plane-strain model turns a discrete row into a continuous wall.
- Why the engines disagree on the pile rows, and what the toe condition and the
  shafts' own moment capacity each contribute to the finite element answer.
- What spacing does to each engine: a 36% swing in the limit equilibrium
  answer, and almost none in the finite element one until the shafts reach their
  moment capacity.
- How a continuous wall is entered and what the finite element engine reports
  for it that no limit equilibrium analysis can: moment, shear, deflection and
  soil reaction down the member.

**Where to go next:** [Piles and concrete piers in FEM](../piles/fem.md) gives
the beam formulation, the assembly and the applicability rule in full, and
[stabilizing piles in LEM](../piles/lem.md) gives the Ito & Matsui theory and
the same rule from the other side; in [LEM-12](lem12_piles.md) the pile row is
analyzed on its own. For a sheet pile wall checked against a published analysis,
see
[the SIGMA/W wall benchmark](../verification/geostudio.md#sigmaw-wall).
