---
title: "Tutorial LEM-1 — Simple Embankment"
description: "Build a single-material embankment in XSLOPE from scratch — with the AI assistant, in the Excel template, or in Studio — find its critical failure surface with Spencer's method, and learn to read the warnings that come with the result."
---

# Tutorial LEM-1 — Simple Embankment

The section below is a 20 ft embankment on a rigid foundation, one soil throughout,
with a 1:1 face and a level crest. Its strength is a cohesion of 500 psf and no
friction angle — a **total-stress undrained** strength.

![The embankment: 20 ft high on a rigid base with a 1:1 face, one soil](images/lem01_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>~10 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>35–40 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to build and run a slope stability model: how to
enter a section as profile lines with a material, how to search for the critical
circular surface, and how to read the result closely enough to catch what a
first model gets wrong.
</div>
<p><span class="tg-pill">profile lines</span><span class="tg-pill">one material</span><span class="tg-pill">Mohr-Coulomb</span><span class="tg-pill">starting circles</span><span class="tg-pill">circular search</span><span class="tg-pill">tension crack</span><span class="tg-pill">water in crack</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_simple_embankment.xlsx](../lem/files/xslope_simple_embankment.xlsx)</div>
</div>

---

## The problem

The problem features the following geometry and material properties:

**Material** — one material, Mohr-Coulomb (`mc`), at 125 pcf with c = 500 psf and
φ = 0. The columns are the `mat` worksheet's own, in its order, so the row goes in
as one block; the row order is the Mat ID. There are no pore pressures — `u`
stays `none` — so the table ends at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `soil` | 125 |  | `mc` | 500 | 0 |

**Geometry** — Profile Line 1, on material 1 (`soil`), one vertex per row:

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 20 | 20 |
| 60 | 20 |

The three vertices are the toe, the crest break — 20 ft up over 20 ft across, a
1:1 face — and the back of the crest. Maximum depth = `0`, the elevation of the
rigid base.

Each table above is laid out exactly as its destination — the template's
worksheets and Studio's editors, same columns in the same order. Select a
table's block of values, copy, and paste it straight into the sheet or editor
rather than retyping it.

---

## Choose how you want to build it

There are three ways to get this model into XSLOPE. They produce the same model —
pick one and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** — hand
   Studio's assistant the drawing (or a sentence describing the slope) and let it
   build the model, then check its work. The fastest path by a wide margin.
2. **[Build the Excel input file](#b-building-the-excel-file)** — fill in the
   template worksheet by worksheet. The next-fastest path, the most explicit one,
   and the one that shows you exactly what the file contains.
3. **[Build it in Studio](#c-building-the-problem-in-studio)** — enter the data
   through Studio's editors, watching the section redraw as you go.

Whichever you choose, rejoin at [Running the analysis](#running-the-analysis).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

### What you need first

The assistant is bring-your-own-model: it does nothing until you give it a provider
and credentials. That setup is a one-time job, described in
[The AI assistant](building_models.md#the-ai-assistant).

### Give it the problem

The drawing at the top of this page has what the assistant needs — height, face
inclination, unit weight, strength.

1. Right-click the problem figure at the top of this page and choose **Copy image**.
2. Click in the assistant's chat box and press Ctrl/Cmd+V to attach it.
3. Type `Build this model` and press **Enter**.

![The assistant reading the drawing and building the model](images/lem01_assistant.png){width=1500}

The assistant works by running short pieces of Python code, each shown in the
dock under **Ran code**, and after every one that changes the model it gets back
the input checks Studio runs before an analysis. In the figure, the checks after
the first snippet find one problem: that code worked out a starting circle and
printed it but did not store it, so the model has no failure surface yet. A later
step stores that circle and a second one through the toe — the two dashed
circles on the canvas.

A geometry this simple is faster to describe than to paste, and a sentence works with
a model that has no vision. Use this instead if you prefer:

<div class="prompt-block" markdown>
```text
Build a model for a simple slope on a rigid foundation. The slope is 20 ft high and the slope face is at an inclination of 1:1, with a level crest extending 40 ft back from the top of the slope. The slope is a uniform soil with a unit weight of 125 pcf and an undrained strength of c = 500 psf, phi = 0. Add a starting circle for a critical-surface search.
```
</div>

The assistant builds into the open project, not into a file: its work appears on the
canvas immediately, and each change it makes goes on the undo stack as its own
labeled step. Nothing is saved until you use **Save As**.

### Check its work

Now we read what it built against the section it was given, and correct it in the
same conversation — plain sentences work, and each correction is undoable.

- **φ = 0.** Check this first: it is the likeliest miss. The drawing states it, but
  a soil given a cohesion is easily given a friction angle as well. If the assistant
  supplied one, say: *"c = 500 psf is an undrained strength. Set phi to 0 and leave
  the pore pressure option at none."*
- **One material**, γ = `125` pcf, c = `500` psf, strength option `mc`.
- **No water.** There should be no piezometric line. If one was added, have it
  removed — with φ = 0 it cannot change the answer, but it is not part of the
  problem.
- **The ground surface** rises 20 ft over a 20 ft run, then runs level. The origin
  does not matter, only the height and the 1:1 face.
- **The maximum depth is at the toe elevation.** The hatched band under the toe is a
  rigid foundation, and it is easy to miss. If the maximum depth is blank or below
  the toe, say: *"The foundation is rigid — set the maximum depth to the elevation of
  the toe."*
- **A starting circle exists**, with its center above and behind the face — and its
  lowest point no lower than the maximum depth. On a rigid base the deep circle is
  *tangent* to the base, never past it. If a circle dips below, say: *"That circle's
  bottom is below the rigid base — set its depth to the base elevation."*
- **Units are declared Imperial**, so the plots label their axes in feet.

Then open the [completed model](../lem/files/xslope_simple_embankment.xlsx) beside
yours and compare. Continue at [Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy under
a name of your own.

We fill the worksheets in the order the model depends on them: `main` first, since
the unit system it declares is what every number after it means; then materials;
then geometry; then the failure surface.

### 1. The `main` worksheet

Most of this sheet is already right:

1. Confirm `main!D8` **Units** is `Imperial`. Choosing a unit system fills
   `main!D10` **Unit weight of water** with that system's value, `62.4` pcf here.
   XSLOPE never converts between systems — the declaration states what the numbers
   you type already mean, and drives the unit labels on the plots.
2. Leave **Tension crack depth**, **Depth of water in crack** and the two seismic
   coefficients, **kh** and **kv**, at `0`.
3. Leave `main!D25` **Water loads** at `auto`, which derives the weight of standing
   water from the water table rather than from a load you type. There is no water
   here, so it changes nothing — but it is the setting to leave alone.
4. Leave **LEM method** and **Number of slices** blank. A blank run option means
   *unspecified — use the default*, which is not the same as zero; you choose the
   method and the slice count at run time.

![The finished main worksheet](images/lem01_sheet_main.png)

### 2. The `mat` worksheet

In the `mat` worksheet, we name each of the materials in the model and enter their
properties, including unit weight and strength parameters. This problem has one
material, on the first row of the table. Enter (or copy-paste) the material
properties from the table above, as shown below:

![The finished mat worksheet](images/lem01_sheet_mat.png)

The ID is what the geometry will reference and the name is what the legends
show. **option** = `mc` is the traditional Mohr-Coulomb envelope, and c = 500
with φ = 0 is the undrained strength: the envelope is flat, so the strength is
500 psf at every depth. **u** = `none` means there is no pore pressure to
compute. The remaining columns belong to the other strength models and to the
finite element analysis, and none of them applies here: a blank cell and the `0`
the figure shows both reach the solver as zero.

### 3. The `profile` worksheet

A profile line is the *top* of a material layer: everything below it, down to the
next profile line or the maximum depth, is that layer's material. Geometry can be
entered as profile lines or as polygons — one closed region per material — but
profile lines are the faster input for simple layered geometry, and they are what
this model uses. That is why
entering the ground surface here defines the whole body of the embankment — one line
on material 1, with the rigid base closing it from below.

1. `profile!B2` **Max Depth** = `0`. This is an *elevation*, not a thickness: it
   places a horizontal rigid base at the toe of the slope.
2. Profile Line #1 — set its **Mat ID** to `1`, the ID you gave the material
   above, and enter (or copy-paste) the three ground-surface points from the
   table above into the `x` / `y` columns beneath, left to right.

![The finished profile worksheet](images/lem01_sheet_profile.png)

The sheet has table blocks for many profile lines; this model uses only the
first, and the rest stay empty.

### 4. The `circles` worksheet

Next, we enter a starting circle for the search. A starting circle is a *guess* at
the critical surface, and the search will refine it. A good strategy: put the
center's x-coordinate above the middle of the slope face, put its y-coordinate at
twice the slope's height, and size the circle so it just touches the rigid base —
here, a center at (10, 40). Enter the circle as shown below, with **Option** =
`Depth`. **Depth** is the *elevation of the circle's lowest point*, not a distance
below ground — so `0` sets the circle tangent to the rigid base, and the loader
forms the radius as R = Yo − Depth = 40.

![The finished circles worksheet](images/lem01_sheet_circles.png)

Save the file, and continue at [Running the analysis](#running-the-analysis) —
open the file in Studio and run it there.

---

## C — Building the problem in Studio {#c-building-the-problem-in-studio}

We start with **File → New**, an empty project, and work down the **Inputs** tree
in the order the model depends on: settings, then the material, then the geometry,
then the starting circle.

### 1. Global parameters

The global parameters declare what every number after them means. Click
**Global parameters** and set **Units** to `Imperial` — XSLOPE never converts
between unit systems; the declaration states what the numbers you type already
mean, and drives the unit labels on the plots. The unit weight of water fills
itself with `62.4`. Leave the tension crack and seismic fields at `0`. The
finished form has the units and nothing else — **Time** and the two FEM
fields stay empty on a limit-equilibrium model:

![The global parameters form](images/lem01_studio_global.png)

Click **OK**.

### 2. Materials

Here we name each material in the model and enter its properties — unit weight
and strength parameters. Everything else will reference the material by its ID,
which is why it comes first. This problem has one material. Click **Materials**.
The editor opens on **Table view**, a material per row. Above the table, the
**Show parameters for:** checkboxes set which inputs the editor shows. Tick
**LEM** and untick the others, then press **List view** for the per-material
form, and **Add**:

1. **Name** = `soil`.
2. **γ** = `125`.
3. **Model (option)** = `mc`, **c** = `500`, **φ** = `0`.
4. **Model (u)** = `none`. There is no pore pressure to compute.

Together c = 500 and φ = 0 are the undrained strength: the envelope is flat, so
the strength is 500 psf at every depth, whatever the normal stress.

![The materials editor on this problem's one material](images/lem01_studio_materials.png)

The strength plot beside the fields redraws as you type. Here it is a flat line at
τ = 500 — the picture of an undrained strength, and confirmation you entered the
one you meant.

### 3. Profile lines

A profile line is the *top* of a material layer: everything below it, down to the
next profile line or the maximum depth, is that layer's material. Geometry can be
entered as profile lines or as polygons — one closed region per material — but
profile lines are the faster input for simple layered geometry, and they are what
this model uses. Entering the
ground surface here therefore defines the whole body of the embankment — one line
on the material you just created, closed from below by the rigid base. Click
**Profile lines**, then **Add line**:

1. Set **Max depth (bottom boundary elevation):** to `0`. This is an *elevation*,
   not a thickness: it places a horizontal rigid base at the toe of the slope.
2. Set **Material:** to `1: soil`.
3. Enter `0, 0` in the blank row the new line starts with, then **Add row** twice
   and enter `20, 20` / `60, 20`. The three points are the toe, the crest break at
   the top of the 1:1 face, and the back of the crest.

There are two ways to enter a line: type or paste its points into the table, or
click them in the preview. Both fill the same table, and you can mix them. This
tutorial types them, since there are only three.
[LEM-6](lem06_polygon_geometry.md#c-building-it-in-studio) draws a zone by
clicking, with each corner snapping to a grid.

![The profile lines editor](images/lem01_studio_profile.png)

The preview redraws as you type, so a mistyped vertex shows up before you commit
it: the line in the material's color, and the hatched line marking the bottom
boundary at y = 0 beneath it. Click **OK**, and the canvas draws the same two
things. Profile-line geometry is drawn as lines; the shaded material zones you
may have seen in other XSLOPE figures are how *polygon* input is drawn.

![The canvas after the profile line](images/lem01_studio_canvas.png)

### 4. The starting circle

A starting circle is a *guess* at the critical surface, and the search will refine
it. A good guess puts the center's x-coordinate above the middle of the slope
face, its y-coordinate at twice the slope's height, and sizes the circle so it
just touches the rigid base. You can type that — or have it built for you.

Click **Circles**, then press **Generate starting circles…**. The generator reads
the geometry you just entered and proposes the same circle typed by hand on the
Excel path — center (10, 40), above the middle of the face at twice the slope height,
tangent to the rigid base.

The generator proposes **one circle through the toe, and one at the base of
each layer**. Here the two candidates share a center and differ only in radius,
and the one that survives is the layer-base circle: R = 40, tangent to the rigid
base at y = 0. Reaching the toe from that same center would take R = 41.23, which
puts the bottom of the circle 1.23 ft *below* the base, on ground the model does
not contain — the candidate the generator reports dropping *"for not daylighting
inside the model"*: its arc never comes back up to the ground surface inside
the section.

![The circles editor on the generated circle](images/lem01_studio_circles.png)

Audit what it made — the same check-its-work step as on the assistant path — and
click **OK**.

Continue below.

## Running the analysis

However you built it, the model is now the same. Before running anything, open
Studio's Inputs view and compare it against this — a geometry error is far cheaper
to find here than in a factor of safety:

![The finished model](images/lem01_inputs_geometry.png){width=1000}

The circle's center is at (10, 40), above the top of the frame; the red arrow is its
radius, drawn from the center down to the arc.

Click **Run LEM…**. Choose:

![The Run LEM dialog](images/lem01_studio_run_lem.png)

1. **Method** = `Spencer`, which the dialog opens on — the method that
   satisfies both force and moment equilibrium, and the one to reach for by
   default.
2. **Analysis** = `Auto search`. The search starts from your circle and refines
   toward the critical one. **Surface** below it is a fixed label reading
   `Circular`, not a choice: this model defines circles and no non-circular
   surface, so there is only one family to run.
3. Leave the slice count at its default of 40.
4. Click **Run**.

---

## Exploring the results

### The search result and its warnings {#the-search-result-and-the-warnings-that-come-with-it}

When the search completes, the search-results plot shows every circle it tried in
gray and the critical circle it settled on in red. A green arrow traces the path
the circle's center followed; on this model the center never leaves (10, 40), so
the starting circle is Spencer's critical circle and the arrow is only a green tip
at that point:

![The circular search](images/lem01_search.png){width=660}

Spencer's answer on that circle:

![Spencer's critical surface](images/lem01_solution_search.png){width=1000}

**FS = 1.282**. In Studio, the solution view also has an amber strip across the top
listing *admissibility warnings*: interslice tension, a line of thrust outside the
slices on about half the boundaries, and tension on the base of 4 slices near
the crest. These warnings mean the solution requires the soil near the crest to
carry tension, which soil cannot do.

### Comparing with Bishop's method {#reading-the-anomaly}

Now we run the same search with **Method** = `Bishop's Simplified`. Bishop satisfies
moment equilibrium only, and for a φ = 0 soil that has a useful consequence: on any
one circle, every moment-equilibrium method — Bishop, Spencer, Morgenstern-Price —
computes exactly the same factor of safety. This is true only when φ = 0. With
friction, the methods give different values on the same circle. So here, any
difference between their searches comes from which circles each method was able
to solve.

![Bishop's critical surface](images/lem01_solution_bishop.png){width=1000}

Bishop finds **FS = 1.215** on a smaller, shallower circle — radius 33.4 against
Spencer's 40.0, breaking out of the crest at x = 36 rather than x = 45 — and that
is a *lower* answer than Spencer's on the same model. Look at the crest end of
the surface: the last few slices' base-stress bars are drawn in red, meaning the
computed normal stress on the base is negative. The solution needs the top of the
slope to hold itself together in tension.

Because φ = 0 here, Spencer would also give 1.215 on Bishop's circle. It reports
1.282 because it could not solve that circle. The last lines of the Spencer run in
Studio's **Log** pane show this:

```text
[! unsolved trials] Spencer could not solve 49 of 173 trial surfaces (on 49, no interslice force inclination satisfies both force and moment equilibrium)
[! crest tension] Tension on the base of 4 slices near the crest. Consider adding a tension crack.
Critical FS = 1.282
Sliding mass = 60,984.2 lb/ft over 50.94 ft of failure surface
```

Spencer's method could not solve 49 of the 173 circles. Spencer has to satisfy both
force and moment equilibrium, and on those circles the tension near the crest is so
large that no solution satisfies both. The second line of the output gives the remedy:
a tension crack.

Neither Spencer's 1.282 nor Bishop's 1.215 is right. Both solutions put the clay
near the crest in tension: the top of the sliding mass hangs on the soil behind
it. Real soil cannot carry tension. It cracks. So both factors of safety count on
strength that is not there. The warnings, the red bars and the unsolved circles
all come from that tension.

### Adding a tension crack {#the-fix-is-in-the-ground-not-the-settings}

The remedy is to put the crack in the model, so that the solution no longer relies
on tension near the crest. For a soil with cohesion and no friction, the
theoretical depth of the tension crack is

$$ z_c = \frac{2c}{\gamma} = \frac{2 \times 500}{125} = 8 \text{ ft} $$

We add the crack to the model:

- **Studio** — open **Global parameters** and set **Tension crack depth** = `8`
  (leave **Water in crack** at `0`; the crack is dry).
- **Excel** — `main!D11` **Tension crack depth** = `8`, `main!D12` = `0`.
- **Assistant** — say: *"Add a dry tension crack 8 ft deep."*

The crack truncates every trial surface where it reaches 8 ft below the crest — the
model stops counting shear strength along the stretch the soil would have cracked
away from.

We run the Spencer search again:

![Spencer on the cracked model](images/lem01_solution_cracked.png){width=1000}

**FS = 1.084**, and this time the solution is clean: no amber strip, no red bars,
and the line of thrust (the dashed red curve) stays inside the sliding mass. The
Log still reports 2 of the 398 trial circles unsolved, against 49 of 173 before. Run
Bishop or Morgenstern-Price on the cracked model and they land on the *same* circle
and the *same* factor of safety: with no tension in the model, the methods agree.

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=8, tcrack_water=0, fs_spencer=1.084, fs_bishop=1.084, fs_mprice=1.084, tolerance=0.005 -->

The cracked answer is lower. 1.282 → 1.084 is a 15% drop: the uncracked model was
counting cohesion along a stretch of surface that the soil would in reality have
already torn open, so its answer was too high. The amber strip, the red bars and
the disagreement between methods on the uncracked run all pointed to the missing
crack.

### Filling the crack with water

A tension crack open at the crest can fill with water after rain. The water pushes
horizontally on the face of the crack, toward the slope, and adds to the forces
driving the slide. Assuming the crack is full of water is therefore more
conservative than assuming it is dry: it gives a lower factor of safety. We fill
the 8 ft crack to the top and run the search again:

- **Studio** — open **Global parameters** and set **Water in crack** = `8`.
- **Excel** — `main!D12` **Depth of water in crack** = `8`.
- **Assistant** — say: *"Fill the tension crack with water to its full 8 ft depth."*

The water pressure rises from zero at the crest to 62.4 × 8 = 499 psf at the bottom
of the crack, so the force on the crack face is the area of that triangle:

$$ P_w = \tfrac{1}{2}\gamma_w d_w^2 = \tfrac{1}{2} \times 62.4 \times 8^2 = 1{,}997 \text{ lb/ft} $$

where γw is the unit weight of water and dw the depth of water in the crack.
$P_w$ is the resultant of the triangular water-pressure distribution that
the figure below draws on the crack face. XSLOPE applies this resultant to the
slice against the crack, horizontally, at one third of the water depth (2.67 ft)
above the bottom of the crack.

![Spencer on the cracked model with the crack full of water](images/lem01_solution_crack_water.png){width=1000}

**FS = 1.013**, 6.5% below the dry-crack 1.084. The blue triangle at the crack is the
water pressure, with its arrows pointing into the sliding mass. Bishop and
Morgenstern-Price land on the same circle and the same 1.013. One base-stress bar is
red: the slice against the crack, where Spencer's solution puts about −645 psf of
tension on the base. With φ = 0 the strength along the base does not depend on the
normal stress, so the tension on that one slice does not change the factor of
safety. The line of thrust stays inside the sliding mass.

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=8, tcrack_water=8, fs_spencer=1.013, fs_bishop=1.013, fs_mprice=1.013, tolerance=0.005 -->

Set **Water in crack** back to `0` before going on; the rest of this page uses the
dry crack.

### Finding the minimum crack depth {#how-deep-does-the-crack-really-need-to-be}

The theoretical depth $z_c = 2c/\gamma$ is a hand-calculation estimate, and it
usually overshoots: it is derived for a level ground surface at active failure, and
the tension zone behind a real slope crest is shallower. A crack just deep enough
to eliminate the tension is the smallest change that fixes the model — anything
deeper removes strength the soil actually has.

We can find that depth with the search itself: re-run it at a few trial depths and
watch for the shallowest clean solution. The tension decreases gradually as the
crack deepens. On this slope 23% of the interior boundaries are in tension at a 4 ft
crack, 10% at 6 ft, 5% at 7 ft and still 3% at 7.4 ft, and the last of it goes at
about **7½ ft**, a little short of the theoretical 8. The factor of safety at 7½ ft
is **1.084**, which is the 8-ft answer to three decimals.

Which to use is a matter of judgment, and on this slope the impact is minor — the
two depths are 0.01% apart in factor of safety. The 7½ ft depth is the closer
model of the soil; the theoretical 8 ft depth is the more conservative choice.
The uncracked model is not a reasonable choice: both cracked answers are well
below its 1.282.

The completed file linked at the top of this page is the uncracked model; keep the
cracked one with **Save As**.

---

## Conclusion

This tutorial covered:

- Building the smallest complete model — one material, one profile line, a
  maximum depth, and a starting circle — three different ways, all producing
  the same file.
- A starting circle as a guess the automated search refines to the critical
  surface.
- Spencer's method as the default, with admissibility warnings that flag a
  solution requiring impossible soil behavior.
- Recognizing crest tension on a φ = 0 slope as a modeling omission, and fixing
  it with a tension crack.
- Water in the tension crack as a horizontal force on the crack face, and the
  factor of safety it costs.

**Where to go next:** [Tutorial LEM-2](lem02_loads_on_the_crest.md) adds loads to
this same section — a surcharge on the crest, the same force as a line load, an
earthquake, and the strength it would take to carry them.

---

## Factor of safety by method

The table gives each method's own search on the uncracked model, before the
tension crack is added:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.215 | 1.215 | 1.336 | 1.320 | 1.264 | 1.282 | 1.228 |

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, fs_oms=1.215, fs_bishop=1.215, fs_janbu=1.336, fs_corps=1.320, fs_lowe=1.264, fs_spencer=1.282, fs_mprice=1.228 -->

The Ordinary Method of Slices (OMS) lands on Bishop's 1.215: with φ = 0 the
strength on a slice base does not depend on the normal force, so the two compute
the same factor of safety on any circle. Morgenstern-Price also satisfies moment
equilibrium, so its 1.228, 1.0% above Bishop, means its search settled on a
different circle. The three force-equilibrium procedures come out higher still:
Lowe & Karafiath 4.0% above Bishop, the Corps of Engineers 8.6% and Janbu 9.9%.
