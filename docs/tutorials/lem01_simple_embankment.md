---
title: "Tutorial LEM-1 — Simple Embankment"
description: "Build a single-material embankment in XSLOPE from scratch — with the AI assistant, in the Excel template, or in Studio — find its critical failure surface with Spencer's method, and learn to read the warnings that come with the result."
---

# Tutorial LEM-1 — Simple Embankment

This tutorial builds and runs a simple slope stability model: a 20 ft embankment of
one soil, with a 1:1 face and a level crest, on a rigid base. It builds the model
three ways (with the AI assistant, in the Excel template, or in Studio), finds the
critical circle with Spencer's method, and shows how to read the warnings that come
with the result.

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
<p><span class="tg-pill">profile lines</span><span class="tg-pill">one material</span><span class="tg-pill">Mohr-Coulomb</span><span class="tg-pill">starting circles</span><span class="tg-pill">circular search</span><span class="tg-pill">tension crack</span><span class="tg-pill">water in crack</span><span class="tg-pill">tension cutoff</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_simple_embankment.xlsx](../lem/files/xslope_simple_embankment.xlsx)</div>
</div>

---

## The problem

The embankment is 20 ft high with a 1:1 face and a 40 ft crest, on a rigid base at
the toe. It is one soil at 125 pcf, with an undrained strength c = 500 psf, φ = 0,
and no pore pressure.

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

Studio's assistant reads a drawing or a description of the slope and builds the model.
You then check it.

### What you need first

The assistant is bring-your-own-model: it does nothing until you give it a provider
and credentials. That setup is a one-time job, described in
[The AI assistant](building_models.md#the-ai-assistant).

### Give it the problem

The drawing at the top of this page has everything the assistant needs.

1. Right-click the problem figure at the top of this page and choose **Copy image**.
2. Click in the assistant's chat box and press Ctrl/Cmd+V to attach it.
3. Type `Build this model` and press **Enter**.

![The assistant reading the drawing and building the model](images/lem01_assistant.png){width=1500}

The assistant works by running short pieces of Python, each shown under **Ran
code**, and checks the model after each change. In the figure, the first check finds
no failure surface yet; a later step adds two starting circles, the dashed circles
on the canvas.

If your model can't read images, describe the slope instead:

<div class="prompt-block" markdown>
```text
Build a model for a simple slope on a rigid foundation. The slope is 20 ft high and the slope face is at an inclination of 1:1, with a level crest extending 40 ft back from the top of the slope. The slope is a uniform soil with a unit weight of 125 pcf and an undrained strength of c = 500 psf, phi = 0. Add a starting circle for a critical-surface search.
```
</div>

The assistant builds into the open project, and each change is a step you can undo.
Nothing is saved until you use **Save As**.

### Check its work

Compare the **Inputs** tree and the canvas with this list:

- One material: γ `125` pcf, `mc`, c `500` psf, φ = 0.
- No piezometric line.
- The ground rising 20 ft over a 20 ft run, then running level.
- Maximum depth at the toe elevation.
- A starting circle centered above and behind the face, its lowest point no
  lower than the maximum depth.
- Units Imperial.

If anything differs, tell the assistant what to change, or compare with the
[completed model](../lem/files/xslope_simple_embankment.xlsx). Continue at
[Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Open [input_template.xlsx](../inputs/input_template.xlsx) and save a copy under a
name of your own. Then fill the worksheets in this order.

### 1. The `main` worksheet

Most of this sheet is already right:

1. Confirm `main!D8` **Units** is `Imperial`. `main!D10` **Unit weight of water**
   fills in as `62.4` pcf. XSLOPE never converts units: **Units** says what your
   numbers mean.
2. Leave **Tension crack depth**, **Depth of water in crack**, **kh** and **kv** at
   `0`.
3. Leave **LEM method** and **Number of slices** blank. You choose both when you run.
4. Leave `main!D17` **Tension cutoff (LEM)** at `NO` and `main!D26` **Water loads** at
   `auto`.

The worksheet then looks like this:

![The finished main worksheet](images/lem01_sheet_main.png)

### 2. The `mat` worksheet

Enter the material on the first row. There are no pore pressures, so the table ends
at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `soil` | 125 |  | `mc` | 500 | 0 |

The row number is the material's ID, which the geometry refers to. **option** =
`mc` with c = 500 and φ = 0 is an undrained strength, the same at every depth. Leave
the other columns blank. The worksheet then looks like this:

![The finished mat worksheet](images/lem01_sheet_mat.png)

### 3. The `profile` worksheet

A profile line is the *top* of a material layer: everything below it, down to the
next line or the maximum depth, is that material. This model needs one line, the
ground surface.

1. Set `profile!B2` **Max Depth** to `0`. This is an *elevation*: it puts the rigid
   base at the toe.
2. For Profile Line #1, set **Mat ID** to `1` and enter its three points in the
   `x` / `y` columns, left to right: the toe, the crest break, and the back of the
   crest.

   | x (ft) | y (ft) |
   | :---: | :---: |
   | 0 | 0 |
   | 20 | 20 |
   | 60 | 20 |

The worksheet then looks like this:

![The finished profile worksheet](images/lem01_sheet_profile.png)

### 4. The `circles` worksheet

A starting circle is a guess at the critical surface, which the search refines. A
good guess has its center above the middle of the face at twice the slope height,
and just touches the rigid base. Enter one circle:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 10 | 40 | Depth | 0 |

**Depth** is the elevation of the circle's lowest point, so `0` makes it touch the
rigid base, with a radius of 40. The worksheet then looks like this:

![The finished circles worksheet](images/lem01_sheet_circles.png)

Save the file, open it in Studio with **File → Open…**, and continue at
[Running the analysis](#running-the-analysis).

---

## C — Building the problem in Studio {#c-building-the-problem-in-studio}

Click **File → New**, and work down the **Inputs** tree.

### 1. Global parameters

Click **Global parameters** and set **Units** to `Imperial`. The unit weight of
water fills in as `62.4`. Leave the other fields as they are:

![The global parameters form](images/lem01_studio_global.png)

Click **OK**. **Units** says what your numbers mean and labels the plots; XSLOPE
never converts them.

### 2. Materials

Click **Materials**, tick **LEM** alone under **Show parameters for:**, click
**List view**, and click **Add material**. Then:

1. **Name** = `soil`.
2. **γ** = `125`.
3. **Model (option)** = `mc`, **c** = `500`, **φ** = `0`.
4. **Model (u)** = `none`. There is no pore pressure to compute.

The strength plot shows a flat line at τ = 500: an undrained strength, the same at
every normal stress.

![The materials editor on this problem's one material](images/lem01_studio_materials.png)

Click **OK**.

### 3. Profile lines

A profile line is the *top* of a material layer: everything below it, down to the
next line or the maximum depth, is that material. This model needs one line, the
ground surface. Every point of it is on a 10 ft grid, so draw it:

1. Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
   `0`. This is an *elevation*: it puts the rigid base at the toe.
2. Click **View…** on the preview's toolbar, and set **x min** to `-10`,
   **x max** to `70` and **y min** to `-10`.
3. Under **Snap**, tick **Grid** and set the step beside it to `10`.
4. Click **Add line**. Its **Material:** is already `1: soil`.
5. Click the toe at (0, 0), the crest break at (20, 20), and the back of the
   crest at (60, 20).
6. Press `Enter` to finish the line.

Here the toe and the crest break are placed, and the pointer is at the back of
the crest:

![Drawing the ground surface: two points placed, the pointer at the back of the crest](images/lem01_studio_profile.png)

The table fills as you click. It should read:

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 20 | 20 |
| 60 | 20 |

To fix a point, drag it on the preview or type over it in the table
([Editing geometry in the preview](../studio/editing.md#editing-geometry-in-the-preview)).
Click **OK**. The canvas shows the ground surface and the rigid base:

![The canvas after the profile line](images/lem01_studio_canvas.png)

### 4. The starting circle

Click **Circles**, then click **Generate starting circles…**. It makes a circle
centered at (10, 40) with R = 40, touching the rigid base:

![The circles editor on the generated circle](images/lem01_studio_circles.png)

A starting circle is a guess at the critical surface, which the search refines.
Click **OK**.

---

## Running the analysis

Click the **LEM · Inputs** tab and compare your model with this figure. A geometry
error is easier to find here than in a factor of safety:

![The finished model](images/lem01_inputs_geometry.png){width=1000}

The circle's center, at (10, 40), is above the frame; the red arrow is its radius.

Click **Run LEM…**:

![The Run LEM dialog](images/lem01_studio_run_lem.png)

1. Leave **Method** on `Spencer`, which satisfies both force and moment
   equilibrium.
2. Set **Analysis** to `Auto search`. The search starts from your circle and moves
   toward the critical one.
3. Leave the slice count at 40, and click **Run**.

---

## Exploring the results

The run adds two tabs above the canvas: **LEM · Search** shows every circle the search
tried, and **LEM · Solution** shows the slices and stresses on the critical circle. We
start with the search, then use the solution to decide whether the answer can be
trusted.

### The search result and its warnings {#the-search-result-and-the-warnings-that-come-with-it}

When the run finishes, Studio opens the **LEM · Search** tab. Every circle tried is
gray, and the critical one is red. Here the center never left (10, 40), so the starting circle is the critical
one:

![The circular search](images/lem01_search.png){width=660}

To color the circles by factor of safety, tick **Color search results** on the
Display panel:

![Spencer's search, with the circles colored by factor of safety](images/lem01_search_colored.png){width=760}

Red is the lowest factor of safety and blue the highest. At the centers left gray,
Spencer found no solution.

Now click the **LEM · Solution** tab to see Spencer's solution on the critical circle:

![Spencer's critical surface](images/lem01_solution_search.png){width=1000}

**FS = 1.282**. An amber strip across the top of the tab lists *admissibility
warnings*: interslice tension, a line of thrust outside the slices on about half
the boundaries, and tension on the base of 4 slices near the crest. The solution
needs the soil near the crest to carry tension, which soil can't do.

### Comparing with Bishop's method {#reading-the-anomaly}

Those warnings are a good reason to check the answer with a second method:

1. Click **Run LEM…**, set **Method** to `Bishop's Simplified`, leave **Analysis** on
   `Auto search`, and click **Run**.
2. Studio opens **LEM · Search** again. Click the **LEM · Solution** tab to see
   Bishop's solution.

![Bishop's critical surface](images/lem01_solution_bishop.png){width=1000}

Bishop finds **FS = 1.215** on a smaller, shallower circle — radius 33.4 against
Spencer's 40.0, breaking out of the crest at x = 36 rather than x = 45. The red
base-stress bars at the crest end mean a negative normal stress: the top of the
slope is held together in tension.

With φ = 0, every moment-equilibrium method (Bishop, Spencer, Morgenstern-Price)
gives the same factor of safety on the same circle. So Spencer would also give
1.215 on Bishop's circle; it reports 1.282 because it couldn't solve that circle.
To see this, scroll up in the **Log** pane, at the bottom of the window, to the last
lines of the Spencer run:

```text
[! unsolved trials] Spencer could not solve 49 of 173 trial surfaces (on 49, no interslice force inclination satisfies both force and moment equilibrium)
[! crest tension] Tension on the base of 4 slices near the crest. Consider adding a tension crack or turning on the tension cutoff.
Critical FS = 1.282
Sliding mass = 60,984.2 lb/ft over 50.94 ft of failure surface
```

On 49 of the 173 circles, the tension near the crest is too large for Spencer to
satisfy both force and moment equilibrium. The second line gives two remedies, a
tension crack and the tension cutoff, and we try both below. Neither 1.282 nor
1.215 is right, because both count on tension near the crest that real soil can't
carry: it cracks.

### Adding a tension crack {#the-fix-is-in-the-ground-not-the-settings}

A tension crack cuts off every trial surface at the depth where the soil would have
torn open. For a soil with cohesion and no friction, its theoretical depth is

$$ z_c = \frac{2c}{\gamma} = \frac{2 \times 500}{125} = 8 \text{ ft} $$

To add the crack and search again:

1. Click **Global parameters**, set **Tension crack depth** to `8`, leave **Water in
   crack** at `0` for a dry crack, and click **OK**.
2. Click **Run LEM…**, leave **Method** on `Bishop's Simplified` and **Analysis** on
   `Auto search`, and click **Run**.
3. Click the **LEM · Solution** tab.

![Bishop on the cracked model](images/lem01_solution_cracked.png){width=1000}

**FS = 1.084**, and the red bars are gone: no slice has tension on its base. The
dotted magenta line is the crack, where the sliding mass now ends. Spencer and
Morgenstern-Price give the same **1.084**: with no tension in the model, the methods
agree.

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=8, tcrack_water=0, fs_spencer=1.084, fs_bishop=1.084, fs_mprice=1.084, tolerance=0.005 -->

The answer is 11% lower than Bishop's 1.215 without a crack, which counted cohesion
along a stretch of surface that the soil would have torn open.

### Filling the crack with water

A crack can fill with water after rain. The water pushes on the crack face toward
the slope, so a full crack is the conservative case. To fill the 8 ft crack:

1. Click **Global parameters**, set **Water in crack** to `8`, and click **OK**.
2. Click **Run LEM…**, leave the settings as they are, and click **Run**.
3. Click the **LEM · Solution** tab.

![Bishop on the cracked model with the crack full of water](images/lem01_solution_crack_water.png){width=1000}

**FS = 1.013**, 6.5% below the dry-crack 1.084. The blue triangle at the crack is
the water pressure, rising from zero at the crest to 62.4 × 8 = 499 psf at the
bottom. The force on the crack face is the area of that triangle:

$$ P_w = \tfrac{1}{2}\gamma_w d_w^2 = \tfrac{1}{2} \times 62.4 \times 8^2 = 1{,}997 \text{ lb/ft} $$

where γw is the unit weight of water and dw the depth of water in the crack. XSLOPE
applies it horizontally to the slice against the crack, one third of the way up
the water (2.67 ft).

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=8, tcrack_water=8, fs_spencer=1.013, fs_bishop=1.013, fs_mprice=1.013, tolerance=0.005 -->

Set **Water in crack** back to `0` in **Global parameters** before going on.

### Finding the minimum crack depth {#how-deep-does-the-crack-really-need-to-be}

The theoretical depth is usually deeper than needed. To find the shortest crack that
removes the tension, set **Tension crack depth** in **Global parameters** to each depth
below, run Bishop again, and count the red bars on the **LEM · Solution** tab:

| Crack depth (ft) | Slices in tension | FS |
| :---: | :---: | :---: |
| 4 | 2 | 1.119 |
| 5 | 1 | 1.103 |
| 5.5 | 0 | 1.097 |
| 8 | 0 | 1.084 |

The red bars disappear at about **5½ ft**. The 8 ft crack gives a slightly lower factor of
safety, so it is the conservative choice.

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=5.5, tcrack_water=0, fs_bishop=1.097, tolerance=0.002 -->

### Using the tension cutoff

Finding that depth by hand took several runs. The **tension cutoff** finds it in one, from
the tensile strength of the soil. Here the soil carries no tension, so its tensile strength
is zero.

1. Click **Global parameters**, set **Tension crack depth** to `0`, and click **OK**.
2. Click **Materials**, set **t_cut**, the tensile strength, to `0`, and click **OK**.
3. Click **Run LEM…**, tick **Tension cutoff**, leave the other settings as they are, and
   click **Run**. The search takes longer this time, because XSLOPE works out a crack for
   every trial circle.
4. Click the **LEM · Solution** tab.

![Bishop with the tension cutoff on](images/lem01_solution_tension_cutoff.png){width=1000}

**FS = 1.096**, with no red bars. The **Log** pane gives the depth and position of the crack:

```text
Tension cutoff: a dry crack 5.942 deep at x = 29.883 ends the sliding mass.
```

That is close to the 5½ ft crack you found by trial.
[Tension Cracks](../lem/overview.md#tension-cracks) explains when to use each method.

<!-- test: file=../lem/files/xslope_simple_embankment.xlsx, type=circular_search, num_slices=40, tcrack_depth=0, tension_cutoff=on, t_cut=0, fs_bishop=1.096, tolerance=0.002 -->

---

## Conclusion

This tutorial covered:

- Building a one-material model three ways.
- A starting circle, refined by the search to the critical surface.
- Spencer's method and its admissibility warnings.
- Crest tension on a φ = 0 slope, fixed with a tension crack.
- Water in the crack, and what it costs.
- The tension cutoff, which finds a crack for each trial surface.

**Where to go next:** [LEM-2](lem02_loads_on_the_crest.md) adds loads to this slope.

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
