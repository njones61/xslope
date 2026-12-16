---
title: "Tutorial LEM-3 — A Layered Slope"
description: "Build a two-layer slope in XSLOPE — a weak embankment on a stronger foundation over rigid rock — with a profile line at the material boundary and a starting circle at the base of each layer, then read why the critical surface settles on the contact between them."
---

# Tutorial LEM-3 — A Layered Slope

A 20 ft embankment with a 2:1 face, built on a 10 ft foundation layer over rigid
rock. Two soils, both undrained, and the fill is the weaker of them: c = 400 psf
against the foundation's 800. The geometry does not show how deep the failure
surface will go: the contact between the two layers controls that, and the model
needs a starting circle at the base of each layer so the search tries both.

![The layered slope: a 20 ft embankment with a 2:1 face on a 10 ft foundation over rigid rock](images/lem03_problem_sketch.png){width=1000}

<div class="tut-glance" markdown>
<div class="tgt-row">
<div class="tgt-tile"><span class="tg-label">Analysis</span><p>Limit equilibrium</p></div>
<div class="tgt-tile"><span class="tg-label">Assistant</span><p>~10 min</p></div>
<div class="tgt-tile"><span class="tg-label">By hand</span><p>~30 min</p></div>
</div>
<div class="tgm-obj" markdown>
**Objectives** — Learn how to model a layered slope: how to carve a section into
zones with stacked profile lines, where starting circles belong when each layer
could fail, and how to read which layer the critical surface runs in and why.
</div>
<p><span class="tg-pill">two materials</span><span class="tg-pill">profile lines</span><span class="tg-pill">per-layer starting circles</span><span class="tg-pill">generated circles</span><span class="tg-pill">circular search</span></p>
<div class="tgm-model" markdown>**Completed model** — [xslope_simple_mult_layers.xlsx](../lem/files/xslope_simple_mult_layers.xlsx)</div>
</div>

---

## The problem

**Materials** — two Mohr-Coulomb (`mc`) soils, both undrained. Unit weights are
pcf and cohesions psf; the row order is the Mat ID the profile lines reference,
and neither soil has pore pressures — `u` stays `none` — so the table ends
at φ:

| name | γ | γsat | option | c | φ |
| --- | :---: | :---: | --- | :---: | :---: |
| `embankment` | 130 |  | `mc` | 400 | 0 |
| `foundation` | 135 |  | `mc` | 800 | 0 |

**Geometry** — a profile line is the *top* of a material layer: everything below
it, down to the next line or the maximum depth, is that layer's material, so a
two-layer section takes two lines and the second is the boundary between the
layers. Geometry can be entered as profile lines or as polygons — one closed
region per material — but profile lines are the faster input for simple layered
sections like this one. One line per material, listed top down, each table one
vertex per row in the paired `x` / `y` columns its worksheet block has.

**Profile Line 1 — material 1 (`embankment`):**

| x (ft) | y (ft) |
| :---: | :---: |
| 0 | 0 |
| 40 | 20 |
| 90 | 20 |

**Profile Line 2 — material 2 (`foundation`):**

| x (ft) | y (ft) |
| :---: | :---: |
| -30 | 0 |
| 90 | 0 |

Line 1 is the ground surface: the toe, the crest break at the top of the 2:1
face, and the back of the crest. Line 2 is the contact — the top of the
foundation, running the full width of the section. Maximum depth = `-10`, the
elevation of the rigid rock.

**Lines go where the material changes, and nowhere else.** The toe and the crest
break are corners of the ground surface, not layer boundaries: they are vertices
of line 1.

The ground runs 30 ft past the toe at elevation 0 because the foundation
continues there. A surface that dips into the foundation has to come back up
somewhere, and it comes up on that flat ground — a section that stopped at the
toe would have nowhere to put the deep mechanism this problem is about.

**Starting circles** — two, sharing a center above the middle of the face at
twice the slope height, one tangent to the base of each layer:

| Xo | Yo | Option | Depth |
| :---: | :---: | --- | :---: |
| 20 | 40 | Depth | 0 |
| 20 | 40 | Depth | -10 |

---

## Choose how you want to build it

Three ways to get this model into XSLOPE. They produce the same model — pick one
and skip the other two.

1. **[Build it with the AI assistant](#a-building-it-with-the-ai-assistant)** —
   describe both layers in a sentence and audit what it entered.
2. **[Build the Excel input file](#b-building-the-excel-file)** — three
   worksheets, a second row in each.
3. **[Build it in Studio](#c-building-it-in-studio)** — the editors, with the
   section redrawing beside them.

Whichever you choose, rejoin at [Running the analysis](#running-the-analysis).

---

## A — Building it with the AI assistant {#a-building-it-with-the-ai-assistant}

The drawing at the top of this page has what the assistant needs — layer
thicknesses, the face inclination, both unit weights, both strengths. Paste it
into the chat box and type `Build this model`, or describe it:

<div class="prompt-block" markdown>
```text
Build a model for a 20 ft embankment with a 2:1 face, toe at (0, 0) and crest break at (40, 20), on a 10 ft foundation layer over rigid rock. The embankment is 130 pcf with c = 400 psf, phi = 0; the foundation is 135 pcf with c = 800 psf, phi = 0. The crest runs 50 ft back from the top of the face, and the ground continues 30 ft beyond the toe. Add starting circles for a critical-surface search.
```
</div>

### Check its work

- **Two materials, the fill first.** The order fixes the Mat IDs, and the profile
  lines reference materials by ID — so an embankment entered second is a section
  built upside down.
- **φ = 0 in both.** The drawing gives each soil a cohesion and φ = 0, which is an
  undrained strength, though it never uses the word. If a friction angle appeared, say:
  *"Both strengths are undrained. Set phi to 0 in both materials and leave the
  pore pressure option at none."*
- **Two profile lines, one per material.** The ground surface on material 1, and
  the contact at y = 0 on material 2. A model with a single line has one layer,
  whatever the material table says.
- **The foundation's line spans the whole section**, from x = −30 to x = 90 —
  including the 30 ft beyond the toe, where the foundation is the ground surface.
- **The maximum depth is the elevation of the rock**, `-10`, not a thickness and
  not the toe elevation. If it came back at 0, say: *"The rigid base is 10 ft
  below the toe — set the maximum depth to -10."*
- **One starting circle at the base of each layer**, both centered above the
  middle of the face. If only one arrived, say: *"Add a second starting circle
  tangent to the base of the foundation, at the same center."*

Continue at [Running the analysis](#running-the-analysis).

---

## B — Building the Excel file {#b-building-the-excel-file}

Start from [input_template.xlsx](../inputs/input_template.xlsx) and save a copy
under a name of your own. Confirm `main!D8` **Units** is `Imperial` and leave the
rest of that sheet alone — no tension crack, no seismic coefficient, and the run
options blank.

### 1. The `mat` worksheet

One row per material, and the row number is the ID. Enter (or copy-paste) the
material properties from the table above, as shown below:

![The finished mat worksheet](images/lem03_sheet_mat.png)

**Rows are ordered top down.** The first row is the material at the surface and
the second the one beneath it, which is the order the profile lines below
assume.

### 2. The `profile` worksheet

1. `profile!B2` **Max Depth** = `-10`. This is an *elevation*: it puts the rigid
   base 10 ft below the toe.
2. Profile Lines #1 and #2 — set each line's **Mat ID** and enter (or
   copy-paste) its vertices from the geometry tables above, one line per
   material, top down.

![The finished profile worksheet](images/lem03_sheet_profile.png)

The second line needs only its two endpoints because it is straight, and it is
the one input that turns a single-material section into a layered one:
everything between it and the maximum depth is now the foundation.

### 3. The `circles` worksheet

Two starting circles, sharing a center above the middle of the face at twice the
slope height — x = 20, y = 40 — and differing only in how deep they reach. Enter
(or copy-paste) the two circles from the table above, as shown below:

![The finished circles worksheet](images/lem03_sheet_circles.png)

**Depth is the elevation of the circle's lowest point**, so `0` is a circle
tangent to the top of the foundation and `-10` one tangent to the rock. On
layered ground, put one circle at the base of each layer: each circle starts the
search on the mechanism along that layer's base, and the search reports whichever
has the lower factor of safety.

Save the file, open it in Studio with **File → Open…**, and continue at
[Running the analysis](#running-the-analysis).

---

## C — Building it in Studio {#c-building-it-in-studio}

We start with **File → New** and work down the **Inputs** tree.

### 1. Materials

Click **Materials**. The editor opens on **Table view**, one material per row.
Under **Show parameters for:**, tick **LEM** and untick the others. Click
**Add material** twice and paste the two materials from the table above,
starting at the first `name` cell:

![The materials editor on this problem's two materials](images/lem03_studio_materials.png)

Click **OK**.

### 2. Profile lines

Click **Profile lines** and set **Max depth (bottom boundary elevation):** to
`-10`. This is an elevation: it puts the rigid base 10 ft below the toe.

Every point of both lines is on a 10 ft grid, so we draw them:

1. Click **Zoom out** on the preview's toolbar once, so that x = −30 is in view.
2. Under **Snap**, tick **Grid** and set the step beside it to `10`.
3. Click **Add line**. **Material:** reads `1: embankment`.
4. Click the toe at (0, 0), the crest break at (40, 20), and the back of the
   crest at (90, 20). Press `Enter` to finish the line.
5. Click **Add line**. **Material:** reads `2: foundation`.
6. Click (−30, 0) and (90, 0). Press `Enter`.

The second line is the contact: everything below it, down to the maximum depth,
is foundation. With it selected, the preview draws it across the full width of
the section:

![The profile lines editor on the contact](images/lem03_studio_profile.png)

Click **OK**.

### 3. Starting circles

Click **Circles**, then click **Generate starting circles…**. It makes three
circles, all centered above the middle of the face at twice the slope height:

![The circles editor on the generated circles](images/lem03_studio_circles.png)

Read the **Depth** column, which is the elevation each one reaches:

| # | Depth | Description |
| :---: | :---: | --- |
| 1 | −4.72136 | through the toe |
| 2 | −10 | tangent to the rigid rock, the base of the foundation |
| 3 | 0 | tangent to the top of the foundation, the base of the embankment |

The generator also adds a circle through the toe (row 1), so you have three
circles where the file has two. The search still finds FS = 1.245, on a circle
within a fraction of a foot of the one in the figures below. Click **OK**.

Continue below.

## Running the analysis

The canvas shows the finished model:

![The finished model](images/lem03_inputs.png){width=1000}

The two profile lines are drawn in their materials' colors, and the two dashed
red arcs are the starting circles: the shallow one bottoming out on the contact,
the deep one on the rock. Their radius arrows run off the top of the frame: the
center the two circles share, (20, 40), sits above it — twice the height of a 20
ft slope.

Click **Run LEM…** and choose **Method** = `Spencer` and **Analysis** =
`Auto search`, with the slice count left at 40:

![The Run LEM dialog on the layered model](images/lem03_studio_run_lem.png)


---

## Exploring the results

### The search result

When the search completes, the search-results plot shows every circle it tried and
the critical one in red:

![The circular search](images/lem03_search.png){width=1000}

The gray circles show both families being tried — the shallow set clustered on
the contact, the deep set running down to the rock. The green arrows trace the
center's path from the two circles' shared start at (20, 40) to (18.5, 43.0):
both seeds are refined together, and both end on the same surface.

![Spencer's critical surface](images/lem03_solution.png){width=1000}

**FS = 1.245**, on a circle centered at (18.5, 43.0) with a radius of 43.0. Its
lowest point is at elevation 0.000: the critical surface is tangent to the
contact, running along the top of the foundation without entering it. Every one
of the 40 slice bases carries c = 400 psf, the fill's strength.

The solution has three admissibility warnings — interslice tension (a most
tensile −1454 lb/ft against a largest compression of 7360), a line of thrust
outside the slice on 18% of the boundaries, and tension on the base of 2 slices
near the crest. This is the crest tension of a φ = 0
slope, which is diagnosed and fixed with a tension crack in
[Tutorial LEM-1](lem01_simple_embankment.md); adding one here at z<sub>c</sub> = 2c/γ = 6.15 ft gives a clean solution at
**FS = 1.175**, on a circle still tangent to the contact. It changes nothing
about which surface is critical, and unlike in the uncracked embankment of LEM-1
the tension never prevented a surface from being solved: Spencer answered on all
511 trial surfaces the search tried.

### Guarding against local minima

A search moves from its starting circle to nearby circles with a lower factor
of safety, so it can stop at a local minimum. That is why the model has a
starting circle at the base of each layer. Here every one of them leads the
search to the same surface, tangent to the contact.
[Tutorial LEM-10](lem10_global_minimum.md) works a slope where they don't.

### A weak foundation {#when-the-deep-circle-is-the-answer}

Which layer controls depends on the soils. Click **Materials**, change the
foundation's **c** to `300`, below the fill's 400, and run the search again:

![Spencer on the same section with a weak foundation](images/lem03_solution_weak.png){width=1000}

**FS = 0.793.** The critical circle now runs down to the rock at elevation −10
and exits 9 ft beyond the toe, through both soils. The circle tangent to the
contact lies wholly in the fill, so it still has FS = 1.245, but it is no longer
critical. The starting circle at the base of the foundation is what lets the
search find this mechanism.

---

## Conclusion

This tutorial covered:

- A layered section built from one profile line per material, placed at the
  boundaries where the material changes and nowhere else.
- Starting circles at the base of each layer — and trying several to confirm
  the search found the minimum rather than a local one.
- Checking the depth of the critical surface: here it runs along the contact,
  staying above the stronger layer.
- A strong layer under a weak one keeps the critical surface above it; with a
  weaker foundation, the surface goes deeper and the factor of safety drops.
- Moment-equilibrium methods agreeing exactly on a φ = 0 circle, with the
  force-equilibrium procedures a few percent higher.

**Where to go next:** [Tutorial LEM-4](lem04_water_in_the_slope.md) adds pore
pressure — a piezometric line through a three-layer section — and measures how
much it lowers the factor of safety on the critical circle. Two later tutorials
extend the layering. [Tutorial LEM-6](lem06_polygon_geometry.md) enters the
layers as polygons rather than profile lines because the base dips, and
[Tutorial LEM-10](lem10_global_minimum.md) works a slope with two competing
mechanisms, where the starting circles determine which one the search finds.

---

## Factor of safety by method {#what-the-other-methods-say}

The table gives each method's own search on the model with the strong
foundation, c = 800 psf:

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.245 | 1.245 | 1.314 | 1.327 | 1.286 | 1.245 | 1.245 |

<!-- test: file=../lem/files/xslope_simple_mult_layers.xlsx, type=circular_search, num_slices=40, fs_oms=1.245, fs_bishop=1.245, fs_janbu=1.314, fs_corps=1.327, fs_lowe=1.286, fs_spencer=1.245, fs_mprice=1.245 -->

The four methods that satisfy moment equilibrium — the Ordinary Method of
Slices (OMS), Bishop, Spencer and
Morgenstern-Price — land on the same circle and the same 1.245. With φ = 0 they
give the same factor of safety on any circle, and here each of them could solve
the critical one. The three force-equilibrium procedures each settle on a flatter,
larger-radius circle of their own (Janbu R = 46.0, Lowe 48.2, Corps 53.3, against
Spencer's 43.0) and come out 3–7% higher. Spencer satisfies both force and
moment equilibrium and is the one to report.
