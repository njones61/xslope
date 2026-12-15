# Editing Inputs

You edit a model's inputs in Studio's editors, and each change shows on the canvas
right away. This page covers the editors, drawing on the preview, double-click to
edit, undo, styles, and opening and saving files.

---

## The Inputs tree and the editors

The **Inputs tree** on the left lists the model's inputs, one row per sheet of the
input template, with a count of the items in each. Click a row to open its editor.

![Inputs tree](images/editing_inputs_tree.png)

| Category | Description |
| --- | --- |
| **Global parameters** | Units, unit weight of water, tension crack, seismic coefficients, and two FEM settings: the tension SRF and K0 initial stress. |
| **Materials** | The unit weight, strength, and hydraulic and elastic properties of each material. |
| **Profile lines** | The profile lines, which set the ground surface and the material zones. Grayed in a model built from polygons. |
| **Polygons** | Material zones, SSR zones, mesh refinement regions, and joint regions. In a model built from profile lines, the row reads **Polygons (overlay)** and holds only the SSR, refinement, and joint regions. |
| **Circles** | The starting circles and the circular search window. |
| **Non-circular pts** | The points of the non-circular surface. |
| **Piezometric lines** | The two piezometric lines, each *piezo* or *phreatic*. |
| **Distributed loads** | The two sets of distributed loads. |
| **Reinforcement lines** | Reinforcement lines. |
| **Joints** | Joint lines: slip surfaces with no reinforcement (FEM only). |
| **Line loads** | Forces per unit width at points on the ground surface. |
| **Piles** | Piles. |
| **Seep BC** | Head, flux, and exit-face boundaries, in two sets. |
| **Transient** | Transient seepage times and time series. The row reads *on* or *off*. |

Most editors show their data in a table. **Materials**, **Reinforcement lines**,
**Joints**, and **Piles** let you choose: **Table view** shows every item, and
**List view** shows one item at a time. Both views edit the same data. The editors
for geometry also have a preview, where you can draw and drag points (see
[Editing geometry in the preview](#editing-geometry-in-the-preview)).

In a table, type into a cell to replace its value, or press `Delete` to empty the
selected cells. `Tab` moves to the next cell, and from the last cell of the table it
adds a row. A row with blank coordinates is not drawn or saved.

To paste from a spreadsheet or a [tutorial](../tutorials/index.md) table, click the
first cell and press `Ctrl+V` (`⌘V` on macOS). Rows are added as needed, and a line
under the table says what was pasted and what was not. `Ctrl+C` (`⌘C`) copies the
selected rows.

Nothing reaches the model until you click **OK**, and **Cancel** discards your
changes. After **OK**, an asterisk in the title bar shows that the model has unsaved
changes. Studio remembers each editor's size and layout.

### Materials

**Table view** matches the `mat` sheet, one row per material. The **Show parameters
for** boxes (LEM, Seepage, FEM, Reliability) hide what an analysis doesn't use.

![Materials table editor](images/editing_materials_table.png)

**List view** shows one material at a time, with only the fields its options use.
**Reliability** adds a **± σ** field beside each value, and needs LEM or FEM ticked.
The plots on the right show the strength envelope and the unsaturated conductivity
curve, and update as you type.

![Materials list view](images/editing_materials_list.png)

Cells a material doesn't use are grayed, or hidden in List view. For example:

- `d` and `ψ` are used only by an `mc` material.
- A blank **u** means `none`, so `r_u`, `phi_b`, and `s_cap` are grayed.
- A blank **unsat** means `lf`, so `a`, `n`, and `l` are grayed.
- An `elastic` material grays its strength cells but keeps **u**, which the finite
  element analysis uses to decide how water loads it (see
  [Walls and other elastic materials](../fem/overview.md#pore-pressure-options)).

For a Hoek-Brown material, the strength plot also shows $m_b$, $s$, and $a$, so you
can check your inputs against a published table.

A blank γ, c, φ, `d`, `ψ`, `E`, `ν`, `r_u`, or `k₁` reads as 0, and a blank `l` as
0.5. The [model checks](analysis.md#model-checks-before-a-run) refuse a γ, `E`, `ν`,
or `k₁` of 0 before a run.

**Display color** sets the material's color on the plots, and **Reset** returns it to
the default.

![Color swatch column in table view](images/editing_materials_table_color.png)

### Global parameters

![Global parameters editor](images/editing_global_form.png)

**Units** declares SI, Imperial, or nothing. **Time** sets the time unit for
conductivities and transient times. Picking Units fills in the unit weight of water
(9.81 or 62.4), which you can type over. Studio never converts numbers between unit
systems. Units only labels them.

With Units set, headers and plot axes show units, such as *c (kPa)* and *x (m)*.
Conductivity and flow units also need a Time unit.

### Profile lines and polygons

Pick a line on the left and edit its points on the right. The preview redraws as you
type, with the selected line highlighted. You can also draw and drag points on the
preview (see [Editing geometry in the preview](#editing-geometry-in-the-preview)).

![Profile lines editor](images/editing_geometry_dialog.png)

The Polygons editor works the same way, and the preview fills the selected polygon:

![Polygons editor](images/editing_polygon_dialog.png)

With no lines or polygons yet, the preview shows 0 to 60 m by 0 to 30 m (0 to 200 ft
by 0 to 100 ft in Imperial units). Scroll to change this range before you draw.

A model's material zones come from profile lines or from polygons, never both. SSR
zones, refinement regions, and joint regions are always polygons.

- In a model built from profile lines, the row reads **Polygons (overlay)**. That
  editor offers only the overlay types, and draws the profile lines underneath.
- In a model built from polygons, **Profile lines** is grayed.
- A new model can use either.

**Size** sets a local mesh size for a line or polygon. Leave it blank to use the
global size from [Build Mesh](analysis.md#building-a-mesh). Size can only make the
mesh finer, and limit equilibrium ignores it.

**Type** (polygons only) is `material` for a soil zone. The other types are overlays:

- The three `ssr` types are [SSR zones](../usage/input_template.md#ssr-zones) for a
  strength reduction run.
- `refine` marks where you want a finer mesh, and needs a Size.
- `joints` marks where a joint network from [Build network](#build-network) goes.

An overlay has no material, so **Mat ID** is grayed:

![Polygons editor on a refine region](images/editing_polygon_dialog_refine.png)

Use a refine region where the geometry doesn't already mark out the area, such as
under a footing or at the tip of a cutoff wall (above). Where regions overlap, the
smallest size applies.

### Circles

Each circle's **Option** sets how its size is given:

- **Depth**: the elevation of the circle's lowest point, not a depth below the ground.
- **Radius**: the radius, **R**.
- **Intercept**: a point the circle passes through, **Xi** and **Yi**.

Cells the Option doesn't use are grayed. A circle that doesn't cross the ground
surface twice is drawn gray and dotted. **Remove all** clears the table. You can also
draw circles on the preview (see [Starting circles](#starting-circles)).

**Generate starting circles…** builds circles from the slope's geometry: one through
the toe of each main face, and one at the base of each layer. The toe circle is an
Intercept circle, so it stays on the toe when you move its center. The others are
Depth circles. A note under the button lists what it built. If the table already has
circles, it asks whether to add to them or replace them.

The **Search window** fields limit an automatic circular search: entry and exit x
ranges, a box for the centers, a maximum tangent depth, and a minimum slip depth.
Leave a field blank for no limit. A range needs both ends, and **OK** refuses one
entered backwards. The preview draws the ranges as bars on the ground surface and the
center box as a dashed rectangle.

### Non-circular surface

The **Non-circular pts** editor lists the surface's points from left to right. Each
point's **Movement** says what a search may do with it: *Free*, *Horiz*, or *Fixed*.
A blank Movement means *Free*, and any other word is drawn as ×. The end points slide
along the ground surface unless they are *Fixed*. A surface that doesn't cross the
ground surface twice is drawn as gray dots. **Remove all** clears the surface.

Some slopes fail along a weak layer. The surface runs flat in the layer and turns up
at each end, which a circle can't follow. **Generate from the weak zone…** builds this
surface for you. It picks the weakest zone, runs a track just above its base, and
turns up to the ground surface at both ends. Points on a level stretch get *Horiz*,
and the rest get *Free*. A note under the button names the zone and why it was
chosen. If no zone is clearly the weakest, a dialog asks you to choose one.

### Distributed loads

A distributed load is a pressure along the ground surface, given as points from left
to right, each with a stress. Each load has its own **Direction**:

- *Normal* (the default) acts perpendicular to the load's line, like a pressure.
- *Vertical* acts straight down, like the weight of a surcharge.

The two differ only on a slope. The preview draws each load its own way.

![Distributed loads editor](images/editing_dloads_editor.png)

**Set 2** is for the second stage of rapid drawdown. You can also draw loads on the
preview (see [Seepage boundaries and distributed loads](#boundaries-and-loads)).

### Line loads

A line load is a force per unit width at a point on the ground surface, such as a
facing plate or a crane pad. Each row gives a point, a magnitude **P**, and an
**Angle** (−90° is straight down). Loads are moved onto the ground surface when you
click **OK**. You can also place them on the preview (see
[Lines and line loads](#lines-and-loads)).

![Line loads editor](images/editing_line_loads_editor.png)

### Reinforcement lines

List view shows one line at a time beside the preview. Table view shows every line,
which helps on a wall with many layers. **Show parameters for** (LEM, FEM) hides the
columns an analysis doesn't use. In either view you can draw and drag lines on the
preview (see [Lines and line loads](#lines-and-loads)).

Picking a **Type** (geosynthetic, nail, tieback, anchor) fills in **Dir** and
**Appl**, and you can change them afterward. A blank Type is a plain tensile line. The
preview marks the pullout breakpoints of the selected line.

![Reinforcement editor (list view)](images/editing_reinforcement_editor.png)

Pullout capacity comes from the development lengths **Lp1** and **Lp2**, or, when
**Adhesion** and **Delta** are both filled, from the overburden along the line. The
**Pullout** line in List view shows which. While Adhesion and Delta are filled, Lp1
and Lp2 are grayed. A new line starts with Lp1 and Lp2 blank, and the model checks
ask for them before a run. **kn**, **ks**, and **Jred** are used only when **Joint**
is Yes.

In Table view, drag the bar between the table and the preview to resize them:

![Reinforcement editor (table view)](images/editing_reinforcement_table.png)

### Joints

Joints are lines the finite element mesh splits along that carry no reinforcement,
such as a rock joint, a bedding plane, or the back of a wall. They are FEM only. A
reinforcement line that is also a slip surface belongs in the Reinforcement editor,
with **Joint** set to Yes. A blank kn or ks is taken from the soil next to the joint.

The preview draws joints green with short ticks. When there are many, only the
selected one keeps its ticks.

![Joints editor (list view)](images/editing_joints_editor.png)

**Add joint** and **Remove joint** add or remove one line. **Remove set** removes
every line of a generated network, and **Remove all** clears the list. To make many
joints at once, use [Build network](#build-network).

### Piles

For each pile, **Appl** sets how its resistance is used: *active* as an allowable
force, or *passive* as its ultimate capacity divided by FS. Leave **H** blank to have
the Ito and Matsui force computed. A model rarely has more than a few piles, so List
view is usually enough.

![Piles editor (list view)](images/editing_piles_editor.png)

![Piles editor (table view)](images/editing_piles_table.png)

### Seep BC

Each of the two sets holds up to ten boundaries. Set 2 is for rapid drawdown. Each
boundary has a **Type**:

- **head** or **reservoir**: a head value and its points. Set 2 has no reservoir.
- **flux**: a **Flux value** and its points.
- **exit face**: points only. An exit face can be a single point.

A set can have several exit faces, such as a downstream slope and a drain. A new
boundary is a head with a blank value. A blank value stays blank rather than becoming
0, and the model checks ask for it before a run. Click a boundary on the preview to
select it, or draw a new one there (see
[Seepage boundaries and distributed loads](#boundaries-and-loads)).

![Seep BC editor](images/editing_seep_bc_editor.png)

### Build network {#build-network}

**Build network…**, at the top right of the Joints editor, makes a whole set of
joints at once. Pick the kind, enter its numbers, choose where it goes, and set the
joint properties. The preview shows the traces. Nothing is written until **OK**.

![Build network dialog](images/editing_joint_network_dialog.png)

There are three kinds:

- *Parallel set*: one dip and one spacing. Dip is counterclockwise from horizontal: 0
  is flat, 90 is vertical, and a set dipping down to the right is negative. An offset
  shifts the set, and a trace length with a gap breaks each trace into pieces.
- *Cross-jointed*: two parallel sets with different dips.
- *Voronoi*: a blocky mass, set by a block size and a seed. The same two numbers
  always give the same network.

A network can cover the whole section, one material, or a joint region (a polygon of
Type `joints`; see [joint regions](../usage/input_template.md#joint-regions)). You can
also limit it to a band of elevations, such as the sandstone above elevation 40.
Traces along the outside of the section are dropped.

The lines are named for the network, such as `bed-01` and `bed-02`:

![Joints editor after a network is built](images/editing_joints_network_rows.png)

To change a network, select one of its rows, click **Remove set**, and build it
again. The dialog remembers your last settings until you close Studio.

### Transient seepage

**Transient** holds the inputs for a [transient seepage run](analysis.md#transient-seepage).
With no times or values entered, the model stays steady. You choose a steady or
transient run in the Run Seepage dialog.

The run controls are at the top right:

- **Duration** and **Save interval**.
- **Stage 1** and **Stage 2**, the rapid drawdown times. Set both or neither.
- **Stability time**, the time an LEM or FEM run takes its pore pressures from. Blank
  means the last saved time.
- **Max suction**, the most suction the
  [starting state](../seep/transient.md#initial-conditions) can hold. Blank means no
  limit.

You can also set the stage and stability times in the
[Run LEM and Run FEM dialogs](analysis.md#seepage-time).

On the left is the time-series table: a **time** column and up to five series, named
**t1** to **t5** unless you rename them. A Seep BC head or flux value that names a
series follows that series over time. A series is interpolated between its points,
and a repeated time makes a sudden step. Before its first point and after its last, it
holds its first or last value. **Extra save times**, beside the table, adds saved
times off the save interval.

The plot under the run controls draws each series as you edit. Heads use the left
axis and fluxes the right. A series that no boundary uses yet is marked *(no BC)*.

![Transient editor](images/editing_transient_editor.png)

---

## Editing geometry in the preview

In every editor with a section preview, you can draw and edit on the preview as well
as in the table. Points you place go into the table, and nothing reaches the model
until **OK**. While you draw, a tag at the top left of the plot shows the next step.

### Selecting, moving, and adding points

Click a line or polygon on the preview to select it. In the **Piezometric lines**
editor, clicking a line also switches to its tab. These actions work on the selected
item:

| Action | Mouse and keys |
| --- | --- |
| Select a point | Click it. Its row is selected in the table. |
| Move a point | Drag it. Press `Esc` before you let go to put it back. |
| Nudge the selected point | Press an arrow key to move it one grid step, or ten steps with `Shift`. |
| Add a point on an edge | Point at the edge until a **+** shows, then click. Drag to add the point and move it in one step. |
| Add a point after the selected one | `Ctrl`-click (`Cmd`-click on macOS) away from the item. Use this to extend a line. |
| Delete the selected point | Press `Delete` or `Backspace`. |
| Delete the whole item | Click empty space so no point is selected, then press `Delete`. **Undo** puts it back. This doesn't apply to a piezometric line or the non-circular surface. |

![A + on an edge of the selected polygon](images/editing_preview_insert.png){width="635"}

In the **Polygons** editor, clicking inside a polygon selects the polygon.

A point shared by two items, such as a corner where two polygons meet, moves with
both. Hold `Shift` while you drag to move it on the selected item only. A point added
on a shared edge goes into both polygons. `Delete` removes a point from the selected
item only.

The points of a profile line, a piezometric line, and the non-circular surface stay
in order from left to right, so a line can't fold back on itself. A polygon dragged
into a crossing turns red, and **OK** refuses it until you fix it.

### Drawing a new item

**Add polygon** in the Polygons editor and **Add line** in the Profile lines editor
start drawing. The new item gets one blank row, so you can type or paste its points
instead. An empty piezometric line or non-circular surface starts drawing when you
open it.

1. Click to place each point.
2. Press `Backspace` to take back the last point.
3. Hold `Shift` to keep the direction at a multiple of 15°.
4. Press `Enter` or double-click to finish. A polygon also finishes when you click its
   first point.

Press `Esc` to cancel the drawing. While you draw, `Esc` and `Enter` act on the
drawing, not the editor. After you finish, **Undo** removes the whole item. Hold
`Space` to pan while you draw.

Typing or pasting into the table ends the drawing. To add more points by clicking,
select the last point and `Ctrl`-click (`Cmd`-click on macOS) past it.

### Lines and line loads {#lines-and-loads}

In the **Reinforcement**, **Piles**, and **Joints** editors, each line has two ends.
Drawing works in both views:

| Action | Mouse and keys |
| --- | --- |
| Draw a new line | Click **Add line** (**Add pile**, **Add joint**), then click one end and then the other. Hold `Shift` to keep the direction at a multiple of 15°. Press `Esc` before the second click to cancel. |
| Select a line or an end | Click it. |
| Move an end | Drag it. Hold `Shift` to keep its direction at a multiple of 15°. |
| Move a whole line | Drag its middle. It keeps its length and angle. |
| Delete the selected line | Press `Delete`. |

While you draw or drag, the coordinate box shows the line's length and angle. A nail
6 long sloping down at 15° reads L 6.00 ∠ −15.0°. Here a geogrid layer is drawn level
from the face, with `Shift` held:

![A new reinforcement layer being drawn](images/editing_preview_segment.png){width="549"}

In the **Line loads** editor, click **Add load**, then click where the load goes. It
lands on the nearest point of the ground surface. Drag a load, or press the left and
right arrow keys, to slide it along the ground.

### Starting circles

In the **Circles** editor, click **Add circle**, click the circle's center, and then
click again to set its size. What the second click snaps to sets the circle's
**Option**:

- a point, such as a corner of the section: the circle passes through it
  (*Intercept*);
- a horizontal line: the circle touches it (*Depth*);
- anywhere else: the click sets the radius (*Radius*).

The circle follows the pointer until you click. A click below the bottom of the model
makes a circle that touches the bottom. A click that would give a circle with no slip
surface places nothing. Here the pointer has snapped to the toe, so the circle will
pass through it:

![A starting circle being drawn through the toe](images/editing_preview_circle.png){width="623"}

To move a circle, drag its center (+). It keeps its point, depth, or radius. You can
also drag an Intercept circle's point.

### Seepage boundaries and distributed loads {#boundaries-and-loads}

A seepage boundary lies on the model's outline: the ground surface, the sides, and
the bottom. A distributed load lies on the ground surface. You draw both by clicking
along that line. Each click lands on the line, and the corners between clicks are
added for you.

| Action | Mouse and keys |
| --- | --- |
| Draw a new boundary or load | Click **Add boundary** or **Add load**, then click along the line. Press `Enter` or double-click to finish. |
| Take back the last click | Press `Backspace` while drawing. |
| Select a point | Click it. Its row is selected in the table. |
| Slide an end | Drag it along the line. Corners are added or removed as it goes. |
| Extend from an end | Select the end and `Ctrl`-click (`Cmd`-click on macOS) farther along the line. |
| Delete an end | Select it and press `Delete`. |
| Delete a whole boundary or load | Select it, with no point selected, and press `Delete`. |

![A new seepage boundary being drawn over the crest](images/editing_preview_path.png){width="650"}

Around the outline, a boundary goes the shorter way between two clicks. To go the
long way, click a point partway along. Double-click at one spot for a one-point exit
face. The corners between the ends belong to the outline, so you can't move or delete
them.

The points of a new load start at a stress of 0. A corner added to a load takes the
stress interpolated from the points on either side.

### Snapping

A point you place or move snaps to nearby geometry. Choose the snaps under **Snap** on
the toolbar:

- **Points**: snaps to a vertex within 8 pixels, marked by a square. It also lines a
  point up with a vertex's x or y, shown by a dashed green guide.
- **Lines**: snaps onto a line, or to where two lines cross, marked by a diamond.
- **Grid**: snaps to a grid at the step you choose, from 0.1 to 10, marked by a
  cross. The arrow keys move a point by this step even with **Grid** off.

A vertex comes first, then a line, then a line-up, then the grid.

![A point lined up with a vertex](images/editing_preview_lineup.png){width="635"}

Hold `Alt` (`Option` on macOS) to place a point with no snap. Zoom in to place it more
precisely.

Each editor snaps only to what its preview shows. In the Seep BC and Distributed
loads editors, a point also snaps to the end of another boundary or load in the same
set, and a load snaps to where a piezometric line meets the ground.

### The preview toolbar

![The toolbar over an editor's preview](images/editing_preview_toolbar.png){width="567"}

The toolbar has **Undo** and **Redo**, the snaps, and the view tools: **Fit**, zoom
in, zoom out, zoom to box, and the hand. In a narrow window the snaps fold into a
**Snap ▾** menu. A box in the lower-left corner shows the coordinates under the
pointer.

Dragging on the preview edits. To pan, drag with the middle button, hold `Space` and
drag, or use the hand. The scroll wheel zooms about the pointer, as on the main
window's plots (see [The canvas](interface.md#the-canvas)).

### Undo, redo, and Cancel

While an editor is open, it keeps its own undo history. Use **Undo** and **Redo**, or
`Ctrl+Z` and `Shift+Ctrl+Z` (`⌘Z` and `⇧⌘Z` on macOS). **Cancel** discards all your
changes, and **OK** applies them as one step on Studio's
[undo stack](#undo-and-redo).

---

## Double-click to edit

In the **Inputs** view, double-click an item on the canvas to open its editor with
that item selected. This works for profile lines, polygons, the max-depth line,
piezometric lines, loads, reinforcement, piles, circles, non-circular points, and
seepage boundaries.

![Double-click to edit a feature](images/editing_double_click.png)

Double-clicking inside a material zone opens the Polygons editor at that zone. In a
model built from profile lines, it opens the Materials editor for that zone's
material. A line or point near the click wins over the zone. Seepage boundaries can be
picked only in Seepage mode, and distributed loads only outside it.

---

## Undo and redo

Every edit goes on Studio's undo stack, including edits made by the
[AI assistant](assistant.md). **Undo** and **Redo** are on the toolbar and the
**Edit** menu. Click the arrow beside either button to see the history, and pick an
entry to jump to it.

![Undo history dropdown](images/editing_undo_history.png)

- An editor's **OK** is one step.
- Undoing back to the last save clears the asterisk in the title bar.
- Studio keeps the last 100 steps.
- An assistant edit that fails is rolled back and leaves no step.

---

## Stale results and the mesh

Editing an input clears the results that depended on it:

- Any edit clears the LEM solution.
- A geometry edit also clears the mesh, so seepage and FEM runs need a new
  **Build Mesh**. Geometry means profile lines, polygons, the max-depth line, and the
  ends of reinforcement lines and piles, including adding or removing one. Other
  reinforcement and pile properties keep the mesh.
- Undo and redo follow the same rules.

---

## Styles

**Styles** set how each feature looks: the color, hatching, and opacity of each
material, and the color, style, and width of each kind of line. Click **Styles…** at
the bottom of the [Display dock](interface.md#the-display-dock).

![Styles dialog](images/editing_styles_dialog.png)

**Restore Defaults** clears your changes. Styles are saved with the project, in a
`{stem}_styles.json` file next to the workbook. The Display dock sets what a plot
shows, and Styles set how it looks.

---

## Opening and saving files

Studio reads and writes the same Excel files as the `xslope` library.

| Action | Result |
| --- | --- |
| **New** | Starts an empty project. Add a material and a profile line, or ask the [assistant](assistant.md), then **Save As**. A new project includes [water loads](../usage/input_template.md#worksheet-main) automatically. |
| **Open** | Opens a workbook with its mesh, seepage and FEM results, and styles. Saved results load without solving again. Open also takes a `.xslz` [project package](../usage/packaging.md). You can also drop either kind of file onto the window. |
| **Save** | Writes back to the same file, keeping its formatting, and updates the mesh, results, and styles files beside it. |
| **Save As** | Writes a new file from the blank template. |

Studio keeps a list of recent files, and asks you to save before **New**, **Open**,
or closing.

A project is the workbook plus the files beside it. **File → Export Project
Package…** zips them into one `.xslz` file (see
[Project Packaging](../usage/packaging.md)).

To start from a CAD drawing, use **File → Import DXF…** (see
[Importing and exporting DXF](analysis.md#dxf-import-and-export)).
