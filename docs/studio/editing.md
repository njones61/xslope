# Editing Inputs

You edit a model's inputs in Studio's editors, and each change shows on the canvas
right away. This page covers the editors, drawing on the preview, double-click to
edit, undo, styles, and opening and saving files.

---

## The Inputs tree and the editors

The **Inputs tree** on the left lists the model's inputs, one row per sheet of the
input template. Click a row to open its editor.

![Inputs tree](images/editing_inputs_tree.png)

| Category | Description |
| --- | --- |
| **Global parameters** | Units, unit weight of water, tension crack, seismic coefficients, and how the sides of the finite element model are held. |
| **Materials** | The unit weight, strength, and hydraulic and elastic properties of each material. |
| **Profile lines** | The profile lines, which set the ground surface and the material zones. |
| **Polygons** | Material zones, SSR zones, mesh refinement regions, and joint regions. |
| **Circles** | The starting circles and the circular search window. |
| **Non-circular pts** | The points of the non-circular surface. |
| **Piezometric lines** | The two piezometric lines, each *piezo* or *phreatic*. |
| **Distributed loads** | The two sets of distributed loads. |
| **Reinforcement lines** | Reinforcement lines. |
| **Joints** | Joint lines: slip surfaces with no reinforcement (FEM only). |
| **Line loads** | Forces per unit width at points on the ground surface. |
| **Piles** | Piles. |
| **Seep BC** | Head, flux, and exit-face boundaries, in two sets. |
| **Transient** | Transient seepage times and time series. |

Most editors show their data in a table. **Materials**, **Reinforcement lines**,
**Joints**, and **Piles** let you choose: **Table view** shows every item, and
**List view** shows one item at a time. Both views edit the same data. The editors
for geometry also have a preview, where you can draw and drag points (see
[Editing geometry in the preview](#editing-geometry-in-the-preview)).

### Materials

**Table view** matches the `mat` sheet, one row per material. The **Show parameters
for** boxes (LEM, Seepage, FEM, Reliability) hide what an analysis doesn't use.

![Materials table editor](images/editing_materials_table.png)

**List view** shows one material at a time, with only the fields its options use.
**Reliability** adds a **± σ** field beside each value. The plots on the right show
the strength envelope and the unsaturated conductivity curve.

![Materials list view](images/editing_materials_list.png)

A blank **u** means `none`, and a blank **unsat** means `lf`. An `elastic` material
keeps **u**, which tells the finite element analysis how water loads it (see
[Walls and other elastic materials](../fem/overview.md#pore-pressure-options)).

For a Hoek-Brown material, the strength plot also shows $m_b$, $s$, and $a$, so you
can check your inputs against a published table.

A blank γ, c, φ, `d`, `ψ`, `E`, `ν`, `r_u`, or `k₁` reads as 0, and a blank `l` as
0.5. The [model checks](analysis.md#model-checks-before-a-run) refuse a γ, `E`, `ν`,
or `k₁` of 0 before a run.

**Display color** sets the material's color on the plots:

![Color swatch column in table view](images/editing_materials_table_color.png)

### Global parameters

The **Global parameters** editor holds the settings that apply to the whole model:

![Global parameters editor](images/editing_global_form.png)

**Units** declares SI, Imperial, or nothing. **Time** sets the time unit for
conductivities and transient times. Picking Units fills in the unit weight of water
(9.81 or 62.4), which you can type over. Studio never converts numbers between unit
systems. Units only labels them.

**Side BC (FEM)** sets how the left and right edges of the finite element model are
held. **Rollers**, the default, fixes the horizontal movement and leaves the vertical
free, so the ground can settle under its own weight; **Fixed** clamps both. The
**FEM · Mesh** tab draws the choice.

### Profile lines and polygons

The **Profile lines** editor lists the lines on the left and the selected line's
points on the right. Edit the points in the table, or draw on the preview (see
[Editing geometry in the preview](#editing-geometry-in-the-preview)):

![Profile lines editor](images/editing_geometry_dialog.png)

The Polygons editor works the same way:

![Polygons editor](images/editing_polygon_dialog.png)

Before you draw the first line or polygon, scroll to set the size of the view.

A model's material zones come from profile lines or from polygons, never both. SSR
zones, refinement regions, and joint regions are always polygons.

- In a model built from profile lines, the row reads **Polygons (overlay)**, and
  that editor offers only the overlay types.
- In a model built from polygons, **Profile lines** is grayed.

**Size** sets a local mesh size for a line or polygon. Leave it blank to use the
global size from [Build Mesh](analysis.md#building-a-mesh). Size can only make the
mesh finer, and limit equilibrium ignores it.

**Type** (polygons only) is `material` for a soil zone. The other types are overlays,
with no material:

- The three `ssr` types are [SSR zones](../usage/input_template.md#ssr-zones) for a
  strength reduction run.
- `refine` marks where you want a finer mesh, and needs a Size.
- `joints` marks where a joint network from [Build network](#build-network) goes.

Here the selected polygon is a refine region at the tip of a cutoff wall:

![Polygons editor on a refine region](images/editing_polygon_dialog_refine.png)

Use a refine region where the geometry doesn't already mark out the area, such as
under a footing or at the tip of a cutoff wall. Where regions overlap, the
smallest size applies.

### Circles

Each circle's **Option** sets how its size is given:

- **Depth**: the elevation of the circle's lowest point, not a depth below the ground.
- **Radius**: the radius, **R**.
- **Intercept**: a point the circle passes through, **Xi** and **Yi**.

Here is the **Circles** editor, with the toe circle selected:

![Circles editor](images/editing_circles_editor.png)

A circle drawn gray and dotted has no slip surface: it doesn't cross the ground
surface twice. You can also draw circles on the preview (see
[Starting circles](#starting-circles)).

**Generate starting circles…** builds circles from the slope's geometry: one through
the toe of each main face, and one at the base of each layer. The toe circle is an
Intercept circle, so it stays on the toe when you move its center. The others are
Depth circles. A face of sand with no cohesion also gets a shallow circle, because its
critical slide runs just below the surface. If no circle fits, extend the section past the
toe and the crest by about twice the height of the slope.

The **Search window** fields limit an automatic circular search: entry and exit x
ranges, a box for the centers, a maximum tangent depth, and a minimum slip depth.
Leave a field blank for no limit. A range needs both ends.

### Non-circular surface

The **Non-circular pts** editor lists the surface's points from left to right. Each
point's **Movement** says what a search may do with it: *Free*, *Horiz*, or *Fixed*.
A blank Movement means *Free*. The end points slide along the ground surface unless
they are *Fixed*. A surface drawn as gray dots doesn't cross the ground surface
twice. Here the surface runs along a weak layer:

![Non-circular surface editor](images/editing_noncirc_editor.png)

Some slopes fail along a weak layer. The surface runs flat in the layer and turns up
at each end, which a circle can't follow. **Generate from the weak zone…** builds this
surface for you. It picks the weakest zone, or asks you to choose when two are
close in strength. The surface runs just above the base of the zone and
turns up to the ground surface at both ends. Points on a level stretch get *Horiz*,
and the rest get *Free*.

### Piezometric lines

The **Piezometric lines** editor has a tab for each of the two lines. Line 2 is for
rapid drawdown. Each line has a **Type**, *piezo* or *phreatic* (see
[Worksheet: piezo](../usage/input_template.md#worksheet-piezo)), and its points from
left to right:

![Piezometric lines editor](images/editing_piezo_editor.png)

### Distributed loads

A distributed load is a pressure along the ground surface, given as points from left
to right, each with a stress. Each load has its own **Direction**:

- *Normal* (the default) acts perpendicular to the load's line, like a pressure.
- *Vertical* acts straight down, like the weight of a surcharge.

The two differ only on a slope. In the **Distributed loads** editor, the preview
draws each load in its own direction:

![Distributed loads editor](images/editing_dloads_editor.png)

**Set 2** is for the second stage of rapid drawdown. You can also draw loads on the
preview (see [Seepage boundaries and distributed loads](#boundaries-and-loads)).

### Line loads

A line load is a force per unit width at a point on the ground surface, such as a
facing plate or a crane pad. In the **Line loads** editor, each row gives a point, a
magnitude **P**, and an **Angle** (−90° is straight down):

![Line loads editor](images/editing_line_loads_editor.png)

Loads are moved onto the ground surface when you click **OK**. You can also place
them on the preview (see [Lines and line loads](#lines-and-loads)).

### Reinforcement lines

In List view, the **Reinforcement lines** editor shows one line at a time beside the
preview:

![Reinforcement editor (list view)](images/editing_reinforcement_editor.png)

Picking a **Type** (geosynthetic, nail, tieback, anchor) fills in **Dir** and
**Appl**, and you can change them afterward. A blank Type is a plain tensile line.

Pullout capacity comes from the development lengths **Lp1** and **Lp2**, or, when
**Adhesion** and **Delta** are both filled, from the overburden along the line.
**kn**, **ks**, and **Jred** are used only when **Joint** is Yes.

Table view shows every line, which helps on a wall with many layers:

![Reinforcement editor (table view)](images/editing_reinforcement_table.png)

### Joints

Joints are lines the finite element mesh splits along that carry no reinforcement,
such as a rock joint, a bedding plane, or the back of a wall. They are FEM only. A
reinforcement line that is also a slip surface belongs in the Reinforcement editor,
with **Joint** set to Yes. A blank kn or ks is taken from the soil next to the joint.

Here is the **Joints** editor in List view:

![Joints editor (list view)](images/editing_joints_editor.png)

To make many joints at once, click **Build network…**. In its dialog, pick the kind,
enter its numbers, choose where it goes, and set the joint properties:
{: #build-network }

![Build network dialog](images/editing_joint_network_dialog.png)

There are three kinds:

- *Parallel set*: one dip and one spacing. Dip is counterclockwise from horizontal: 0
  is flat, 90 is vertical, and a set dipping down to the right is negative. A trace
  length with a gap breaks each trace into pieces.
- *Cross-jointed*: two parallel sets with different dips.
- *Voronoi*: a blocky mass, set by a block size and a seed.

A network can cover the whole section, one material, or a joint region (a polygon of
Type `joints`; see [joint regions](../usage/input_template.md#joint-regions)). You can
also limit it to a band of elevations, such as the sandstone above elevation 40.

The lines are named for the network, such as `bed-01` and `bed-02`:

![Joints editor after a network is built](images/editing_joints_network_rows.png)

**Remove set** removes every line of the selected row's network. To change a
network, remove it and build it again.

### Piles

For each pile, **Appl** sets how its resistance is used: *active* as an allowable
force, or *passive* as its ultimate capacity divided by FS. Leave **H** blank to have
the Ito and Matsui force computed. Here is the **Piles** editor in List view and in
Table view:

![Piles editor (list view)](images/editing_piles_editor.png)

![Piles editor (table view)](images/editing_piles_table.png)

### Seep BC

Each of the two sets holds up to ten boundaries. Set 2 is for rapid drawdown. Each
boundary has a **Type**:

- **head** or **reservoir**: a head value and its points. Set 2 has no reservoir.
- **flux**: a **Flux value** and its points.
- **exit face**: points only. An exit face can be a single point.

A set can have several exit faces, such as a downstream slope and a drain. You can
also draw boundaries on the preview (see
[Seepage boundaries and distributed loads](#boundaries-and-loads)). Here is the
**Seep BC** editor:

![Seep BC editor](images/editing_seep_bc_editor.png)

### Transient seepage

**Transient** holds the inputs for a [transient seepage run](analysis.md#transient-seepage).
With no times or values entered, the model stays steady.

The run controls are at the top right:

- **Duration** and **Save interval**.
- **Stage 1** and **Stage 2**, the rapid drawdown times. Set both or neither.
- **Stability time**, the time an LEM or FEM run takes its pore pressures from. Blank
  means the last saved time.
- **Max suction**, the most suction the
  [starting state](../seep/transient.md#initial-conditions) can hold. Blank means no
  limit.

On the left is the time-series table: a **time** column and up to five series. A Seep
BC head or flux value that names a series follows that series over time. A series is
interpolated between its points, and a repeated time makes a sudden step. Before its
first point and after its last, it holds its first or last value. **Extra save
times** adds saved times off the save interval. Here is the **Transient** editor:

![Transient editor](images/editing_transient_editor.png)

---

## Editing geometry in the preview

In every editor with a section preview, you can draw and edit on the preview as well
as in the table. While you draw, a tag at the top left of the plot shows the next
step.

### Selecting, moving, and adding points

Click a line or polygon on the preview to select it. These actions work on the
selected item:

| Action | Mouse and keys |
| --- | --- |
| Select a point | Click it. |
| Move a point | Drag it. Press `Esc` before you let go to put it back. |
| Nudge the selected point | Press an arrow key to move it one grid step, or ten steps with `Shift`. |
| Add a point on an edge | Point at the edge until a **+** shows, then click. |
| Add a point after the selected one | `Ctrl`-click (`Cmd`-click on macOS) away from the item. Use this to extend a line. |
| Delete the selected point | Press `Delete` or `Backspace`. |
| Delete the whole item | Click empty space so no point is selected, then press `Delete`. |

Here a **+** shows where a new point will go on the edge of the selected polygon:

![A + on an edge of the selected polygon](images/editing_preview_insert.png){width="973"}

A point shared by two items, such as a corner where two polygons meet, moves with
both. Hold `Shift` while you drag to move it on the selected item only. A point added
on a shared edge goes into both polygons.

The points of a profile line, a piezometric line, and the non-circular surface stay
in order from left to right, so a line can't fold back on itself. A polygon dragged
into a crossing turns red, and **OK** refuses it until you fix it.

### Drawing a new item

**Add polygon** in the Polygons editor and **Add line** in the Profile lines editor
start drawing. You can also type or paste the points into the table instead. An empty
piezometric line or non-circular surface starts drawing when you open it.

1. Click to place each point.
2. Press `Backspace` to take back the last point.
3. Hold `Shift` to keep the direction at a multiple of 15°.
4. Press `Enter` or double-click to finish. A polygon also finishes when you click its
   first point.

Press `Esc` to cancel the drawing. After you finish, **Undo** removes the whole item.
Hold `Space` to pan while you draw.

### Lines and line loads {#lines-and-loads}

In the **Reinforcement**, **Piles**, and **Joints** editors, each line has two ends:

| Action | Mouse and keys |
| --- | --- |
| Draw a new line | Click **Add line** (**Add pile**, **Add joint**), then click one end and then the other. Hold `Shift` to keep the direction at a multiple of 15°. |
| Move an end | Drag it. |
| Move a whole line | Drag its middle. It keeps its length and angle. |
| Delete the selected line | Press `Delete`. |

While you draw or drag, the coordinate box shows the line's length and angle. Here a
geogrid layer is drawn level from the face:

![A new reinforcement layer being drawn](images/editing_preview_segment.png){width="502"}

In the **Line loads** editor, click **Add load**, then click where the load goes. It
lands on the nearest point of the ground surface. Drag a load to slide it along the
ground.

### Starting circles

In the **Circles** editor, click **Add circle**, click the circle's center, and then
click again to set its size. What the second click snaps to sets the circle's
**Option**:

- a point, such as a corner of the section: the circle passes through it
  (*Intercept*);
- a horizontal line: the circle touches it (*Depth*);
- anywhere else: the click sets the radius (*Radius*).

A click below the bottom of the model makes a circle that touches the bottom. Here
the pointer has snapped to the toe, so the circle will pass through it:

![A starting circle being drawn through the toe](images/editing_preview_circle.png){width="623"}

To move a circle, drag its center (+).

### Seepage boundaries and distributed loads {#boundaries-and-loads}

A seepage boundary lies on the model's outline: the ground surface, the sides, and
the bottom. A distributed load lies on the ground surface. You draw both by clicking
along that line. Each click lands on the line, and the corners between clicks are
added for you.

| Action | Mouse and keys |
| --- | --- |
| Draw a new boundary or load | Click **Add boundary** or **Add load**, then click along the line. Press `Enter` or double-click to finish. |
| Take back the last click | Press `Backspace` while drawing. |
| Slide an end | Drag it along the line. |
| Extend from an end | Select the end and `Ctrl`-click (`Cmd`-click on macOS) farther along the line. |
| Delete a whole boundary or load | Select it, with no point selected, and press `Delete`. |

Here a levee's river-side head boundary is being drawn. It follows the ground and
turns up the slope at the toe:

![A levee's river-side head boundary being drawn](images/editing_preview_path.png){width="895"}

Around the outline, a boundary goes the shorter way between two clicks. To go the
long way, click a point partway along. Double-click at one spot for a one-point exit
face.

The points of a new load start at a stress of 0. A corner added to a load takes the
stress interpolated from the points on either side.

### Snapping

A point you place or move snaps to nearby geometry. Choose the snaps under **Snap** on
the toolbar:

- **Points**: snaps to a vertex, and lines a point up with a vertex's x or y.
- **Lines**: snaps onto a line, or to where two lines cross.
- **Grid**: snaps to a grid at the step you choose. The arrow keys move a point by
  this step.

Here a new layer boundary is being drawn across a slope. Its right end is lined up
with the right end of the line above, as the dashed guide shows:

![A new layer boundary's end lined up with the line above](images/editing_preview_lineup.png){width="1010"}

Hold `Alt` (`Option` on macOS) to place a point with no snap.

Each editor snaps only to what its preview shows. In the Seep BC and Distributed
loads editors, a point also snaps to the end of another boundary or load in the same
set, and a load snaps to where a piezometric line meets the ground.

### The preview toolbar

The toolbar above the preview has **Undo** and **Redo**, the snaps, and the view
tools: **View…**, **Fit**, zoom in, zoom out, zoom to box, and **Pan** (the hand).

![The toolbar over an editor's preview](images/editing_preview_toolbar.png){width="607"}

Dragging on the preview edits. To pan, drag with the middle button, hold `Space` and
drag, or click **Pan**. The scroll wheel zooms.

In the **Profile lines** and **Polygons** editors, **View…** shows a range you
type: **x min**, **x max**, and **y min**. The scale is the same in x and y, so the
top of the view follows from the window's shape. In an empty model, this sets where
you start drawing.

### Undo, redo, and Cancel

While an editor is open, **Undo** and **Redo** step through your changes in it.
**OK** adds them to Studio's [undo stack](#undo-and-redo) as one step.

---

## Double-click to edit

In the **Inputs** view, double-click an item on the canvas to open its editor with
that item selected. Here the outline of a dam's core was double-clicked, and the
**Profile lines** editor opened with the core's line selected:

![The Profile lines editor opened at the dam's core](images/editing_double_click.png)

Double-clicking inside a material zone opens the Polygons editor at that zone. In a
model built from profile lines, it opens the Materials editor for that zone's
material. Seepage boundaries can be picked only in Seepage mode, and distributed
loads only outside it.

---

## Undo and redo

Every edit goes on Studio's undo stack, including edits made by the
[AI assistant](assistant.md). **Undo** and **Redo** are on the toolbar and the
**Edit** menu. Click the arrow beside either button to see the history, and pick an
entry to jump to it. Here is the **Undo** history after four edits, one of them by
the assistant:

![Undo history dropdown](images/editing_undo_history.png)

---

## Stale results and the mesh

Editing an input clears the results that depended on it:

- Any edit clears the LEM solution.
- A geometry edit also clears the mesh, so seepage and FEM runs need a new
  **Build Mesh**. Geometry means profile lines, polygons, the max-depth line, and the
  ends of reinforcement lines and piles.
- The **Seep · Mesh** and **FEM · Mesh** tabs are not results: they are redrawn with
  every edit, and go only with the mesh.
- Undo and redo follow the same rules.

The inputs can't be changed during a run. You can open an editor to check a value,
but **OK**, Undo, and Redo are gray until the run finishes or you cancel it.

---

## Styles

**Styles** set how each feature looks: the color, hatching, and opacity of each
material, and the color, style, and width of each kind of line. Click **Styles…** at
the bottom of the [Display dock](interface.md#the-display-dock) to open this dialog:

![Styles dialog](images/editing_styles_dialog.png)

Styles are saved with the project, in a `{stem}_styles.json` file next to the
workbook.

---

## Opening and saving files

Studio reads and writes the same Excel files as the `xslope` library.

| Action | Result |
| --- | --- |
| **New** | Starts an empty project. Add a material and a profile line, or ask the [assistant](assistant.md), then **Save As**. A new project includes [water loads](../usage/input_template.md#worksheet-main) automatically. |
| **Open** | Opens a workbook with its mesh, seepage and FEM results, and styles. Saved results load without solving again. Open also takes a `.xslz` [project package](../usage/packaging.md). |
| **Save** | Writes back to the same file and updates the mesh, results, and styles files beside it. |
| **Save As** | Writes a new file from the blank template. |

You can open another file while a run is going. It opens in a second Studio window,
and the run finishes in the first. **New** and the imports work the same way.

A project is the workbook plus the files beside it. **File → Export Project
Package…** zips them into one `.xslz` file (see
[Project Packaging](../usage/packaging.md)).

To start from a CAD drawing, use **File → Import DXF…** (see
[Importing and exporting DXF](analysis.md#dxf-import-and-export)).
