# Editing Inputs

Studio is an editor for the model's inputs. Every edit you
make updates the in-memory model and re-renders the canvas immediately. This page
covers the editors, editing geometry with the mouse, double-click-to-edit,
undo/redo, styles, and the file lifecycle.

---

## The Inputs tree and the editors

The **Inputs tree** (left dock) lists the model's inputs, one row per sheet of the
input template, with a count of the items on each. Click a row to open its editor:

![Inputs tree](images/editing_inputs_tree.png)

| Category | Description |
| --- | --- |
| **Global parameters** | The project's units and time unit, unit weight of water, tension-crack depth/water, horizontal and vertical seismic coefficients, and the FEM-only tension SRF and K0 initial stress. |
| **Materials** | The material table — name, unit weight, strength option and parameters, and (by mode) hydraulic and elastic properties. |
| **Profile lines** | The profile-line geometry (master/detail); rebuilds the ground surface and material zones. Grayed in a model whose material zones are polygons. |
| **Polygons** | The polygon sheet — material zones, SSR zones, mesh refinement regions, and joint-network regions. In a model whose material zones come from profile lines, the row reads **Polygons (overlay)** and holds the SSR, refinement, and joint-network regions only. |
| **Circles** | The starting circles (center, radius/depth/intercept) and the circular search window. |
| **Non-circular pts** | The non-circular surface (vertex table). |
| **Piezometric lines** | The two piezometric lines, each with its **Type**: *piezo* or *phreatic*. |
| **Distributed loads** | The two distributed-load sets, each load with its direction. |
| **Reinforcement lines** | Reinforcement lines (rebuilt into the engine's display format). |
| **Joints** | Joint lines — slip surfaces with no reinforcement in them (FEM only); whole sets of them through [Build network](#build-network). |
| **Line loads** | Concentrated line loads (force per unit width) on the ground surface. |
| **Piles** | Pile lines. |
| **Seep BC** | Specified-head lines, specified-flux lines, and exit faces (two BC sets). |
| **Transient** | The transient-seepage run controls and time series (see [Transient seepage](#transient-seepage)); the row reads *on* or *off*. |

Editors are forms (for scalars) or tables (for tabular data). Tabular editors let
you add, remove, and reorder rows. Typing into a selected cell replaces its
value, and `Delete` (`delete` on a Mac keyboard) empties the selected cells; a
column of choices keeps its entry. `Tab` moves along the row, and from the last
cell of the last row it adds a row and moves into its first cell.

**Add point** adds a row with its coordinates blank. A row is not a point until its
coordinates are filled in: the preview does not draw it, and **OK** does not save
it.

An editor with a preview opens at 1600 × 1000 pixels, held to three quarters of the
screen's width and height. Studio remembers the size and pane sizes you leave each
editor at, and opens it that way the next time.

**Every table takes a block from the clipboard.** Click the cell the block starts
at and press `Ctrl+V` (`⌘V` on macOS). Columns are separated by tabs and
rows by newlines — what a spreadsheet copies, and how the tables in the
[tutorials](../tutorials/index.md) are laid out — and the values fill right and
down from the cell you clicked. Rows are added when the block runs past the last
one, so pasting into an empty table fills it in one step; columns are not,
and a block wider than the table has its extra columns dropped. A column of
choices (Option, Movement, Type, …) takes any spelling of one of its own entries;
text naming none of them, and a cell the row's own settings hold read-only, are
left as they were. A line under the table reports what was pasted, and counts
anything that was not. `Ctrl+C` (`⌘C`) copies the selected rows back out in the same
form, and the paste is an edit like any other — **Cancel** discards it.

The materials editor has two interchangeable views. **Table view** mirrors the
`mat` worksheet row-for-row, with **Show parameters for** toggles (LEM / Seepage /
FEM / Reliability) that hide the parameters an analysis doesn't use — table
columns here, and fields, groups and plots in the list view:

![Materials table editor](images/editing_materials_table.png)

**List view** edits one material at a time as a grouped form — Identity, Unit
weights, Strength, Pore pressure, Conductivity — showing only the fields the
ticked analyses and the selected strength and conductivity options use; a group
whose every field hides disappears whole. The **Reliability** toggle reveals the
**± σ** field next to each value, and is available when LEM or FEM is on, since
the σ values belong to those parameters. The confirmation plots on the right — the
strength envelope with LEM or FEM shown, the unsaturated-conductivity curve with
Seepage — redraw as you type, so a wrong option is easy to see:

![Materials list view](images/editing_materials_list.png)

A cell that the material's options leave unused is grayed in the table view, as on
the `mat` sheet, and grayed or hidden in the list view. For example, `d` and `ψ`,
which define the K<sub>c</sub> = 1 envelope for rapid drawdown and the two-stage
seismic analysis, are used only by an `mc` material. A blank **u** reads as `none`
and a blank **unsat** as `lf`, as they do when the file loads, so each grays what
that choice leaves unread: `r_u`, `phi_b` and `s_cap` for a blank **u**, and the
van Genuchten `a`, `n` and `l` for a blank **unsat**. A Gardner (`gard`) material
keeps `h0` live, because a transient seepage run reads it. An `elastic` material
grays its strength cells, `t_cut`, `d`, `ψ`, `phi_b` and `s_cap`, but keeps **u**
live: the finite element analysis reads it to decide how the water loads a wall or
rock, `none` for a sealed one and `seep` or `piezo` for one water passes through
([Walls and other elastic materials](../fem/overview.md#pore-pressure-options)).

On a Hoek-Brown material the strength envelope also reads out the rock-mass constants
$m_b$, $s$ and $a$ that σci, GSI, mi and D derive to — the three numbers a published
Hoek-Brown table quotes, so the four entered inputs can be confirmed against one.

A property left blank reads as the value an empty `mat` sheet cell loads as: 0 for
γ, c, φ, `d`, `ψ`, `E`, `ν`, `r_u` and `k₁`, and 0.5 for the van Genuchten `l`, in
both views. A zero is a real value for most of these. Where no material can have
one — a γ, `E`, `ν` or `k₁` of 0 — the
[model checks](analysis.md#model-checks-before-a-run) refuse it by name before the
run that reads it.

The **Display color** swatch under Identity sets the material's color on the
plots (**Reset** returns it to the default palette); the same swatch is the first
column of the table view. Both views edit the same rows, so switching is
lossless.

![Color swatch column in table view](images/editing_materials_table_color.png)

![Global parameters form](images/editing_global_form.png)

The **Global parameters** form opens with two dropdowns above the numeric fields.
**Units** declares the model's unit system — **SI**, **Imperial**, or blank
(undeclared) — and **Time** declares the time base (`sec`, `min`, `hr`, `day`, or
blank) that seepage conductivities and transient times are measured in. Picking a
Units system **autofills** the unit weight of water with that system's canonical
value (9.81 for SI, 62.4 for Imperial); it is typeable-over, so a seawater or brine
override still stands, and a blank Units selection leaves the entered value
untouched. xslope never converts numbers between systems — the declaration only
drives labeling and load-time sanity checks — so it is a statement of what the
entered numbers already mean.

Once a system is declared, **unit suffixes** appear where a value has a natural
unit: editor field and column headers read *Unit weight of water (pcf)*, *c (kPa)*,
and so on, and the plots label their axes (*x (m)*, *y (ft)*). A model that declares
no system keeps the bare, unit-less labels. The time-bearing units (conductivity,
flow rate) stay unlabeled until a Time base is also declared, so a time unit is
never guessed.

Edits are validated, applied to the model, mark the document **dirty** (an asterisk
in the title bar), and re-render the affected layers. Records preserve fields that
aren't shown in a given editor, so editing one column never drops the others.

The geometry editors (profile lines and polygons) use a master/detail layout — pick
a line on the left, edit its vertices on the right. A **live preview** pane redraws
the section as you type, with the selected line highlighted, so a mistyped vertex
is visible before you commit. Points can also be moved, added, and drawn with the
mouse on the preview; see [Editing geometry in the preview](#editing-geometry-in-the-preview).

![Profile lines editor](images/editing_geometry_dialog.png)

The polygons editor is the same dialog — the preview fills the selected zone and
dims the rest:

![Polygons editor](images/editing_polygon_dialog.png)

With no profile lines or polygons yet, the preview shows 0 to 60 m by 0 to 30 m (0
to 200 ft by 0 to 100 ft in Imperial units). Scroll to make this range larger or
smaller before you draw. If you delete every line or polygon, the view stays where it
was.

A model's material zones come from **profile lines** (stacked surfaces, with zones
derived from them) or from **polygons** drawn directly, never both. SSR zones,
refinement regions, and joint-network regions are polygons too, and a model of
either kind can have them. The Inputs tree follows the model:

- In a model built from profile lines, the polygon row reads **Polygons (overlay)**
  and counts the SSR, refinement, and joint-network regions. Its editor offers only
  those Types, draws the profile lines and the max-depth line under them, and snaps
  to them. **OK** leaves the profile lines and their zones as they were.
- In a model built from polygons, **Polygons** counts every polygon, material zones
  and the rest together, and **Profile lines** is grayed. Its tooltip says why.
- Until a model has a profile line or a material polygon, both rows open.

**Size** is an optional local mesh size, available on every profile line and every
polygon. Leave it blank and the region meshes at the global target size set on the
[Build Mesh](analysis.md#building-a-mesh) dialog; enter a value and the elements inside that
polygon, or along that line, are built to it instead. It has no effect on a
limit-equilibrium run, which does not mesh, and it only ever refines — a value at or
above the global size cannot make the mesh coarser there. A declared Size shows in the
item list, so a refinement is visible without opening each polygon in turn.

**Type** (polygons only) says what kind of region a polygon is. `material` — the
default — is a soil zone. Every other Type is an overlay, drawn over the material
zones. The three `ssr` types are [SSR zones](../usage/input_template.md#ssr-zones):
analysis regions that constrain a strength-reduction run and are never meshed or
sliced. `refine` is a pure meshing region that carries no material and no analysis
meaning, so a `refine` polygon must have a Size, and the dialog will not close until
it does. `joints` marks where a joint network built with
[Build network](#build-network) exists. Choosing any Type other than `material`
grays out **Mat ID** and the material name, because an overlay is not a soil zone
and has no material:

![Polygons editor on a refine region](images/editing_polygon_dialog_refine.png)

Use a refine region to resolve something the geometry does not already mark out — the
ground beneath a footing, the zone a slip surface is expected to cross, the tip of a
cutoff wall (above). Where a Size is what you want on a layer that already exists,
put it on that material zone or profile line instead. Refine regions may overlap
anything, including each other; where several apply, the smallest size applies.

The remaining feature editors follow the same pattern — a table (or master/detail
list) plus a live preview of the feature on the section.

The failure surfaces have two editors: **Circles**, a circle table, and
**Non-circular pts**, which opens the **non-circular surface** as a list of vertices
ordered left→right, each with a **Movement** setting (*Free*, *Horiz*, *Fixed*) that
governs what the search may do with that vertex. The entry and exit points slide
along the ground surface under *Free* or *Horiz*, and a *Fixed* one stays where it
is. A blank Movement means *Free*, and a point you place on the preview is written
*Free*. A word that is none of the three is drawn as × on the preview, for the
model checks to name. Clicking a vertex in the preview selects its row, and vice
versa. A surface that does not cross the ground surface twice is drawn as gray
dots, with a note saying why. **Remove all** clears the surface.

Each circle's **Option** grays the size cells it does not read, as on the `circles`
sheet: Depth reads Depth, Radius reads R, and Intercept reads Xi and Yi. **Depth**
is the elevation of the circle's lowest point, not a depth below the ground. A
circle that does not cross the ground surface twice has no slip surface. It is
drawn gray and dotted, with a note saying why when you select it. **Remove all**
clears the table. You can also draw circles on the preview (see
[Starting circles](#starting-circles)).

The circles editor carries a **Generate starting circles…** button — the same
generator the Run LEM model checks offer as a remedy when a model has no failure
surface. It reads the slope's own geometry and proposes, for each significant face,
a circle through the toe and one at the base of each layer, centered above the
middle of the face at twice the slope height; candidates that would leave through a
vertical edge of the section are dropped. The toe circle is an Intercept circle, so
it keeps passing through the toe when you move its center. The others are Depth
circles. A note under the button
lists what it built and what it dropped, so the rows can be checked against it. With circles
already in the table it asks first, and can add to them instead of replacing them.
On a section with no room for a circle to daylight the button is dimmed and its
tooltip gives the reason.

Under the table, the **Search window** group holds the ten optional limits that
confine an automated circular search — entry and exit x ranges, a center box, a
maximum tangent depth and a minimum slip depth. They are the `circles` sheet's own
J8:K17 block, and each is independent: a blank field is a limit that is not applied,
a range applies only when both of its ends are filled, and an all-blank group is the
unconstrained search. A range typed backwards is rejected when you press **OK**,
with a message naming the pair, because it leaves a search nowhere to look; a file
that carries one from elsewhere still opens, and the Run dialog rejects the search
for the same reason. Whatever the group
holds is drawn on the preview with the circles: the entry and exit ranges as bars
lying on the ground surface, the center box as a dashed rectangle. Editing a limit
drops any solution already computed — it changes what a search would find — but
keeps the mesh, which the window has no bearing on.

The non-circular editor carries a **Generate from the weak zone…** button. Some
slopes fail along a weak layer rather than along their own geometry, and no circle
passes through that mechanism — the surface runs flat inside the seam and turns up
sharply at each end — so a model with a weak seam needs a surface a circular search
cannot produce. The button builds one: it ranks the material zones by the shear
strength each can mobilize at the stress it actually carries, lays a track just above
the base of the weakest, and ramps up to the ground surface at both ends. It places a
vertex only where one is needed — where the track bends, or where the search
could move it — so a flat seam comes out as the two ends of its track rather than a
subdivision of a straight line. Points on a level stretch of the seam get the
Movement *Horiz*, and the rest are *Free*. A note under the button gives the
zone it chose and the reason, so the surface can be checked against it. On an empty table it simply builds the surface; where
there are points already, it asks first. Either way the generated points land in the
table, so you can edit them and Cancel still discards them.

When no zone is clearly the weakest, a **Choose the weak zone** dialog lists every
zone with its material color, its strength model and its computed strength, and the
surface is built for the one you pick. The same list is used to override the
automatic choice. On a model that has nothing to track — a single material zone, or
no zones at all — the button is dimmed and its tooltip gives the reason.

**Distributed loads** are pressures spread along a line on the ground surface. Each
load is a left→right series of points carrying a stress, and each has its own
**Direction**. *Normal* — the default — applies the stress perpendicular to the load's
own line, which is what a pressure does. *Vertical* applies it straight down whatever
the line's slope, which is what the dead weight of a surcharge does. The two are
identical on level ground and diverge on a slope, where a normal load carries a
horizontal thrust that a surcharge does not; the preview draws each load its own way,
so the difference is visible while you set it:

![Distributed loads editor](images/editing_dloads_editor.png)

Direction belongs to the load, not to the set, so a model may mix the two, and
deleting or re-picking loads never moves a direction onto a different load. **Set 2**
is the second rapid-drawdown stage and works the same way. A load can also be drawn
and edited on the preview by clicking along the ground surface (see
[Seepage boundaries and distributed loads](#boundaries-and-loads)).

**Line loads** are concentrated forces per unit width acting at a point on the
ground surface (a facing plate, a crane pad). Each row is a point, a magnitude
**P**, and an **Angle** (−90° = straight down); loads are snapped onto the ground
surface on save. A load can also be placed and moved on the preview (see
[Lines and line loads](#lines-and-loads)):

![Line loads editor](images/editing_line_loads_editor.png)

Like the materials editor, the **reinforcement** and **pile** editors each offer
two interchangeable views. The default **List view** edits one line at a time as a
grouped form beside the live section preview; **Table view** is available for bulk
entry of many lines. Both views edit the same rows, so switching is lossless, and
the **Show parameters for** (LEM / FEM) toggles hide the columns an analysis doesn't
use in the table. In either view, a line can be drawn and moved on the preview (see
[Lines and line loads](#lines-and-loads)).

**Reinforcement** lines are grouped as **Identity** (the line's label),
**Geometry** (endpoints), **Capacity** (Tmax, Tres, E, Area), **Anchorage**
(the pullout law, Tend1/Tend2 end capacities, Spacing), and **Type** —
picking a Type (geosynthetic, nail, tieback, anchor) fills **Dir** and **Appl**
with that support's pair, exactly as the `reinforce` worksheet's formulas do.
Change either afterwards and the change stands; picking a Type again puts the
preset back. A blank Type means a generic tensile line, tangent and active. The
preview draws the lines on the section with the selected one emphasized and its
pullout breakpoints marked:

![Reinforcement editor (list view)](images/editing_reinforcement_editor.png)

A line develops its pullout capacity one of two ways: over the development lengths
**Lp1** and **Lp2**, or, when **Adhesion** and **Delta** are both filled, from the
effective overburden along the line. The values decide which law is in force, so a
file edited outside Studio opens on the law it actually uses. In the list view, a
read-only **Pullout** line at the top of the Anchorage group names it:
*Overburden (Adhesion, Delta)* when both are filled, *Development length (Lp1,
Lp2)* otherwise. It changes as you fill or clear Adhesion and Delta, which is how a
line moves from one law to the other; there is no selector. While Adhesion and
Delta are both filled, Lp1 and Lp2 are grayed in both views, their values kept in
the cells. Adhesion and Delta themselves are never grayed, and Studio never clears
them: on a jointed line the finite element interface reads them as its strength
whatever the pullout law. A new line
starts with Lp1 and Lp2 blank, so the model checks ask for them before a run instead
of reading 0, a fully anchored end. **kn**, **ks** and **Jred** are grayed unless
**Joint** is Yes, the only case in which they are read.

Table view lays every column out at once — the bulk-entry path for the fifteen-plus
lines of a tiered wall. Drag the bar between the table and the preview to resize
them:

![Reinforcement editor (table view)](images/editing_reinforcement_table.png)

**Joints** are the lines the finite element mesh splits along that carry no
reinforcement — a rock joint, a bedding plane, a block-on-block contact, the back
of a wall against the soil. Their fields group as **Identity**, **Geometry**,
**Strength** (c, phi and the tension cutoff the joint parts at) and **Stiffness**
(kn, ks and the Jred switch that decides whether a strength reduction reduces the
joint with the soil). The preview draws each line the way the section does, green
and dashed with short ticks on both sides, with the selected one emphasized. Past
a handful of lines the ticks come off and the traces go solid — on a generated
network of hundreds of them the ticks are all you can see — but the selected line
keeps the full mark whatever the count, so you can always find the row you are on:

![Joints editor (list view)](images/editing_joints_editor.png)

A reinforcement line that is *also* a slip surface stays in the reinforcement
editor with its **Joint** column set, so that the sheet between the two faces is
still there; this editor is for the lines that have nothing between them. Blank kn
and ks are derived from the adjacent soil. Every column is FEM only — the limit
equilibrium engines do not read the sheet, and a seepage run lets water flow across
a joint as if it were not there — so this editor carries no engine toggle: there is
nothing to toggle between. A whole set of joint lines at once —
bedding at a spacing, a conjugate pair, a blocky mass — is generated by
[Build network](#build-network), below.

**Add joint** and **Remove joint** take one line. Below them, both views carry
**Remove set** — every line of the set the selected row belongs to, which is how
a generated network is removed: as the one set it was built as, in one step —
and **Remove all**, which clears the list after asking. Remove set is available
only on a generated row; a line you entered yourself belongs to no set. Nothing
is committed until the editor's **OK**.

**Piles** group their fields as **Identity**, **Geometry**, **Capacity / design**
(H, D, S, Vcap, Mcap, and the FEM E/I/Area), and **Behavior** — the **Appl** dropdown chooses how
the pile resistance enters the analysis (active = allowable force; passive =
ultimate capacity ÷ FS), and leaving **H** blank auto-computes the Ito & Matsui
force. A model rarely has more than a few piles, so the list view is usually all
you need; the table is there for the exceptions:

![Piles editor (list view)](images/editing_piles_editor.png)

![Piles editor (table view)](images/editing_piles_table.png)

**Seep BC** is a master/detail editor over the two BC sets (Set 2 drives rapid
drawdown). Each set is one list of boundaries: **Add boundary** adds one and
**Remove boundary** takes the selected one out, up to ten per set, as many as the
`seep bc` sheet has tables. Each boundary has a **Type**: a **head** or a
**reservoir** (a head value plus its points), a **flux** (a **Flux value** plus its
points), or an **exit face** (its points only). Set 2 has no reservoir type. The
list keeps heads and reservoirs first, then fluxes, then exit faces, the order the
sheet is written in, and a boundary given another type moves to its group. An exit
face is optional, and a set may have several, such as a downstream slope and a
drain's outlet. An exit face may be a single point, which the preview draws as a
dot. The preview draws every boundary in the set over the section with the selected
one highlighted, and clicking a boundary there selects it. A boundary is drawn and
edited there by clicking along the model's outline (see
[Seepage boundaries and distributed loads](#boundaries-and-loads)). A new boundary starts as
a head with its value blank, and the list names it *blank* until a value is
entered; a value cleared from its field stays blank rather than becoming 0, which is
a real head. The model checks name a blank value before any run that
reads it:

![Seep BC editor](images/editing_seep_bc_editor.png)

### Build network {#build-network}

A jointed rock mass is entered as a **set** rather than one line at a time — bedding
at a dip and a spacing, a conjugate set crossing it, a blocky mass with no preferred
orientation — and **Build network…**, at the top right of
the joints editor, is where that set is described. Pick the kind, give it its
parameters, say where it exists, and fill in the one property set every trace in it
gets; the preview draws the traces the description resolves to, over the model's
existing joint lines in gray, and the line under it counts them. Nothing is written
until OK.

![Build network dialog](images/editing_joint_network_dialog.png)

**The kinds.** A *parallel set* is one orientation at one spacing: a dip
(counter-clockwise from horizontal, so 0 is flat, 90 is vertical, and a set
descending to the right is negative), the perpendicular spacing between traces, and
an offset that slides the whole set across its own normal. A *trace length* with a
*gap* makes the set discontinuous — each trace exists for that length, stops for a
rock bridge, and resumes. *Cross-jointed* is two of those crossing, each with its
own dip, spacing and offset; the two dips must differ, because two sets at one dip
lie on top of one another and the mesh split needs material between them.
*Voronoi* is a blocky mass, described by its block size and a seed rather than by
an orientation: the same two numbers reproduce the same network exactly.

**Where the set exists.** The whole section, one material (every zone carrying it),
or a **joint region** — a polygon whose Type is `joints`, drawn in the Polygons
editor (see [joint regions](../usage/input_template.md#joint-regions)), which is how a set is confined to ground no material
boundary draws. Any of those can be cut to an **elevation band**, which is what
"the sandstone above elevation 40" asks for; either end may be left open. A trace
that would run along the outside of the section is dropped, because the mesh splits
a joint by putting material on both sides of it and there is none out there; a
trace along a band's own edge is kept, since a band is a line drawn through
material.

**What it writes.** The dialog writes the lines. Every row is named for the set it came from and its
place in it — `bed-01`, `bed-02`, … — which is the name the plots, the messages
and the report show, and which is what groups the rows of one network:

![Joints editor after a network is built](images/editing_joints_network_rows.png)

The description itself is not stored, so nothing reopens a set: to change a
network, select one of its rows, press **Remove set**, and build another. (Within
a session the dialog opens on the parameters you last built with, under a fresh
name, so that is one number to change rather than nine to re-enter.) A hand-typed
label belongs to no set, so a line you entered yourself is never caught up in
removing one.

### Transient seepage

**Transient** edits the model's transient-seepage inputs — the data that a
[transient run](analysis.md#transient-seepage) steps through. There is no on/off
toggle: with no times or values entered the model stays steady (the
steady-vs-transient *run* choice lives on the Run Seepage dialog). It gathers:

- the **run controls** — **Duration**, **Save interval**, the rapid-drawdown
  **Stage 1** / **Stage 2** times (set both or neither; Stage 1 earlier than Stage 2),
  the **Stability time**, which names the instant a single-time LEM or FEM run
  reads its pore pressures from (blank means the last saved frame), and the **Max
  suction**, the most suction the [starting state](../seep/transient.md#initial-conditions)
  may hold (blank means no cap). The stage times
  and the stability time can also be set at their point of use, in the
  [Run LEM and Run FEM dialogs](analysis.md#seepage-time) — both places write the same
  values;
- the **time-series table** — a shared **time** axis and up to five named series
  (the names default to **t1**–**t5**, matching the input template's tseep sheet,
  and can be renamed). A
  seep BC head/flux **value** cell that contains a series name is driven by that
  series (a time-varying boundary condition). A blank cell is no breakpoint (the
  series is linearly interpolated between its own points), and a **repeated time** is
  an instantaneous step;
- an **Extra save times** list — a column immediately to the right of the series
  table — for saving frames at specific instants beyond the save-interval grid.

The left column is one time-data block: the series names, the series table, and the
save-times list beside it. The table is wide enough to show the time and all five
series at once. The run controls sit at the top of the right column, with a live
plot beneath them that draws every named series against time, updating as you edit,
so the drawdown curve is visible while you build it. Markers show the defined breakpoints
and dashed lines the stage times. The run holds a series at its first value before
its first breakpoint and at its last value after its last, so a dotted line carries
each series from time 0 to its first breakpoint and from its last breakpoint to the
end of the run (the **Duration**, or the latest time entered when there is none).

Heads and fluxes have different units, so they are read on different axes. When the
plot has both, heads are on the left axis and fluxes on the right; a plot with one
kind has the left axis only. A series takes its kind from the seepage boundaries that
name it. A series that no boundary names yet is drawn as a flux if its values are all
under a tenth of the model's height, and as a head otherwise, and the legend marks it
*(no BC)*.

Every field carries hover help, and the strip at the bottom explains the field you
are in.

![Transient editor](images/editing_transient_editor.png)

---

## Editing geometry in the preview

In the **Polygons**, **Profile lines**, **Piezometric lines**, and **Non-circular
surface** editors, the points of a polygon or line can be edited with the mouse on
the preview as well as typed into the table. So can the lines of the
**Reinforcement**, **Piles**, and **Joints** editors and the points of the **Line
loads** editor (see [Lines and line loads](#lines-and-loads)), and the boundaries and
loads of the **Seep BC** and **Distributed loads** editors (see
[Seepage boundaries and distributed loads](#boundaries-and-loads)), and the circles of
the **Circles** editor (see [Starting circles](#starting-circles)). A point placed on
the preview goes into the table just as a typed one does, and nothing reaches the
model until **OK**. While you draw, a tag at the top left of the plot shows the
next step.

### Selecting, moving, and adding points

Click a polygon or line on the preview to select it. In the **Piezometric lines**
editor, a click on a line switches to its tab. The selected item is highlighted with
its points marked, and these actions work on it:

| Action | Mouse and keys |
| --- | --- |
| Select a point | Click it. Its row is selected in the table. A click on empty space leaves no point selected. |
| Move a point | Drag it. Press `Esc` before letting go to put it back. |
| Nudge the selected point | Press an arrow key to move it one grid step, or ten steps with `Shift`. |
| Add a point on an edge | Point at an edge. A **+** shows where the point will go. Click to add it there, or drag to add it and move it in one step. |
| Add a point after the selected one | `Ctrl`-click (`Cmd`-click on macOS) away from the item. This is how a line is extended past its end. |
| Delete the selected point | Press `Delete` or `Backspace` (`delete` on a Mac keyboard). |
| Delete the whole item | With the item selected and none of its points (click empty space to clear the point), press `Delete` or `Backspace`. **Undo** puts it back. A piezometric line and the non-circular surface are not removed this way. |

![A + on an edge of the selected polygon](images/editing_preview_insert.png){width="635"}

In the **Polygons** editor, a click inside a polygon, away from its points and edges,
selects the polygon and no point.

A point that two items share, such as a corner where two polygons meet, moves with
both of them. Hold `Shift` while dragging to move only the selected item's point. A
point added on an edge that two polygons share goes into both, so the boundary stays
shared. `Delete` removes a point from the selected item only, and another item with
a point at the same place keeps its own.

The points of a profile line, a piezometric line, and the non-circular surface stay
in order across the section: a point is held between the x-coordinates of the points
on either side of it, so a line cannot turn back on itself. A polygon whose outline
is dragged into a crossing is drawn red, and **OK** refuses it, naming the polygon,
until the outline is fixed. The dialog stays open with the edits kept, so the point
can be moved or the change undone.

### Drawing a new item

**Add polygon** in the Polygons editor and **Add line** in the Profile lines editor
start drawing a new item. The new item's table gets one blank row with the cursor in
it, so its points can be typed or pasted instead. A piezometric line or non-circular
surface with no points opens with a blank row too, and is drawn the same way, starting
when its tab or editor opens.

1. Click to place each point. The first click fills the blank row. A line follows
   the pointer from the last point, and on a polygon a dashed line shows how the
   outline will close.
2. To take back the last point placed, press `Backspace` (or `Delete`). Drawing goes
   on from the point before it.
3. Hold `Shift` to lock the direction from the last point to a multiple of 15°.
4. Press `Enter` or double-click to finish. A polygon also finishes with a click on
   its first point. The item stays selected, with no point selected.

Press `Esc` to cancel the drawing: a new item is removed, and the points placed on an
empty line are taken away. **Undo** puts them back. After you finish, **Undo**
removes the whole item. While drawing, `Esc` and `Enter`
cancel or finish the drawing wherever the keyboard is in the editor, never the editor
itself. Hold `Space` to pan without leaving the drawing.

Typing a cell or pasting a block into the table also ends the drawing, since the
points now come from the table. A later click on the preview adds no point, and
`Esc` removes nothing. To go on adding points by clicking, select the last point and
`Ctrl`-click (`Cmd`-click on macOS) away from the item, as for any existing item.

### Lines and line loads {#lines-and-loads}

The **Reinforcement**, **Piles**, and **Joints** editors draw and edit their lines on
the preview, in the list view and the table view alike. Each line is one row with two
ends:

| Action | Mouse and keys |
| --- | --- |
| Draw a new line | Click **Add line** (**Add pile**, **Add joint**), then click one end and then the other. Drawing ends with the second click. Hold `Shift` to lock the direction to a multiple of 15°. Press `Esc` before the second click to remove the new line. |
| Select a line | Click it. |
| Select an end | Click it. Its x and y are highlighted in the table, or in the form in the list view. |
| Move an end | Drag it. Hold `Shift` to keep its direction from the other end at a multiple of 15°. |
| Move a whole line | Drag its middle. The line keeps its length and angle, and the end nearer the pointer snaps. |

While the second end is placed or an end is dragged, the coordinate box also shows
the line's length and its angle from horizontal, negative below it: a nail 6 long
sloping down at 15° reads L 6.00 ∠ −15.0°. Here a new geogrid layer is drawn from the
face, with `Shift` held to keep it level:

![A new reinforcement layer being drawn](images/editing_preview_segment.png){width="549"}

A line cannot lose one end, so `Delete` on the preview removes the whole selected
line, as **Remove line** (**Remove pile**, **Remove joint**) does.

In the **Line loads** editor, a load sits on the ground surface. Click **Add load**,
then click where the load goes: it lands on the nearest point of the ground surface.
A dragged load slides along the ground, and the left and right arrow keys move it one
grid step along it. `Delete` removes the selected load.

### Starting circles

In the **Circles** editor, click **Add circle**, click the circle's center, and then
click again to set its size. What the second click snaps to decides the circle's
**Option**:

- a point, such as a corner of the section: the circle passes through it
  (*Intercept*);
- a horizontal line: the circle touches it (*Depth*);
- anywhere else: the click sets the radius (*Radius*).

The whole circle follows the pointer until you click. A click below the bottom of
the model makes a circle that touches the bottom. A click that would give a circle
with no slip surface places nothing. Here the pointer has snapped to the toe, so the
circle will pass through it:

![A starting circle being drawn through the toe](images/editing_preview_circle.png){width="623"}

To move a circle, drag its center (+). It keeps its point, depth, or radius. An
Intercept circle's point can be dragged too.

### Seepage boundaries and distributed loads {#boundaries-and-loads}

In the **Seep BC** editor, a boundary lies on the model's outline: the ground
surface, the sides, and the bottom. In the **Distributed loads** editor, a load lies
on the ground surface. Both are drawn by clicking along that line. Each click lands
on the nearest point of the line, and the line's corners between two clicks are
added for you:

| Action | Mouse and keys |
| --- | --- |
| Draw a new boundary or load | Click **Add boundary** or **Add load**, then click along the line. (Or type or paste the points into the blank row the new item's table gets.) From the last point to the pointer, the drawing follows the outline or the ground surface round its corners. Press `Enter` or double-click to finish. |
| Take back the last click | Press `Backspace` (or `Delete`) while drawing. The corners that click added go with it. |
| Select a point | Click it. Its row is selected in the table. |
| Slide an end | Drag it along the line. The corners it passes are added, and the ones it leaves are removed. An end stops short of the nearest point you placed yourself, so the boundary never turns back over itself. |
| Extend from an end | Select the end and `Ctrl`-click (`Cmd`-click on macOS) farther along the line. |
| Delete an end | Select it and press `Delete`. |
| Delete a whole boundary or load | With it selected and none of its points, press `Delete`. |

![A new seepage boundary being drawn over the crest](images/editing_preview_path.png){width="650"}

Round the outline, a boundary goes the shorter way between two clicks. To take it the
long way, click a point partway along. A double-click at one spot makes a boundary
one point long, which an exit face may be. A point between the ends is the outline's
own, so it is selected but not moved, and `Delete` leaves it in place. The arrow
keys do not move these points.

A load's points run from left to right. A click to the left of a load extends its
left end, and a click between its ends adds nothing. A corner that a load gains when
an end is dragged or extended takes the stress interpolated between the points on
either side of it, or the end's stress when it lies beyond the end. The points of a
new load start at a stress of 0.

### Snapping

A point being placed or moved snaps to the geometry near the pointer, by the snaps
ticked under **Snap** on the toolbar. Where more than one applies, a vertex comes
first, then a line, then lining up with a vertex, then the grid.

- **Points** — within 8 screen pixels of a vertex, the point takes the vertex's exact
  coordinates, marked by a square. **Points** also lines a point up with a vertex:
  when the pointer is within 8 pixels of a vertex's x or y, the point takes that x or
  y exactly, and a dashed green guide is drawn from the vertex. Lined up both ways,
  the point goes where the two guides cross; near a line, it goes where the guide
  crosses the line.
- **Lines** — within 8 pixels of a line, the point lands exactly on the line, or on
  the crossing of two lines, marked by a diamond. With **Grid** also on, the
  point's place along the line is on the grid, so a click near a grid point that a
  line passes through lands on that point. On a sloping line, x is on the grid (y
  on a line steeper than 45°) and the other coordinate follows the line.
- **Grid** — the point goes to the nearest node of a grid at the step chosen beside
  it, from 0.1 to 10 model units, marked by a cross. The grid is drawn as dots behind
  the section while it is on. The arrow keys move a point by this step whether or not
  **Grid** is ticked.

![A point lined up with a vertex](images/editing_preview_lineup.png){width="635"}

Hold `Alt` (`Option` on macOS) to place a point freely, with no snap. A point placed
without a snap is rounded to the finest digit the pointer can set at the current
zoom, so zoom in to place a point more precisely.

An editor snaps only to what its preview draws. The Profile lines editor snaps to the
profile lines and the max-depth line. The Polygons editor snaps to the polygons, and
in a model built from profile lines, to the profile lines and max-depth line drawn
under them. The Piezometric lines, Non-circular surface, Reinforcement, Piles, and
Joints editors snap to their own lines and to the section drawn under them. The
Circles editor snaps to the section. In the
Line loads editor, **Points** snaps a load to a corner of the ground surface. In the
Seep BC and Distributed loads editors, **Points** snaps a point to a corner of the
outline or the ground surface, or to the point of another boundary or load in the
same set, and
**Lines** snaps it to where a line of the section meets it; a load also snaps to
where a piezometric line meets the ground. A vertex scrolled out of view is not lined up with.

### The preview toolbar

![The toolbar over an editor's preview](images/editing_preview_toolbar.png){width="567"}

The toolbar over the preview is one row: **Undo** and **Redo**; the snap settings; and
the view tools,
which are **Fit**, zoom in, zoom out, zoom to box, and the hand. When the window is too narrow for the whole row, the snap settings fold
into a **Snap ▾** menu.

Every input editor's preview of the section has these view tools, and a box in its
lower-left corner that shows the coordinates under the pointer. When a snap applies, the box shows the
snapped point and the snap's marker. It moves to the lower-right corner while the
pointer is over it.

A drag on an editor's preview edits rather than pans. To pan, drag with the middle
button, hold `Space` and drag, or click the hand and drag until you click it again or
press `Esc`. All three also work while drawing. The zoom buttons zoom about the middle
of the view, and the scroll wheel zooms about the pointer, as on the main window's
plots (see [The canvas](interface.md#the-canvas)).

### Undo, redo, and Cancel

These editors each keep their own undo history while they are open. Every change
made in the dialog is one step: a point moved, added, or deleted, an item drawn,
added, or removed, a typed cell or value, or a change of Type, Direction, material,
or Size. Use the
**Undo** and **Redo** buttons, or `Ctrl+Z` and `Shift+Ctrl+Z` (`⌘Z` and `⇧⌘Z` on
macOS). **Cancel** discards every change made since the editor opened, and **OK**
applies them all as one step on Studio's [undo stack](#undo-and-redo).

---

## Double-click to edit

On the **Inputs** view, double-clicking a feature on the canvas opens the right
editor with the picked item pre-selected — no need to find it in the tree first.

![Double-click to edit a feature](images/editing_double_click.png)

Studio maps the click to the drawing's coordinates and hit-tests the geometry, so
this works on:

- profile lines and polygon outlines, including SSR zones, refinement regions, and
  joint-network regions (opens the geometry editor at that line or polygon),
- the max-depth line, piezometric lines, distributed loads, line loads,
  reinforcement, piles,
- failure circles and non-circular points,
- seepage boundary conditions (specified-head lines, specified-flux lines, and exit faces),
- a material-zone interior — on a polygon file this opens the **Polygons** editor
  at that zone, and on a profile file (whose zones are derived from the profile
  lines rather than entered directly) it opens the materials editor for that zone.

A feature within the pick radius always takes precedence — a line, point, or vertex
is picked even where it lies on a zone boundary — and a zone interior is picked only
where nothing else is near. Where zones overlap or nest, the smallest zone containing
the click is the one that opens.

The hit-test is **mode-aware** — seepage BCs are only pickable in Seepage mode,
distributed loads only outside it — matching what the plot draws. Result views are
view-only; double-click-to-edit is the Inputs view only.

---

## Undo and redo

Every edit — whether from an editor, a canvas pick, or the [AI assistant](assistant.md)
— is captured on a snapshot **undo stack**. Undo and redo are on the toolbar (and
the **Edit** menu, with the usual Ctrl/Cmd+Z and Shift+Ctrl/Cmd+Z shortcuts).

Each toolbar button is a **split-button**: clicking it undoes or redoes one step,
while the **dropdown arrow** shows the labeled history — *"Edit Materials"*,
*"Edit Profile Lines"*, *"Assistant: materials, dloads"* — and selecting an entry
jumps straight to that point in one action (an Office/Photoshop-style history).

![Undo history dropdown](images/editing_undo_history.png)

Undo and redo behave as follows:

- **Assistant edits are undoable** just like manual ones — if the assistant changes
  something you didn't want, undo reverts it. A failed assistant snippet rolls back
  automatically and leaves nothing on the stack.
- Undoing or redoing back to the **last-saved state** clears the dirty flag (the
  title asterisk disappears).
- The history is capped (the most recent 100 steps are kept).
- An editor's **OK** is one step, however many changes were made in it. The
  geometry editors also undo step by step while they are open (see
  [Undo, redo, and Cancel](#undo-redo-and-cancel)).

---

## Stale results and the mesh

Results are derived from the inputs, so editing an input that a result depended on
makes that result stale. Studio handles this automatically:

- Editing any input clears a stale **LEM solution** (its tab is removed).
- Editing the **geometry** (profile/polygon lines, max depth, the endpoints of a
  reinforcement or pile row, or adding or removing a row) also clears the
  **mesh**, so Seepage and FEM runs need a new **Build Mesh**. Changing a
  row's other properties — spacing, capacities, stiffness, how its force is
  applied — leaves the mesh in place, because a row enters the mesh only as a
  constraint line.
- Undo/redo apply the same rule — stale solution tabs are dropped, and the mesh
  follows the restored geometry.

Studio always leaves you on a valid picture, so an edit visibly refreshes the
Inputs view.

---

## Styles

**Styles** are the persistent, project-global visual identity of each feature —
material fill color/hatch/opacity, and line color/style/width for features like
piezo lines, circles, and reinforcement. Open the **Styles…** button at the bottom
of the [Display dock](interface.md#the-display-dock) to edit them, with a live
preview.

![Styles dialog](images/editing_styles_dialog.png)

- **Materials** are styled by their `mat_id`: a fill color from an earth-tone
  palette, a soil-ish hatch, and an opacity.
- **Features** carry a color, line style (where conventional), and width.
- **Restore Defaults** clears all customizations in one click.

Styles are saved per project in a `{stem}_styles.json` sidecar next to the Excel
file, holding only the differences from the built-in defaults. A project with no
customizations writes no sidecar, and opening a project loads its styles
automatically.

Styles are *how a feature looks*, and they persist with the project. The
[Display options](interface.md#the-display-dock) in the dock are *what a plot shows* —
per-view and not saved. Visibility toggles (show/hide a feature) are therefore a
display concern and live with the display options, not the styles.

---

## File lifecycle

Studio reads and writes the same Excel format as the `xslope` library, so files
round-trip between Studio, scripts, and notebooks.

| Action | Result |
| --- | --- |
| **New** | Creates an empty project — every category present but blank, a blank canvas. Build it up with the editors (start with a material and a profile line) or the [assistant](assistant.md), then Save As. A new project takes its [water loads](../usage/input_template.md#worksheet-main) automatically, like the template it will be saved into: draw the piezometric line or the seepage boundaries and the engine supplies the weight of the standing water itself. |
| **Open** | Loads an Excel file and renders the Inputs view. Auto-loads any `{stem}_mesh.json`, `{stem}_seep.csv`, FEM, and `{stem}_styles.json` sidecars, restoring saved seep/FEM solutions without re-solving. Open also accepts a `.xslz` [project package](../usage/packaging.md), which is unpacked to loose files first and then opened like any other project. Dropping either kind of file onto the Studio window opens it the same way. |
| **Save** | Writes back to the same file, preserving the template formatting, and reconciles the mesh/seep/FEM/style sidecars against the current model. |
| **Save As** | Writes a new file through the bundled blank template. |

Studio keeps a **Recent files** list, and prompts to save unsaved changes before
New, Open, or closing.

A project is the workbook plus those sidecars, so moving one means moving them all.
**File → Export Project Package…** zips the whole set into a single `.xslz` file for
sending or archiving; see [Project Packaging](../usage/packaging.md).

A model can also be started from a DXF drawing, via **File → Import DXF…** — a wizard
maps each CAD layer to an input feature. See
[Importing and exporting DXF](analysis.md#dxf-import-and-export).
