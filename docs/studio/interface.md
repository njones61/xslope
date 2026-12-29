# The Interface

This page is a tour of the Studio window. Later pages cover
[editing](editing.md), [running analyses](analysis.md), and the
[AI assistant](assistant.md) in depth.

![Annotated main window](images/interface_overview.png){width="1200"}

---

## Layout at a glance

The window is organized around a central **canvas** with docks on each side:

| Region | Purpose |
| --- | --- |
| **Toolbar** (top) | New / Open, Undo / Redo, the analysis-mode switch, Build Mesh, Run, Parametric, Reliability, Newmark, and Generate Report. |
| **Inputs tree** (left, top) | A list of every input category; click one to edit it. |
| **Display dock** (left, bottom) | Per-view plot options for the active tab, plus the **Styles…** button. |
| **Canvas + view tabs** (center) | The plots. Each analysis mode has its own tabs; its **Inputs** tab is always present, and result tabs are added as you run analyses. |
| **Log pane** (bottom) | Live engine output — convergence traces, search progress, warnings. |
| **Assistant dock** (right) | The [AI chat panel](assistant.md). |

Docks can be moved, stacked, floated, or closed; the **View** menu toggles each
one back on.

---

## The canvas

Every view, the Inputs view and every other tab, is an image of a Matplotlib figure. A view
of the cross-section can be zoomed and panned, and has a row of view tools over it:

![View tools](images/interface_view_tools.png){width="346"}

| Control | Action |
| --- | --- |
| **Fit** | Frame the drawing to the window. |
| **Zoom in** / **Zoom out** (magnifiers with + and −) | Zoom in or out about the middle of the view. |
| **Zoom to box** (magnifier in a frame) | A checkable mode: drag a rectangle to zoom into it. It stays on, for several zooms in a row, until it is clicked again. |

A few views add buttons of their own at the right end of the row, such as
**1D Details…** on **FEM · Solution**.

In the main window, drag the view to pan. (In an input editor's preview a drag
edits the geometry instead; see
[Editing geometry in the preview](editing.md#the-preview-toolbar).) A drag with
the middle button (the wheel pressed) pans in any cross-section view. The scroll
wheel zooms in and out about the pointer, whatever tool is on. On a trackpad, a
two-finger scroll and a pinch zoom the same way. The whole figure — axes, title, labels, margins — zooms
together like an image viewer. Text stays crisp because the figure is re-rendered
at a resolution matched to the zoom level rather than scaled as pixels.

Charts fit their pane and do not zoom or pan. These are the materials editor's
strength and conductivity curves, the transient series plot, and the result charts:
the Monte Carlo histogram and convergence plot, the sensitivity tornado and curves,
the Newmark, FS vs time, and design plots, and the FEM member profiles. A chart
taller than its pane, such as a tornado with many parameters, has a vertical scroll
bar, and the wheel or trackpad scrolls it.

Right-click any plot, a cross-section or a chart, and choose **Save image…** to save
it (see [Exporting views](analysis.md#exporting-views-images-and-dxf)).

On the **Inputs** view, double-clicking a feature opens its editor with the item
pre-selected. That view shows a select (arrow) cursor and a *"(double-click on a
feature to edit)"* hint as a reminder. See
[Editing inputs](editing.md#double-click-to-edit).

---

## Analysis mode (LEM / Seepage / FEM)

A **Mode** switch in the toolbar selects the analysis type. It is a strip of three
buttons, one per type, with the current mode highlighted — one click switches:

![Mode selector](images/interface_mode_selector.png)

- **LEM** — limit-equilibrium slope stability. `Ctrl+1` (`⌘1` on macOS).
- **Seepage** — finite-element groundwater flow. `Ctrl+2` (`⌘2`).
- **FEM** — finite-element slope stability (SSRM). `Ctrl+3` (`⌘3`).

The mode controls three things:

1. **What the Inputs view emphasizes** — the material table shows the columns
   relevant to that mode (strength columns for LEM, hydraulic for seepage, elastic
   for FEM).
2. **Which view tabs show** — each mode has its own tabs (see
   [The view tabs](#the-view-tabs)).
3. **What Run does** — the **Run** button is mode-driven, reading **Run LEM…**,
   **Run Seep…**, or **Run FEM…**. **Build Mesh** appears only in Seepage and FEM
   mode, and Seep/FEM runs stay disabled until a mesh has been built.

---

## The view tabs

The central area is a tab strip. Each tab belongs to one analysis mode and is
named for it, and only the mode in force shows its tabs. Each mode's **Inputs** tab
is always first; the **Mesh** tabs appear when a mesh is built, and running an
analysis adds its result tabs and switches to them:

![View tabs](images/interface_view_tabs.png)

| Tab | Shown after | Content |
| --- | --- | --- |
| **LEM · Inputs**, **Seep · Inputs**, **FEM · Inputs** | always | The model geometry and inputs, as each mode draws them. |
| **LEM · Search** | an automated search | All trial surfaces, the critical surface, and the search path. The surfaces can be colored by factor of safety. |
| **LEM · Solution** | any LEM solve | The critical surface with slices, base stresses, and thrust line. |
| **LEM · Reliability** | a Taylor series reliability run | The most-likely-value surface with the F⁺ and F⁻ surfaces. |
| **Seep · Mesh** | Build Mesh | The mesh and the seepage boundary conditions. |
| **Seep · Solution** | a seepage run | The head and flow solution. |
| **Seep · Transient** | a transient seepage run | The saved-frame sequence with a play bar (see [Transient seepage](analysis.md#transient-seepage)). |
| **FEM · Mesh** | Build Mesh | The mesh with its supports, loads and members, and the pore pressure each element is given. |
| **FEM · Solution** | an FEM run | The deformation and shear strain results. |

The other result tabs are named the same way: **LEM · Newmark**, **LEM · Reliability
MC**, and a Parametric study's **Sensitivity**, **Design** and **FS vs Time** tabs,
which belong to the mode the study ran in (**FEM · Sensitivity**, for example).

Switching modes shows that mode's tabs and opens the one you last viewed there, or
its Inputs tab the first time. Results are kept when you switch: switching back
shows them again.

Opening or creating a project clears the result tabs. Editing an input that
invalidates a result removes the now-stale tab, and the Mesh tabs are redrawn with
the change (see [Stale results](editing.md#stale-results-and-the-mesh)).

A model with a second boundary set, for rapid drawdown, has a second pair of seepage
tabs (**Seep · Mesh 2** / **Seep · Solution 2**), so you can compare BC 1 and BC 2
side by side.

---

## The Display dock

The **Display** dock (under the Inputs tree) holds *per-view* plot options that
follow the active tab — what to show, not how to solve. Examples:
coordinate labels and legend columns on the Inputs view; slice numbers, the tension
crack, and seep contours on the LEM · Solution view; the variable to plot, contour levels, and
flow lines/vectors on the Seep · Solution view; the pore pressure on FEM · Mesh;
plot type, deformation controls, and the converged/at-failure field-state switch on
FEM · Solution. Changing an option re-renders the cached result immediately — no
re-solve.

![Display dock](images/interface_display_dock.png)

At the bottom of the dock, the **Styles…** button opens the project-wide
[Styles dialog](editing.md#styles) for per-feature colors, hatches, and line
styles.

The two are kept separate. *Display options*
are per-view and ephemeral — what a plot shows. *Styles* are project-global and
persistent — how a feature looks, its color, hatch, and line style.

---

## The Log pane

Long-running solves stream their engine output to the **Log pane** live — Bishop
iteration counts, search refinement steps, seepage convergence traces, SSRM factor
brackets. A progress bar and a **Cancel** button appear at the right of the status
bar during a run; cancelling aborts cleanly and leaves no partial result tab.

The **pt** box in the pane's title bar sets the pane's font size, and Studio
remembers the size you pick. It starts at 12 pt on macOS and 9 pt on Windows,
where text of the same point size is drawn larger.

![Log pane during a run](images/interface_log_pane.png)
