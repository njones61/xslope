---
title: "What's new in XSLOPE"
description: "What's new in XSLOPE 1.2.2, the free slope stability program: a tension cutoff for limit equilibrium, search results in color, models drawn in Studio, overlay polygons on profile-line models, the assistant on a ChatGPT plan, agentic coding, a finite element pore pressure plot, rewritten tutorials, and the full changelog of every release."
---

# What's New

## XSLOPE 1.2.2

- **Tension cutoff.** The limit equilibrium methods can end each slip surface at a vertical crack just
  deep enough to keep the tension on its slice bases within the soil's tensile strength
  ([Tension Cutoff](lem/overview.md#tension-cutoff)).
- **Search results in color.** The trial surfaces of an automated search can be colored by factor of
  safety ([Visualization of Search Results](lem/search.md#visualization-of-search-results)).
- **Fixes**, among them the inflow of a transient seepage run, which could be far too high while a
  reservoir was rising, and soil nails in Slide2 files, which were skipped on import.

## XSLOPE 1.2.1

- **View tabs by analysis mode.** Each analysis mode in Studio shows only its own view tabs, and the
  mesh tabs appear as soon as a mesh is built ([The view tabs](studio/interface.md#the-view-tabs)).
- **Strain color limits.** The shear strain plot takes your own color scale limits, so one local
  concentration no longer leaves the rest of the slip surface pale
  ([Finite element (FEM)](studio/analysis.md#finite-element-fem)).

## XSLOPE 1.2.0

- **Draw the model in Studio.** The input editors' previews take clicks: add points, drag them, and
  insert one on an edge, with snapping to points, lines and a grid
  ([Editing geometry in the preview](studio/editing.md#editing-geometry-in-the-preview)). Seepage
  boundaries and distributed loads are drawn along the model's outline. Reinforcement, piles and
  joints take two clicks, a line load one, and a starting circle its center and a point it passes
  through. A double-click on an item in the main plot opens its editor
  ([Double-click to edit](studio/editing.md#double-click-to-edit)).
- **Overlay polygons on profile-line models.** Strength reduction zones, mesh refinement regions
  and joint-network regions can be drawn over a model built on profile lines
  ([Profile lines and polygons](studio/editing.md#profile-lines-and-polygons)).
- **The assistant on a ChatGPT plan.** A ChatGPT Plus or Pro plan can pay for the AI assistant in
  place of an API key ([Signing in with ChatGPT](studio/assistant.md#chatgpt-plan)).
- **Agentic coding.** One command, `xslope-skill`, installs the XSLOPE skill for Claude Code or
  Codex ([Agentic Coding](usage/agentic.md)).
- **A pore pressure plot for finite element runs.** The FEM Results view and the Analysis Report
  show the pore pressure each element is given ([Pore pressure](fem/overview.md#pore-pressure)).
- **Tutorials rewritten for Studio.** Each input is entered or drawn in the step that uses it, and
  every page is shorter ([Tutorials](tutorials/index.md)).
- **Fixes**, among them Word reports from the Mac app, which all failed, and SLOPE/W piles saved
  before GeoStudio 2025.2, which imported with no force.

Installers for every release are on the [releases page](https://github.com/njones61/xslope/releases). The full
changelog below lists every change.

## Full Changelog

<!-- changelog -->
