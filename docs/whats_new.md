---
title: "What's new in XSLOPE"
description: "What's new in XSLOPE 1.2.0, the free slope stability program: models drawn in Studio, overlay polygons on profile-line models, the assistant on a ChatGPT plan, agentic coding, a finite element pore pressure plot, rewritten tutorials, and the full changelog of every release."
---

# What's New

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
