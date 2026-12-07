---
title: "What's new in XSLOPE"
description: "What's new in XSLOPE 1.1.2, the free slope stability program: groundwater imported from Slide2 and RS2, more of each vendor model, seepage without an exit face, faster rock joints, and the full changelog of every release."
---

# What's New

## XSLOPE 1.1.2

- **Groundwater from Slide2 and RS2.** A model whose pore pressure comes from Slide2's or RS2's
  finite element groundwater analysis, steady or transient, now imports as XSLOPE's own seepage
  model ([Rocscience files](usage/rocscience.md#finite-element-groundwater)). SEEP/W analyses import
  the same way ([GeoStudio files](usage/geostudio.md#seepw-model)).
- **More of each vendor model comes across.** Slide2 brings its supports, loads and rapid drawdown.
  RS2 brings its strength-reduction search and exclusion areas, joints, liners and bolts. SLOPE/W
  brings its piles, unsaturated strength, and the analysis's method and number of slices. An exported GeoStudio
  file now carries the tension cracks, ru, piles and Hoek-Brown strengths it used to drop or
  misstate.
- **Seepage.** A model with no exit face is solved as saturated–unsaturated flow, as the other
  programs solve it ([Seepage](seep/overview.md#confined-and-unconfined-problems)). A specified head
  can be a single point, such as a toe drain. The input template is version 29: each seepage set
  holds up to ten boundaries, each with its own type, and Studio edits them as one list
  ([seep bc sheet](usage/input_template.md#worksheet-seep-bc)). A model can have several exit
  faces, such as a downstream slope and a drain outlet.
- **Faster rock joints.** Strength reduction on a jointed model runs faster, with answers unchanged
  to the last digit ([Rock joints](fem/joints.md#running-a-jointed-model)).
- **Fixes**, among them a search that stopped short of its entry or exit range limit, two loads
  meeting end to end counted twice where they meet, and a geogrid force that jumped as its crossing
  moved from one slice to the next.

Installers for every release are on the [releases page](https://github.com/njones61/xslope/releases). The full
changelog below lists every change.

## Full Changelog

<!-- changelog -->
