---
title: "What's new in XSLOPE"
description: "What's new in XSLOPE 1.1.1, the free slope stability program: an animated flow trace of steady seepage, reliability and reinforcement updates, more of GeoStudio imported, and the full changelog of every release."
---

# What's New

## XSLOPE 1.1.1

- **Flow trace.** A steady seepage solution can be shown as an animation, with particles streaming
  along the flow, so the paths through a filter or under a cutoff stand out at a glance. In Studio, tick
  [Flow trace](studio/analysis.md#flow-trace) on the seepage Display panel; Save animation writes a GIF. In
  Python, [`animate_flow_trace`](seep/overview.md#results) does the same, and a transient run can be saved
  as a GIF with [`save_transient_animation`](seep/transient.md).
- **Contour lines can be turned off** on a seepage plot, to show filled contours, flow lines, or the flow
  trace on their own.
- **Reliability.** The Taylor series reports the normal reliability index beside the lognormal one, and
  Studio's Monte Carlo tab draws the probability of failure as the run converges. The
  [reliability pages](reliability/index.md) are rewritten with XSLOPE's own examples.
- **Reinforcement past the ground surface** develops bond only from where it enters the ground, in both
  limit equilibrium and the finite element method ([Reinforcement](reinforcement/overview.md)).
- **GeoStudio import** brings in more of SLOPE/W: Hoek-Brown strength curves, anchor shear, and pullout
  per unit area, with surcharges that no longer press on vertical faces
  ([GeoStudio files](usage/geostudio.md)).
- **Fixes**, among them distributed loads counted twice at a vertical step (GitHub #11), a stray (0, 0)
  point in a new profile line in Studio, and a circle that touches the ground only at a vertex.

Installers for every release are on the [releases page](https://github.com/njones61/xslope/releases). The full
changelog below lists every change.

## Full Changelog

<!-- changelog -->
