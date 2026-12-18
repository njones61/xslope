# Copyright 2025 Norman L. Jones
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import warnings

import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Polygon

from . import colormaps as _colormaps  # noqa: F401  (registers the BGYR ramp by name)
from .plot import (adaptive_colorbar_ticks, declared_unit_labels, fill_merged,
                   JOINT_COLOR, JOINT_LINEWIDTH, JOINT_TICK_MAX_LINES)


def _fem_cbar_label(fem_data, base, unit_key):
    """``"<base> (<unit>)"`` when ``fem_data`` declares a unit system and supplies a
    non-empty label for ``unit_key`` (e.g. ``"stress"``, ``"force_per_len"``,
    ``"length"``); the bare ``base`` otherwise.

    Units plan phase 4: labels the FEM stress / force / displacement colorbars where a
    system is declared. Undeclared models get the exact same string as today, so those
    figures stay pixel-identical."""
    labels = declared_unit_labels(fem_data)
    if labels:
        unit = labels.get(unit_key)
        if unit:
            return f"{base} ({unit})"
    return base

#: The deformed grid's color on a JOINTED deformation panel. The joint faces are
#: drawn in the panel's own deformed color over it, so the elements have to give
#: way — light enough to read as context, dark enough to still carry the shape.
_DEFORMED_GRID_UNDER_JOINTS = '0.62'

#: The outside of the deformed mesh, drawn as its own dark line. Without it the
#: only thing carrying the deformed ground surface is the light element grid,
#: and the offset against the dashed undeformed outline — the crest that moved,
#: the face that bulged — is exactly what the panel is read for.
_DEFORMED_BOUNDARY_COLOR = '#22262b'
_DEFORMED_BOUNDARY_PT = 1.4

#: The deformed mesh of a jointed model is filled with a faint tint
#: (:func:`_draw_block_tints`), at ``_BLOCK_TINT_ALPHA`` so the element edges and
#: the field stay readable through the fill. By default (``color_blocks=False``)
#: the tint is one per MATERIAL zone, in the colors the inputs and mesh plots
#: give the zones, and the blocks are read from the joint faces drawn between
#: them. With ``color_blocks=True`` each block takes its own tint from
#: ``_BLOCK_TINTS`` at ``_BLOCK_TINT_ALPHA_BY_BLOCK``, assigned so that two
#: blocks sharing a joint face never take the same one
#: (:func:`_block_tint_indices`); the fourth tint is used only where a block's
#: neighbors already hold the first three.
_BLOCK_TINTS = ('#c8d8ea', '#ecd9c0', '#cfe3c6', '#e3d3e6')
_BLOCK_TINT_ALPHA = 0.22
_BLOCK_TINT_ALPHA_BY_BLOCK = 0.45

# Median rendered element edge (device px) below which two full interleaved grids
# (original + deformed) tangle; below it the original mesh collapses to its domain
# boundary outline so the deformed grid alone carries the deformation.
_DENSE_TANGLE_EDGE_PX = 9.0


#: What a result panel says when it was asked for the at-failure field and there is
#: none to draw — the capture ran away, or did not complete — so the panel is the
#: last converged field instead. Named on the panel because a figure that quietly
#: substitutes one field for another is a figure a reader cannot check.
CAPTURE_FALLBACK_TITLE = "last converged state — at-failure capture not available (runaway)"


def _fallback_clause(solution, title):
    """``title``, naming the state a failure panel is actually drawing.

    Two cases, and a panel drawing a capture that ran to its own ceiling, or that
    the distance fence stopped (see ``xslope.fem._CAPTURE_DISTANCE_FRAC``), gets
    neither: a fenced capture is the at-failure state the panel's own title
    names, taken at a set distance instead of a set iteration count. A capture
    the finite guard STOPPED is the mechanism — the state the section was in a
    few iterations into coming apart — and the clause names the iteration it
    was taken at, so the reader knows the field is a moment and not
    an equilibrium. A panel standing on the converged field because there was no
    capture at all says that instead.

    The clause goes on a SECOND LINE rather than after a dash. A panel title is
    laid out from its own axes' center, so a clause appended inline grows the
    title sideways until it runs over whatever sits beside the panel — the
    neighbouring panel's title in a composite, or its own colorbar's exponent
    label. Wrapping keeps the title inside the panel's width however long the
    clause is, which is what a self-adjusting layout means here.
    """
    if solution.get("_capture_fallback", False):
        return f"{title}\n{CAPTURE_FALLBACK_TITLE}"
    if (solution.get("capture_truncated")
            and solution.get("capture_truncated_kind") != "distance"):
        at = solution.get("capture_truncated_at")
        # Every stop but one is the section running away; the exception is the
        # arithmetic giving out, and it is the only one named differently.
        why = ("not a number"
               if solution.get("capture_truncated_kind") == "non_finite"
               else "runaway")
        if at is not None:
            return f"{title}\ncapture stopped at iteration {at} ({why})"
        return f"{title}\ncapture stopped early"
    return title


#: What a panel drawing the undecided top trial of a run that found no failure
#: says in place of "at Failure": the field is the last trial the search solved,
#: and the search could not decide it.
UNDECIDED_TRIAL_TITLE = "Last trial (undecided)"


def _failure_words(solution, fs_follows=False):
    """The state words a panel title carries for the field it draws: " at
    Failure" for the captured at-failure field, the undecided-trial words for
    the top trial of a run that found no failure (where ``fs_follows`` is False;
    :func:`_fs_title` places them before the factor of safety otherwise), and
    nothing for a converged field."""
    if not solution.get("_at_failure", False):
        return ""
    if solution.get("_undecided", False):
        return "" if fs_follows else f"  {UNDECIDED_TRIAL_TITLE}"
    return " at Failure"


def _fs_title(base, F, fs=None, at_failure=False, lower=False, undecided=False):
    """Result-panel title that keeps the SSRM factor of safety and the rendered
    viscoplastic state unambiguous.

    Normal SSRM panels draw the last-converged field. When ``fs`` is supplied,
    they read "<base> at Last Converged (Scale = Nx)  FS = X.XXX", with the
    state before any scale and the factor of safety once, to three decimals.
    The field's trial factor ``F`` is not printed alongside it. Without ``fs``,
    standalone trial panels retain "F = X.XXX" (or just ``base`` without F).

    ``at_failure`` marks a panel rendering the UNCONVERGED at-failure field (captured
    a margin beyond critical). It leads with the factor of safety and stops there —
    "at Failure" already discloses the field is the unconverged trial state, so a
    parenthetical naming the trial F would only repeat that disclosure as noise.

    ``lower`` marks a run that found no failure, whose ``fs`` is a lower bound:
    every panel then reads "FS ≥ X" (two decimals, cut down), and the panel
    drawing the undecided top trial (``undecided``) reads
    "Last trial (undecided)  FS ≥ X".
    """
    if lower and fs is not None:
        from .fem import ssrm_fs_text
        state = f"  {UNDECIDED_TRIAL_TITLE}" if (at_failure and undecided) else ""
        return f"{base}{state}  {ssrm_fs_text(fs, True)}"
    if at_failure and fs is not None:
        return f"{base}  FS = {fs:.3f}"
    if fs is not None:
        first, newline, rest = base.partition("\n")
        label, scale, suffix = first.partition(" (Scale =")
        first = f"{label} at Last Converged{scale}{suffix}"
        return f"{first}{newline}{rest}  FS = {fs:.3f}"
    if F is None:
        return base
    return f"{base}  F = {F:.3f}"


#: What the viscoplastic maximum shear strain field is called — the name the
#: documentation uses for it, and therefore the one the panel caption, the
#: sentence citing it, the colorbar and the results view's own list all use. It
#: had four: "Maximum shear strain" (which is the name of a DIFFERENT column,
#: the total-strain one), "vp_shear_strain", "VP Max Shear Strain" and "Shear
#: strain".
SHEAR_STRAIN_LABEL = "Viscoplastic shear strain"

#: The pore-pressure view's name -- its colorbar, the FEM results view's plot list
#: and the report's caption (xslope.report.FEM_PANELS) all say it.
PORE_PRESSURE_LABEL = "Pore pressure"

#: The pore-pressure view's default ramp (Norm 978a): every band its own hue, and
#: its blue low end stands apart from the white of dry ground.
PORE_PRESSURE_CMAP = "BGYR"

#: What the same panel is called on a model that has no viscoplastic strain to
#: draw — see :func:`_joint_slip_panel`.
JOINT_SLIP_PANEL_LABEL = "Joint slip"


def _vector_cbar_label(disp_elastic):
    """The displacement-vector colorbar's label, naming the field it colors: the
    viscoplastic magnitude where the elastic part is known and can be taken out,
    the total magnitude otherwise. It read "VP Displacement Magnitude" either
    way."""
    return ("Viscoplastic displacement magnitude, |u|" if disp_elastic is not None
            else "Displacement magnitude, |u|")


#: The most of the section's larger dimension any point of the deformed mesh may
#: be drawn to have moved. An exaggeration past this stops being the slope: the
#: shape says more about the multiplier than about the mechanism. Chosen by
#: rendering (4%: at the height rule alone a wide section's crest swung far
#: enough to read as a different slope).
_DEFORM_MAX_FRACTION = 0.04

#: Below this fraction of the section, a displacement field is residue rather
#: than mechanism and the panel draws the mesh undeformed, saying so, rather than
#: exaggerating noise. See :func:`deformation_below_resolution` for the
#: measurements the number sits between.
_DEFORM_NEGLIGIBLE_FRACTION = 1e-8


def format_deform_scale(scale):
    """The multiplier as the plot title and the report print it: whole numbers
    from 10 up, one decimal from 1 to 10, two significant digits below 1."""
    scale = float(scale)
    if round(scale, 1) >= 10:
        return f"{scale:.0f}"
    if scale >= 1:
        return f"{scale:.1f}"
    return f"{scale:.2g}"


def deformation_scale(fem_data, field, deform_percent=15):
    """The exaggeration the deformed-mesh panel is drawn at.

    The displacements a slope settles under gravity are invisible at true scale,
    so the deformed grid is drawn at a multiplier chosen to make the largest one
    ``deform_percent`` of the mesh height. That multiplier is a fact about the
    figure a reader needs — a shape drawn at 54x is not the shape of the slope —
    and it is derived HERE so the number the report prints and the number the
    figure is drawn at cannot be two numbers.

    ``field`` is the solve_fem field the panel renders (the at-failure snapshot
    where one is being drawn), and the scale is measured on its viscoplastic
    displacement where the elastic part is known, matching plot_deformed_mesh.

    The multiplier is not floored at 1: a field that has already moved further
    than ``deform_percent`` of the mesh height (an at-failure field) gets a
    multiplier below 1, so the percentage still sets the drawn size.
    """
    nodes = fem_data["nodes"]
    max_disp = float(np.max(displacement_magnitude(fem_data, field)))
    mesh_height = np.max(nodes[:, 1]) - np.min(nodes[:, 1])
    if max_disp <= 1e-30 or deformation_below_resolution(fem_data, field):
        return 1.0
    # Two bounds, and the smaller wins. The first makes the largest displacement
    # `deform_percent` of the mesh HEIGHT, which is what a reader needs to see a
    # settlement at all. The second is a ceiling on the whole picture: no point
    # of the mesh moves further than _DEFORM_MAX_FRACTION of the section's larger
    # dimension, so a wide section cannot be pulled apart by a rule written for a
    # tall one, and a mechanism of a few microns cannot be exaggerated into a
    # shape that is no longer the slope.
    extent = _section_extent(fem_data)
    return min(mesh_height * deform_percent / 100,
               extent * _DEFORM_MAX_FRACTION) / max_disp


def _section_extent(fem_data):
    """The section's larger dimension — what "how far did it move" is read
    against."""
    nodes = np.asarray(fem_data["nodes"], dtype=float)
    return max(float(np.ptp(nodes[:, 0])), float(np.ptp(nodes[:, 1]))) or 1.0


def deformation_below_resolution(fem_data, field):
    """True where this field's displacement is too small to draw as a shape.

    An exaggeration is a multiplier on a measurement, and below some measurement
    there is nothing to multiply: what is left is the solver's own residue, and
    scaling it to a readable size draws a picture of the residue. The 234-trace
    block is the case — nothing yielded in it, its viscoplastic displacement is
    a hundredth of the smallest real mechanism measured on these models, and at
    the height rule it was drawn at twenty million times, which is what the owner
    could make nothing of.

    The threshold is a fraction of the section, so it means the same on a 10 m
    block and a 100 m slope, and it was chosen against measurements rather than
    picked: RJ-18's three sliding slabs sit at 5.9e-7 of the section and the 60
    degree toppling set at 8.8e-7, both real — their viscoplastic displacement
    equals the joint slip the solve measured — while the block network sits at
    7.4e-9. The line goes between them, not through them.
    """
    return (float(np.max(displacement_magnitude(fem_data, field)))
            <= _DEFORM_NEGLIGIBLE_FRACTION * _section_extent(fem_data))


def displacement_magnitude(fem_data, field):
    """Nodal viscoplastic displacement magnitudes for one solve_fem field.

    The quantity the displacement-vector panel draws an arrow of, and the one the
    deformed grid is scaled by — read here once so a caller pinning two panels to
    a shared scale measures what those panels measure.
    """
    nodes = fem_data["nodes"]
    disp = (field or {}).get("displacements", np.zeros(2 * len(nodes)))
    disp_elastic = (field or {}).get("displacements_elastic", None)
    if disp_elastic is not None:
        disp = disp - disp_elastic
    u_arr, v_arr = _extract_uv(disp, fem_data)
    return np.sqrt(u_arr ** 2 + v_arr ** 2)


def shear_strain_field(fem_data, field):
    """The per-element array the viscoplastic shear strain panel contours, with
    the same fallback that panel makes — total shear strain where a solution
    carries no viscoplastic one. ``None`` where neither is there."""
    values = (field or {}).get("vp_shear_strain", None)
    if values is not None:
        return np.asarray(values, dtype=float)
    strains = (field or {}).get("strains", None)
    if strains is not None and np.asarray(strains).shape[1:] and \
            np.asarray(strains).shape[1] >= 4:
        return np.asarray(strains, dtype=float)[:, 3]
    return None


def shared_panel_scales(fem_data, fields, deform_percent=15):
    """One color range, one exaggeration and one arrow scale for a set of fields.

    A section drawn at two states — the mechanism at failure and the last
    converged trial — is two pictures of ONE run, and each auto-scaled to its own
    field is two pictures of two. Held together, a strain color means the same
    strain in both, the deformed grids are exaggerated by the same multiplier, and
    an arrow of a given length means the same displacement: the difference
    between the pictures is then the difference between the states. This is the
    rule the paired seepage sets are drawn under, applied to the field states.

    Returns ``{"vmin", "vmax", "deform_scale", "vector_max"}``, each ``None``
    where the set gives nothing to hold: a variable one field does not carry, or
    one flat across the set, leaves the panels that draw it to scale themselves,
    which is what a run drawn at one state wants.

    The exaggeration is the SMALLER of the two the fields ask for — drawn at the
    larger, the field that moved further would leave the section.
    """
    fields = [f for f in (fields or []) if f]
    out = {"vmin": None, "vmax": None, "deform_scale": None, "vector_max": None}
    if len(fields) < 2:
        return out

    lo, hi = [], []
    for field in fields:
        values = shear_strain_field(fem_data, field)
        if values is None:
            lo, hi = [], []
            break
        nodal = _nodal_average(fem_data, values)
        finite = nodal[np.isfinite(nodal)]
        if not finite.size:
            lo, hi = [], []
            break
        lo.append(float(finite.min()))
        hi.append(float(finite.max()))
    if lo and max(hi) > min(lo):
        out["vmin"], out["vmax"] = min(lo), max(hi)

    scales = [deformation_scale(fem_data, field, deform_percent)
              for field in fields]
    if scales:
        out["deform_scale"] = min(scales)

    peaks = [float(displacement_magnitude(fem_data, field).max())
             for field in fields]
    if peaks and max(peaks) > 0:
        out["vector_max"] = max(peaks)
    return out


def _place_deform_legend(ax, show_legend=True):
    """Draw the deformed-mesh legend (Original / Deformed, plus any reinforcement
    entries) INSIDE the deformation axes, in the empty corner above the slope
    profile. A compact semi-opaque frame keeps it legible over the mesh while
    consuming zero layout height — replacing the old full-width legend band that
    ate a strip between panels."""
    if not show_legend:
        return
    handles, labels = ax.get_legend_handles_labels()
    if not handles:
        return
    leg = ax.legend(handles, labels, loc='upper right', fontsize=9, frameon=True,
                    framealpha=0.9, borderpad=0.4, handlelength=1.6, labelspacing=0.3)
    # The plotted grids may be sub-point hairlines on a dense mesh; give the legend
    # swatches a fixed readable weight so Original/Deformed stay identifiable.
    for lh in getattr(leg, "legend_handles", getattr(leg, "legendHandles", [])):
        try:
            lh.set_linewidth(2.0)
        except Exception:
            pass


#: The word under the pore pressure color bar's low-end triangle (1139a).
DRY_LABEL = "Dry"


def _label_dry_end(cbar):
    """Name the pore pressure color bar's low-end triangle, just under its point:
    the triangle carries the color of every value at or below zero, the dry
    ground drawn white, and nothing else on the plot says so (1139a)."""
    from matplotlib.transforms import offset_copy
    if cbar.extend not in ("min", "both"):
        return None
    frac = cbar.extendfrac if isinstance(cbar.extendfrac, (int, float)) else 0.05
    cax = cbar.ax
    text = cax.text(0.5, -frac, DRY_LABEL,
                    transform=offset_copy(cax.transAxes, fig=cax.figure, y=-2,
                                          units="points"),
                    ha="center", va="top", clip_on=False,
                    fontsize=plt.rcParams["ytick.labelsize"])
    text.set_gid("PORE_PRESSURE_DRY")
    return text


def _place_stacked_cbars(fig, ax, specs):
    """Stack full-height colorbars to the right of ``ax`` via make_axes_locatable —
    innermost first — each in its own appended slot so their ticks and rotated labels
    never collide (the bug when a field colorbar and a reinforcement-force colorbar
    shared one slot). ``specs`` is a list of (mappable, label); a None mappable
    reserves an invisible slot of the same width (used to keep sibling panels
    x-aligned). The first slot hugs the axes; later ones get a wide pad to clear the
    previous bar's tick+axis labels. Returns the list of Colorbar objects (None where
    a slot was reserved but empty). Self-adjusting — no overlap at any figure aspect."""
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    div = make_axes_locatable(ax)
    cbars = []
    for k, (mappable, label) in enumerate(specs):
        pad = 0.15 if k == 0 else 0.75
        cax = div.append_axes("right", size="3%", pad=pad)
        if mappable is None:
            cax.set_axis_off()
            cbars.append(None)
            continue
        cb = fig.colorbar(mappable, cax=cax)
        cb.set_label(label, rotation=270, labelpad=15)
        if getattr(mappable, "get_gid", lambda: None)() == "PORE_PRESSURE_CONTOURS":
            _label_dry_end(cb)
        cbars.append(cb)
    return cbars


def _refit_panel_heights(fig, axes, tol=0.02, passes=4):
    """Shrink the figure by the height its equal-aspect panels leave unused.

    The stacked-panel height is first computed from an ESTIMATE of the axes width
    — the figure width less a structural allowance for margins and one colorbar
    slot. The number of slots is not fixed: a shear-strain panel carries the field
    bar alone, or the field bar plus a joint-slip bar plus a reinforcement-force
    bar, and every sibling panel reserves the same width so the stack stays
    x-aligned. Three slots leave the panels narrower than the estimate, so each
    equal-aspect panel shrinks inside its grid row and the row's spare height
    opens as a gap between panels. ``tight_layout`` cannot see that shrink: it
    lays out the nominal boxes, and the aspect is applied afterwards, at draw
    time.

    So measure it. Draw, compare each panel's nominal row box against the box it
    was actually drawn in, and take the difference off the figure height. Nothing
    here is assumed about how many colorbars there are or how wide they turn out
    to be; the loop settles as soon as every row is the height its own panel
    needs.
    """
    for _ in range(passes):
        fig.tight_layout()
        fig.canvas.draw()
        dpi = fig.get_dpi()
        slack = 0.0
        for ax in axes:
            spec = ax.get_subplotspec()
            if spec is None:
                continue
            cell_h = spec.get_position(fig).height * fig.get_figheight()
            drawn_h = ax.get_window_extent().height / dpi
            slack += max(0.0, cell_h - drawn_h)
        if slack <= tol:
            break
        fig.set_figheight(float(np.clip(fig.get_figheight() - slack, 3.0, 60.0)))
    fig.tight_layout()


def _extract_uv(disp, fem_data):
    """Extract per-node u,v displacements from a mixed-DOF displacement vector."""
    dof_offset = fem_data.get("dof_offset", None)
    if dof_offset is not None:
        n_nodes = len(fem_data["nodes"])
        u = np.array([disp[dof_offset[i]] for i in range(n_nodes)])
        v = np.array([disp[dof_offset[i] + 1] for i in range(n_nodes)])
    else:
        u = disp[0::2]
        v = disp[1::2]
    return u, v


def plot_fem_data(fem_data, figsize=(12, 7), show_nodes=False, show_bc=True,
                  label_elements=False, label_nodes=False, alpha=0.6, bc_symbol_size=0.03, save_png=False, save_dxf=False, dpi=300, legend_ncol="auto", legend_frame=False, show_title=True, show_legend=True, fig=None, style=None,
                  pore_pressure=False, pp_colormap=None, pp_interval=None,
                  show_water_table=True, note=None):
    """
    Plots a FEM mesh colored by material zone with boundary conditions displayed.

    With ``pore_pressure``, the elements are filled with the pore pressure each one
    is given (:func:`plot_pore_pressure`) in place of the material colors, and a
    color bar replaces the materials in the legend; the material boundaries, the
    supports, the loads and the 1D elements are drawn as before. ``pp_colormap``
    and ``pp_interval`` (a contour interval in the model's pressure units; None
    for twenty levels) shape the contours, and ``show_water_table`` draws the
    piezometric line or the seepage solution's phreatic surface. ``note`` is
    added to the title as a second line.

    Args:
        fem_data: Dictionary containing FEM data from build_fem_data
        figsize: Figure size
        show_nodes: If True, plot node points
        show_bc: If True, plot boundary condition symbols
        label_elements: If True, label each element with its number at its centroid
        label_nodes: If True, label each node with its number just above and to the right
        alpha: Transparency for element faces
        bc_symbol_size: Size factor for boundary condition symbols (as fraction of mesh size)
    """
    from matplotlib.collections import PatchCollection

    # Extract data from fem_data
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_materials = fem_data["element_materials"]
    element_types = fem_data.get("element_types", None)
    bc_type = fem_data["bc_type"]
    bc_values = fem_data["bc_values"]

    own_fig = fig is None
    if own_fig:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig.clear()
        ax = fig.add_subplot(111)
    materials = np.unique(element_materials)

    # Material colors (style overrides → palette default). Mesh material IDs are
    # 1-based (gmsh); the style sheet / inputs key by 0-based mat_id, so map mat-1
    # — this also aligns the zone colors with the Inputs view.
    from .style import resolve_style, material_style
    _st = resolve_style(style)
    mat_to_color = {mat: material_style(_st, int(mat) - 1)["color"] for mat in materials}

    # If element_types is not provided, assume all triangles (backward compatibility)
    if element_types is None:
        element_types = np.full(len(elements), 3)

    # Batch polygons and edge lines by material for efficient rendering
    # Key: material -> list of polygon vertex arrays
    mat_fill_polys = {mat: [] for mat in materials}
    edge_segments = []  # for outer boundaries of quadratic elements

    for idx, element_nodes in enumerate(elements):
        element_type = element_types[idx]
        mat = element_materials[idx]

        if element_type == 3:  # Linear triangle
            mat_fill_polys[mat].append(nodes[element_nodes[:3]])

        elif element_type == 6:  # Quadratic triangle - subdivide into 4 sub-triangles
            n0, n1, n2 = nodes[element_nodes[0]], nodes[element_nodes[1]], nodes[element_nodes[2]]
            n3, n4, n5 = nodes[element_nodes[3]], nodes[element_nodes[4]], nodes[element_nodes[5]]
            mat_fill_polys[mat].extend([
                np.array([n0, n3, n5]),
                np.array([n3, n1, n4]),
                np.array([n5, n4, n2]),
                np.array([n3, n4, n5]),
            ])
            # Outer boundary edges
            edge_segments.extend([[n0, n1], [n1, n2], [n2, n0]])

        elif element_type == 4:  # Linear quadrilateral
            mat_fill_polys[mat].append(nodes[element_nodes[:4]])

        elif element_type == 8:  # Quadratic quadrilateral - subdivide into 4 sub-quads
            n0, n1, n2, n3 = nodes[element_nodes[0]], nodes[element_nodes[1]], nodes[element_nodes[2]], nodes[element_nodes[3]]
            n4, n5, n6, n7 = nodes[element_nodes[4]], nodes[element_nodes[5]], nodes[element_nodes[6]], nodes[element_nodes[7]]
            center = np.array([(n0[0]+n1[0]+n2[0]+n3[0]+n4[0]+n5[0]+n6[0]+n7[0]) / 8,
                               (n0[1]+n1[1]+n2[1]+n3[1]+n4[1]+n5[1]+n6[1]+n7[1]) / 8])
            mat_fill_polys[mat].extend([
                np.array([n0, n4, center, n7]),
                np.array([n4, n1, n5, center]),
                np.array([center, n5, n2, n6]),
                np.array([n7, center, n6, n3]),
            ])
            edge_segments.extend([[n0, n1], [n1, n2], [n2, n3], [n3, n0]])

        elif element_type == 9:  # 9-node quadrilateral
            n0, n1, n2, n3 = nodes[element_nodes[0]], nodes[element_nodes[1]], nodes[element_nodes[2]], nodes[element_nodes[3]]
            n4, n5, n6, n7 = nodes[element_nodes[4]], nodes[element_nodes[5]], nodes[element_nodes[6]], nodes[element_nodes[7]]
            center = nodes[element_nodes[8]]
            mat_fill_polys[mat].extend([
                np.array([n0, n4, center, n7]),
                np.array([n4, n1, n5, center]),
                np.array([center, n5, n2, n6]),
                np.array([n7, center, n6, n3]),
            ])
            edge_segments.extend([[n0, n1], [n1, n2], [n2, n3], [n3, n0]])

    # Render filled polygons as batched PatchCollections (one per material)
    # The materials that end up with a fill on the axes — the legend is keyed off
    # this list rather than off the material column, so a zone whose elements are
    # of a shape this function does not fill gets no swatch.
    filled_materials = []
    pp_mappable = None
    if pore_pressure:
        pp_mappable = plot_pore_pressure(ax, fem_data, show_mesh=True,
                                         show_water_table=show_water_table,
                                         colormap=pp_colormap or PORE_PRESSURE_CMAP,
                                         interval=pp_interval, draw_cbar=False)
        mat_fill_polys = {mat: [] for mat in materials}   # no material fills
        edge_segments = []
    for mat in materials:
        polys = mat_fill_polys[mat]
        if not polys:
            continue
        filled_materials.append(mat)
        has_edge = any(element_types[i] in (3, 4) for i, m in enumerate(element_materials) if m == mat)
        has_no_edge = any(element_types[i] in (6, 8, 9) for i, m in enumerate(element_materials) if m == mat)
        color = mat_to_color[mat]

        if has_edge and not has_no_edge:
            # All linear elements — draw with edges
            patch_list = [Polygon(p) for p in polys]
            pc = PatchCollection(patch_list, facecolor=color, edgecolor='k', linewidth=0.5, alpha=alpha, gid='MESH_FILL')
            ax.add_collection(pc)
        elif has_no_edge and not has_edge:
            # All quadratic sub-polys — no edges on fills, so merge them: cell-by-
            # cell fills leave hairlines inside every element (plot.fill_merged).
            fill_merged(ax, polys, facecolor=color, alpha=alpha, gid='MESH_FILL')
        else:
            # Mixed — separate linear (with edges) and quadratic sub-polys (no edges)
            linear_polys = []
            sub_polys = []
            sub_idx = 0
            for i in range(len(elements)):
                if element_materials[i] != mat:
                    continue
                et = element_types[i]
                if et == 3:
                    linear_polys.append(polys[sub_idx]); sub_idx += 1
                elif et == 4:
                    linear_polys.append(polys[sub_idx]); sub_idx += 1
                elif et == 6:
                    sub_polys.extend(polys[sub_idx:sub_idx+4]); sub_idx += 4
                elif et in (8, 9):
                    sub_polys.extend(polys[sub_idx:sub_idx+4]); sub_idx += 4
            if linear_polys:
                pc = PatchCollection([Polygon(p) for p in linear_polys], facecolor=color, edgecolor='k', linewidth=0.5, alpha=alpha, gid='MESH_FILL')
                ax.add_collection(pc)
            if sub_polys:
                fill_merged(ax, sub_polys, facecolor=color, alpha=alpha, gid='MESH_FILL')

    # Render outer boundary edges of quadratic elements as a single LineCollection
    if edge_segments:
        lc = LineCollection(edge_segments, colors='k', linewidths=0.5, gid='MESH')
        ax.add_collection(lc)

    # Label element numbers at centroids if requested
    if label_elements:
        for idx, element_nodes in enumerate(elements):
            element_type = element_types[idx]
            if element_type == 3:
                element_coords = nodes[element_nodes[:3]]
            elif element_type == 4:
                element_coords = nodes[element_nodes[:4]]
            elif element_type == 6:
                element_coords = nodes[element_nodes[:6]]
            elif element_type == 8:
                element_coords = nodes[element_nodes[:8]]
            else:
                element_coords = nodes[element_nodes[:9]]
            centroid = np.mean(element_coords, axis=0)
            ax.text(centroid[0], centroid[1], str(idx+1),
                    ha='center', va='center', fontsize=6, color='black', alpha=0.4,
                    zorder=10)

    if show_nodes:
        ax.plot(nodes[:, 0], nodes[:, 1], 'k.', markersize=2, gid='MESH_NODES')

    # Label node numbers if requested
    if label_nodes:
        for i, (x, y) in enumerate(nodes):
            ax.text(x + 0.5, y + 0.5, str(i+1), fontsize=6, color='blue', alpha=0.7,
                    ha='left', va='bottom', zorder=11)

    # Get material names if available
    material_names = fem_data.get("material_names", [])

    legend_handles = []
    for mat in filled_materials:
        if material_names and mat <= len(material_names):
            label = material_names[mat - 1]
        else:
            label = f"Material {mat}"
        legend_handles.append(
            patches.Patch(facecolor=mat_to_color[mat], alpha=alpha,
                          edgecolor="none", label=label)
        )

    # Plot 1D elements (reinforcement truss + pile beam + joint trace) using
    # LineCollection. A bar-less joint line — a row of the joints sheet — has 1D
    # elements of its own but no member between its faces, so it is drawn as the
    # joint it is rather than counted as reinforcement. The split itself cannot
    # show on a mesh plot (the node copies stand at one point), so this trace is
    # the only thing that tells a jointed line from a line the mesh is not split
    # along, which is what docs/fem/joints.md says a mesh plot does.
    elements_1d = fem_data.get("elements_1d", np.array([]).reshape(0, 3))
    pile_elem_mask = fem_data.get("pile_elem_mask", np.zeros(len(elements_1d), dtype=bool))
    barless_mask = _barless_mask(fem_data, len(elements_1d))
    n_reinf_plotted = 0
    n_pile_plotted = 0
    n_joint_plotted = 0
    # A reinforcement line whose Joint column reads yes is split along like a
    # joint line, and carries two interface elements per span (soil above
    # against the bar, bar against soil below). Its bars are drawn in the
    # reinforcement style with the joint ticks the inputs plot gives a jointed
    # sheet, so the mesh plot tells a jointed sheet from a bonded one; and the
    # title's joint count is the interface-element count the mesh dialog
    # reports, which includes them, not just the bar-less joint lines.
    jd = fem_data.get("joint_data") or {}
    jointed_line_ids = set(int(v) for v in (jd.get("jointed_lines") or []))
    line_of_1d = np.asarray(fem_data.get("element_materials_1d",
                                         np.zeros(len(elements_1d))), dtype=int)
    n_joint_total = int(jd.get("n", 0) or 0)
    jointed_reinf_segs = []
    if len(elements_1d) > 0:
        reinf_segs = []
        pile_segs = []
        joint_segs = []
        for elem_idx in range(len(elements_1d)):
            elem_nodes_1d = elements_1d[elem_idx]
            seg = [nodes[elem_nodes_1d[0]], nodes[elem_nodes_1d[1]]]
            if barless_mask[elem_idx]:
                joint_segs.append(seg)
                n_joint_plotted += 1
            elif pile_elem_mask[elem_idx]:
                pile_segs.append(seg)
                n_pile_plotted += 1
            else:
                reinf_segs.append(seg)
                n_reinf_plotted += 1
                if (elem_idx < len(line_of_1d)
                        and int(line_of_1d[elem_idx]) in jointed_line_ids):
                    jointed_reinf_segs.append(seg)
        if reinf_segs:
            lc = LineCollection(reinf_segs, colors='red', linewidths=2.5, zorder=5, gid='REINFORCEMENT')
            ax.add_collection(lc)
            legend_handles.append(
                plt.Line2D([0], [0], color='red', lw=2.5, label=f'Reinforcement ({n_reinf_plotted} elements)')
            )
        if jointed_reinf_segs:
            from .plot import draw_joint_ticks
            span = float(np.ptp(nodes[:, 0])) if len(nodes) else 1.0
            for seg in jointed_reinf_segs:
                draw_joint_ticks(ax, [seg[0][0], seg[1][0]], [seg[0][1], seg[1][1]],
                                 span, 'red', alpha=0.9, zorder=5)
            n_sheet_joint = n_joint_total - n_joint_plotted
            legend_handles.append(
                plt.Line2D([0], [0], color='red', lw=2.5, marker='|', markersize=7,
                           markeredgewidth=1.0,
                           label=f'Jointed reinforcement ({n_sheet_joint} joint elements)')
            )
        if pile_segs:
            lc = LineCollection(pile_segs, colors='green', linewidths=3.5, zorder=5, gid='PILES')
            ax.add_collection(lc)
            legend_handles.append(
                plt.Line2D([0], [0], color='green', lw=3.5, label=f'Pile ({n_pile_plotted} elements)')
            )
        if joint_segs:
            lc = LineCollection(joint_segs, colors=JOINT_COLOR,
                                linewidths=JOINT_LINEWIDTH, zorder=5, gid='JOINTS')
            ax.add_collection(lc)
            legend_handles.append(
                plt.Line2D([0], [0], color=JOINT_COLOR, lw=JOINT_LINEWIDTH,
                           label=f'Joint ({n_joint_plotted} elements)')
            )

    # Plot boundary conditions
    if show_bc:
        saved_roller_x = fem_data.get("roller_x_nodes", set())
        _plot_boundary_conditions(ax, nodes, bc_type, bc_values, legend_handles, bc_symbol_size, saved_roller_x)

    from .plot import _legend_below
    # Adjust plot limits to accommodate force arrows
    x_min, x_max = nodes[:, 0].min(), nodes[:, 0].max()
    y_min, y_max = nodes[:, 1].min(), nodes[:, 1].max()
    
    # Add extra space for force arrows if they exist
    force_nodes = np.where(bc_type == 4)[0]
    if len(force_nodes) > 0:
        # Find the extent of force arrows
        mesh_size = min(x_max - x_min, y_max - y_min)
        symbol_size = mesh_size * bc_symbol_size
        
        # Add padding for force arrows (they extend outward from nodes)
        y_padding = symbol_size * 4  # Extra space above for upward arrows
        x_padding = (x_max - x_min) * 0.05  # Standard padding
        y_padding_bottom = (y_max - y_min) * 0.05
    else:
        # Standard padding
        x_padding = (x_max - x_min) * 0.05
        y_padding = (y_max - y_min) * 0.05
        y_padding_bottom = y_padding
    
    ax.set_xlim(x_min - x_padding, x_max + x_padding)
    ax.set_ylim(y_min - y_padding_bottom, y_max + y_padding)
    # Box-adjust (the default) keeps the requested x/y limits and shrinks the axes
    # box to a snug wide strip — matching plot_seep_data and the FEM result plots.
    # (adjustable="datalim" would instead expand the data range to fill the axes,
    # which overrides the limits set above and makes matplotlib log a "Ignoring
    # fixed limits…" warning on every redraw.)
    ax.set_aspect("equal")
    
    # Count element types for title
    num_tri = np.sum((element_types == 3) | (element_types == 6))
    num_quad = np.sum((element_types == 4) | (element_types == 8) | (element_types == 9))
    num_1d = len(elements_1d)
    parts = []
    if num_tri > 0:
        parts.append(f"{num_tri} triangles")
    if num_quad > 0:
        parts.append(f"{num_quad} quads")
    if n_reinf_plotted > 0:
        parts.append(f"{n_reinf_plotted} reinforcement")
    if n_pile_plotted > 0:
        parts.append(f"{n_pile_plotted} pile")
    if max(n_joint_total, n_joint_plotted) > 0:
        parts.append(f"{max(n_joint_total, n_joint_plotted)} joint")
    title = (f"FEM Mesh with Pore Pressure ({', '.join(parts)})" if pore_pressure
             else f"FEM Mesh with Material Zones ({', '.join(parts)})")
    if note:
        title += "\n" + note
    
    if show_title:
        ax.set_title(title)
    # The pore pressure's color bar beside the plot, as tall as the plot (the
    # solution view's placement), rather than the figure's height.
    pp_cbars = (_place_stacked_cbars(
        fig, ax, [(pp_mappable, _fem_cbar_label(fem_data, PORE_PRESSURE_LABEL,
                                                "stress"))])
        if pp_mappable is not None else [])
    fig.tight_layout()
    for cb in pp_cbars:
        adaptive_colorbar_ticks(fig, cb)
    # Combined legend below the plot, after tight_layout so its reserved bottom
    # margin (for multi-row legends) isn't clobbered.
    _legend_below(ax, fig, handles=legend_handles,
                  legend_ncol=legend_ncol, frameon=legend_frame, show_legend=show_legend)

    base_name = 'plot_' + title.lower().replace(' ', '_').replace(':', '').replace(',', '').replace('(', '').replace(')', '')
    if save_png:
        fig.savefig(base_name + '.png', dpi=dpi, bbox_inches='tight')
    if save_dxf:
        from .cad import axes_to_dxf
        axes_to_dxf(ax, base_name + '.dxf')

    if own_fig:
        plt.show()
    return fig


def _plot_boundary_conditions(ax, nodes, bc_type, bc_values, legend_handles, bc_symbol_size=0.03, saved_roller_x=None):
    """
    Plot boundary condition symbols on the mesh.

    BC types, as build_fem_data assigns them:
    0 = free (do nothing)
    1 = fixed, u = v = 0 (small triangle below node)
    2 = x roller, u = 0 and v free (small circle + line, left/right sides)
    3 = y roller — never assigned: the side restraint is 'rollers' (code 2) or
        'fixed' (code 1), and no other step writes a 3
    4 = specified force (vector arrow)

    The legend says what each symbol HOLDS, in words, not the code behind it: a
    reader of the mesh figure is being told which displacements the solution was
    found under, and 'bc_type=3' beside a symbol drawn on the code-2 nodes told
    them the wrong axis in the code's own vocabulary.
    """
    from matplotlib.collections import PatchCollection

    # Get mesh bounds for symbol sizing
    x_min, x_max = nodes[:, 0].min(), nodes[:, 0].max()
    y_min, y_max = nodes[:, 1].min(), nodes[:, 1].max()
    mesh_size = min(x_max - x_min, y_max - y_min)
    symbol_size = mesh_size * bc_symbol_size

    # Fixed boundary conditions (type 1) - triangle below node
    fixed_nodes = np.where(bc_type == 1)[0]
    if len(fixed_nodes) > 0:
        triangle_height = symbol_size
        triangle_width = symbol_size * 0.8
        tri_patches = []
        for node_idx in fixed_nodes:
            x, y = nodes[node_idx]
            tri_patches.append(patches.Polygon([
                [x - triangle_width/2, y - triangle_height],
                [x + triangle_width/2, y - triangle_height],
                [x, y]
            ], closed=True))
        pc = PatchCollection(tri_patches, facecolor='none', edgecolor='red', linewidth=1.5,
                             gid='FIXED_BC')
        ax.add_collection(pc)

        legend_handles.append(
            plt.Line2D([0], [0], marker='^', color='red', linestyle='None',
                      markersize=8, label='Fixed')
        )

    # X-roller boundary conditions (type 2) - circle + line on left/right sides
    x_roller_nodes = np.where(bc_type == 2)[0]
    if saved_roller_x:
        x_roller_nodes = np.unique(np.concatenate([x_roller_nodes, np.array(sorted(saved_roller_x), dtype=int)]))
    if len(x_roller_nodes) > 0:
        circle_radius = symbol_size * 0.4
        line_length = symbol_size
        x_mid = (x_min + x_max) / 2
        circle_patches = []
        roller_line_segs = []
        for node_idx in x_roller_nodes:
            x, y = nodes[node_idx]
            is_left_side = x < x_mid
            if is_left_side:
                cx = x - circle_radius
                lx = cx - circle_radius
            else:
                cx = x + circle_radius
                lx = cx + circle_radius
            circle_patches.append(patches.Circle((cx, y), circle_radius))
            roller_line_segs.append([[lx, y - line_length/2], [lx, y + line_length/2]])

        pc = PatchCollection(circle_patches, facecolor='none', edgecolor='blue', linewidth=1,
                             gid='ROLLER_BC')
        ax.add_collection(pc)
        lc = LineCollection(roller_line_segs, colors='blue', linewidths=1, gid='ROLLER_BC')
        ax.add_collection(lc)

        legend_handles.append(
            plt.Line2D([0], [0], marker='o', color='blue', linestyle='None',
                      markersize=6, markerfacecolor='none', markeredgewidth=1,
                      label='Roller, free vertically')
        )

    # Specified force boundary conditions (type 4) - vector arrows
    force_nodes = np.where(bc_type == 4)[0]
    if len(force_nodes) > 0:
        force_magnitudes = np.array([np.sqrt(bc_values[ni][0]**2 + bc_values[ni][1]**2) for ni in force_nodes])
        max_force = force_magnitudes.max() if len(force_magnitudes) > 0 else 0
        if max_force > 0:
            scale = symbol_size * 3 / max_force
            gap = symbol_size * 0.5
            arrow_segs = []
            tip_xs, tip_ys = [], []

            for node_idx in force_nodes:
                x, y = nodes[node_idx]
                fx, fy = bc_values[node_idx]
                scaled_fx = fx * scale
                scaled_fy = fy * scale
                mag = np.sqrt(scaled_fx**2 + scaled_fy**2)
                if mag == 0:
                    continue
                ux, uy = scaled_fx / mag, scaled_fy / mag
                tail_x = x - scaled_fx
                tail_y = y - scaled_fy
                tip_x = x - ux * gap
                tip_y = y - uy * gap
                arrow_segs.append([[tail_x, tail_y], [tip_x, tip_y]])
                tip_xs.append(tip_x)
                tip_ys.append(tip_y)

            if arrow_segs:
                lc = LineCollection(arrow_segs, colors='green', linewidths=1.2,
                                    gid='APPLIED_FORCE')
                ax.add_collection(lc)
                ax.plot(tip_xs, tip_ys, marker='v', color='green', markersize=3, linestyle='None',
                        gid='APPLIED_FORCE')

                # The key goes with the arrows, not with the nodes: a node can be
                # marked as loaded and carry a force of zero, and every arrow of
                # zero length is skipped above. Keyed from the node list, such a
                # model promised a green arrow the figure never drew.
                legend_handles.append(
                    plt.Line2D([0], [0], marker=r'$\rightarrow$', color='green', linestyle='None',
                              markersize=12, label='Applied force')
                )

def plot_fem_results(fem_data, solution, plot_type=['deformation', 'shear_strain', 'displace_vector'],
                    deform_percent=15, show_mesh=True, show_reinforcement=True, figsize=(12, 8), label_elements=False,
                    block_grid=None, joint_linewidth=None, color_blocks=False,
                    plot_nodes=False, plot_elements=False, plot_boundary=True, displacement_tolerance=0.5,
                    scale_vectors=True, cmap=None, cbar_shrink=None, save_png=False, save_dxf=False, dpi=300, legend_ncol="auto", legend_frame=False, show_title=True, show_legend=True, fig=None,
                    mesh_on_fields=False, fs=None, failure_solution=None,
                    show_original='outline', deformed_color='k', deform_scale=None,
                    field_state=None, strain_state=None, color_by_magnitude=False, vector_cmap='viridis',
                    vmin=None, vmax=None, vector_max=None, show_joints=None,
                    ssrm_record=None, fs_is_lower_bound=None,
                    material_boundaries=False):
    """
    Plot FEM results with various visualization options.

    Parameters:
        fem_data: FEM data dictionary from build_fem_data
        solution: FEM solution dictionary from solve_fem
        plot_type: Comma-separated plot types. Valid types:
            'deformation' - deformed mesh overlay
            'displace_mag' - displacement magnitude contours
            'displace_vector' - displacement vectors at corner nodes, on a
                jointed model as on any other; a jointed model's blocks are
                drawn on the 'deformation' panel (``show_joints``)
            'stress' - von Mises stress contours
            'strain' - equivalent strain contours
            'shear_strain' - viscoplastic max shear strain contours
            'yield' - Mohr-Coulomb yield function contours
            'ssrm_curve' - the maximum displacement of every strength reduction
                trial against its F, drawn from ``ssrm_record`` on its own axes
                (no section, no colorbar); see :func:`plot_ssrm_curve`
            'pore_pressure' - the pore pressure each element is given (an input:
                the same at every F), contoured one material at a time with
                dry ground white and the water table drawn over it
        ssrm_record: The strength reduction run the 'ssrm_curve' panel is drawn
            from — :func:`xslope.fem.solve_ssrm`'s result, or the meta sidecar
            a saved run was written with (:func:`xslope.fem.import_fem_meta`).
            Asking for the panel without a record that carries at least two
            trials with a displacement raises ``ValueError`` with the reason.
        deform_percent: Target deformation as percentage of mesh height (default 15).
        block_grid: On a jointed model's deformation panel, whether the element
            grid is drawn under the blocks; None follows :func:`block_grid_default`.
        joint_linewidth: Width in points of the joint faces on that panel; None
            takes :data:`JOINT_FACE_LINEWIDTH`.
        color_blocks: On a jointed model's deformation panel, fill each block
            with its own tint (cycling :data:`_BLOCK_TINTS`) instead of one tint
            per material zone (the default, False).
        show_mesh: Show mesh lines where the mesh IS the content — the deformation
            panel's original-vs-deformed grid (and the displace_vector panel's edge
            context). It does NOT overlay edges on the filled-field contour panels
            (shear_strain / stress / strain / displace_mag / yield); those edges
            muddy the fill the way they did the seepage flow nets, so they are opt-in
            via ``mesh_on_fields`` instead. This keeps the default three-panel figure
            (deformation / shear_strain / displace_vector) clean: the deformation
            grid stays, the shear-strain band reads uncluttered.
        mesh_on_fields: Overlay light element edges on the filled-field contour
            panels (shear_strain / stress / strain / displace_mag / yield). Off by
            default (the fill is the content); turn on to inspect element boundaries
            against the field.
        show_reinforcement: Show reinforcement elements
        show_joints: Draw each interface (joint) element's state on the line it
            runs along — intact, slipping or open — with a colorbar for the
            relative displacement. None (default) follows the model: on when
            it has joints, off otherwise. With no joints, the default deformation
            plot has black mesh lines and no material fill. An explicit boolean
            retains the caller's display choice.
        figsize: Figure size (width, height)
        label_elements: Show element ID labels at centroids
        plot_nodes: For displace_vector, show dots at node locations
        plot_elements: For displace_vector, show all element edges
        plot_boundary: For displace_vector, show boundary edges only (default)
        displacement_tolerance: Fraction of max displacement below which vectors are hidden
        scale_vectors: For displace_vector, auto-scale vectors for visibility
        color_by_magnitude: For displace_vector, color each arrow by |u| with a real
            colorbar instead of solid black. Default False keeps the paper-figure
            convention (black arrows, no field colorbar) unchanged.
        vector_cmap: Colormap for displace_vector's color_by_magnitude (default
            'viridis').
        cmap: Color ramp for the shear-strain or pore-pressure contours
            (matplotlib colormap name). None keeps each panel's default
            ('coolwarm' for shear strain, 'BGYR' for pore pressure).
        cbar_shrink: Colorbar length as a fraction of the axes height (0–1).
            None keeps the automatic size (depends on the number of panels).
        save_png: Save figure to PNG file
        dpi: Resolution for saved PNG
        fs: Optional SSRM factor of safety (the bracket-midpoint result['FS']). When
            given, converged panel titles read "at Last Converged … FS = X.XXX"
            and at-failure titles retain "at Failure … FS = X.XXX". The trial
            factor is not printed alongside FS. When omitted, standalone trial
            titles retain "F = X.XXX".
        fs_is_lower_bound: True for a run that found no failure
            (``result['fs_is_lower_bound']``): ``fs`` is then the lower bound it
            confirmed, every title reads "FS ≥ X", and ``failure_solution`` is
            the undecided top trial, titled "Last trial (undecided)" in place of
            "at Failure". None reads it off ``ssrm_record``.
        failure_solution: Optional at-failure (unconverged) solve_fem field captured by
            solve_ssrm (result['failure_solution']). When given, the deformation and
            displacement-vector panels render it — the runaway rotational mechanism
            Griffiths & Lane plot — instead of the sub-critical last-converged
            settlement, and the deformation title reads "…at Failure" leading with FS.
            None (default) falls back to ``solution`` for those panels.
        field_state: Which field EVERY result panel renders, when ``failure_solution``
            is given — deformation, displace_vector, AND the filled-contour panels
            (displace_mag / stress / strain / shear_strain / yield) all follow the
            SAME selection, so a multi-panel results figure never mixes states (the
            strain band, the displacement mechanism, and the deformed mesh always
            trace the same field). 'failure' (default) renders every panel from the
            at-failure (unconverged) field, titled "...at Failure  FS = X". 'converged'
            renders every panel from the last-converged ``solution`` instead — the
            deformation panel gets its own auto-scale exaggeration on that field, and
            panels carrying FS read "at Last Converged … FS = X.XXX".
            With no ``failure_solution``, both selections
            are identical (there's only one field to render) — automatic fallback.
        strain_state: Pre-generalization alias for ``field_state`` (it originally
            governed only the filled-contour panels, before the deformation and
            displace_vector panels were brought under the same switch). Kept for
            backward compatibility; pass either kwarg — ``field_state`` wins if both
            are given.
        show_original: Original-mesh reference on the deformation panel — a tri-state
            passed to plot_deformed_mesh: 'outline' (default) a dashed light boundary
            outline at every density, 'mesh' the full light-gray grid (outline when
            dense), False none.
        deformed_color: Deformed-grid color on the deformation panel (default 'k'
            paper black; 'blue' for the former house style).
        deform_scale: Explicit deformation multiplier. None (default) auto-computes
            it so the rendered field's max displacement is ``deform_percent`` of the
            mesh height; a value overrides the auto-computation.
        vmin, vmax: Contour range for the shear-strain panel, and ``vector_max``
            the |u| the longest displacement arrow stands for. All three are None
            by default, which scales every panel to the field it draws — what a run
            drawn at ONE state wants. A caller drawing the SAME run at two states
            resolves one set of them from both fields (:func:`shared_panel_scales`)
            and passes it to both calls, so a color, an exaggeration and an arrow
            length mean the same thing in both pictures. They are also the user's
            own limits for the shear-strain color scale: a field beyond them is
            drawn in the end color, and the colorbar carries an arrow at that end.
        material_boundaries: Draw the material zone boundaries (and the outside
            of the mesh) as thin dark lines over every section panel, so a
            mechanism can be read against the layers it runs through. The
            deformation panel draws them on the deformed mesh. Off by default.
    """

    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    displacements = solution.get("displacements", np.zeros(2 * len(nodes)))

    if show_joints is None:
        show_joints = bool((fem_data.get("joint_data") or {}).get("n"))

    # Carry the SSRM factor of safety into the solution the panels see, so titles can
    # name BOTH it and the last-converged F the field was rendered at. Shallow copy:
    # shares the arrays, never mutates the caller's dict (result['last_solution']).
    if fs_is_lower_bound is None:
        fs_is_lower_bound = bool((ssrm_record or {}).get("fs_is_lower_bound"))
    fs_is_lower_bound = bool(fs_is_lower_bound)
    if fs is not None:
        solution = {**solution, "_ssrm_fs": fs,
                    "_ssrm_fs_lower": fs_is_lower_bound}

    # ``field_state`` is the SINGLE switch governing EVERY result panel — deformation,
    # displace_vector, and the filled-contour panels (displace_mag / stress / strain /
    # shear_strain / yield) alike — so a multi-panel results figure never mixes states.
    # 'failure' (default) puts every panel on the at-failure (unconverged) field
    # solve_ssrm captured; 'converged' puts every panel on the last-converged
    # ``solution`` instead (its own auto-scale exaggeration, and the established dual-
    # title convention). ``strain_state`` is the pre-generalization kwarg name (it used
    # to govern only the contour panels); kept as a back-compat alias.
    if field_state is None:
        field_state = strain_state if strain_state is not None else 'failure'
    if field_state not in ('failure', 'converged'):
        raise ValueError(f"Unknown field_state: '{field_state}'. Valid: 'failure', 'converged'.")

    # The at-failure (unconverged) mechanism solve_ssrm captured, tagged so every
    # panel's title can disclose it ("_at_failure") and carry the SSRM FS. Absent a
    # captured field there's nothing to switch to — ``solution`` (the converged field)
    # serves as both states, so field_state becomes a no-op (automatic fallback).
    if failure_solution is not None:
        # A field carrying `capture_failed` is NOT the failure state: it is the last
        # converged field, standing in because the capture could not be published —
        # the usual reason being that it ran away, which is not a mechanism (see
        # xslope.fem.solve_ssrm). It is drawn, and every panel titles it for what it
        # is rather than "at Failure".
        _fallback = bool(failure_solution.get("capture_failed"))
        failure_field = {**failure_solution,
                         "_at_failure": not _fallback,
                         "_capture_fallback": _fallback,
                         # On a run that found no failure the field is the
                         # undecided top trial, and is titled as that.
                         "_undecided": (not _fallback and (
                             fs_is_lower_bound
                             or bool(failure_solution.get("undecided_trial"))))}
        if fs is not None:
            failure_field["_ssrm_fs"] = fs
            failure_field["_ssrm_fs_lower"] = fs_is_lower_bound
    else:
        failure_field = solution

    # ONE selection drives every panel: deformation and displace_vector read
    # deform_field directly; the filled-contour panels read contour_field, which is
    # simply the SAME field (kept as a separate name for readability at the call
    # sites below) — so the strain band, the displacement mechanism, and the deformed
    # mesh always trace the same F.
    deform_field = failure_field if field_state == 'failure' else solution
    contour_field = deform_field

    # Accept a single string or a list of strings
    if isinstance(plot_type, str):
        plot_types = [plot_type.strip().lower()]
    else:
        plot_types = [pt.strip().lower() for pt in plot_type]
    valid_types = ['displace_mag', 'displace_vector', 'deformation', 'stress', 'strain', 'shear_strain', 'yield',
                   'ssrm_curve', 'pore_pressure']
    
    # Validate plot types
    for pt in plot_types:
        if pt not in valid_types:
            raise ValueError(f"Unknown plot_type: '{pt}'. Valid types: {valid_types}")
    # The displacement curve is drawn from the run's trial record, not from the
    # field: refuse up front, with the reason, rather than draw an empty axes.
    if 'ssrm_curve' in plot_types:
        _why = ssrm_curve_unavailable(ssrm_record)
        if _why:
            raise ValueError(_why)
    
    # Auto-calculate deformation scale so max displacement is deform_percent of the mesh
    # height, measured on the field the deformation panel actually renders (the at-
    # failure field when present) so the exaggeration is honest. An explicit deform_scale
    # kwarg overrides. Use VP displacement if available (matches plot_deformed_mesh).
    if deform_scale is None:
        deform_scale = deformation_scale(fem_data, deform_field, deform_percent)
    
    # Create subplots based on number of plot types.
    n_plots = len(plot_types)

    # Mesh bounds and a single uniform cushion, in DATA UNITS, applied to BOTH axes.
    # With equal aspect this gives every panel identical visual breathing room on all
    # four sides so the content never welds to the frame; the height derivation and
    # the colorbar (which spans the padded axes box) both inherit it. A few percent
    # of the larger domain dimension — self-adjusting, not a fixed data-unit constant.
    nodes = fem_data["nodes"]
    x_min, x_max = np.min(nodes[:, 0]), np.max(nodes[:, 0])
    y_min, y_max = np.min(nodes[:, 1]), np.max(nodes[:, 1])
    pad = 0.035 * max(x_max - x_min, y_max - y_min)
    if pad <= 0:
        pad = 1.0
    x_margin = y_margin = pad

    # Single-panel plots (the Studio case: one result at a time) fill the space —
    # the real colorbar is placed with make_axes_locatable so it tracks the plot-box
    # height (mirroring plot_seep_solution). The default multi-panel figure stacks
    # equal-aspect strips (deformation / shear_strain / displace_vector) and gives
    # each the SAME make_axes_locatable treatment: the field bar is full-height and
    # every panel keeps an identical-width colorbar slot so the panels stay x-aligned.
    # This "deferred colorbar" layout applies whenever every requested panel is one
    # whose internal colorbar we can suppress; any other field type falls back to the
    # legacy inline colorbars so nothing else regresses.
    single = n_plots == 1
    _deferrable = {'deformation', 'shear_strain', 'displace_vector', 'ssrm_curve'}
    defer_cbars = (not single) and all(pt in _deferrable for pt in plot_types)

    own_fig = fig is None
    if not own_fig:
        # Embedded: reuse the caller's figure (GUI canvas). Build the same panel
        # layout on it via fig.subplots instead of creating a new pyplot figure.
        fig.clear()
        if not single and not defer_cbars:
            # Legacy multi-panel uses constrained layout; the deferred-colorbar path
            # uses make_axes_locatable + tight_layout instead (the two don't mix).
            try:
                fig.set_layout_engine("constrained")
            except Exception:
                pass

    if single:
        # With equal aspect, a wide/short slope only fills a thin band of a tall
        # figure, leaving the colorbar towering over the actual plot. Size the
        # figure height to the data aspect ratio so the image fills the figure
        # and the colorbar matches its height.
        data_w = (x_max - x_min) + 2 * x_margin
        data_h = (y_max - y_min) + 2 * y_margin
        if plot_types[0] == 'ssrm_curve':
            # A curve, not a section: no data aspect to follow, so the figure's
            # own proportions, capped at the height asked for.
            single_height = float(np.clip(0.55 * figsize[0], 2.0, figsize[1]))
        elif data_w > 0:
            single_height = figsize[0] * (data_h / data_w)
            # Clamp to a sensible range so very flat/steep slopes stay readable
            single_height = float(np.clip(single_height, 2.0, figsize[1]))
        else:
            single_height = figsize[1]
        if own_fig:
            fig, ax = plt.subplots(figsize=(figsize[0], single_height))
        else:
            ax = fig.add_subplot(111)
        axes = [ax]
    else:
        # Content derives the frame: each stacked equal-aspect strip renders at ~the
        # axes width (figure width minus L/R margins and the colorbar slot) times the
        # padded domain aspect, plus a fixed slab for its title/ticks. Summing gives a
        # figure height that packs the panels as compact, identically sized rows with
        # no stretching to fill an over-tall grid cell — the same content-derives-the-
        # frame principle used for the single-panel path. Self-adjusting to the slope's
        # own aspect; the 1.4"/0.6" allowances are structural chrome, not per-figure.
        data_w = (x_max - x_min) + 2 * x_margin
        data_h = (y_max - y_min) + 2 * y_margin
        aspect = (data_h / data_w) if data_w > 0 else 0.4
        axes_w = max(1.0, figsize[0] - 1.4)      # width minus margins + colorbar slot
        panel_h = axes_w * aspect
        total_height = float(np.clip(n_plots * (panel_h + 0.6), 3.0, 60.0))
        if defer_cbars:
            # Plain subplots + tight_layout so the make_axes_locatable colorbars
            # (placed after the loop) compose cleanly; constrained layout fights them.
            if own_fig:
                fig, axes = plt.subplots(n_plots, 1, figsize=(figsize[0], total_height))
            else:
                axes = fig.subplots(n_plots, 1)
        else:
            # Legacy path (non-default panel combos): constrained layout keeps the
            # inline colorbars x-aligned.
            if own_fig:
                fig, axes = plt.subplots(n_plots, 1,
                                         figsize=(figsize[0], total_height),
                                         layout='constrained')
            else:
                axes = fig.subplots(n_plots, 1)
        if not isinstance(axes, (list, np.ndarray)):
            axes = [axes]
        elif isinstance(axes, np.ndarray):
            axes = list(axes)


    # For a single-panel plot, the colorbar is deferred and placed manually
    # (seep-style) after layout so it matches the plot-box height; capture the
    # contour mappable + its label here.
    single_mappable = None
    single_cbar_label = None
    # Reinforcement/pile force colorbar specs deferred out of the shear-strain panel
    # (populated only when reinforcement forces are present) so they can be placed
    # beside the field colorbar without collision.
    reinf_cbar_specs = []
    deform_cbar_specs = []
    # displace_vector's OWN deferred mappable (only set when color_by_magnitude is
    # on) — placed on its own panel below, the same mappable/label-return
    # convention as the shear-strain field above.
    vector_mappable = None
    vector_cbar_label = _vector_cbar_label(
        deform_field.get("displacements_elastic", None))

    # In the single-panel case AND the deferred multi-panel case the sub-plotters
    # suppress their own (real or dummy) colorbar; plot_fem_results places the
    # make_axes_locatable colorbars uniformly after the loop.
    defer_panel_cbar = single or defer_cbars

    # Plot each type
    for i, pt in enumerate(plot_types):
        ax = axes[i]

        # Calculate colorbar parameters based on number of plots
        if n_plots == 1:
            cb_shrink = 0.8
            cbar_labelpad = 20
        elif n_plots == 2:
            cb_shrink = 0.7  # Slightly larger than before
            cbar_labelpad = 15
        else:  # 3 or more plots
            cb_shrink = 0.5  # Slightly larger than before
            cbar_labelpad = 12
        # Explicit override from the caller (the Studio colorbar-size control).
        if cbar_shrink is not None:
            cb_shrink = cbar_shrink

        # The displacement curve is not a section: its own axes, its own limits,
        # no equal aspect and no colorbar.
        if pt == 'ssrm_curve':
            _interval = (ssrm_record or {}).get("final_interval")
            plot_ssrm_curve(ax, ssrm_record, fs=fs, final_interval=_interval,
                            fem_data=fem_data, show_title=show_title,
                            show_legend=show_legend,
                            fs_is_lower_bound=fs_is_lower_bound)
            continue

        # Filled-field contour panels take ``mesh_on_fields`` (opt-in edge overlay,
        # default off) so the fill reads clean; the deformation panel keeps
        # ``show_mesh`` because there the grid IS the content, and displace_vector
        # keeps it for its edge/boundary context.
        if pt == 'displace_mag':
            plot_displacement_contours(ax, fem_data, contour_field, mesh_on_fields, show_reinforcement,
                                     cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements)
        elif pt == 'displace_vector':
            vector_mappable = plot_displacement_vectors(ax, fem_data, deform_field, show_mesh, show_reinforcement,
                                    cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements,
                                    plot_nodes=plot_nodes, plot_elements=plot_elements, plot_boundary=plot_boundary,
                                    displacement_tolerance=displacement_tolerance, scale_vectors=scale_vectors,
                                    color_by_magnitude=color_by_magnitude, vector_cmap=vector_cmap,
                                    vector_max=vector_max,
                                    single_panel=defer_panel_cbar)
        elif pt == 'deformation':
            deform_cbar_specs = plot_deformed_mesh(ax, fem_data, deform_field, deform_scale,
                             show_original=show_original, deformed_color=deformed_color,
                             show_reinforcement=show_reinforcement,
                             cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad,
                             label_elements=label_elements, single_panel=defer_panel_cbar,
                             at_failure=deform_field.get("_at_failure", False),
                             joint_faces=show_joints, block_grid=block_grid,
                             joint_linewidth=joint_linewidth,
                             color_blocks=color_blocks,
                             material_boundaries=material_boundaries) or []
            if single:
                reinf_cbar_specs = deform_cbar_specs
        elif pt == 'stress':
            plot_stress_contours(ax, fem_data, contour_field, mesh_on_fields, show_reinforcement,
                               cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements)
        elif pt == 'strain':
            plot_strain_contours(ax, fem_data, contour_field, mesh_on_fields, show_reinforcement,
                               cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements)
        elif pt == 'shear_strain':
            single_mappable, reinf_cbar_specs = plot_shear_strain_contours(
                ax, fem_data, contour_field, mesh_on_fields, show_reinforcement,
                cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements,
                cmap=cmap, single_panel=defer_panel_cbar, vmin=vmin, vmax=vmax,
                show_joints=show_joints, joint_linewidth=joint_linewidth)
            single_cbar_label = SHEAR_STRAIN_LABEL
        elif pt == 'yield':
            plot_yield_function_contours(ax, fem_data, contour_field, mesh_on_fields, show_reinforcement,
                                        cbar_shrink=cb_shrink, cbar_labelpad=cbar_labelpad, label_elements=label_elements)
        elif pt == 'pore_pressure':
            # An input, not a result: the same at every F and in every field state.
            mappable = plot_pore_pressure(ax, fem_data, show_mesh=mesh_on_fields,
                                          colormap=cmap or PORE_PRESSURE_CMAP,
                                          draw_cbar=not defer_panel_cbar)
            if defer_panel_cbar:
                single_mappable = mappable
                single_cbar_label = _fem_cbar_label(fem_data, PORE_PRESSURE_LABEL, "stress")
            ax.set_title(PORE_PRESSURE_LABEL)

        # Material boundaries over the undeformed section panels (the deformation
        # panel drew them on its deformed mesh; the pore pressure panel always
        # draws them).
        if material_boundaries and pt not in ('deformation', 'pore_pressure'):
            draw_material_boundaries(ax, fem_data)

        # Set consistent axis limits for all plots (including single plots)
        ax.set_xlim(x_min - x_margin, x_max + x_margin)
        ax.set_ylim(y_min - y_margin, y_max + y_margin)
        ax.set_aspect('equal')
        if not show_title:
            ax.set_title("")

    # Single-panel layout (the Studio case: one result shown at a time). When
    # there's a colorbar, attach it with make_axes_locatable so it tracks the
    # (equal-aspect, wide/short) plot's real height instead of towering over it,
    # then a single tight_layout gives symmetric margins AND reserves room for the
    # colorbar's tick + axis labels so nothing is clipped. No hand-tuned margins.
    if single:
        ax = axes[0]
        # Field colorbar (inner) plus any deferred reinforcement/pile force colorbars
        # (outer, separated) — each a full-height slot, no collision. At most one of
        # single_mappable (shear_strain) / vector_mappable (displace_vector) is ever
        # set here since n_plots == 1, so appending the vector spec never collides.
        specs = ([(single_mappable, single_cbar_label)] if single_mappable is not None
                 else []) + list(reinf_cbar_specs)
        if vector_mappable is not None:
            specs = specs + [(vector_mappable, vector_cbar_label)]
        cbars = _place_stacked_cbars(fig, ax, specs) if specs else []
        # A single-panel deformation view carries its Original/Deformed legend inside
        # the axes too (empty corner above the profile), so Studio matches the stack.
        if plot_types[0] == 'deformation':
            # The block look (tints, dark outline, dashed original) carries its
            # meaning in the drawing and takes no legend, like the blocks panel.
            _place_deform_legend(axes[0], show_legend and not show_joints)
        try:
            fig.tight_layout()
        except Exception:
            pass
        # Height-adaptive, round-valued ticks (after layout, so each cax has its
        # final drawn height) — the full-height caxes carry them cleanly.
        for cb in cbars:
            if cb is not None:
                adaptive_colorbar_ticks(fig, cb)

    elif defer_cbars:
        # Deferred multi-panel layout: give every stacked panel the SAME set of
        # colorbar slots via make_axes_locatable so the panels stay x-aligned; put the
        # real (full-height) field colorbar — and any deferred reinforcement/pile
        # force bars — on the shear-strain panel, the displace_vector magnitude
        # colorbar (only when color_by_magnitude is on) on ITS OWN panel, and reserve
        # identical invisible slots on whichever panels have none. Slot count is
        # equalized to the WIDER of the two panels' own spec lists (normally just the
        # shear-strain field, unaffected) so every panel stays the same width either
        # way. Each cax tracks its panel's padded, equal-aspect box, so the bars span
        # the frame including the cushion.
        field_idx = plot_types.index('shear_strain') if 'shear_strain' in plot_types else None
        field_specs = ([(single_mappable, single_cbar_label)] if single_mappable is not None
                       else []) + list(reinf_cbar_specs)
        vector_idx = plot_types.index('displace_vector') if 'displace_vector' in plot_types else None
        vector_specs = [(vector_mappable, vector_cbar_label)] if vector_mappable is not None else []
        # The deformation panel's own slip colorbar, when its joints are
        # colored by slip.
        deform_idx = plot_types.index('deformation') if 'deformation' in plot_types else None
        deform_specs = list(deform_cbar_specs)
        n_slots = max(len(field_specs), len(vector_specs), len(deform_specs))
        field_cbars = []
        vector_cbars = []
        for j, ax_j in enumerate(axes):
            if j == field_idx and field_specs:
                padded = field_specs + [(None, "")] * (n_slots - len(field_specs))
                field_cbars = _place_stacked_cbars(fig, ax_j, padded)
            elif j == vector_idx and vector_specs:
                padded = vector_specs + [(None, "")] * (n_slots - len(vector_specs))
                vector_cbars = _place_stacked_cbars(fig, ax_j, padded)
            elif j == deform_idx and deform_specs:
                padded = deform_specs + [(None, "")] * (n_slots - len(deform_specs))
                vector_cbars += _place_stacked_cbars(fig, ax_j, padded)
            elif n_slots:
                # Match the widest panel's reserved width with invisible slots.
                _place_stacked_cbars(fig, ax_j, [(None, "")] * n_slots)
        # Original/Deformed legend inside the deformation panel (zero layout height),
        # replacing the old full-width legend band between panels.
        if plot_types[0] == 'deformation':
            # The block look (tints, dark outline, dashed original) carries its
            # meaning in the drawing and takes no legend, like the blocks panel.
            _place_deform_legend(axes[0], show_legend and not show_joints)
        try:
            # The figure this stack was opened at was sized from an estimated
            # axes width; the colorbar slots just placed are what that estimate
            # stands for, so refit the height to the width they left. An
            # embedded figure belongs to the caller's canvas and is not resized.
            if own_fig:
                _refit_panel_heights(fig, axes)
            else:
                fig.tight_layout()
        except Exception:
            pass
        for cb in field_cbars + vector_cbars:
            if cb is not None:
                adaptive_colorbar_ticks(fig, cb)

    else:
        # Legacy multi-panel (non-default combos): inline colorbars already drawn;
        # just drop the deformation legend inside its panel.
        if plot_types and plot_types[0] == 'deformation':
            # The block look (tints, dark outline, dashed original) carries its
            # meaning in the drawing and takes no legend, like the blocks panel.
            _place_deform_legend(axes[0], show_legend and not show_joints)

    if save_png:
        fig.savefig('fem_results.png', dpi=dpi, bbox_inches='tight')
    if save_dxf:
        from .cad import axes_to_dxf
        # One DXF per panel (each plot type), since the figure is multi-panel.
        for i, pt in enumerate(plot_types):
            if i < len(axes):
                axes_to_dxf(axes[i], f'fem_results_{pt}.dxf')

    if own_fig:
        plt.show()
    
    # Return appropriate values
    if n_plots == 1:
        return fig, axes[0]
    else:
        return fig, axes


def plot_displacement_contours(ax, fem_data, solution, show_mesh=True, show_reinforcement=True,
                              cbar_shrink=0.8, cbar_labelpad=20, label_elements=False):
    """
    Plot total displacement magnitude as filled contours using the viridis colormap.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    displacements = solution.get("displacements", np.zeros(2 * len(nodes)))
    
    # Calculate displacement magnitudes
    u, v = _extract_uv(displacements, fem_data)
    disp_mag = np.sqrt(u**2 + v**2)
    
    # Create triangulation for contouring
    triangles = []
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        if elem_type == 3:  # Triangle
            triangles.append([elem[0], elem[1], elem[2]])
        elif elem_type == 4:  # Quad - split into triangles
            triangles.append([elem[0], elem[1], elem[2]])
            triangles.append([elem[0], elem[2], elem[3]])
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            triangles.append([elem[0], elem[1], elem[2]])
        elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
            triangles.append([elem[0], elem[1], elem[2]])
            triangles.append([elem[0], elem[2], elem[3]])
    
    if triangles:
        triangles = np.array(triangles)
        
        # Create contour plot
        tcf = ax.tricontourf(nodes[:, 0], nodes[:, 1], triangles, disp_mag, gid='DISPLACEMENT_CONTOURS',
                         
                           levels=20, cmap='viridis', alpha=0.8)
        
        # Colorbar
        cbar = ax.figure.colorbar(tcf, ax=ax)
        cbar.set_label(_fem_cbar_label(fem_data, 'Displacement Magnitude', 'length'),
                       rotation=270, labelpad=cbar_labelpad)
        adaptive_colorbar_ticks(ax.figure, cbar)
    
    # Plot mesh
    if show_mesh:
        plot_mesh_lines(ax, fem_data, color='black', alpha=0.3, linewidth=0.5)
    
    # Plot reinforcement
    if show_reinforcement and 'elements_1d' in fem_data:
        plot_reinforcement_lines(ax, fem_data, solution)
    
    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data)
    
    ax.set_aspect('equal')
    title = 'Displacement Magnitude Contours' + _failure_words(solution)
    ax.set_title(_fallback_clause(solution, title))


def _get_mesh_boundary(fem_data):
    """
    Compute the boundary edges of the mesh.
    
    Returns:
        boundary_edges: List of (node1, node2) tuples representing boundary edges
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    
    # Count how many times each edge appears
    edge_count = {}
    
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        
        # Define edges for each element type
        if elem_type == 3:  # Triangle
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[0])]
        elif elem_type == 4:  # Quadrilateral
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[3]), (elem[3], elem[0])]
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[0])]
        elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[3]), (elem[3], elem[0])]
        else:
            continue
        
        # Count each edge (both directions)
        for edge in edges:
            # Normalize edge direction (smaller node first)
            normalized_edge = tuple(sorted(edge))
            edge_count[normalized_edge] = edge_count.get(normalized_edge, 0) + 1
    
    # Boundary edges appear only once
    boundary_edges = [edge for edge, count in edge_count.items() if count == 1]
    
    return boundary_edges


# Reference cutoff used SOLELY to freeze the quiver length-scale (see the autoscale
# note in plot_displacement_vectors below). Matches plot_fem_results' own default
# displacement_tolerance, so a call at that default resolves the identical scale a
# plain scale=None autoscale would — default renders are unaffected — while every
# OTHER cutoff reuses that same frozen value instead of computing its own.
_VECTOR_SCALE_REF_TOLERANCE = 0.5

#: The fraction of the section's width the arrow standing for a pinned pair's
#: peak displacement is drawn at (the seepage figures' vector_scale default,
#: plot_seep.py). Pinned panels are drawn in absolute data units off this one
#: number, so a drawn length maps to one displacement in every panel of a pair.
_VECTOR_PIN_FRACTION = 0.05


def plot_displacement_vectors(ax, fem_data, solution, show_mesh=True, show_reinforcement=True,
                             cbar_shrink=0.8, cbar_labelpad=20, label_elements=False,
                             plot_nodes=False, plot_elements=False, plot_boundary=True,
                             displacement_tolerance=1e-6, scale_vectors=True, single_panel=False,
                             color_by_magnitude=False, vector_cmap='viridis',
                             vector_max=None):
    """
    Plot displacement vectors at corner nodes of each element.

    If viscoplastic solution data is available (displacements_elastic in solution),
    plots VP displacement (total - elastic) to show the failure mechanism rather
    than the gravity settlement. Otherwise plots total displacement.

    Parameters:
        ax: Matplotlib axes
        fem_data: FEM data dictionary
        solution: FEM solution dictionary
        show_mesh: Show mesh lines or boundary
        show_reinforcement: Show reinforcement elements
        label_elements: Show element ID labels
        plot_nodes: If True, show dots at all node locations
        plot_elements: If True, show all element edges
        plot_boundary: If True, show only boundary edges (default)
        displacement_tolerance: Fraction of max displacement below which vectors are hidden
        scale_vectors: If True (default), auto-scale vectors for visibility
        color_by_magnitude: If True, color each arrow by its |u| instead of solid
            black, and return the mappable (a real colorbar, labeled "VP Displacement
            Magnitude, |u|") instead of drawing/skipping the blank alignment bar —
            same mappable/label-return convention as plot_shear_strain_contours, so
            plot_fem_results places it with the same _place_stacked_cbars call.
            Default False keeps today's solid-black rendering (and blank alignment
            colorbar) bit-for-bit.
        vector_cmap: Colormap for color_by_magnitude (default 'viridis').
        vector_max: The |u| the LONGEST arrow of the whole SET of panels stands
            for. None (default) lets matplotlib scale this field's own arrows,
            which is what a field drawn alone wants. Given, the panel is drawn in
            absolute data units: vector_max maps to a fixed fraction of the
            section's width (_VECTOR_PIN_FRACTION) and every arrow is |u| times
            that one length-per-displacement, so a drawn length means the same
            displacement in every panel a caller pins to one number (see
            shared_panel_scales). This is the rule the paired seepage velocity
            panels are drawn under (plot_seep.py).

    Returns:
        mappable: The colored Quiver artist when color_by_magnitude is True (for the
            caller to place a colorbar from), else None.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    displacements = solution.get("displacements", np.zeros(2 * len(nodes)))

    # Use VP displacement (total - elastic) if available, to show failure mechanism
    # This removes the gravity settlement and shows only plastic deformation
    disp_elastic = solution.get("displacements_elastic", None)
    if disp_elastic is not None:
        disp_vp = displacements - disp_elastic
        u, v = _extract_uv(disp_vp, fem_data)
    else:
        u, v = _extract_uv(displacements, fem_data)
    disp_mag = np.sqrt(u**2 + v**2)
    max_disp_mag = np.max(disp_mag)

    if max_disp_mag < 1e-30:
        print("Warning: No VP displacements to plot")
        return None

    # Collect corner nodes only (avoid mid-side nodes of quad8/tri6)
    corner_nodes = set()
    for i, elem in enumerate(elements):
        et = element_types[i]
        if et == 8 or et == 9:
            for j in range(4):
                corner_nodes.add(elem[j])
        elif et == 6:
            for j in range(3):
                corner_nodes.add(elem[j])
        else:
            for j in range(et):
                corner_nodes.add(elem[j])

    # Absolute threshold
    abs_tol = displacement_tolerance * max_disp_mag

    # Element edges (full light-gray mesh) and the boundary outline (black) are
    # independent context layers — either, both, or neither. (show_mesh is kept
    # for API compatibility but no longer gates these; the caller drives them
    # directly via plot_elements / plot_boundary.)
    if plot_elements:
        plot_mesh_lines(ax, fem_data, color='lightgray', alpha=0.5, linewidth=0.5)
    if plot_boundary:
        boundary_edges = _get_mesh_boundary(fem_data)
        for edge in boundary_edges:
            x_coords = [nodes[edge[0], 0], nodes[edge[1], 0]]
            y_coords = [nodes[edge[0], 1], nodes[edge[1], 1]]
            ax.plot(x_coords, y_coords, 'k-', alpha=0.7, linewidth=1.0)

    # Plot small vectors at corner nodes
    corner_list = sorted(corner_nodes)
    cx = nodes[corner_list, 0]
    cy = nodes[corner_list, 1]
    cu = u[corner_list]
    cv = v[corner_list]
    cmag = disp_mag[corner_list]

    mask = cmag > abs_tol

    if np.sum(mask) == 0:
        print("Warning: All displacements below tolerance")
        return None

    # scale_vectors=True: let Matplotlib auto-size the arrows so they are visible
    # (relative magnitudes preserved). scale_vectors=False: draw each arrow at its
    # true displacement magnitude in data units (may be very small for plastic VP
    # displacements), useful for reading actual displacement sizes.
    quiver_style = dict(angles='xy', width=0.002, headwidth=3, headlength=4,
                       headaxislength=3, pivot='tail')
    pinned = (vector_max is not None and float(vector_max) > 0)
    if scale_vectors and pinned:
        # One scale in ABSOLUTE data units for every panel pinned to this
        # vector_max — the rule the paired seepage velocity panels are drawn
        # under (plot_seep.py): the pair's peak displacement is drawn at a fixed
        # fraction of the section's width, and every arrow in every panel is |u|
        # times that same length-per-displacement. Nothing here depends on this
        # panel's own arrow population, so two panels of one pair cannot resolve
        # two scales — which is what multiplying each panel's OWN matplotlib
        # autoscale did (the autoscale is 1.8 * mean(|u|) * max(10, sqrt(N)) over
        # THIS field's visible arrows, a different number in each panel).
        x_range = float(np.max(nodes[:, 0]) - np.min(nodes[:, 0]))
        pin_factor = (x_range * _VECTOR_PIN_FRACTION) / float(vector_max)
        cu = cu * pin_factor
        cv = cv * pin_factor
        scale_kwargs = {"scale_units": "xy", "scale": 1.0}
    elif scale_vectors:
        # mpl's scale=None autoscale is 1.8 * mean(|u|) * max(10, sqrt(N)) over
        # whatever ARRAY is actually handed to quiver() — so deleting the
        # below-cutoff entries BEFORE calling quiver (today's mask[...] indexing)
        # changes both N and the mean, and hence the scale, every time
        # displacement_tolerance changes (Studio's "Vector cutoff" spinner
        # rescales the survivors live as you drag it). Fix: resolve the autoscale
        # once from the FIXED reference cutoff's own field (an invisible temporary
        # quiver, immediately drawn and removed) and reuse that frozen number for
        # the actually-visible arrows, so arrow-length-per-|u| no longer depends on
        # the live cutoff. At the reference cutoff itself — today's default,
        # _VECTOR_SCALE_REF_TOLERANCE — the visible mask IS the reference mask, so
        # this is a no-op short-circuit straight back to today's scale=None call.
        ref_mask = cmag > _VECTOR_SCALE_REF_TOLERANCE * max_disp_mag
        if not np.any(ref_mask):
            ref_mask = mask
        if np.array_equal(ref_mask, mask):
            scale_kwargs = {"scale": None}
        else:
            _ref_q = ax.quiver(cx[ref_mask], cy[ref_mask], cu[ref_mask], cv[ref_mask],
                              alpha=0, scale=None, **quiver_style)
            # Quiver works its autoscale out lazily, at draw time. A figure with
            # no interactive canvas behind it — which is every figure the report
            # renders into — never draws here, and the number came back None; ask
            # the artist for it directly, and fall back to the draw for a backend
            # where that private step is not there.
            try:
                _ref_q._init()
            except Exception:
                pass
            if _ref_q.scale is None:
                ax.figure.canvas.draw()
            scale = _ref_q.scale
            _ref_q.remove()
            if scale is None:
                # Nothing to hold this panel to; mpl scales it as it always did.
                scale_kwargs = {"scale": None}
            else:
                scale_kwargs = {"scale": scale}
    else:
        scale_kwargs = {"scale_units": "xy", "scale": 1.0}

    mappable = None
    if color_by_magnitude:
        from matplotlib.colors import Normalize
        # The colorbar spans the same |u| the arrow lengths do, so a pinned pair
        # is one scale in both readings of the field.
        top = max(float(vector_max), max_disp_mag) if vector_max else max_disp_mag
        _q = ax.quiver(cx[mask], cy[mask], cu[mask], cv[mask], cmag[mask],
                  gid='DISPLACE_VECTORS', cmap=vector_cmap,
                  norm=Normalize(vmin=0.0, vmax=top), alpha=0.9,
                  **quiver_style, **scale_kwargs)
        mappable = _q
    else:
        _q = ax.quiver(cx[mask], cy[mask], cu[mask], cv[mask], gid='DISPLACE_VECTORS',
                  color='black', alpha=0.7, **quiver_style, **scale_kwargs)

    # Plot node dots if requested
    if plot_nodes:
        ax.plot(nodes[:, 0], nodes[:, 1], 'k.', markersize=1, alpha=0.4, gid='MESH_NODES')

    # Plot reinforcement
    if show_reinforcement and 'elements_1d' in fem_data:
        plot_reinforcement_lines(ax, fem_data, solution)

    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data)

    # Colorbar. Three cases:
    #   color_by_magnitude, single_panel: defer — return the mappable so the caller
    #     places a REAL full-height colorbar via _place_stacked_cbars, exactly the
    #     mappable/label-return convention plot_shear_strain_contours uses.
    #   color_by_magnitude, not single_panel (legacy inline-colorbar figures): draw
    #     the real colorbar inline now, same styling as the other filled-field panels.
    #   not color_by_magnitude: today's behavior — a blank alignment colorbar so
    #     stacked panels stay x-aligned, skipped entirely for a single-panel plot
    #     (nothing to align to). Bit-for-bit unchanged from before this option existed.
    if color_by_magnitude:
        if not single_panel:
            cbar = ax.figure.colorbar(mappable, ax=ax, shrink=cbar_shrink)
            cbar.set_label(
                _fem_cbar_label(fem_data, _vector_cbar_label(disp_elastic),
                                'length'),
                rotation=270, labelpad=cbar_labelpad)
            adaptive_colorbar_ticks(ax.figure, cbar)
    elif not single_panel:
        dummy_data = np.array([[0, 1]])
        dummy_im = ax.imshow(dummy_data, cmap='viridis', alpha=0)
        cbar = ax.figure.colorbar(dummy_im, ax=ax, shrink=cbar_shrink)
        cbar.set_label('', color='white')
        cbar.set_ticks([])
        cbar.set_ticklabels([])
        cbar.outline.set_color('white')
        cbar.outline.set_linewidth(0)

    F = solution.get("F", None)
    # One name for the panel — the documentation's, and the results view's — with
    # the field it drew as a qualifier, not as a second name for the same thing.
    title = ('Displacement Vectors (viscoplastic)' if disp_elastic is not None
             else 'Displacement Vectors')
    # at_failure when the panel is drawing the captured unconverged field (routed here
    # by plot_fem_results): leads with FS; "at Failure" already discloses the state.
    title = _fs_title(_fallback_clause(solution, title), F,
                      solution.get("_ssrm_fs"),
                      at_failure=solution.get("_at_failure", False),
                      lower=solution.get("_ssrm_fs_lower", False),
                      undecided=solution.get("_undecided", False))
    ax.set_title(title, fontsize=12, pad=15)

    return mappable if single_panel else None


def _yielded_elements(solution, n_elements):
    """The elements a solution reports as yielded: its ``plastic_elements`` flag,
    True where a Gauss point is at or over its yield surface (see
    ``xslope.fem._at_yield_points``). The element-averaged yield function is NOT a
    substitute: the solve leaves points that are at their strength a hair inside the
    surface, and the average of points on a convex surface lies inside it, so
    ``yield_function > 0`` misses nearly all of them. It is read only for a field
    that carries no flag."""
    flag = solution.get("plastic_elements")
    if flag is not None and len(flag) == n_elements:
        return np.asarray(flag, dtype=bool)
    yf = solution.get("yield_function")
    if yf is not None and len(yf) == n_elements:
        return np.asarray(yf) > 0
    return np.zeros(n_elements, dtype=bool)


def plot_stress_contours(ax, fem_data, solution, show_mesh=True, show_reinforcement=True,
                        cbar_shrink=0.8, cbar_labelpad=20, label_elements=False):
    """
    Plot von Mises stress contours with yielded elements outlined (see
    `_yielded_elements`).
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    stresses = solution.get("stresses", np.zeros((len(elements), 4)))

    plastic_elements = _yielded_elements(solution, len(elements))
    
    # Extract von Mises stresses
    von_mises = stresses[:, 3]  # 4th column is von Mises stress
    
    # Create element patches with color based on stress
    patches_list = []
    stress_values = []
    
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        if elem_type == 3:  # Triangle
            coords = nodes[elem[:3]]
            patch = Polygon(coords, closed=True)
            patches_list.append(patch)
            stress_values.append(von_mises[i])
        elif elem_type == 4:  # Quadrilateral
            coords = nodes[elem[:4]]
            patch = Polygon(coords, closed=True)
            patches_list.append(patch)
            stress_values.append(von_mises[i])
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            coords = nodes[elem[:3]]
            patch = Polygon(coords, closed=True)
            patches_list.append(patch)
            stress_values.append(von_mises[i])
        elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
            coords = nodes[elem[:4]]
            patch = Polygon(coords, closed=True)
            patches_list.append(patch)
            stress_values.append(von_mises[i])
    
    if patches_list:
        from matplotlib.collections import PatchCollection
        
        # Create patch collection
        p = PatchCollection(patches_list, alpha=0.8, edgecolors='none', gid='STRESS_CONTOURS')
        p.set_array(np.array(stress_values))
        p.set_cmap('plasma')
        ax.add_collection(p)
        
        # Colorbar
        cbar = ax.figure.colorbar(p, ax=ax)
        cbar.set_label(_fem_cbar_label(fem_data, 'von Mises Stress', 'stress'),
                       rotation=270, labelpad=cbar_labelpad)
        adaptive_colorbar_ticks(ax.figure, cbar)
    
    # Highlight plastic elements with thick boundary
    if np.any(plastic_elements):
        for i, elem in enumerate(elements):
            if plastic_elements[i]:
                elem_type = element_types[i]
                if elem_type == 3:  # Triangle
                    coords = nodes[elem[:3]]
                    coords = np.vstack([coords, coords[0]])  # Close the polygon
                    ax.plot(coords[:, 0], coords[:, 1], 'r-', linewidth=2, alpha=0.8)
                elif elem_type == 4:  # Quadrilateral
                    coords = nodes[elem[:4]]
                    coords = np.vstack([coords, coords[0]])  # Close the polygon
                    ax.plot(coords[:, 0], coords[:, 1], 'r-', linewidth=2, alpha=0.8)
                elif elem_type == 6:  # 6-node triangle - use corner nodes
                    coords = nodes[elem[:3]]
                    coords = np.vstack([coords, coords[0]])  # Close the polygon
                    ax.plot(coords[:, 0], coords[:, 1], 'r-', linewidth=2, alpha=0.8)
                elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
                    coords = nodes[elem[:4]]
                    coords = np.vstack([coords, coords[0]])  # Close the polygon
                    ax.plot(coords[:, 0], coords[:, 1], 'r-', linewidth=2, alpha=0.8)
    
    # Plot mesh
    if show_mesh:
        plot_mesh_lines(ax, fem_data, color='gray', alpha=0.3, linewidth=0.3)
    
    # Plot reinforcement with force visualization. The joint lines go on
    # first, under the bars they stand beside; their colorbar carries the
    # slip and their key names the three states (plot_joint_states).
    plot_joint_states(ax, fem_data, solution)
    if show_reinforcement and 'elements_1d' in fem_data:
        plot_reinforcement_forces(ax, fem_data, solution)
    
    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data)
    
    ax.set_aspect('equal')
    title = ('von Mises Stress (Red outline = Yielding/Plastic Elements)'
             + _failure_words(solution))
    ax.set_title(_fallback_clause(solution, title))


def plot_deformed_mesh(ax, fem_data, solution, deform_scale=1.0,
                       show_original='outline', deformed_color='k', show_reinforcement=True,
                       cbar_shrink=0.8, cbar_labelpad=20, label_elements=False,
                       single_panel=False, at_failure=False, show_mesh=None,
                       joint_faces=False, block_grid=None, joint_linewidth=None,
                       color_blocks=False, material_boundaries=False):
    """
    Plot deformed mesh overlay on original mesh.

    ``material_boundaries`` draws the material zone boundaries on the deformed
    mesh (see :func:`draw_material_boundaries`).

    Draws the deformed mesh in ``deformed_color`` (default paper black 'k') over an
    original-mesh reference governed by ``show_original``. Uses VP displacement
    (total - elastic) when available to show the failure mechanism rather than gravity
    settlement. The deform_scale parameter amplifies the displacements for visibility.

    Parameters:
        deform_scale: Displacement multiplier for visibility.
        show_original: Original (undeformed) reference — a tri-state:
            'outline' (default) draws a light DASHED boundary outline only, at every
                mesh density (Griffiths & Lane convention; Norm's Variant E look);
            'mesh' draws the full light-gray original grid, collapsing to the dashed
                outline when the mesh is dense enough that two grids would tangle;
            False/None draws no original reference.
        deformed_color: Color of the deformed grid (default 'k'; pass 'blue' for the
            former house style).
        at_failure: When True the title reads "…at Failure" and leads with the SSRM
            factor of safety (the field is the unconverged at-failure state).
        show_mesh: Legacy boolean alias for ``show_original`` (True→'mesh',
            False→off); prefer ``show_original``. None (default) leaves show_original
            in effect.
        block_grid: On a jointed model, whether the light-gray element grid is
            drawn under the blocks. None (default) follows
            :func:`block_grid_default`; True or False is the user's own choice.
        joint_linewidth: Width of the joint faces in points; None takes
            :data:`JOINT_FACE_LINEWIDTH`.
        color_blocks: With ``joint_faces``, fill each block (a connected piece
            of the mesh after the joint split, :func:`xslope.mesh.block_components`)
            with its own tint, cycling :data:`_BLOCK_TINTS`. False (default)
            fills one tint per material zone.
        joint_faces: Draw the two faces of every joint element over the deformed
            grid, and drop the grid itself to a light gray so they read over it.
            Both copies of each face are drawn, so a joint that has slipped or
            opened shows as two lines that no longer lie on each other — which is
            the whole picture on a jointed model: the blocks move as bodies and
            the motion is AT the joints, not spread through the elements.
            Where the field measured the joints' state, a closed face is gray
            at ``joint_linewidth``, a slipping one is on the green slip ramp
            at the same width, an opened stretch is two thin gray lines with a
            white gap, the key goes off the section, and the slip colorbar's
            spec is returned for the caller to place.
    """
    # Legacy alias: an explicit show_mesh bool maps onto the tri-state so older
    # callers keep working (True == the former full-grid-or-outline behavior).
    if show_mesh is not None:
        show_original = 'mesh' if show_mesh else False

    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    displacements = solution.get("displacements", np.zeros(2 * len(nodes)))

    # Use VP displacement (total - elastic) if available, to show failure mechanism
    disp_elastic = solution.get("displacements_elastic", None)
    if disp_elastic is not None:
        disp = displacements - disp_elastic
    else:
        disp = displacements

    # Calculate deformed node positions
    u, v = _extract_uv(disp, fem_data)
    nodes_deformed = nodes + deform_scale * np.column_stack([u, v])
    
    # Mesh-line hierarchy with a device-pixel floor so nothing renders sub-pixel
    # (which smears each line into an antialiased haze). The deformed grid is the
    # story: crisp, full opacity, at the floored adaptive width, in deformed_color.
    # The original is a light reference governed by show_original (below).
    floor_pt = _mesh_pixel_floor_pt(ax)
    lw = _adaptive_mesh_linewidth(ax, fem_data, floor_pt)
    _, n_across = _mesh_edge_stats(fem_data)
    tangle = _rendered_edge_px(ax, n_across) < _DENSE_TANGLE_EDGE_PX

    fem_data_deformed = fem_data.copy()
    fem_data_deformed["nodes"] = nodes_deformed

    # Original (undeformed) reference — tri-state show_original:
    #   'mesh'    : full light-gray grid, collapsing to the dashed boundary outline
    #               when the mesh is dense enough that two interleaved grids tangle
    #               (median rendered edge below a few device px).
    #   'outline' : the dashed light boundary outline ONLY, at every density — the
    #               Griffiths & Lane convention (the deformed grid carries the
    #               deformation, the outline marks the undeformed extent). Default.
    #   False/None: no original reference.
    if show_original == 'mesh':
        if tangle:
            _plot_boundary_outline(ax, fem_data, color='0.55', alpha=0.6, linewidth=lw,
                                   linestyle='--', label='Original (outline)')
        else:
            plot_mesh_lines(ax, fem_data, color='lightgray', alpha=0.5,
                            linewidth=lw, label='Original')
    elif show_original:      # 'outline' (default; any truthy value that isn't 'mesh')
        _plot_boundary_outline(ax, fem_data, color='0.55', alpha=0.7,
                               linewidth=max(lw, floor_pt), linestyle='--',
                               label='Original (outline)')

    # Plot deformed mesh. On a jointed model the picture is the BLOCKS: what the
    # joints cut the mass into, where those pieces went, and which of them moved
    # as one body. So the elements step back to a light gray under a faint tint
    # per block, every block's own outline is drawn — its joint faces in the
    # joint's own green, the outside of the mesh in a dark line of its own — and
    # the element edges come off entirely once there are enough joints that the
    # grid is all a reader can see.
    # The same look on a model with no joint: one block, one tint, the grid in
    # light gray under it and the deformed outline dark against the dashed
    # original — so a bonded and a jointed run of one section draw alike, and
    # the only difference on the page is the faces the joints add.
    block_look = bool(joint_faces)
    draw_faces = block_look and bool((fem_data.get("joint_data") or {}).get("n"))
    face_cbar_specs = []
    show_edges = True
    if block_look:
        from .mesh import block_boundary_edges, block_components
        comp = block_components(fem_data)
        blocks, exterior = block_boundary_edges(fem_data, comp)
        # The grid's default follows the jointed-line count (see
        # block_grid_default); an explicit block_grid is the user's override.
        show_edges = (block_grid_default(fem_data) if block_grid is None
                      else bool(block_grid))
        _draw_block_tints(ax, fem_data, nodes_deformed, comp,
                          per_block=color_blocks)
    if show_edges:
        plot_mesh_lines(ax, fem_data_deformed,
                        color=_DEFORMED_GRID_UNDER_JOINTS if block_look
                        else deformed_color,
                        alpha=1.0, linewidth=lw, label='Deformed')
    if material_boundaries:
        draw_material_boundaries(ax, fem_data_deformed,
                                 linewidth=MATERIAL_BOUNDARY_WIDTH_OVER_GRID)
    if block_look:
        # The outside of the deformed mesh, as a line of its own: what moved,
        # against the dashed outline of where it was.
        if exterior:
            ax.add_collection(LineCollection(
                [nodes_deformed[e, :2] for e in exterior],
                colors=_DEFORMED_BOUNDARY_COLOR,
                linewidths=max(lw, floor_pt, _DEFORMED_BOUNDARY_PT), alpha=1.0,
                zorder=6.4, label='Deformed (outline)'))
        if draw_faces:
            face_cbar_specs = _draw_joint_faces(
                ax, fem_data, solution, nodes_deformed, blocks,
                max(floor_pt, float(joint_linewidth or JOINT_FACE_LINEWIDTH)))

    # Plot members in both original and deformed configurations. The two
    # configurations are told apart by COLOR, on both kinds of member: the
    # original is the muted reference (gray reinforcement, the pile's own green)
    # and the deformed is drawn in red, the same red the deformed grid's story
    # is told in. Both pile overlays were green and lay one on top of the other.
    if show_reinforcement and 'elements_1d' in fem_data:
        plot_reinforcement_lines(ax, fem_data, solution, color='gray', alpha=0.5,
                                 linewidth=2, label='Original Reinforcement',
                                 pile_color=PILE_COLOR)
        plot_reinforcement_lines(ax, fem_data_deformed, solution, color='red',
                                 alpha=0.8, linewidth=2,
                                 label='Deformed Reinforcement',
                                 pile_color=PILE_DEFORMED_COLOR)
    
    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data_deformed)  # Label on deformed mesh
    
    # Add a dummy colorbar to maintain consistent spacing with other plots so the
    # x-axis alignment stays consistent across stacked subplots. Skipped for a
    # single-panel plot (the Studio case), where there's nothing to align to and
    # the invisible colorbar would just steal the right margin.
    if not single_panel and face_cbar_specs:
        # Joints colored by slip carry the slip colorbar, here as on the strain
        # panel, in the slot the invisible spacer would have taken.
        for sm, lbl in face_cbar_specs:
            cbar = ax.figure.colorbar(sm, ax=ax, shrink=cbar_shrink)
            cbar.set_label(lbl, rotation=270, labelpad=cbar_labelpad)
    elif not single_panel:
        dummy_data = np.array([[0, 1]])
        dummy_im = ax.imshow(dummy_data, cmap='viridis', alpha=0)
        cbar = ax.figure.colorbar(dummy_im, ax=ax, shrink=cbar_shrink)
        cbar.set_label('Deformation Scale', rotation=270, labelpad=cbar_labelpad, color='white')
        cbar.set_ticks([])  # Remove tick marks
        cbar.set_ticklabels([])  # Remove tick labels

        # Make the colorbar completely invisible by setting colors to background
        cbar.outline.set_color('white')  # Make the border invisible
        cbar.outline.set_linewidth(0)    # Remove the border line

    # Note: Axis limits will be set by the calling function for consistent multi-plot alignment
    # When used as a standalone plot, matplotlib will auto-scale appropriately
    F = solution.get("F", None)
    disp_label = 'Viscoplastic Deformation' if disp_elastic is not None else 'Mesh Deformation'
    if at_failure and not solution.get("_undecided", False):
        disp_label += ' at Failure'
    if deformation_below_resolution(fem_data, solution):
        # Nothing was drawn but the undeformed mesh (deform_scale is 1 here), and
        # the title says which: a printed exaggeration would claim a shape was
        # measured, when what the field holds is residue.
        base = f'{disp_label} below drawing resolution (undeformed)'
    else:
        scale_str = format_deform_scale(deform_scale)
        base = f'{disp_label} (Scale = {scale_str}x)'
    # The at-failure field is the UNCONVERGED state, solved a margin beyond critical to
    # develop the mechanism; _fs_title(at_failure=...) leads with FS — "at Failure"
    # already carries the disclosure, so no trial-F clause.
    title = _fs_title(_fallback_clause(solution, base), F,
                      solution.get("_ssrm_fs"), at_failure=at_failure,
                      lower=solution.get("_ssrm_fs_lower", False),
                      undecided=solution.get("_undecided", False))
    ax.set_title(title, fontsize=12, pad=15)
    return face_cbar_specs


def _add_element_labels(ax, fem_data):
    """
    Add element ID labels at element centers.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        
        # Get element nodes for centroid calculation
        if elem_type == 3:  # Triangle
            elem_nodes = nodes[elem[:3]]
        elif elem_type == 4:  # Quad
            elem_nodes = nodes[elem[:4]]
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            elem_nodes = nodes[elem[:3]]
        elif elem_type in [8, 9]:  # 8 or 9-node quad - use corner nodes
            elem_nodes = nodes[elem[:4]]
        else:
            continue
            
        # Calculate centroid
        centroid = np.mean(elem_nodes, axis=0)
        
        # Add label (1-based indexing for display)
        ax.text(centroid[0], centroid[1], str(i+1),
                ha='center', va='center', fontsize=6, 
                color='darkblue', alpha=0.7, zorder=100)


def _mesh_edge_stats(fem_data):
    """(median element edge length in data units, elements-across-the-domain-width).

    Measures actual corner-edge lengths rather than inferring from element count, so
    it stays honest on refined / mixed-density meshes. Sampled for speed on big
    meshes."""
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data.get("element_types", None)
    if element_types is None or len(elements) == 0:
        return 0.0, 20.0
    step = max(1, len(elements) // 2000)
    lengths = []
    for i in range(0, len(elements), step):
        et = element_types[i]
        nc = 3 if et in (3, 6) else 4 if et in (4, 8, 9) else int(et)
        pts = nodes[elements[i][:nc]]
        d = np.hypot(*(pts - np.roll(pts, -1, axis=0)).T)
        lengths.append(np.median(d))
    med_edge = float(np.median(lengths)) if lengths else 0.0
    x_w = float(nodes[:, 0].max() - nodes[:, 0].min())
    n_across = (x_w / med_edge) if med_edge > 0 else 20.0
    return med_edge, max(n_across, 1.0)


def _rendered_edge_px(ax, n_across):
    """Median element edge length in device pixels at the axes' current drawn width
    — the on-screen element size that decides whether two interleaved grids tangle."""
    fig = ax.figure
    try:
        axes_w_px = float(ax.get_window_extent().width)
    except Exception:
        axes_w_px = 0.0
    if axes_w_px <= 1.0:
        axes_w_px = fig.get_size_inches()[0] * fig.dpi * 0.8
    return axes_w_px / max(n_across, 1.0)


def _mesh_pixel_floor_pt(ax):
    """Linewidth floor in points that renders as one full device pixel at the
    figure's dpi (72 pt/inch ÷ dpi). Lines never go below this, so they stay crisp
    instead of smearing into a sub-pixel antialiased haze; density beyond the floor
    is carried by alpha / the boundary-outline fallback, never by thinner geometry."""
    dpi = ax.figure.dpi or 100.0
    return 72.0 / dpi


def _adaptive_mesh_linewidth(ax, fem_data, floor_pt=None):
    """Mesh-line weight from the RENDERED element size, so a dense mesh reads as a
    legible hairline grid instead of fusing into a solid blob while a coarse teaching
    mesh keeps ~its usual weight. The on-screen element size (points) = axes width
    (points) / elements-across; the line is a fixed fraction of that. Calibrated so a
    ~20-element-across mesh renders at ~1.0 pt, then clamped to [pixel floor, 1.5 pt]
    — the floor keeps lines a crisp full device pixel (no sub-pixel blur). Uses the
    axes' current drawn width (tracks the Studio canvas) and the mesh's own edge
    stats (robust to refinement)."""
    med_edge, n_across = _mesh_edge_stats(fem_data)
    if floor_pt is None:
        floor_pt = _mesh_pixel_floor_pt(ax)
    if med_edge <= 0:
        return max(1.0, floor_pt)
    fig = ax.figure
    try:
        axes_w_px = float(ax.get_window_extent().width)
    except Exception:
        axes_w_px = 0.0
    if axes_w_px <= 1.0:
        axes_w_px = fig.get_size_inches()[0] * fig.dpi * 0.8
    axes_w_pts = axes_w_px * 72.0 / fig.dpi
    elem_pts = axes_w_pts / n_across
    lw = 0.030 * elem_pts
    return float(np.clip(lw, floor_pt, 1.5))


def plot_mesh_lines(ax, fem_data, color='black', alpha=1.0, linewidth=None, label=None):
    """
    Plot mesh element boundaries.

    linewidth=None (the default) sizes the line adaptively from the rendered element
    size (:func:`_adaptive_mesh_linewidth`) so dense meshes stay a legible hairline
    grid; pass an explicit value to force a fixed weight.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]

    if linewidth is None:
        linewidth = _adaptive_mesh_linewidth(ax, fem_data)

    lines = []
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        if elem_type == 3:  # Triangle
            # Add triangle edges
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[0])]
        elif elem_type == 4:  # Quadrilateral
            # Add quad edges
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[3]), (elem[3], elem[0])]
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[0])]
        elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
            edges = [(elem[0], elem[1]), (elem[1], elem[2]), (elem[2], elem[3]), (elem[3], elem[0])]
        else:
            continue
        
        for edge in edges:
            line_coords = nodes[[edge[0], edge[1]]]
            lines.append(line_coords)
    
    if lines:
        lc = LineCollection(lines, colors=color, alpha=alpha, linewidths=linewidth, label=label, gid='MESH')
        ax.add_collection(lc)


def _plot_boundary_outline(ax, fem_data, color='0.55', alpha=0.6, linewidth=1.0,
                           linestyle='-', label=None):
    """Draw only the mesh's outer boundary (domain outline), no interior element
    edges — the stand-in for the original grid so it never tangles with the deformed
    grid drawn on top. ``linestyle`` defaults to solid; the deformation panel passes
    '--' for the dashed undeformed-extent outline (Griffiths & Lane convention)."""
    nodes = fem_data["nodes"]
    segs = [[nodes[a], nodes[b]] for a, b in _get_mesh_boundary(fem_data)]
    if segs:
        lc = LineCollection(segs, colors=color, alpha=alpha, linewidths=linewidth,
                            linestyles=linestyle, label=label, gid='MESH')
        ax.add_collection(lc)


#: What a pile is drawn in wherever its geometry is shown: the package-wide pile
#: color (xslope.style's "piles"), so a pile looks the same on every figure.
PILE_COLOR = 'green'

#: What a pile is drawn in where a figure shows it DEFORMED beside its original
#: position. The deformation panel already draws the deformed reinforcement in
#: red over the original in gray, so red on that panel means "this is the
#: deformed configuration" and not "this is a reinforcement line" — the
#: reinforcement's own geometry color is gray. Original and deformed piles were
#: both drawn in green and could not be told apart at any exaggeration.
PILE_DEFORMED_COLOR = 'red'


def block_grid_default(fem_data):
    """Whether the deformed-blocks panel draws its element grid by default.

    The grid comes off past :data:`JOINT_TICK_MAX_LINES` jointed lines — the
    same count at which the section drawings drop their joint ticks — because
    on a generated network the blocks are a few elements each and the grid
    buries the block outlines that are the whole reading. Below it the grid
    shows how each block deformed inside its faces. Studio reads this to set
    the "Element edges" box when a jointed result comes up; the user can then
    set the box either way.
    """
    jd = (fem_data or {}).get("joint_data") or {}
    if not jd.get("n"):
        return True
    n_jlines = len(np.unique(np.asarray(jd["line_id"], dtype=int)))
    return n_jlines <= JOINT_TICK_MAX_LINES


def _barless_mask(fem_data, n):
    """Per-1D-element: True where the element belongs to a joint line with no bar.

    All False on a model with no joints sheet, and on a solution read back from a
    sidecar whose fem_data predates the key.
    """
    m = np.asarray((fem_data or {}).get("barless_1d_mask",
                                        np.zeros(n, dtype=bool)), dtype=bool)
    return m if len(m) == n else np.zeros(n, dtype=bool)


def plot_reinforcement_lines(ax, fem_data, solution, color='red', alpha=1.0,
                             linewidth=2, label=None, pile_color=PILE_COLOR):
    """
    Plot reinforcement and pile elements as lines with distinct colors.

    ``color`` is the reinforcement color; ``pile_color`` the pile color, which
    defaults to the package-wide green. A caller drawing the same members twice
    — original and deformed — passes a different color for each configuration on
    BOTH kinds, or the two overlays are indistinguishable.
    """
    if 'elements_1d' not in fem_data:
        return

    nodes = fem_data["nodes"]
    elements_1d = fem_data["elements_1d"]
    element_types_1d = fem_data["element_types_1d"]
    pile_elem_mask = fem_data.get("pile_elem_mask", np.zeros(len(elements_1d), dtype=bool))
    # A bar-less joint line's 1D elements are not a member and are not drawn as
    # one: the line's own state is drawn on it by plot_joint_states.
    barless = _barless_mask(fem_data, len(elements_1d))

    reinf_lines = []
    pile_lines = []
    for i, elem in enumerate(elements_1d):
        elem_type = element_types_1d[i]
        if elem_type >= 2:
            if barless[i]:
                continue
            line_coords = nodes[elem[:2]]
            if pile_elem_mask[i]:
                pile_lines.append(line_coords)
            else:
                reinf_lines.append(line_coords)

    if reinf_lines:
        lc = LineCollection(reinf_lines, colors=color, alpha=alpha, linewidths=linewidth, label=label, gid='REINFORCEMENT')
        ax.add_collection(lc)
    if pile_lines:
        pile_label = label.replace('Reinforcement', 'Pile') if label and 'Reinforcement' in label else None
        lc = LineCollection(pile_lines, colors=pile_color, alpha=alpha, linewidths=linewidth + 1, label=pile_label, gid='PILES')
        ax.add_collection(lc)


#: The legend entries that state something about a member's FORCE. Every one of
#: them is a claim read off a solved array, so none may appear over a solution
#: that carries no such array — see :func:`_member_forces_in_solution`. Named
#: once here so ``test_a_member_overlay_claims_no_force_it_was_not_given`` can
#: pin their absence without restating the strings.
MEMBER_FORCE_LEGEND_LABELS = (
    'Inactive (no tension)',
    'At residual (Tres)',
    'Ruptured',
)

#: What a member drawn as geometry alone is called in the legend: the kind of
#: member it is, and nothing about what it carries.
REINFORCEMENT_GEOMETRY_LABEL = 'Reinforcement line'
PILE_GEOMETRY_LABEL = 'Pile line'

#: The neutral pair a geometry-only member is drawn in — an outline and a core,
#: the same weights the classified draws use, in one color that ranks nothing.
_GEOMETRY_MEMBER_COLOR = '#BBBBBB'


def _elem_flags(solution, key, n):
    """A per-1D-element boolean array from ``solution``, length ``n``.

    A solution that never recorded the flag, or recorded it at some other
    length, yields all-False: the state is unknown, and an unknown state is one
    the figure does not mark.
    """
    values = (solution or {}).get(key)
    if values is None:
        return np.zeros(n, dtype=bool)
    values = np.asarray(values, dtype=bool)
    return values if values.shape == (n,) else np.zeros(n, dtype=bool)


def _member_forces_in_solution(solution, key):
    """Whether ``solution`` actually carries the solved force array ``key``.

    A solution reloaded from companion files written before the member results
    existed has the nodal and element fields and nothing else. Substituting
    zeros for the array that is missing does not produce a neutral drawing: it
    produces a confident one. Every bar classifies as carrying no tension and
    the overlay prints "Inactive (no tension)" over six members whose force was
    never computed. This is the predicate
    :func:`xslope.report._member_forces_recorded` applies to the same arrays
    before it prints a forces table.
    """
    values = solution.get(key)
    return values is not None and len(values) > 0


def plot_reinforcement_forces(ax, fem_data, solution, draw_cbar=True):
    """
    Plot reinforcement elements colored by force level.

    Color scheme:
    - Blue to green to yellow to red: 0 to Tmax (tension force ramp)
    - Magenta: element has softened to its residual capacity Tres
    - Black: element has ruptured — softened with no residual left, carrying
      nothing
    - Green: element carrying no tension (inactive or in compression)

    The two marked states are read from ``softened_1d_elements``, the array the
    solver sets when an element DROPS to its residual capacity. An element that
    has reached its peak capacity and is holding there is a different thing: it
    is at Tmax, not at Tres, and it rides the force ramp at the color its force
    earns. Classifying from ``failed_1d_elements`` instead — the yield latch,
    which the solver sets for reporting the moment an element reaches its cap —
    put every bar that was holding its full capacity under a legend entry
    reading "At residual", which is the one state those bars were not in.

    Where the solution carries no force array for a kind of member, that kind is
    drawn as GEOMETRY ONLY: one neutral color, a legend entry naming the kind,
    no classification and no colorbar. The force colors above are read off a
    solved array, and a solution that never recorded one cannot be colored by it.
    The two kinds are judged separately — a run that solved reinforcement forces
    and no pile forces colors the bars and draws the piles plain.

    draw_cbar=True (default) draws the force colorbar(s) inline on ``ax`` with
    ``colorbar(ax=ax)`` — fine when it is the only colorbar. When a field colorbar
    (e.g. VP shear strain) is also present, pass draw_cbar=False: the force
    colorbar(s) are NOT drawn and their (ScalarMappable, label) specs are returned so
    the caller can lay them out beside the field bar without collision (both via
    make_axes_locatable). Always returns a list of (mappable, label) specs.
    """
    cbar_specs = []
    if 'elements_1d' not in fem_data:
        return cbar_specs

    from matplotlib.colors import LinearSegmentedColormap
    import matplotlib.cm as cm

    nodes = fem_data["nodes"]
    elements_1d = fem_data["elements_1d"]
    reinf_forces_known = _member_forces_in_solution(solution, "forces_1d")
    forces_1d = solution.get("forces_1d", np.zeros(len(elements_1d)))
    t_allow = fem_data.get("t_allow_by_1d_elem", np.ones(len(elements_1d)))
    t_res = fem_data.get("t_res_by_1d_elem", np.zeros(len(elements_1d)))
    softened_1d = _elem_flags(solution, "softened_1d_elements", len(elements_1d))

    # Find global Tmax (max of all t_allow values)
    t_max_global = t_allow.max() if len(t_allow) > 0 else 1.0

    # Custom colormap: blue -> white -> red (coolwarm style)
    force_cmap = LinearSegmentedColormap.from_list(
        'force_ramp', ['#2166ac', '#f7f7f7', '#d73027'], N=256)

    # Classify and draw each element
    normal_lines = []
    normal_colors = []
    tres_lines = []
    pullout_lines = []
    inactive_lines = []

    pile_elem_mask = fem_data.get("pile_elem_mask", np.zeros(len(elements_1d), dtype=bool))
    pile_force_lines = []
    pile_force_colors = []
    forces_pile_lateral = solution.get("forces_pile_lateral", np.array([]))
    pile_forces_known = _member_forces_in_solution(solution, "forces_pile_lateral")

    # Members whose force the solution never recorded: drawn where they are, in
    # one neutral color, named by kind and classified as nothing.
    reinf_geometry_lines = []
    pile_geometry_lines = []

    # Build pile element index mapping: global 1d index -> pile force index
    pile_force_idx = 0

    # A bar-less joint line's 1D elements are the curve the split ran along and
    # not a member: they carry no force, and drawn here they would be classified
    # as members carrying none. The line's own state is drawn by
    # plot_joint_states.
    barless = _barless_mask(fem_data, len(elements_1d))

    for i in range(len(elements_1d)):
        if barless[i]:
            continue
        elem = elements_1d[i]
        coords = nodes[elem[:2]]

        if pile_elem_mask[i]:
            # Pile element — color by lateral (shear) force, where one was solved.
            if not pile_forces_known:
                pile_geometry_lines.append(coords)
            elif pile_force_idx < len(forces_pile_lateral):
                pile_force_lines.append(coords)
                pile_force_colors.append(abs(forces_pile_lateral[pile_force_idx]))
            pile_force_idx += 1
            continue

        if not reinf_forces_known:
            reinf_geometry_lines.append(coords)
            continue

        force = forces_1d[i]
        # Softened: the element dropped off its peak onto whatever residual it
        # was given. With no residual left and no force in it, it has lost
        # everything — the line's own Tres is zero, or the envelope develops
        # nothing where it sits. Bond slip alone never puts an element here: it
        # is perfectly plastic and leaves the ramped capacity standing (see
        # build_fem_data's t_res assignment). This is the same three-part
        # definition :func:`xslope.fem_details.reinforcement_profile` uses, so
        # the overlay and the member detail figure mark the same elements.
        is_softened = softened_1d[i]

        if is_softened and t_res[i] < 1e-6 and force < 1e-6:
            pullout_lines.append(coords)
        elif is_softened:
            tres_lines.append(coords)
        elif force > 1e-6:
            ratio = min(force / t_max_global, 1.0) if t_max_global > 0 else 0.0
            normal_lines.append(coords)
            normal_colors.append(force_cmap(ratio))
        else:
            inactive_lines.append(coords)

    # Draw the members whose force was never solved: geometry, neutral, named by
    # kind. No ramp, no state, no colorbar — there is nothing to color them by.
    for geometry_lines, geometry_label in ((reinf_geometry_lines, REINFORCEMENT_GEOMETRY_LABEL),
                                           (pile_geometry_lines, PILE_GEOMETRY_LABEL)):
        if not geometry_lines:
            continue
        lc_outline = LineCollection(geometry_lines, colors='black', linewidths=4.5,
                                    alpha=0.9, zorder=3.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(geometry_lines, colors=_GEOMETRY_MEMBER_COLOR, linewidths=3,
                            alpha=0.9, zorder=4)
        ax.add_collection(lc)
        ax.plot([], [], '-', color=_GEOMETRY_MEMBER_COLOR, linewidth=3, alpha=0.9,
                label=geometry_label)

    # Draw inactive elements (green, solid)
    if inactive_lines:
        lc_outline = LineCollection(inactive_lines, colors='black', linewidths=4.5, alpha=0.9, zorder=3.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(inactive_lines, colors='#00CC00', linewidths=3, alpha=0.9, zorder=4)
        ax.add_collection(lc)
        ax.plot([], [], '-', color='#00CC00', linewidth=3, alpha=0.9, label='Inactive (no tension)')

    # Draw normal tension elements (force-colored)
    if normal_lines:
        lc_outline = LineCollection(normal_lines, colors='black', linewidths=4.5, alpha=0.9, zorder=4.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(normal_lines, colors=normal_colors, linewidths=3, alpha=0.9, zorder=5)
        ax.add_collection(lc)

        # Force colorbar — draw inline, or hand back the spec for collision-free
        # placement beside the field colorbar.
        sm = cm.ScalarMappable(cmap=force_cmap, norm=plt.Normalize(0, t_max_global))
        sm.set_array([])
        # Reinforcement/pile forces are per unit width of slope (force/length). Label
        # once so both the inline colorbar and the deferred stacked-colorbar spec agree.
        reinf_force_label = _fem_cbar_label(fem_data, 'Reinforcement Force', 'force_per_len')
        cbar_specs.append((sm, reinf_force_label))
        if draw_cbar:
            cbar = ax.figure.colorbar(sm, ax=ax, shrink=0.6, pad=0.02)
            cbar.set_label(reinf_force_label, rotation=270, labelpad=15, fontsize=10)

    # Draw elements that softened onto their residual capacity (magenta)
    if tres_lines:
        lc_outline = LineCollection(tres_lines, colors='black', linewidths=4.5, alpha=0.9, zorder=5.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(tres_lines, colors='magenta', linewidths=3, alpha=0.9, zorder=6)
        ax.add_collection(lc)
        ax.plot([], [], '-', color='magenta', linewidth=3, label='At residual (Tres)')

    # Draw pulled-out elements (black, solid)
    if pullout_lines:
        lc_outline = LineCollection(pullout_lines, colors='black', linewidths=4.5, alpha=0.9, zorder=5.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(pullout_lines, colors='black', linewidths=3, alpha=0.9, zorder=6)
        ax.add_collection(lc)
        ax.plot([], [], '-', color='black', linewidth=3, alpha=0.9, label='Ruptured')

    # Draw pile elements colored by lateral (shear) force
    if pile_force_lines:
        from matplotlib.colors import Normalize
        max_lateral = max(pile_force_colors) if pile_force_colors else 1.0
        pile_cmap = plt.cm.Greens
        pile_norm = Normalize(vmin=0, vmax=max_lateral if max_lateral > 0 else 1.0)
        colors = [pile_cmap(pile_norm(v)) for v in pile_force_colors]
        lc_outline = LineCollection(pile_force_lines, colors='black', linewidths=5, alpha=0.9, zorder=5.9)
        ax.add_collection(lc_outline)
        lc = LineCollection(pile_force_lines, colors=colors, linewidths=3.5, alpha=0.9, zorder=6)
        ax.add_collection(lc)
        sm = cm.ScalarMappable(cmap=pile_cmap, norm=pile_norm)
        sm.set_array([])
        pile_force_label = _fem_cbar_label(fem_data, 'Pile Shear Force', 'force_per_len')
        cbar_specs.append((sm, pile_force_label))
        if draw_cbar:
            cbar = ax.figure.colorbar(sm, ax=ax, shrink=0.6, pad=0.02)
            cbar.set_label(pile_force_label, rotation=270, labelpad=15, fontsize=10)

    # Add legend if any special states exist
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        if not _merge_joint_bar_legend(ax, 'bars', handles, labels):
            _tag_legend(ax.legend(loc='lower right', fontsize=9, framealpha=0.9),
                        'bars', handles, labels)

    return cbar_specs


def _tag_legend(leg, role, handles, labels):
    """Mark a legend as the joint key ('joints') or the bars' ('bars')."""
    leg._xslope_role = (role, list(handles), list(labels))
    return leg


def _merge_joint_bar_legend(ax, role, handles, labels):
    """Fold this key into the other's when the joint key and the bars' legend
    share a panel: one legend, joint entries first, in the joint key's corner
    and style. Returns False (draw nothing) when the axes carries no legend
    from the other of the two."""
    prev = getattr(ax.get_legend(), '_xslope_role', None)
    other = 'bars' if role == 'joints' else 'joints'
    if prev is None or prev[0] != other:
        return False
    if role == 'joints':
        h, l = list(handles) + prev[1], list(labels) + prev[2]
    else:
        h, l = prev[1] + list(handles), prev[2] + list(labels)
    leg = _place_joint_key(ax, h, l)
    leg._xslope_role = ('both', h, l)
    return True


def _section_shape(ax):
    """The ground the panel draws, as one shapely geometry in data coordinates:
    the union of every element's corner polygon at each node set the drawer
    registered on ``ax`` (the model's own nodes, plus the deformed ones on the
    deformation panel). Cached on the axes. None when nothing registered."""
    reg = getattr(ax, '_xslope_section', None)
    if reg is None:
        return None
    cached = getattr(ax, '_xslope_section_shape', None)
    if cached is not None:
        return cached
    import shapely
    from .mesh import element_corner_polygons
    fem_data, node_sets = reg
    polys = []
    for nodes_xy in node_sets:
        for poly in element_corner_polygons(fem_data, nodes_xy):
            if poly is not None and len(poly) >= 3:
                polys.append(shapely.Polygon(np.asarray(poly, dtype=float)[:, :2]))
    shape = None
    if polys:
        try:
            shape = shapely.union_all(polys)
        except Exception:
            # GEOS can refuse the overlay on a deformed mesh whose element
            # polygons overlap or fold (RJ-14: "found two shells in EdgeRing
            # list"). The key placer only asks whether a corner box touches the
            # ground, so the unmerged polygons answer that just as well.
            shape = _PolygonList(polys)
    ax._xslope_section_shape = shape
    return shape


class _PolygonList:
    """A stand-in for a shapely geometry when the union cannot be built: the
    element polygons kept apart, answering ``intersects`` as any of them."""

    def __init__(self, polys):
        self._polys = polys

    def intersects(self, other):
        return any(p.intersects(other) for p in self._polys)


def _register_section(ax, fem_data, *node_sets):
    """Tell the key placer which ground this panel draws (see _section_shape)."""
    prev = getattr(ax, '_xslope_section', None)
    sets = list(prev[1]) if prev is not None else []
    sets += [np.asarray(n, dtype=float) for n in node_sets]
    ax._xslope_section = (fem_data, sets)
    ax._xslope_section_shape = None


def _place_joint_key(ax, handles, labels):
    """The joint key, off the section: in the first corner of the axes whose box
    the drawn ground (``_section_shape``) does not reach, or, where no corner is
    clear, below the axes under the tick labels — the rule ``_ssrm_curve_legend``
    applies to the curve. The corner is chosen when the legend is drawn or
    measured, so it is tested against the panel's final limits, which the
    callers set after the drawers return."""
    from matplotlib.legend import Legend
    from matplotlib.legend_handler import HandlerTuple
    from shapely.geometry import box as _box
    leg = ax.legend(handles, labels, loc="upper left", fontsize=8, frameon=True,
                    framealpha=0.92, edgecolor="#cccccc", borderpad=0.6,
                    handlelength=2.6,
                    handler_map={tuple: HandlerTuple(ndivide=1, pad=0.0)})
    draw0, ext0 = leg.draw, leg.get_window_extent

    def _choose(renderer):
        shape = _section_shape(ax)
        inv = ax.transData.inverted()
        for loc in ("upper left", "upper right", "lower right", "lower left"):
            leg._loc = Legend.codes[loc]
            leg.set_bbox_to_anchor(None)
            bb = Legend.get_window_extent(leg, renderer).padded(4)
            (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
            if shape is None or not shape.intersects(
                    _box(min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))):
                return
        # No corner is clear: below the axes, under the x tick labels.
        tb = ax.xaxis.get_tightbbox(renderer)
        ybot = (tb.y0 if tb is not None else ax.bbox.y0) - 4
        yfrac = ax.transAxes.inverted().transform((0.0, ybot))[1]
        leg._loc = Legend.codes["upper center"]
        leg.set_bbox_to_anchor((0.5, yfrac), transform=ax.transAxes)

    def _draw(renderer):
        _choose(renderer)
        return draw0(renderer)

    def _extent(renderer=None):
        r = renderer if renderer is not None else ax.figure._get_renderer()
        _choose(r)
        return ext0(r)

    leg.draw = _draw
    leg.get_window_extent = _extent
    return leg


#: How a joint reads on a results panel. Slip is the only quantity a joint has,
#: so slip is the only thing carried by color; a joint that is not slipping is
#: the neutral gray that says nothing happened, and one that has OPENED is
#: marked rather than colored, because opening is a condition rather than a
#: quantity and a second color ramp on the same line would compete with the
#: field underneath it.
_JOINT_INTACT_COLOR = '#999999'
_JOINT_SLIP_CMAP = 'joint_slip'

#: The slip ramp itself: bright lime through to dark green. The field under this
#: overlay is ``coolwarm`` — blue low, WHITE through the middle, red high — so
#: the ramp has to be a hue the field cannot produce at any of its values; a
#: purple line sat inside the field's own range at both ends and disappeared
#: into it. Every color here is green-dominant, which no coolwarm value is.
#:
#: Both ends were chosen by rendering, against the toppling set where the slip
#: runs from the smallest reading to the largest across a field that goes from
#: dark blue to red through white. A standard ``YlGn`` truncated at its pale end
#: was the other candidate and lost on its low end: its light yellow-green spans
#: went soft exactly where the field is at its white middle. A saturated lime does not — it is far from white at
#: any value, and far from both of the field's ends.
#:
#: Dark at zero and bright at the top: the brightest color marks the largest
#: slip, so the eye lands on the joint that moved the most.
_JOINT_SLIP_COLORS = ('#0a5c1e', '#3fa62c', '#aef000')

#: Nominal weight (points) of a joint span that is NOT slipping — the lightest
#: mark that still says where the surface is. A joint has no width and a network
#: can carry hundreds of them, so weight is the one thing the drawing cannot
#: spend; the floor at one device pixel is applied by the caller so the line
#: stays crisp rather than smearing into a sub-pixel haze.
_JOINT_HAIRLINE_PT = 0.9

#: Nominal weight (points) of a span that IS slipping. Slip is the reading the
#: overlay exists to carry, so it takes the extra weight and the intact spans
#: stay out of the way.
_JOINT_SLIP_PT = 1.6
#: The white gap, in points, between the two thin lines an OPENED stretch is
#: drawn as: the faces drawn apart, along the whole stretch that parted.
_JOINT_OPEN_GAP_PT = 1.4

#: No span carries a white under-stroke on a results panel: a slipping span is
#: its green alone, a closed one plain gray (the hairline on the strain panel,
#: the joint-face width on the block drawing), and white is kept for the one
#: place it means something, the gap down an OPENED stretch.




def solution_has_joint_state(fem_data, solution):
    """True where this model has joints AND this field measured their state.

    A field reloaded from a sidecar, or one captured before the interface
    existed, carries the displacements but none of the joint arrays; reading
    those absent arrays as zeros would report every interface intact, a state
    nothing measured. So the two questions — does the model have joints, did
    this field measure them — are answered together, and every drawing that
    depends on joint state asks this one function.
    """
    from .joint import solution_has_joint_state as _measured
    jd = fem_data.get("joint_data")
    if jd is None or not jd.get("n"):
        return False
    return bool(_measured(solution, jd["n"]))


def _draw_joint_faces(ax, fem_data, solution, nodes_deformed, blocks, lw):
    """Draw the joints on the deformation panel.

    Where this field measured the joints' state they are drawn by
    :func:`plot_joint_states` at the deformed node positions, with the strain
    panel's styling except for one weight: a closed span is gray at ``lw`` (the
    joint-face width), not the hairline, because the thick gray closed joints
    are what make the blocks read as blocks. A slipping span is on the green
    ramp at ``lw`` with no white under-stroke, an opened one is two thin gray
    lines with a white gap, the key goes off the section and the slip
    colorbar's spec is returned for the caller to place. A field that measured no
    joint state draws the faces plain, in the joint's own green, and returns
    nothing.
    """
    if not solution_has_joint_state(fem_data, solution):
        faces = [e for edges in blocks.values() for e in edges]
        if faces:
            ax.add_collection(LineCollection(
                [nodes_deformed[e, :2] for e in faces], colors=JOINT_COLOR,
                linewidths=lw, alpha=1.0, zorder=6.5))
        return []
    return plot_joint_states(ax, fem_data, solution, draw_cbar=False,
                             linewidth=lw, closed_linewidth=lw,
                             nodes=nodes_deformed)


def _draw_block_tints(ax, fem_data, nodes_xy, comp, per_block=False):
    """Fill the deformed mesh with a faint tint, per material zone or per block.

    ``per_block=False`` (default): one tint per MATERIAL zone, the same colors
    the inputs and mesh plots give the zones, so a bonded and a jointed run of
    one section draw alike and the blocks are read from the faces drawn between
    them.

    ``per_block=True``: each block (``comp``, the block index per element from
    :func:`xslope.mesh.block_components`) takes a tint from ``_BLOCK_TINTS`` at
    ``_BLOCK_TINT_ALPHA_BY_BLOCK``, chosen by :func:`_block_tint_indices` so no
    two blocks that share a joint face take the same tint: on a toppling set the
    columns alternate, while a section whose joints stop inside the mass comes
    back as one block under one tint.
    """
    from matplotlib.collections import PolyCollection
    from .mesh import element_corner_polygons
    alpha = _BLOCK_TINT_ALPHA
    if per_block:
        keys = np.asarray(comp, dtype=int)
        tint = _block_tint_indices(fem_data, keys)
        color_of = {c: _BLOCK_TINTS[t] for c, t in tint.items()}
        alpha = _BLOCK_TINT_ALPHA_BY_BLOCK
    else:
        from .style import material_style, resolve_style
        keys = np.asarray(fem_data.get("element_materials",
                                       np.ones(len(fem_data["elements"]))), dtype=int)
        # Mesh material ids are 1-based (gmsh); the style sheet keys by the
        # 0-based mat_id, as the mesh plot does, so the zones take the Inputs
        # view's colors.
        st = resolve_style(None)
        color_of = {int(m): material_style(st, int(m) - 1)["color"]
                    for m in np.unique(keys)}
    polys, colors = [], []
    for poly, k in zip(element_corner_polygons(fem_data, nodes_xy), keys):
        if poly is None:
            continue
        polys.append(poly)
        colors.append(color_of[int(k)])
    if polys:
        ax.add_collection(PolyCollection(
            polys, facecolors=colors, edgecolors='none',
            alpha=alpha, zorder=0.5))


def _block_tint_indices(fem_data, comp):
    """Which of ``_BLOCK_TINTS`` each block takes, as ``{block: tint index}``.

    Two blocks are neighbors when they share a joint face: a node pair of an
    interface element has one node in each. The blocks are visited in order of
    their centroid x starting from the toe side (the end of the section whose
    top is lower), and each takes the first of the first three tints no
    already-colored neighbor holds; the fourth only when all three are taken.
    Visiting from the toe keeps the assignment stable and makes a column set
    alternate.
    """
    comp = np.asarray(comp, dtype=int)
    blocks = [int(b) for b in np.unique(comp)]
    elements = np.asarray(fem_data["elements"], dtype=int)
    nodes = np.asarray(fem_data["nodes"], dtype=float)[:, :2]
    # Every node's block(s), through the elements it belongs to.
    blocks_of = {}
    for e, b in zip(elements, comp):
        for n in e:
            if n >= 0:
                blocks_of.setdefault(int(n), set()).add(int(b))
    nbrs = {b: set() for b in blocks}
    jd = fem_data.get("joint_data") or {}
    if jd.get("n"):
        conn = np.asarray(jd["conn"], dtype=int)
        n_pairs = np.asarray(jd.get("n_pairs", [conn.shape[1] // 2] * len(conn)),
                             dtype=int)
        for row, npr in zip(conn, n_pairs):
            for a, c in zip(row[:npr], row[npr:2 * npr]):
                for ba in blocks_of.get(int(a), ()):
                    for bc in blocks_of.get(int(c), ()):
                        if ba != bc:
                            nbrs[ba].add(bc)
                            nbrs[bc].add(ba)
    # Centroid x of each block (undeformed), and which end is the toe.
    cx = {}
    for b in blocks:
        cx[b] = float(nodes[np.unique(elements[comp == b][elements[comp == b] >= 0]),
                            0].mean())
    x0, x1 = nodes[:, 0].min(), nodes[:, 0].max()
    band = 0.01 * max(x1 - x0, 1e-12)
    top_left = nodes[nodes[:, 0] <= x0 + band, 1].max()
    top_right = nodes[nodes[:, 0] >= x1 - band, 1].max()
    toe_right = top_right < top_left
    order = sorted(blocks, key=lambda b: (-cx[b] if toe_right else cx[b], b))
    tint = {}
    for b in order:
        taken = {tint[n] for n in nbrs[b] if n in tint}
        tint[b] = next((t for t in range(3) if t not in taken), 3)
    return tint


#: Width, in points, of a joint face on the deformation panel. Studio's display
#: panel overrides it per view ("Joint width"); a face reads at this weight on a
#: page figure where the 1.6 pt trace of the inputs plot was too thin to see.
JOINT_FACE_LINEWIDTH = 2.6

#: How far, in points, each face of a jointed sheet is drawn from the bar.
_JOINT_FACE_OFFSET_PT = 3.2


def _spans_on_bars(fem_data, spans):
    """Per span, whether its line carries a bar (a jointed reinforcement sheet)
    rather than being a bar-less joint line."""
    n1d = len(fem_data.get("elements_1d", []))
    barless = _barless_mask(fem_data, n1d)
    line_of = np.asarray(fem_data.get("element_materials_1d", np.zeros(n1d)),
                         dtype=int)
    bar_lines = set(int(v) for v in line_of[~barless]) if n1d else set()
    return [int(r["line"]) in bar_lines for r in spans]


def _offset_sheet_spans(ax, coords, slipping, slips, on_bar, opened=None):
    """Draw a jointed sheet's spans as two lines, one each side of the bar.

    The offset is fixed in points and applied in display space, so it is the
    same width at any scale and stays perpendicular to the sheet whatever the
    axes' aspect."""
    if opened is None:
        opened = np.zeros(len(coords), dtype=bool)
    if not any(on_bar):
        return coords, slipping, slips, np.asarray(opened, dtype=bool)
    d_px = _JOINT_FACE_OFFSET_PT * (ax.figure.dpi or 100.0) / 72.0
    to_disp = ax.transData.transform
    to_data = ax.transData.inverted().transform
    out_c, out_s, out_v, out_o = [], [], [], []
    for c, sl, v, ob, op in zip(coords, slipping, slips, on_bar, opened):
        if not ob:
            out_c.append(c); out_s.append(sl); out_v.append(v); out_o.append(op)
            continue
        p = to_disp(np.asarray(c, dtype=float))
        t = p[1] - p[0]
        L = float(np.hypot(*t))
        if L <= 0.0:
            continue
        nrm = np.array([-t[1], t[0]]) / L * d_px
        for sgn in (1.0, -1.0):
            out_c.append(to_data(p + sgn * nrm)); out_s.append(sl); out_v.append(v)
            out_o.append(op)
    return (out_c, np.asarray(out_s, dtype=bool), np.asarray(out_v, dtype=float),
            np.asarray(out_o, dtype=bool))


def _joint_spans(fem_data, solution, nodes=None):
    """One record per station span of every jointed line: where it is, what state
    it is in, and how far the two faces have slid.

    A span carries TWO joint elements — the soil above against the bar, and the
    bar against the soil below — and they stand on the same chord, so they are
    read together: the span's state is the worse of the two and its slip is the
    larger. Drawing them separately would put one line exactly on top of the
    other and report whichever happened to be drawn last.

    ``nodes`` (default the model's own) are the positions the spans are drawn
    at; the deformation panel passes the deformed ones. Each record also
    carries ``faces``: every distinct face of the span's elements at those
    positions, so a panel that shows the faces apart can draw each.
    """
    if not solution_has_joint_state(fem_data, solution):
        return []      # no joint, or a saved field that measured none of them
    jd = fem_data["joint_data"]
    conn = np.asarray(jd["conn"], dtype=int)
    side = np.asarray(jd["side"], dtype=int)
    nodes = np.asarray(fem_data["nodes"] if nodes is None else nodes, dtype=float)
    n = int(jd["n"])
    slip = np.asarray(solution.get("joint_slip", np.zeros((n, 3))), dtype=float)
    opened = np.asarray(solution.get("joint_open", np.zeros((n, 3), dtype=bool)))
    slipping = np.asarray(solution.get("joint_slipping",
                                       np.zeros((n, 3), dtype=bool)))
    if len(slip) != n or len(opened) != n or len(slipping) != n:
        return []
    w = np.asarray(jd["w"], dtype=float) > 0.0
    spans = {}
    for i in range(n):
        bar = conn[i, 3:6] if side[i] == 1 else conn[i, 0:3]
        key = tuple(sorted(int(v) for v in bar))
        rec = spans.get(key)
        if rec is None:
            rec = spans[key] = {
                "line": int(jd["line_id"][i]),
                # the element's three stations: start, end, midside
                "xy": nodes[conn[i, 0:3], :2],
                "open_st": np.zeros(3, dtype=bool),
                "slip_st": np.zeros(3, dtype=bool),
                "slip_v": np.zeros(3, dtype=float),
                "faces": {}}
        for f in (conn[i, 0:3], conn[i, 3:6]):
            rec["faces"].setdefault(tuple(sorted(int(v) for v in f)),
                                    [int(v) for v in f])
        active = w[i]
        rec["open_st"] |= (opened[i] & active)
        rec["slip_st"] |= (slipping[i] & active)
        rec["slip_v"] = np.maximum(rec["slip_v"],
                                   np.where(active, np.abs(slip[i]), 0.0))
    # Each station span is drawn as its two halves, start-to-midside and
    # midside-to-end, so a state can be read at the resolution the element
    # measured it. A half has OPENED only when both of its stations have — a
    # single parted station between two that are still in contact is below
    # what the drawing can honestly show — and a half that has not opened is
    # slipping when either of its stations is.
    out = []
    for rec in spans.values():
        xy, op, sl, sv = rec["xy"], rec["open_st"], rec["slip_st"], rec["slip_v"]
        for (p, q) in ((0, 2), (2, 1)):
            is_open = bool(op[p] and op[q])
            faces = [np.array([nodes[f[p], :2], nodes[f[q], :2]])
                     for f in rec["faces"].values()]
            out.append({"line": rec["line"],
                        "coords": np.array([xy[p], xy[q]]),
                        "faces": faces,
                        "open": is_open,
                        "slipping": bool((sl[p] or sl[q]) and not is_open),
                        "slip": float(max(sv[p], sv[q]))})
    return out


def _joint_slip_cmap():
    """The slip ramp, built from :data:`_JOINT_SLIP_COLORS` — see the note
    there for why it is a green one and why it starts saturated."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(
        _JOINT_SLIP_CMAP, list(_JOINT_SLIP_COLORS))


def _joint_slip_panel(fem_data):
    """Whether the strain panel of this model is the JOINT SLIP panel.

    A jointed model whose every material is linear elastic cannot accumulate
    viscoplastic strain anywhere: nothing can yield, and the whole mechanism is
    slip and opening on the interfaces. The field the panel would contour is
    zero by construction, so the panel is given to the joints instead — the body
    flat, the slip overlay carrying the reading, and the slip colorbar the scale.

    The decision is read from the MATERIALS, never from the size of the field.
    A model draws the same panel whatever a particular solve happened to leave in
    it, and a nearly-zero strain field on a model that could have yielded still
    draws as the strain it is.
    """
    if not (fem_data.get("joint_data") or {}):
        return False
    names = [str(n) for n in (fem_data.get("material_names") or [])]
    elastic = {str(n) for n in (fem_data.get("elastic_materials") or [])}
    return bool(names) and all(n in elastic for n in names)


def plot_joint_states(ax, fem_data, solution, draw_cbar=True, linewidth=None,
                      nodes=None, closed_linewidth=None):
    """Draw the joint (interface) elements colored by their slip.

    A joint has no strain, so it appears in a shear-strain field only through
    what it does to the soil beside it. This is the joint's own reading, and it
    is drawn the same way on the strain panel and on the deformation panel, so
    that a network of hundreds of traces still leaves the panel legible:

    * a span that is closed (not slipping) is neutral gray — nothing happened
      there, and it says so quietly. Its weight is ``closed_linewidth``: None
      (the strain panel and the joints' own panel) is the hairline,
      :data:`_JOINT_HAIRLINE_PT`; the block drawing passes the joint-face
      width, because there the thick gray closed joints are what make the
      blocks read as blocks. Either is floored at one device pixel so it stays
      crisp;
    * a span that is slipping is colored by how far its faces have slid, on a
      green ramp the ``coolwarm`` field cannot produce at any of its values (see
      :data:`_JOINT_SLIP_COLORS`), with no white under-stroke; its weight is
      ``linewidth`` — :data:`_JOINT_SLIP_PT` over a strain field (None), the
      joint-face width on the block drawing and on the joints' own panel;
    * an OPENED stretch is drawn as its two faces apart — two gray hairlines
      with a white gap of :data:`_JOINT_OPEN_GAP_PT` between them, on every
      panel — rather than colored, because opening is a condition and not a
      quantity;
    * a jointed reinforcement SHEET is drawn as its two faces, one each side of
      the bar, so the bar keeps the middle;
    * a key names the three states, placed off the section
      (:func:`_place_joint_key`); the colorbar carries the slip, and when
      nothing on the model is slipping there is no colorbar and every joint
      draws gray.

    ``nodes`` are the positions to draw at (the deformation panel passes the
    deformed ones; default the model's own). There, a span that is closed or
    slipping draws each of its faces at its own deformed position, so faces
    that slid apart show apart; an opened span and a sheet's span are drawn
    about the faces' mean line.

    Returns the ``(mappable, label)`` specs, empty on a model with no joint and
    on one where no joint slipped, so a caller that stacks colorbars can place
    this one beside the field bar.
    """
    import matplotlib.cm as cm
    from matplotlib.colors import Normalize

    spans = _joint_spans(fem_data, solution, nodes)
    if not spans:
        return []
    _register_section(ax, fem_data, fem_data["nodes"],
                      *([nodes] if nodes is not None else []))

    floor = _mesh_pixel_floor_pt(ax)
    lw_intact = max(_JOINT_HAIRLINE_PT, floor)
    # A closed span is the hairline, except on the block drawing, which passes
    # the joint-face width: there the thick gray joints outline the blocks.
    lw_closed = max(float(closed_linewidth) if closed_linewidth is not None
                    else _JOINT_HAIRLINE_PT, floor)
    # Over a strain field the slipped lengths stay at _JOINT_SLIP_PT so the
    # field is not buried; the block drawing and the joints' own panel pass the
    # joint-face width (Studio's Joint width sets it).
    lw_slip = max(float(linewidth) if linewidth is not None else _JOINT_SLIP_PT,
                  floor)
    on_bar = _spans_on_bars(fem_data, spans)
    slipping = np.array([bool(r["slipping"]) for r in spans])
    slips = np.array([float(r["slip"]) for r in spans])
    opened = np.array([bool(r["open"]) for r in spans])

    cbar_specs = []
    smax = float(slips[slipping].max()) if slipping.any() else 0.0
    if smax > 0.0:
        cmap = _joint_slip_cmap()
        norm = Normalize(vmin=0.0, vmax=smax)
        sm = cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        label = _fem_cbar_label(fem_data, 'Joint slip', 'length')
        cbar_specs.append((sm, label))
        if draw_cbar:
            cbar = ax.figure.colorbar(sm, ax=ax, shrink=0.6, pad=0.02)
            cbar.set_label(label, rotation=270, labelpad=15, fontsize=10)
    else:
        slipping = np.zeros(len(spans), dtype=bool)   # nothing to color

    # What each span draws as. At the model's own nodes a span is its chord.
    # At deformed nodes a closed or slipping bar-less span is each of its faces
    # where it went; an opened span and a sheet's span are the faces' mean line
    # (the sheet's two faces are drawn either side of the bar below, and the
    # opened symbol is itself the two faces apart).
    coords, sl_l, sv_l, op_l, ob_l = [], [], [], [], []
    for r, sl, sv, op, ob in zip(spans, slipping, slips, opened, on_bar):
        if nodes is None:
            lines = [r["coords"]]
        elif ob or op:
            lines = [np.mean(np.asarray(r["faces"]), axis=0)]
        else:
            lines = r["faces"]
        for c in lines:
            coords.append(c); sl_l.append(sl); sv_l.append(sv)
            op_l.append(op); ob_l.append(ob)
    # A span on a jointed SHEET shares its chord with the bar's own overlay,
    # which is three points wide with a black outline: a line drawn down its
    # middle is invisible. So on a bar-carrying line each span is drawn twice,
    # a few points either side of the bar — where the two faces are — and the
    # bar keeps the middle.
    coords, slipping, slips, opened = _offset_sheet_spans(
        ax, coords, np.asarray(sl_l, dtype=bool), np.asarray(sv_l, dtype=float),
        ob_l, np.asarray(op_l, dtype=bool))
    intact = [c for c, sl, op in zip(coords, slipping, opened) if not sl and not op]
    slid = [c for c, sl, op in zip(coords, slipping, opened) if sl and not op]
    parted = [c for c, op in zip(coords, opened) if op]
    # Opaque throughout: a thin line has no contrast to spare.
    if intact:
        ax.add_collection(LineCollection(
            intact, colors=_JOINT_INTACT_COLOR, linewidths=lw_closed,
            alpha=1.0, zorder=6.5))
    if slid:
        ax.add_collection(LineCollection(
            slid, colors=[cmap(norm(s)) for s, sl, op in zip(slips, slipping, opened)
                          if sl and not op],
            linewidths=lw_slip, alpha=1.0, zorder=6.5))
    # An OPENED stretch is drawn as its two faces apart: a gray line the width
    # of two hairlines and the gap, with a white line the width of the gap down
    # its middle, along the whole stretch that parted.
    gap = max(_JOINT_OPEN_GAP_PT, floor)
    if parted:
        ax.add_collection(LineCollection(
            parted, colors=_JOINT_INTACT_COLOR, linewidths=2 * lw_intact + gap,
            alpha=1.0, zorder=6.55))
        ax.add_collection(LineCollection(
            parted, colors='white', linewidths=gap, alpha=1.0, zorder=6.6))

    # The key: the three states a joint can be in on this panel.
    from matplotlib.lines import Line2D
    handles, labels = [], []
    if intact:
        handles.append(Line2D([0], [0], color=_JOINT_INTACT_COLOR, lw=lw_closed))
        labels.append("closed, no slip")
    if slid:
        handles.append(Line2D([0], [0], color=cmap(0.7), lw=lw_slip))
        labels.append("slipping (color = slip)")
    if parted:
        handles.append((Line2D([0], [0], color=_JOINT_INTACT_COLOR,
                               lw=2 * lw_intact + gap),
                        Line2D([0], [0], color='white', lw=gap)))
        labels.append("opened")
    if handles and not _merge_joint_bar_legend(ax, 'joints', handles, labels):
        _tag_legend(_place_joint_key(ax, handles, labels),
                    'joints', handles, labels)
    return cbar_specs


def plot_reinforcement_force_profiles(fem_data, solution, figsize=(12, 8), save_png=False, dpi=300):
    """
    Plot axial force profiles along each reinforcement line as subplots.
    """
    if 'elements_1d' not in fem_data:
        print("No reinforcement elements found")
        return None, None
    
    nodes = fem_data["nodes"]
    elements_1d = fem_data["elements_1d"]
    element_materials_1d = fem_data["element_materials_1d"]
    forces_1d = solution.get("forces_1d", np.zeros(len(elements_1d)))
    t_allow = fem_data.get("t_allow_by_1d_elem", np.ones(len(elements_1d)))
    t_res = fem_data.get("t_res_by_1d_elem", np.zeros(len(elements_1d)))
    failed_1d = solution.get("failed_1d_elements", np.zeros(len(elements_1d), dtype=bool))
    
    # Group elements by reinforcement line (material ID)
    # A bar-less joint line owns 1D elements but no bar, so it has no force
    # profile to draw: its reading is the interface's, in the joint detail.
    _bl = _barless_mask(fem_data, len(elements_1d))
    unique_lines = np.unique(np.asarray(element_materials_1d)[~_bl])
    n_lines = len(unique_lines)
    
    if n_lines == 0:
        print("No reinforcement lines found")
        return None, None
    
    # Create subplot layout
    if n_lines <= 3:
        fig, axes = plt.subplots(n_lines, 1, figsize=figsize, squeeze=False)
        axes = axes.flatten()
    else:
        rows = int(np.ceil(n_lines / 2))
        fig, axes = plt.subplots(rows, 2, figsize=figsize, squeeze=False)
        axes = axes.flatten()
    
    for line_idx, line_id in enumerate(unique_lines):
        ax = axes[line_idx]
        
        # Get elements for this line
        line_elements = np.where(element_materials_1d == line_id)[0]
        
        if len(line_elements) == 0:
            continue
        
        # Get element positions along the line
        positions = []
        forces = []
        t_allow_line = []
        t_res_line = []
        failed_line = []
        
        for elem_idx in line_elements:
            elem = elements_1d[elem_idx]
            # Use midpoint of element
            mid_point = 0.5 * (nodes[elem[0]] + nodes[elem[1]])
            # Distance along line (simplified - use x-coordinate)
            positions.append(mid_point[0])
            forces.append(forces_1d[elem_idx])
            t_allow_line.append(t_allow[elem_idx])
            t_res_line.append(t_res[elem_idx])
            failed_line.append(failed_1d[elem_idx])
        
        # Sort by position
        sorted_indices = np.argsort(positions)
        positions = np.array(positions)[sorted_indices]
        forces = np.array(forces)[sorted_indices]
        t_allow_line = np.array(t_allow_line)[sorted_indices]
        t_res_line = np.array(t_res_line)[sorted_indices]
        failed_line = np.array(failed_line)[sorted_indices]
        
        # Plot force profile
        ax.plot(positions, forces, 'b-o', linewidth=2, markersize=6, label='Tensile Force')
        ax.plot(positions, t_allow_line, 'g--', linewidth=1, label='Allowable Force')
        
        if np.any(t_res_line > 0):
            ax.plot(positions, t_res_line, 'orange', linestyle='--', linewidth=1, label='Residual Force')
        
        # Mark failed elements
        if np.any(failed_line):
            failed_positions = positions[failed_line]
            failed_forces = forces[failed_line]
            ax.scatter(failed_positions, failed_forces, color='red', s=100, marker='x', 
                      linewidth=3, label='Failed Elements', zorder=10)
        
        # Formatting. Reinforcement forces are per unit width of slope (force/length);
        # label with the declared force_per_len unit, or the bare 'Force' (byte-for-byte
        # as before) when the model declares no unit system.
        ax.set_xlabel('Position along line')
        ax.set_ylabel(_fem_cbar_label(fem_data, 'Force', 'force_per_len'))
        ax.set_title(f'Reinforcement Line {line_id} Force Profile')
        ax.grid(True, alpha=0.3)
        ax.legend()
        
        # Set y-limits to show all relevant values
        max_val = max(np.max(np.abs(forces)), np.max(t_allow_line))
        if max_val > 0:
            ax.set_ylim([-max_val * 0.1, max_val * 1.1])
    
    # Hide unused subplots
    for i in range(n_lines, len(axes)):
        axes[i].set_visible(False)
    
    plt.tight_layout()
    
    if save_png:
        filename = 'plot_reinforcement_force_profiles.png'
        plt.savefig(filename, dpi=dpi, bbox_inches='tight')
    
    return fig, axes


def ssrm_trials(record):
    """The per-trial record a strength reduction run kept, oldest first.

    ``record`` is :func:`xslope.fem.solve_ssrm`'s own result, or the meta sidecar
    a saved run was written with (:func:`xslope.fem.ssrm_run_record` carries the
    trials into it unchanged). Trials with no factor to place are dropped: a
    record is only as good as the numbers in it.
    """
    out = []
    for trial in ((record or {}).get("trials") or []):
        try:
            F = float(trial.get("F"))
        except (TypeError, ValueError):
            continue
        out.append({"F": F,
                    "role": str(trial.get("role") or "bisect"),
                    # 'stable' is the verdict the bisection acted on; a record
                    # written before the hybrid criterion existed carries only
                    # 'converged', which was then the same thing.
                    "stood": bool(trial.get("stable",
                                            trial.get("converged", False)))})
    return out


def ssrm_has_convergence_history(record):
    """True when a run's record holds a search at all: two trials or more.

    A displacement catastrophe run keeps no trial record, and a run restored from
    a file written before the record was persisted keeps none either. The
    displacement curve asks the stricter question, whether the trials carry their
    displacements (:func:`ssrm_curve_unavailable`).
    """
    return len(ssrm_trials(record)) >= 2


def ssrm_interval_history(record):
    """``[(F_lo, F_hi), …]`` — the interval after each trial, in trial order.

    The search is replayed from the roles the trials were solved under, which is
    what :func:`xslope.fem.solve_ssrm` moves its own ends by: a lower-bound trial
    sets the low end whether or not it stood (the bracketing loop lowers it until
    it does), an upper-bound trial sets the high end, and each bisection trial
    moves the end its verdict belongs to. An end not yet established is ``None``.
    """
    lo = hi = None
    history = []
    for trial in ssrm_trials(record):
        if trial["role"] == "lower":
            lo = trial["F"]
        elif trial["role"] == "upper":
            hi = trial["F"]
        elif trial["stood"]:
            lo = trial["F"]
        else:
            hi = trial["F"]
        history.append((lo, hi))
    return history


#: What the fourth finite element results plot is called — in the results view's
#: plot list, in the report's caption for it, and as ``plot_fem_results``'s
#: ``plot_type`` key ``"ssrm_curve"``.
SSRM_CURVE_LABEL = "Displacement vs F"

#: Its title on the figure.
SSRM_CURVE_TITLE = "Displacement vs strength reduction factor"

#: How a trial that did not stand ended, keyed by its ``exit_reason``, as the
#: key names it. A reason not listed was stopped by the iteration limit: the
#: solve stops on equilibrium, on a displacement or divergence test, or there.
_SSRM_CURVE_ENDINGS = {
    "diverging": ("displacements ran away", "v"),
    "disp_limit": ("past the displacement limit", "^"),
    "displacement_limit": ("past the displacement limit", "^"),
    "steady_slip": ("sliding steadily on its joints", "D"),
    "not_slowing": ("did not slow, counted as sliding", "D"),
    "inconclusive": ("still slowing when the limit came, left undecided", "p"),
    "yield_gate": ("settled outside the yield surface", "D"),
    "nonfinite": ("calculation stopped producing numbers", "X"),
}
_SSRM_CURVE_BUDGET = ("stopped at the iteration limit, still moving", "s")
_SSRM_CURVE_STOOD_COLOR = "#1f4e79"
_SSRM_CURVE_FELL_COLOR = "#c62828"


def ssrm_curve_points(record):
    """The trials a strength reduction run recorded a displacement for, sorted by F.

    Each is ``{"F", "max_displacement", "stood", "converged", "ending"}``, where
    ``ending`` is the key's words for how a trial that did not stand ended (None
    for one that stood). A trial with no finite displacement — a record written before trials
    carried one, or a trial whose arithmetic gave out — has no place on the curve
    and is left off it.
    """
    points = []
    for trial in ((record or {}).get("trials") or []):
        if not isinstance(trial, dict):
            continue
        try:
            F = float(trial.get("F"))
            u = float(trial.get("max_displacement"))
        except (TypeError, ValueError):
            continue
        if not (np.isfinite(F) and np.isfinite(u)):
            continue
        if trial.get("stable") is not None:
            stood = bool(trial["stable"])
        elif trial.get("converged") is not None:
            stood = bool(trial["converged"])
        else:
            stood = trial.get("verdict") == "CONVERGED"
        ending = None
        if not stood:
            ending = _SSRM_CURVE_ENDINGS.get(trial.get("exit_reason"),
                                             _SSRM_CURVE_BUDGET)[0]
        converged = bool(trial.get("converged",
                                   trial.get("verdict") == "CONVERGED"))
        points.append({"F": F, "max_displacement": u, "stood": stood,
                       "converged": converged, "ending": ending})
    points.sort(key=lambda p: p["F"])
    return points


def ssrm_curve_unavailable(record):
    """Why ``record`` cannot be drawn as a displacement curve, in one line, or None.

    A single finite element solve keeps no trial record; a run saved before the
    trials carried their displacement keeps trials with nothing to plot.
    """
    trials = (record or {}).get("trials") or []
    if not trials:
        return ("No strength reduction trials are recorded for this result, so "
                "there is no displacement curve to draw.")
    if len(ssrm_curve_points(record)) < 2:
        return ("This run's trials do not record their displacements (it was "
                "saved before they did); solve it again to draw the curve.")
    return None


def _ssrm_curve_legend(ax, handles, labels, title):
    """The key, in the joint-slip panel's styling, in the first corner of the axes
    the drawing leaves empty — tested against the drawn points, the lines joining
    them and the factor-of-safety rule — or, where no corner is clear, in reserved
    space below the axes, in two columns, so the plot keeps its full width."""
    from matplotlib.legend_handler import HandlerTuple
    style = dict(fontsize=8, frameon=True, framealpha=0.92, edgecolor="#cccccc",
                 borderpad=0.6, handlelength=2.6, title=title, title_fontsize=8,
                 handler_map={tuple: HandlerTuple(ndivide=1, pad=0.0)})
    fig = ax.figure
    canvas = fig.canvas
    if not hasattr(canvas, "get_renderer"):
        # A bare Figure (the report's, a test's) has no renderer until a canvas
        # gives it one; Agg is the canvas savefig would use.
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    # Everything drawn, as display points: the markers, the lines sampled along
    # their length, and the vertical rules.
    pts = []
    for line in ax.lines:
        xy = np.column_stack([np.asarray(line.get_xdata(), float),
                              np.asarray(line.get_ydata(), float)])
        if line.get_transform() != ax.transData:
            xy = line.get_transform().transform(xy)
        else:
            xy = ax.transData.transform(xy)
        for a, b in zip(xy[:-1], xy[1:]):
            pts.extend(a + (b - a) * t for t in np.linspace(0.0, 1.0, 24))
        pts.extend(xy)
    pts = np.asarray(pts, float) if pts else np.zeros((0, 2))
    for loc in ("upper left", "lower right", "upper right", "lower left"):
        leg = ax.legend(handles, labels, loc=loc, **style)
        box = leg.get_window_extent(renderer).padded(4)
        inside = ((pts[:, 0] >= box.x0) & (pts[:, 0] <= box.x1)
                  & (pts[:, 1] >= box.y0) & (pts[:, 1] <= box.y1)) if len(pts) else []
        if not np.any(inside):
            return leg
        leg.remove()
    return ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.16),
                     ncol=2, **style)


def plot_ssrm_curve(ax, record, fs=None, final_interval=None, fem_data=None,
                    show_title=True, show_legend=True, fs_is_lower_bound=None):
    """The maximum displacement of every strength reduction trial against its F.

    One marker per trial, sorted by F. Filled markers are trials in which the
    slope reached equilibrium, joined by a thin line. Open markers are trials
    that were stopped before it did, drawn with no line through them at the
    displacement they had when they were stopped, and the key names how each
    ended. The reported factor of safety is ruled as a vertical line and the
    final bracket is shaded behind it. On a run that found no failure
    (``fs_is_lower_bound``, read off the record when None) the line sits at the
    highest strength the slope was confirmed to stand at and the key reads
    "FS ≥ X", three decimals cut down.

    Read it for its shape. A flat run and a sharp knee is a strength limit. A
    steady climb with no knee means the slope kept moving at every strength the
    search tried, and the factor of safety depends on the iteration limit.

    ``record`` is :func:`xslope.fem.solve_ssrm`'s result or the meta sidecar a
    saved run was written with (:func:`xslope.fem.ssrm_run_record`, restored by
    :func:`xslope.fem.import_fem_meta`). ``fs`` and ``final_interval`` default to
    the record's own. ``fem_data`` supplies the declared length unit for the axis
    label. Raises ``ValueError`` with a one-line reason
    (:func:`ssrm_curve_unavailable`) where the record has fewer than two trials
    with a displacement.
    """
    from matplotlib.lines import Line2D
    why = ssrm_curve_unavailable(record)
    if why:
        raise ValueError(why)
    points = ssrm_curve_points(record)
    if fs is None:
        fs = (record or {}).get("FS")
    if final_interval is None:
        final_interval = (record or {}).get("final_interval")
    if fs_is_lower_bound is None:
        fs_is_lower_bound = bool((record or {}).get("fs_is_lower_bound"))

    us = [p["max_displacement"] for p in points]
    handles, labels = [], []
    stood = [p for p in points if p["stood"]]
    # The line joins only the trials in which the slope reached equilibrium. A
    # trial that was stopped still moving sits where it was when it was stopped,
    # which is not where it was going, and a line through it would read as the
    # displacement going back down.
    if len(stood) > 1:
        ax.plot([p["F"] for p in stood], [p["max_displacement"] for p in stood],
                "-", color="0.45", lw=1.0, zorder=2)
    if stood:
        ax.plot([p["F"] for p in stood], [p["max_displacement"] for p in stood],
                "o", color=_SSRM_CURVE_STOOD_COLOR, ms=6.5, ls="none", zorder=4)
        handles.append(Line2D([0], [0], marker="o", ls="none", ms=6.5,
                              color=_SSRM_CURVE_STOOD_COLOR))
        # A trial the hybrid criterion counted as standing without converging
        # (its displacements had stopped) is still a standing trial, and the key
        # does not claim convergence for it.
        labels.append("reached equilibrium" if all(p["converged"] for p in stood)
                      else "reached equilibrium or stopped moving")
    endings = []
    for p in points:
        if p["ending"] is not None and p["ending"] not in endings:
            endings.append(p["ending"])
    markers = {label: marker for label, marker in
               list(_SSRM_CURVE_ENDINGS.values()) + [_SSRM_CURVE_BUDGET]}
    for ending in endings:
        mine = [p for p in points if p["ending"] == ending]
        ax.plot([p["F"] for p in mine], [p["max_displacement"] for p in mine],
                markers[ending], mfc="white", mec=_SSRM_CURVE_FELL_COLOR, mew=1.5,
                ms=6.5, ls="none", zorder=4)
        handles.append(Line2D([0], [0], marker=markers[ending], ls="none", ms=6.5,
                              mfc="white", mec=_SSRM_CURVE_FELL_COLOR, mew=1.5))
        labels.append(ending)

    if final_interval is not None and len(final_interval) == 2:
        lo, hi = float(final_interval[0]), float(final_interval[1])
        if hi > lo:
            ax.axvspan(lo, hi, color="#7f8c9a", alpha=0.18, lw=0, zorder=1)
            handles.append(Patch(facecolor="#7f8c9a", alpha=0.18, edgecolor="none"))
            labels.append("final bracket")
    if fs is not None:
        ax.axvline(float(fs), color="#1f4e79", ls="--", lw=1.4, zorder=3)
        handles.append(Line2D([0], [0], color="#1f4e79", ls="--", lw=1.4))
        from .fem import ssrm_fs_text
        labels.append(ssrm_fs_text(float(fs), bool(fs_is_lower_bound), 3))

    ax.set_xlabel("Strength reduction factor, F")
    ax.set_ylabel(_fem_cbar_label(fem_data, "Maximum displacement", "length"))
    # Displacement is measured from zero, so the axis is too: a flat branch then
    # reads as flat rather than being stretched to fill the height.
    top = max(us)
    ax.set_ylim(0.0, top * 1.1 if top > 0 else 1.0)
    ax.margins(x=0.06)
    ax.grid(alpha=0.25)
    if show_title:
        ax.set_title(SSRM_CURVE_TITLE, fontsize=12, pad=15)
    if show_legend and handles:
        title = ("open marker: where the trial was when it was stopped, "
                 "still moving"
                 if endings else None)
        _ssrm_curve_legend(ax, handles, labels, title)
    return ax


#: Each element type's sub-triangles over its corner AND midside nodes, so a
#: quadratic element's contours follow its own nodes rather than its corners only.
_SUBTRIANGLES = {
    3: ((0, 1, 2),),
    4: ((0, 1, 2), (0, 2, 3)),
    6: ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)),
    8: ((0, 4, 7), (4, 1, 5), (5, 2, 6), (6, 3, 7), (4, 5, 6), (4, 6, 7)),
    9: ((0, 4, 8), (4, 1, 8), (1, 5, 8), (5, 2, 8), (2, 6, 8), (6, 3, 8), (3, 7, 8), (7, 0, 8)),
}


def _material_edges(fem_data):
    """Corner-to-corner element edges that lie on a material boundary or on the
    outside of the mesh, as an (n, 2, 2) array of segments."""
    nodes = np.asarray(fem_data["nodes"], dtype=float)
    em = np.asarray(fem_data["element_materials"], dtype=int)
    seen = {}
    for i, elem in enumerate(fem_data["elements"]):
        n_corner = 3 if fem_data["element_types"][i] in (3, 6) else 4
        c = [int(k) for k in elem[:n_corner]]
        for a, b in zip(c, c[1:] + c[:1]):
            key = (a, b) if a < b else (b, a)
            seen.setdefault(key, []).append(int(em[i]))
    segs = [nodes[list(k)] for k, mats in seen.items()
            if len(mats) == 1 or len(set(mats)) > 1]
    return np.array(segs) if segs else np.zeros((0, 2, 2))


#: Material boundaries over a result: thin and neutral, so they read against any
#: color ramp without competing with it, under the members and joints. Over the
#: deformed grid, whose lines are as dark, they are told apart by weight.
MATERIAL_BOUNDARY_COLOR = "0.15"
MATERIAL_BOUNDARY_WIDTH = 0.9
MATERIAL_BOUNDARY_WIDTH_OVER_GRID = 2.2


def draw_material_boundaries(ax, fem_data, linewidth=MATERIAL_BOUNDARY_WIDTH):
    """Draw the material zone boundaries and the outside of the mesh on ``ax``
    as dark lines, at the positions ``fem_data["nodes"]`` gives (pass a copy
    with displaced nodes to draw them on a deformed mesh)."""
    ax.add_collection(LineCollection(
        _material_edges(fem_data), colors=MATERIAL_BOUNDARY_COLOR,
        linewidths=linewidth, zorder=3, gid="MATERIAL_BOUNDARIES"))


def plot_pore_pressure(ax, fem_data, show_mesh=False, show_water_table=True,
                       levels=20, colormap=PORE_PRESSURE_CMAP, draw_cbar=True,
                       vmax=None, dry_color="white", interval=None):
    """Filled contours of the pore pressure the solver gives each element.

    The field comes from :func:`xslope.fem.pore_pressure_by_material` and is
    contoured one material at a time, so a boundary between materials whose water
    comes from different sources stays a sharp step instead of a ramp averaged
    across it. Each material's signed field is contoured and everything at or
    below zero is drawn in ``dry_color``, apart from the ramp, so dry ground reads
    as dry with any ramp and the edge of the wet zone is the water table itself.

    Material boundaries are drawn as thin dark lines. With ``show_water_table``,
    the piezometric line is drawn as the inputs plot draws it, where a material
    reads it, and a seepage solution's phreatic surface as the seepage view draws
    it, a black line, where a material takes its water from seepage.

    ``interval``, when given, is the contour interval in the model's pressure units
    and replaces ``levels``: the bands run from zero up past the largest pressure
    in steps of ``interval``.

    Returns the contour mappable (None when the whole model is dry), so a caller
    can place the colorbar itself with ``draw_cbar=False``.
    """
    import matplotlib.tri as mtri
    from .fem import pore_pressure_by_material

    nodes = np.asarray(fem_data["nodes"], dtype=float)
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    by_mat = pore_pressure_by_material(fem_data)

    def own_nodes(p):
        return np.unique(np.concatenate([np.asarray(elements[e][:element_types[e]])
                                         for e in p["elements"]]))

    top = max((float(p["u"][own_nodes(p)].max()) for p in by_mat), default=0.0)
    if vmax is not None:
        top = float(vmax)
    mappable = None
    if top > 0:
        # The first level sits just above zero, so zero and below -- dry -- is the
        # ramp's "under" color.
        if interval is not None and interval > 0:
            lv = np.arange(int(np.ceil(top / interval)) + 1) * float(interval)
            if len(lv) < 2:
                lv = np.array([0.0, float(interval)])
        else:
            lv = np.linspace(0.0, top, levels + 1)
        lv[0] = lv[-1] * 1e-9
        cmap = plt.get_cmap(colormap).copy()
        cmap.set_under(dry_color)
        for p in by_mat:
            tris = [[elements[e][k] for k in sub]
                    for e in p["elements"]
                    for sub in _SUBTRIANGLES.get(int(element_types[e]), _SUBTRIANGLES[3])]
            triang = mtri.Triangulation(nodes[:, 0], nodes[:, 1],
                                        np.asarray(tris, dtype=int))
            cs = ax.tricontourf(triang, p["u_signed"], levels=lv, cmap=cmap,
                                extend="min")
            cs.set_gid("PORE_PRESSURE_CONTOURS")
            mappable = cs
            if (show_water_table and p["source"] == "seep"
                    and p["u_signed"][own_nodes(p)].min() < 0.0
                    < p["u_signed"][own_nodes(p)].max()):
                ph = ax.tricontour(triang, p["u_signed"], levels=[0.0],
                                   colors="black", linewidths=2.0, zorder=4)
                ph.set_gid("PHREATIC")
    else:
        # A dry model: every element is the dry color.
        for e in range(len(elements)):
            n_corner = 3 if element_types[e] in (3, 6) else 4
            ax.add_patch(Polygon(nodes[elements[e][:n_corner]],
                                 facecolor=dry_color, edgecolor="none"))

    if show_mesh:
        plot_mesh_lines(ax, fem_data, color="lightgray", alpha=0.6)
    ax.add_collection(LineCollection(_material_edges(fem_data), colors="0.25",
                                     linewidths=0.8, zorder=3))

    if show_water_table and any(p["source"] == "piezo" for p in by_mat):
        # Drawn as the inputs plot draws it (xslope.plot.plot_piezo_line): the
        # style's piezometric-line color, with the water-level symbol at its middle.
        from .plot import draw_water_level_symbol
        from .style import feature_style, resolve_style
        f1 = feature_style(resolve_style(None), "piezo_line")
        coords = sorted(fem_data.get("piezo_line_coords") or [])
        if len(coords) >= 2:
            xs = np.array([c[0] for c in coords], dtype=float)
            ys = np.array([c[1] for c in coords], dtype=float)
            color = f1.get("color", "b")
            ax.plot(xs, ys, color=color, linewidth=f1.get("linewidth", 2),
                    linestyle=f1.get("linestyle", "-"), zorder=4, gid="PIEZO")
            mid_x = 0.5 * (xs[0] + xs[-1])
            draw_water_level_symbol(ax, mid_x, float(np.interp(mid_x, xs, ys)),
                                    color=color, markersize=8, extra_gap_points=2.0)

    ax.set_aspect("equal")
    ax.autoscale_view()
    if draw_cbar and mappable is not None:
        cbar = ax.figure.colorbar(mappable, ax=ax, pad=0.02)
        cbar.set_label(_fem_cbar_label(fem_data, PORE_PRESSURE_LABEL, "stress"),
                       rotation=270, labelpad=20)
        _label_dry_end(cbar)
        adaptive_colorbar_ticks(ax.figure, cbar)
    return mappable


def plot_strain_contours(ax, fem_data, solution, show_mesh=True, show_reinforcement=True,
                        cbar_shrink=0.8, cbar_labelpad=20, label_elements=False):
    """
    Plot von Mises equivalent strain contours computed from total strains.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    strains = solution.get("strains", np.zeros((len(elements), 4)))
    
    if strains.shape[1] < 3:
        print("Warning: Strain data not available or incomplete")
        return
    
    # Calculate equivalent strain (von Mises equivalent strain)
    # For plane strain: equiv_strain = sqrt(2/3) * sqrt(eps_x^2 + eps_y^2 + eps_x*eps_y + 3/4*gamma_xy^2)
    eps_x = strains[:, 0]
    eps_y = strains[:, 1]
    gamma_xy = strains[:, 2]
    
    equiv_strain = np.sqrt((2/3) * (eps_x**2 + eps_y**2 + eps_x*eps_y + 0.75*gamma_xy**2))
    
    # Plot contours
    _plot_element_contours(ax, fem_data, equiv_strain, 'Equivalent Strain', 
                          show_mesh, show_reinforcement, cbar_shrink, cbar_labelpad, label_elements)


def plot_shear_strain_contours(ax, fem_data, solution, show_mesh=True, show_reinforcement=True,
                              cbar_shrink=0.8, cbar_labelpad=20, label_elements=False, cmap=None,
                              single_panel=False, vmin=None, vmax=None, show_joints=True,
                              joint_linewidth=None):
    """
    Plot viscoplastic max shear strain contours.

    Uses accumulated viscoplastic strains from the solution (vp_shear_strain key).
    Falls back to total shear strain if VP data is not available.

    When ``single_panel`` is True the inline colorbar is suppressed and the contour
    mappable is returned so the caller can place the colorbar manually (sized to the
    plot box). Returns the mappable (or None).

    ``vmin`` / ``vmax`` pin the contour range, for a caller drawing this field at
    more than one state on one scale (:func:`shared_panel_scales`).
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]

    vp_shear_strain = solution.get("vp_shear_strain", None)
    if vp_shear_strain is None:
        # Fallback to total shear strain if VP not available
        strains = solution.get("strains", np.zeros((len(elements), 4)))
        if strains.shape[1] >= 4:
            vp_shear_strain = strains[:, 3]
        else:
            print("Warning: Shear strain data not available")
            return None, []

    # On a model that can only fail on its joints the strain field is zero by
    # construction, and this panel is the joints' (see _joint_slip_panel). The
    # field handed to the contour routine is then an explicit zero rather than a
    # field of numerical dust, so the body draws flat and no scale is invented
    # for something that never happened.
    slip_panel = show_joints and _joint_slip_panel(fem_data)
    panel_label = JOINT_SLIP_PANEL_LABEL if slip_panel else SHEAR_STRAIN_LABEL
    field = (np.zeros(len(elements), dtype=float) if slip_panel
             else vp_shear_strain)

    # show_mesh draws the element edges over the contours (reinforcement is drawn
    # separately below with force-based coloring, so it stays False here).
    mappable = _plot_nodal_contours(ax, fem_data, field, panel_label,
                        show_mesh, False, cbar_shrink, cbar_labelpad,
                        colormap=cmap or 'coolwarm', label_elements=label_elements,
                        draw_cbar=not single_panel, vmin=vmin, vmax=vmax)

    # Draw reinforcement with force-based coloring. When the strain colorbar is
    # deferred (single_panel — placed by plot_fem_results via make_axes_locatable),
    # defer the force colorbar the same way and hand its spec back, so the two bars
    # get separate full-height slots instead of colliding in one.
    # A joint carries no strain of its own, so the contour field says nothing
    # about it. With Show joints on, every jointed model draws every joint on
    # this panel — wall contacts, rock joints and a jointed sheet's two faces
    # either side of its bar — colored by slip, with the slip colorbar beside
    # the field's and the key naming closed / slipping / opened, off the
    # section (plot_joint_states). The deformation panel draws them the same
    # way. On a model whose soil or rock can yield the joints are drawn over
    # the strain field, at the thin over-field width, and the panel keeps its
    # strain title and colorbar; on an all-elastic model the panel is the
    # joints' own (slip_panel), titled Joint slip, and the slipped lengths draw
    # at the joint-face width.
    jointed = bool((fem_data.get("joint_data") or {}).get("n"))
    joint_cbar_specs = (plot_joint_states(
                            ax, fem_data, solution,
                            draw_cbar=not single_panel,
                            linewidth=((joint_linewidth or JOINT_FACE_LINEWIDTH)
                                       if slip_panel else None))
                        if (show_joints and jointed) else [])
    reinf_cbar_specs = []
    if show_reinforcement and 'elements_1d' in fem_data:
        reinf_cbar_specs = plot_reinforcement_forces(
            ax, fem_data, solution, draw_cbar=not single_panel)
    reinf_cbar_specs = joint_cbar_specs + reinf_cbar_specs

    F = solution.get("F", None)
    at_failure = solution.get("_at_failure", False)
    title = panel_label + _failure_words(solution, fs_follows=True)
    # at_failure when plot_fem_results routed this panel onto the at-failure field
    # (field_state='failure', the default): leads with FS, matching the
    # deformation/displace_vector panels so the figure tells one story.
    title = _fs_title(_fallback_clause(solution, title), F,
                      solution.get("_ssrm_fs"), at_failure=at_failure,
                      lower=solution.get("_ssrm_fs_lower", False),
                      undecided=solution.get("_undecided", False))
    ax.set_title(title, fontsize=12, pad=15)
    return mappable, reinf_cbar_specs


def plot_yield_function_contours(ax, fem_data, solution, show_mesh=True, show_reinforcement=True, 
                                cbar_shrink=0.8, cbar_labelpad=20, label_elements=False):
    """
    Plot yield function values (Mohr-Coulomb failure criterion).
    Positive values indicate yielding/failure, negative values indicate elastic state.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    yield_function = solution.get("yield_function", None)
    
    if yield_function is None:
        print("Warning: Yield function data not available in solution")
        # Create dummy data
        yield_function = np.zeros(len(elements))
    
    # Create custom colormap for yield function visualization
    # Strong blue for very negative (very safe), white near zero, red for positive (yielding)
    from matplotlib.colors import LinearSegmentedColormap
    
    # Define color transitions for yield function
    # F < 0: shades of blue/green (elastic/safe)
    # F = 0: white/light gray (critical)
    # F > 0: shades of red (yielding/plastic)
    colors_below = ['#0000FF', '#0066FF', '#00AAFF', '#00DDDD', '#CCCCCC']  # Blue to gray
    colors_above = ['#FFCCCC', '#FF9999', '#FF6666', '#FF3333', '#FF0000', '#CC0000']  # Light red to dark red
    
    # Create custom colormap with sharp transition at F=0
    n_bins = 256
    n_below = int(n_bins * 0.7)  # 70% for negative values
    n_above = n_bins - n_below   # 30% for positive values
    
    from matplotlib.colors import ListedColormap
    colors_below_interp = plt.cm.Blues_r(np.linspace(0.2, 0.9, n_below))
    colors_above_interp = plt.cm.Reds(np.linspace(0.3, 1.0, n_above))
    colors_all = np.vstack([colors_below_interp, colors_above_interp])
    cmap_yield = ListedColormap(colors_all)
    
    # Set visualization bounds - asymmetric to focus on near-yield region
    vmin = -200  # Cap negative values for better contrast
    vmax = 50    # Positive values are more important
    
    # Plot each element as a colored patch
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Polygon
    patches_list = []
    values_list = []
    
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        if elem_type == 3:  # Triangle
            coords = nodes[elem[:3]]
        elif elem_type == 4:  # Quad
            coords = nodes[elem[:4]]
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            coords = nodes[elem[:3]]
        elif elem_type in [8, 9]:  # 8 or 9-node quad - use corner nodes
            coords = nodes[elem[:4]]
        else:
            continue
            
        patch = Polygon(coords, closed=True)
        patches_list.append(patch)
        # Clip values for visualization
        values_list.append(np.clip(yield_function[i], vmin, vmax))
    
    if patches_list:
        # Element edges are baked into the patch collection; gate them on show_mesh
        # (the caller's mesh_on_fields opt-in) so the yield field reads clean by
        # default like the other filled-field panels.
        p = PatchCollection(patches_list, alpha=0.9,
                            edgecolors='gray' if show_mesh else 'none', linewidths=0.3)
        p.set_array(np.array(values_list))
        p.set_cmap(cmap_yield)
        p.set_clim(vmin, vmax)
        ax.add_collection(p)
        
        # Add colorbar with custom ticks
        cbar = ax.figure.colorbar(p, ax=ax, shrink=cbar_shrink)
        cbar.set_label('Yield Function F', rotation=270, labelpad=cbar_labelpad)
        
        # Set custom ticks to highlight key values
        tick_values = [-200, -100, -50, -20, -10, -5, 0, 5, 10, 20, 50]
        tick_labels = ['-200', '-100', '-50', '-20', '-10', '-5', '0', '5', '10', '20', '50']
        # Filter ticks to those within bounds
        valid_ticks = [(v, l) for v, l in zip(tick_values, tick_labels) if vmin <= v <= vmax]
        if valid_ticks:
            tick_values, tick_labels = zip(*valid_ticks)
            cbar.set_ticks(tick_values)
            cbar.set_ticklabels(tick_labels)
        
        # Add a line at F=0
        cbar.ax.axhline(y=0, color='black', linewidth=2)
    
    # Add yield function values as text on elements (if requested or for yielding elements)
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        
        # Get element centroid
        if elem_type == 3:  # Triangle
            elem_nodes = nodes[elem[:3]]
        elif elem_type == 4:  # Quad
            elem_nodes = nodes[elem[:4]]
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            elem_nodes = nodes[elem[:3]]
        elif elem_type in [8, 9]:  # 8 or 9-node quad - use corner nodes
            elem_nodes = nodes[elem[:4]]
        else:
            continue
            
        centroid = np.mean(elem_nodes, axis=0)
        
        # Show values for elements that are close to yielding or already yielding
        # or if label_elements is True
        f_val = yield_function[i]
        
        if label_elements or f_val > -50:  # Show if requested or if close to yielding
            # Format the number based on magnitude
            if abs(f_val) < 10:
                text = f'{f_val:.1f}'
            else:
                text = f'{f_val:.0f}'
            
            # Choose text color based on value
            if f_val > 0:
                color = 'white'  # White on red background
                fontweight = 'bold'
            elif f_val > -10:
                color = 'black'  # Black on light background
                fontweight = 'normal'
            else:
                color = 'white'  # White on blue background
                fontweight = 'normal'
            
            # Only show for elements near yield or if explicitly requested
            if label_elements or f_val > -30:
                ax.text(centroid[0], centroid[1], text,
                       ha='center', va='center', fontsize=5,
                       color=color, fontweight=fontweight, alpha=0.8)
    
    # Outline the yielded elements (the solution's flag, see _yielded_elements)
    yielded = _yielded_elements(solution, len(elements))
    for i, elem in enumerate(elements):
        if yielded[i]:
            elem_type = element_types[i]
            if elem_type == 3:  # Triangle
                coords = nodes[elem[:3]]
            elif elem_type == 4:  # Quad
                coords = nodes[elem[:4]]
            elif elem_type == 6:  # 6-node triangle - use corner nodes
                coords = nodes[elem[:3]]
            elif elem_type in [8, 9]:  # 8 or 9-node quad - use corner nodes
                coords = nodes[elem[:4]]
            else:
                continue
            
            # Close the polygon
            coords = np.vstack([coords, coords[0]])
            ax.plot(coords[:, 0], coords[:, 1], 'k-', linewidth=2.5, alpha=1.0)  # Black border for yielding elements
    
    # Add reinforcement if requested
    if show_reinforcement and 'elements_1d' in fem_data:
        plot_reinforcement_lines(ax, fem_data, solution)
    
    # Add title indicating yield state
    title = ('Yield Function (Red: F>0 Yielding/Plastic, Blue: F<0 Elastic)'
             + _failure_words(solution))
    ax.set_title(_fallback_clause(solution, title), fontsize=12, pad=15)
    
    # Add statistics to the plot
    n_yielding = int(np.sum(yielded))
    n_total = len(yield_function)
    n_critical = np.sum((yield_function > -10) & (yield_function <= 0))  # Near yielding
    
    stats_text = f'Yielding: {n_yielding}/{n_total} elements\n'
    stats_text += f'Critical (F>-10): {n_critical} elements\n'
    stats_text += f'Max F: {np.max(yield_function):.1f}\n'
    stats_text += f'Min F: {np.min(yield_function):.1f}'
    
    ax.text(0.02, 0.98, stats_text,
            transform=ax.transAxes, fontsize=9, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.7))


def _plot_element_contours(ax, fem_data, values, label, show_mesh=True, show_reinforcement=True,
                          cbar_shrink=0.8, cbar_labelpad=20, label_elements=False, colormap='viridis'):
    """
    Plot element-based scalar data as colored patches (one color per element).
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]
    
    # For element-based values, we need to interpolate to nodes or use a different approach
    # Let's use a simpler approach: plot each element as a colored patch
    
    # Create contour plot by directly coloring elements
    if np.max(values) > np.min(values):  # Only plot if there's variation
        # Normalize values for colormap
        vmin, vmax = np.min(values), np.max(values)
        norm = plt.Normalize(vmin=vmin, vmax=vmax)
        cmap = plt.get_cmap(colormap)
        
        # Plot each element as colored patch
        for i, elem in enumerate(elements):
            elem_type = element_types[i]
            color = cmap(norm(values[i]))
            
            if elem_type == 3:  # Triangle
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, facecolor=color, edgecolor='none', alpha=0.8)
                ax.add_patch(triangle)
            elif elem_type == 4:  # Quad
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, facecolor=color, edgecolor='none', alpha=0.8)
                ax.add_patch(quad)
            elif elem_type == 6:  # 6-node triangle - use corner nodes
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, facecolor=color, edgecolor='none', alpha=0.8)
                ax.add_patch(triangle)
            elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, facecolor=color, edgecolor='none', alpha=0.8)
                ax.add_patch(quad)
        
        # Create colorbar using a ScalarMappable
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = ax.figure.colorbar(sm, ax=ax, pad=0.05)
        cbar.set_label(label, rotation=270, labelpad=cbar_labelpad)
        adaptive_colorbar_ticks(ax.figure, cbar)
    else:
        # Uniform values - just color all elements the same
        for i, elem in enumerate(elements):
            elem_type = element_types[i]
            if elem_type == 3:  # Triangle
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, facecolor='lightblue', edgecolor='none', alpha=0.7)
                ax.add_patch(triangle)
            elif elem_type == 4:  # Quad
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, facecolor='lightblue', edgecolor='none', alpha=0.7)
                ax.add_patch(quad)
            elif elem_type == 6:  # 6-node triangle - use corner nodes
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, facecolor='lightblue', edgecolor='none', alpha=0.7)
                ax.add_patch(triangle)
            elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, facecolor='lightblue', edgecolor='none', alpha=0.7)
                ax.add_patch(quad)
    
    # Overlay mesh if requested
    if show_mesh:
        for i, elem in enumerate(elements):
            elem_type = element_types[i]
            if elem_type == 3:  # Triangle
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, fill=False, edgecolor='black', linewidth=0.5, alpha=0.7)
                ax.add_patch(triangle)
            elif elem_type == 4:  # Quad
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, fill=False, edgecolor='black', linewidth=0.5, alpha=0.7)
                ax.add_patch(quad)
            elif elem_type == 6:  # 6-node triangle - use corner nodes
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, fill=False, edgecolor='black', linewidth=0.5, alpha=0.7)
                ax.add_patch(triangle)
            elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, fill=False, edgecolor='black', linewidth=0.5, alpha=0.7)
                ax.add_patch(quad)
    
    # Add reinforcement if requested
    if show_reinforcement:
        elements_1d = fem_data.get("elements_1d", np.array([]).reshape(0, 3))
        if len(elements_1d) > 0:
            for elem in elements_1d:
                if len(elem) >= 2:
                    x_coords = [nodes[elem[0], 0], nodes[elem[1], 0]]
                    y_coords = [nodes[elem[0], 1], nodes[elem[1], 1]]
                    ax.plot(x_coords, y_coords, 'r-', linewidth=2, alpha=0.8)
    
    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data)
    
    ax.set_aspect('equal')


def _nodal_average(fem_data, element_values):
    """Element values averaged onto the nodes — the array the filled-contour
    panels actually contour.

    Split out of :func:`_plot_nodal_contours` so a caller pinning two panels to
    one contour range measures the range on the SAME numbers the panels draw:
    averaging onto nodes narrows an element field, and a range taken off the
    element array would wash the fill out.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]

    nodal_values = np.zeros(len(nodes))
    node_counts = np.zeros(len(nodes))

    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        elem_nodes = elem[:elem_type] if elem_type <= len(elem) else elem

        # Add this element's value to all its nodes
        for node_id in elem_nodes:
            if node_id < len(nodes):
                nodal_values[node_id] += element_values[i]
                node_counts[node_id] += 1

    # Average values at nodes (avoid division by zero)
    valid_nodes = node_counts > 0
    nodal_values[valid_nodes] /= node_counts[valid_nodes]
    return nodal_values


def _plot_nodal_contours(ax, fem_data, element_values, label, show_mesh=True, show_reinforcement=True,
                        cbar_shrink=0.8, cbar_labelpad=20, colormap='viridis', label_elements=False,
                        draw_cbar=True, vmin=None, vmax=None):
    """
    Plot smooth filled contours by averaging element values to nodes and triangulating.

    Returns the contour mappable (or None if the field was uniform / empty) so a
    caller can place the colorbar itself; when ``draw_cbar`` is True (default) the
    colorbar is drawn inline as before.

    ``vmin`` / ``vmax`` pin the contour levels to a range the caller holds several
    panels to (see :func:`shared_panel_scales`); None (default) scales each panel
    to its own field.
    """
    nodes = fem_data["nodes"]
    elements = fem_data["elements"]
    element_types = fem_data["element_types"]

    nodal_values = _nodal_average(fem_data, element_values)

    # Create triangulation for smooth contouring
    triangles = []
    for i, elem in enumerate(elements):
        elem_type = element_types[i]
        if elem_type == 3:  # Triangle
            triangles.append([elem[0], elem[1], elem[2]])
        elif elem_type == 4:  # Quad - split into triangles
            triangles.append([elem[0], elem[1], elem[2]])
            triangles.append([elem[0], elem[2], elem[3]])
        elif elem_type == 6:  # 6-node triangle - use corner nodes
            triangles.append([elem[0], elem[1], elem[2]])
        elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
            triangles.append([elem[0], elem[1], elem[2]])
            triangles.append([elem[0], elem[2], elem[3]])
    
    if not triangles:
        print("No valid elements for contouring")
        return None

    import matplotlib.tri as tri
    triangles = np.array(triangles)
    
    # Create triangulation
    triang = tri.Triangulation(nodes[:, 0], nodes[:, 1], triangles)
    
    # Create smooth contour plot
    mappable = None
    # The range the levels span: the caller's where it pinned one, this field's
    # otherwise. A pinned range is used even where this field is flat inside it —
    # that IS the fact the pair is drawn to show.
    low = np.min(nodal_values) if vmin is None else float(vmin)
    high = np.max(nodal_values) if vmax is None else float(vmax)
    # The colorbar's out-of-range arrows are drawn only where this field really
    # does run past the pinned range — a range that spans the fields it was
    # resolved from clips nothing, and an arrow on it would say it had.
    extend = 'neither'
    if vmin is not None or vmax is not None:
        below = float(np.min(nodal_values)) < low - 1e-12
        above = float(np.max(nodal_values)) > high + 1e-12
        extend = ('both' if below and above else
                  'min' if below else 'max' if above else 'neither')
    if high > low:  # Only plot if there's variation
        levels = np.linspace(low, high, 20)
        cs = ax.tricontourf(triang, nodal_values, levels=levels, cmap=colormap,
                            extend=extend)
        # DXF layer named after the plotted quantity (e.g. "Viscoplastic shear strain").
        cs.set_gid((label or 'CONTOURS').upper().replace(' ', '_') + '_CONTOURS')
        mappable = cs

        # Add colorbar (unless the caller will place it itself — single-panel case).
        # Full frame-height bar (constrained-layout native: no shrink) with
        # height-adaptive, round-valued ticks so the labels never stack.
        if draw_cbar:
            cbar = ax.figure.colorbar(cs, ax=ax, pad=0.02)
            cbar.set_label(label, rotation=270, labelpad=20)
            adaptive_colorbar_ticks(ax.figure, cbar)
    else:
        # Uniform values - just color all elements the same
        uniform_color = plt.get_cmap(colormap)(0.5)
        for triangle_nodes in triangles:
            coords = nodes[triangle_nodes]
            triangle = plt.Polygon(coords, facecolor=uniform_color, edgecolor='none', alpha=0.8)
            ax.add_patch(triangle)

    # Overlay mesh element edges if requested (light gray, matching the element
    # edges drawn on the deformation / displacement-vector plots).
    if show_mesh:
        for i, elem in enumerate(elements):
            elem_type = element_types[i]
            if elem_type == 3:  # Triangle
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, fill=False, edgecolor='lightgray', linewidth=0.5, alpha=0.6)
                ax.add_patch(triangle)
            elif elem_type == 4:  # Quad
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, fill=False, edgecolor='lightgray', linewidth=0.5, alpha=0.6)
                ax.add_patch(quad)
            elif elem_type == 6:  # 6-node triangle - use corner nodes
                coords = nodes[elem[:3]]
                triangle = plt.Polygon(coords, fill=False, edgecolor='lightgray', linewidth=0.5, alpha=0.6)
                ax.add_patch(triangle)
            elif elem_type in [8, 9]:  # 8-node or 9-node quad - use corner nodes
                coords = nodes[elem[:4]]
                quad = plt.Polygon(coords, fill=False, edgecolor='lightgray', linewidth=0.5, alpha=0.6)
                ax.add_patch(quad)

    # Add reinforcement if requested
    if show_reinforcement:
        elements_1d = fem_data.get("elements_1d", np.array([]).reshape(0, 3))
        if len(elements_1d) > 0:
            for elem in elements_1d:
                if len(elem) >= 2:
                    x_coords = [nodes[elem[0], 0], nodes[elem[1], 0]]
                    y_coords = [nodes[elem[0], 1], nodes[elem[1], 1]]
                    ax.plot(x_coords, y_coords, 'r-', linewidth=2, alpha=0.8)

    # Add element labels if requested
    if label_elements:
        _add_element_labels(ax, fem_data)

    ax.set_aspect('equal')
    return mappable
