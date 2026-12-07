"""The flow trace moves particles at the solved speed, seeds them by equal flux,
keeps them in the mesh, and loops without a seam; the animation exporter writes
what it is asked to.

The model is a 10 x 2 rectangle of linear triangles with a head of 10 on the left
face and 0 on the right, so the flow is uniform and horizontal: Darcy velocity
k * 10 / 10 = k. The rows are graded (finer toward mid-height), so equal spacing
of the release points is a property of the flux, not of the mesh. The halves
above and below the row at mid-height can carry different k.

  A. SPEED AND DIRECTION. With k = 1 and speed_scale "true", a particle's
     displacement over a stretch of display time, divided by the model time that
     stretch stands for, is the Darcy velocity (1, 0) to 1e-6; with porosity 0.25 it
     is the seepage velocity (4, 0).
  B. TRUE AND COMPRESSED PACE. With k = 1 below mid-height and 3 above, the top
     layer's particles move 3 times as fast as the bottom's on "true" and sqrt(3)
     times on "sqrt" (to 2%), along the same paths.
  C. EQUAL FLUX SEEDING. The inflow release points carry the solve's whole inflow
     (the reported flowrate, to 1e-9), sit on the inflow face, and are equally
     spaced in y on the uniform model despite the graded rows (to 1e-6); on the
     layered model three quarters of them are in the faster top half (to 1 point:
     the nodal flows spread the jump in k over the two edges beside the
     interface node, about half a point here). Ordering the inflow edges by their
     start point instead of walking them head to tail broke the spacing (0.026 to
     0.072 for 0.050), and so did sharing each node's flow equally between its two
     edges on graded rows.
  D. NOBODY LEAVES THE MESH ALIVE. Every inflow path ends on the outflow face, and
     at 40 frames over the loop every drawn point is inside the mesh or on its
     boundary (to 1e-9 of the model width).
  E. THE LOOP CLOSES. frame(P) is frame(0) exactly, and frame(t + P) is frame(t) at
     random t, for both seed kinds.
  F. THE EXPORTER. save_animation writes a GIF with the animation's frame count,
     endless looping and 50 ms frames at 20 fps. Asked for an MP4 without ffmpeg it
     raises a RuntimeError naming ffmpeg (with ffmpeg it writes a non-empty file).
  G. TRANSIENT EXPORT. earth_dam_tseep's shipped saved frames (read back, not
     re-solved), written by save_transient_animation at 0.5 s a frame: one GIF
     frame per saved frame, 500 ms each, titled with the frame times in order, and
     a written frame matches plot_seep_solution drawn directly with the transient
     view's options (97% of pixels within 8 levels; the rest are anti-aliased
     edges on the GIF's shared palette).
  H. STUDIO'S SAVE ANIMATION. A copy of the same workbook opened in a real Studio
     window (sandboxed settings, offscreen): the transient view's Save animation
     writes the view's frames in the view's order, at the play bar's speed (2x is
     250 ms a frame), drawn with the display panel's current options: with Filled
     contours turned on, a written frame matches a direct render with them on and
     not one with them off. Skipped without PySide6.
  I. SINKS INSIDE THE MESH. The right face made no-flow and a drain of fixed head
     0 put on the interior nodes at x = 7, 0.5 < y < 1.5 (40 columns): every
     inflow particle ends on the drain line (x = 7 to 1e-9, y within the drain)
     and no trip runs past two loops. Before the fix none of them left: they
     hopped across the drain until the trace's cap (1600 display seconds). The
     same with the drain one node of the no-flow right face (x = 10, y = 1): every
     inflow particle ends at that node (to 1e-9); before, none did.
  J. JOINT-SPLIT MESH. The rectangle split along x = 5 (the nodes there copied
     onto the right-hand elements, the map from joint_node_merge as
     build_seep_data records it): the trace is built on the merged nodes and
     every inflow particle crosses the joint and ends on the outflow face. Before
     the fix matplotlib refused the split triangulation ("Triangulation is
     invalid").
  K. NO FLOW. Head 10 on both faces: build_flow_trace raises NoFlowError saying
     nothing flows, instead of animating round-off (max velocity 1e-13).
  L. SPECIFIED FLUX INFLOW. A flux of 0.5 into the top edge over 2 <= x <= 4
     (assemble_flux_nodal, positive into the domain) with the head faces: the
     release points on that stretch of the top edge carry its share of the
     inflow (q * L over the total, to 2 points of 300), the inflow found is the
     flowrate (to 1e-9), and every one of those particles travels into the
     domain and ends on the outflow face.
  M. GIF MEMORY AND CANCEL. Mid-export, the GIF writer holds no full RGB frame:
     what it holds is under a quarter of the frames' raw RGB size (it held all
     of it before). A Cancel raised from the progress callback writes no file
     (before, the partial GIF was written).
  N. HEADS SET BY A TIME SERIES. The drawdown tutorial (Tutorial SEEP-3,
     docs/tutorials/files/xslope_earth_dam_drawdown.xlsx, tri3 at its default
     size): its pool face is a reservoir bound to the 'pool' series, so
     seep_data's bc_type leaves that face free and the steady solve applies it
     at t = 0. The trace reads what the solve applied: the inflow it finds is
     the flowrate (to 1e-9; it found 1e-15 before), every release point is on
     the pool face below the t = 0 pool level, and every inflow particle ends on
     the downstream exit face or toe head boundary.
  O. RE-ENTRANT EXIT CORNER. Rocscience GW-5 (gw005.xlsx, tri3 at 0.5): the
     step face's head boundary rises from a no-flow shelf at the corner (30, 2).
     Every inflow particle ends on an outflow boundary; before the fix 122 of
     525, those released low on the left face, slid along the underside of the
     shelf and stalled 0.3 m short of the corner.
  P. NO STEP THROUGH A SHEET PILE. double_sheetpile (tri3 at its default size)
     and clay_blanket (tri3 at 1.5): no stored path step crosses a boundary edge
     (the piles are thin wedges, a few cm thick near the toe), and at 40 frames
     over the loop no drawn point lies off the mesh (more than 1e-6 of the model
     width). Before the fix 357 and 311 steps cut through a pile, with 45 and
     157 drawn points off the mesh. Particles that reverse in place against a
     pile near its toe end there (the trace reports them as jammed) instead of
     running to the step cap.
  Q. ROUND THE PILE TOE. clay_blanket and sheetpile_s75 (tri3 at their default
     sizes): every inflow path reaches an exit (525 of 525 on each; with the
     crossing check alone 480 and 414 did, the rest jammed at the toe) and no
     step crosses a boundary edge. The toe's corner takes its triangles' other
     corners' mean velocity, a particle blocked by the wall within a step of
     the toe rounds it, and a step's midpoint across a thin pile reads this
     side's flow, not the far face's.
"""
import contextlib
import io
import os
import shutil
import sys
import tempfile

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

import matplotlib
matplotlib.use("Agg")


def _rect(k_bottom=1.0, k_top=1.0, nx=20, L=10.0, H=2.0):
    """A confined rectangle, head 10 on the left face and 0 on the right. Its
    materials carry no unsaturated law (kr0 and h0 blank), which is what makes a
    model with no exit face confined: with a law the solve is saturated-unsaturated,
    and the right end, where the head falls below the top, would desaturate."""
    # Graded rows, finer toward a row at mid-height (the material interface).
    ys = H * np.array([0, .15, .275, .375, .45, .5, .55, .625, .725, .85, 1.0])
    xs = np.linspace(0, L, nx + 1)
    X, Y = np.meshgrid(xs, ys)
    nodes = np.column_stack([X.ravel(), Y.ravel()])

    def nid(i, j):
        return j * (nx + 1) + i
    els, mats = [], []
    for j in range(len(ys) - 1):
        for i in range(nx):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            m = 2 if 0.5 * (ys[j] + ys[j + 1]) > H / 2 else 1
            els += [[a, b, c], [a, c, d]]
            mats += [m, m]
    n = len(nodes)
    bc_type = np.zeros(n, int)
    bc_values = np.zeros(n)
    left = np.isclose(nodes[:, 0], 0.0)
    right = np.isclose(nodes[:, 0], L)
    bc_type[left | right] = 1
    bc_values[left] = 10.0
    return {"nodes": nodes, "elements": np.array(els),
            "element_types": np.full(len(els), 3), "element_materials": np.array(mats),
            "bc_type": bc_type, "bc_values": bc_values, "flux_nodal": np.zeros(n),
            "k1_by_mat": np.array([k_bottom, k_top]), "k2_by_mat": np.array([k_bottom, k_top]),
            "angle_by_mat": np.zeros(2), "kr0_by_mat": np.zeros(2),
            "h0_by_mat": np.zeros(2), "unsat_by_mat": None, "vg_a_by_mat": None,
            "vg_n_by_mat": None, "vg_l_by_mat": None, "unit_weight": 9.81}


def _solve(seep):
    from xslope.seep import run_seepage_analysis
    with contextlib.redirect_stdout(io.StringIO()):
        return run_seepage_analysis(seep)


def _velocity_of(tr, k, dtau):
    """Mean model-time velocity of particle k over dtau of display time from the
    middle of its path (true scale: model time = display time * time_per_s)."""
    pid = tr.path_id[k]
    mid = 0.5 * tr.path_end[pid]
    p = tr._position(np.array([pid, pid]), np.array([mid, mid + dtau]))
    return (p[1] - p[0]) / (dtau * tr.info["time_per_display_second"])


def run():
    from xslope.flow_trace import build_flow_trace, inflow_release_points, TraceField, _nearest_edge
    failures = []

    seep = _rect()
    sol = _solve(seep)
    W = 10.0

    # A. speed and direction
    for por, want in ((None, 1.0), (0.25, 4.0)):
        tr = build_flow_trace(seep, sol, n_particles=200, inflow_share=1.0,
                              speed_scale="true", porosity=por, seed=1)
        ks = np.nonzero(tr.path_end[tr.path_id] > 0.5)[0][:50]
        v = np.array([_velocity_of(tr, k, 0.2) for k in ks])
        err = np.abs(v - [want, 0.0]).max()
        kind = tr.info["velocity_kind"]
        print(f"  A. porosity {por}: {kind} velocity, worst error {err:.2e} (want ({want:g}, 0))")
        if not err < 1e-6:
            failures.append(f"A. porosity {por}: particle velocity off by {err:.3g}")
        if kind != ("darcy" if por is None else "seepage"):
            failures.append(f"A. porosity {por}: velocity kind {kind}")

    # B. layered speeds, true and sqrt
    seep2 = _rect(1.0, 3.0)
    sol2 = _solve(seep2)
    for scale, want in (("true", 3.0), ("sqrt", np.sqrt(3.0))):
        tr = build_flow_trace(seep2, sol2, n_particles=400, inflow_share=1.0,
                              speed_scale=scale, seed=2)
        f = tr.field
        top, bot = [], []
        for k in range(len(tr.path_id)):
            pid = tr.path_id[k]
            y = tr._position(np.array([pid]), np.array([0.0]))[0, 1]
            if tr.path_end[pid] < 0.2:
                continue
            p = tr._position(np.array([pid, pid]), np.array([0.05, 0.15]))
            step = np.hypot(*(p[1] - p[0]))
            # Stay clear of the interface, where the nodal velocity is averaged.
            if y > 1.25:
                top.append(step)
            elif y < 0.75:
                bot.append(step)
        ratio = np.median(top) / np.median(bot)
        print(f"  B. {scale}: top/bottom display speed {ratio:.4f} (want {want:.4f})")
        if not abs(ratio / want - 1) < 0.02:
            failures.append(f"B. {scale}: speed ratio {ratio:.4f}, want {want:.4f}")

    # C. equal-flux seeding
    field = TraceField(seep, sol)
    n = 40
    pts, q_each, q_tot = inflow_release_points(field, n)
    ys = np.sort(pts[:, 1])
    spacing = np.diff(ys)
    print(f"  C. uniform: inflow {q_tot:.12g} vs flowrate {sol['flowrate']:.12g}; "
          f"x within {np.abs(pts[:, 0]).max():.1e} of the face; "
          f"spacing {spacing.min():.6f}..{spacing.max():.6f} (want {2.0 / n:.6f})")
    if not abs(q_tot - sol["flowrate"]) < 1e-9 * sol["flowrate"]:
        failures.append(f"C. inflow found {q_tot} != flowrate {sol['flowrate']}")
    if not np.abs(pts[:, 0]).max() < 1e-3:
        failures.append("C. release points are not on the inflow face")
    if not np.abs(spacing - 2.0 / n).max() < 1e-6:
        failures.append(f"C. release spacing {spacing.min()}..{spacing.max()}, want {2.0 / n}")
    field2 = TraceField(seep2, sol2)
    pts2, _, _ = inflow_release_points(field2, n)
    n_top = int((pts2[:, 1] > 1.0).sum())
    print(f"  C. layered k 1 / 3: {n_top} of {n} release points in the top half (want {0.75 * n:g})")
    if not abs(n_top - 0.75 * n) <= 1:
        failures.append(f"C. layered: {n_top} of {n} release points in the top half")

    # D and E on a mixed trace
    for scale in ("true", "sqrt"):
        tr = build_flow_trace(seep2, sol2, n_particles=300, inflow_share=0.5,
                              speed_scale=scale, seed=3)
        f = tr.field
        inflow = np.nonzero(tr.kind == "inflow")[0]
        ends = np.array([tr._position(np.array([p]), np.array([tr.path_end[p]]))[0]
                         for p in np.unique(tr.path_id[inflow])])
        off_face = np.abs(ends[:, 0] - 10.0).max()
        worst = 0.0
        for t in np.linspace(0, tr.P, 40, endpoint=False):
            seg, _, _ = tr.frame(t)
            p = seg.reshape(-1, 2)
            out = f.locate(p) < 0
            if out.any():
                q = p[out]
                e = _nearest_edge(f, q)
                A, B = f.bnd_pa[e], f.bnd_pb[e]
                d = B - A
                s = np.clip(((q - A) * d).sum(1) / (d * d).sum(1), 0, 1)
                worst = max(worst, float(np.hypot(*(A + d * s[:, None] - q).T).max()))
        print(f"  D. {scale}: inflow paths end within {off_face:.1e} of the outflow face; "
              f"farthest drawn point off the mesh {worst:.1e}")
        if not off_face < 1e-9 * W:
            failures.append(f"D. {scale}: an inflow path ends {off_face:.3g} from the outflow face")
        if not worst <= 1e-9 * W:
            failures.append(f"D. {scale}: a drawn point lies {worst:.3g} outside the mesh")

        s0, a0, r0 = tr.frame(0.0)
        sP, aP, rP = tr.frame(tr.P)
        same = s0.shape == sP.shape and np.array_equal(s0, sP) and np.array_equal(a0, aP)
        rng = np.random.default_rng(4)
        worst_t = 0.0
        for t in rng.random(5) * tr.P:
            s1, a1, _ = tr.frame(t)
            s2, a2, _ = tr.frame(t + tr.P)
            if s1.shape != s2.shape:
                worst_t = np.inf
                break
            worst_t = max(worst_t, float(np.abs(s1 - s2).max(initial=0)),
                          float(np.abs(a1 - a2).max(initial=0)))
        kinds = sorted(set(tr.kind[np.mod(-tr.phase, tr.P) < tr.L]))
        print(f"  E. {scale}: frame(P) == frame(0) {same}; worst frame(t+P) - frame(t) "
              f"{worst_t:.1e}; lit at t=0: {kinds}")
        if not same:
            failures.append(f"E. {scale}: frame(P) differs from frame(0)")
        if not worst_t < 1e-9:
            failures.append(f"E. {scale}: frame(t+P) differs from frame(t) by {worst_t:.3g}")

    # F. the exporter
    from PIL import Image
    from xslope.anim_export import save_animation, ffmpeg_available
    from xslope.plot_seep import animate_flow_trace
    import matplotlib.pyplot as plt
    with tempfile.TemporaryDirectory() as tmp:
        anim = animate_flow_trace(seep, sol, n_particles=100, loop_seconds=1.0, fps=20,
                                  dpi=40, figsize=(4, 2))
        gif = os.path.join(tmp, "t.gif")
        save_animation(anim, gif, fps=20)
        plt.close("all")
        im = Image.open(gif)
        nf, dur, loop = im.n_frames, im.info.get("duration"), im.info.get("loop")
        print(f"  F. GIF: {nf} frames (want 20), {dur} ms a frame (want 50), loop {loop} (want 0)")
        if (nf, dur, loop) != (20, 50, 0):
            failures.append(f"F. GIF has {nf} frames, {dur} ms, loop {loop}")
        mp4 = os.path.join(tmp, "t.mp4")
        has = ffmpeg_available()
        anim = animate_flow_trace(seep, sol, n_particles=50, loop_seconds=0.5, fps=10,
                                  dpi=40, figsize=(4, 2))
        try:
            save_animation(anim, mp4, fps=10)
            ok = has and os.path.getsize(mp4) > 0
            msg = "written" if ok else "written without ffmpeg?"
        except RuntimeError as e:
            ok = (not has) and "ffmpeg" in str(e)
            msg = f"RuntimeError: {e}"
        plt.close("all")
        print(f"  F. MP4 (ffmpeg {'found' if has else 'not found'}): {msg}")
        if not ok:
            failures.append(f"F. MP4 with ffmpeg {'found' if has else 'missing'}: {msg}")
    failures += _sink_checks()
    failures += _joint_check()
    failures += _no_flow_check()
    failures += _flux_check()
    failures += _gif_memory_checks(seep, sol)
    failures += _series_check()
    failures += _reentrant_corner_check()
    failures += _sheet_pile_check()
    failures += _pile_toe_check()
    failures += _transient_checks()
    return failures


def _inflow_ends(tr):
    pids = np.unique(tr.path_id[tr.kind == "inflow"])
    return np.array([tr._XY[tr._last[p]] for p in pids]), tr.path_end[pids]


def _sink_checks():
    from xslope.flow_trace import build_flow_trace
    failures = []
    # I(a). an interior drain line
    s = _rect(nx=40)
    n = s["nodes"]
    right = np.isclose(n[:, 0], 10.0)
    s["bc_type"][right] = 0
    s["bc_values"][right] = 0.0
    drain = np.isclose(n[:, 0], 7.0) & (n[:, 1] > 0.5) & (n[:, 1] < 1.5)
    s["bc_type"][drain] = 1
    s["bc_values"][drain] = 0.0
    sol = _solve(s)
    tr = build_flow_trace(s, sol, n_particles=300, inflow_share=1.0, loop_seconds=8.0)
    ends, trips = _inflow_ends(tr)
    ylo, yhi = n[drain, 1].min(), n[drain, 1].max()
    on = (np.abs(ends[:, 0] - 7.0) < 1e-9) & (ends[:, 1] >= ylo - 1e-9) & (ends[:, 1] <= yhi + 1e-9)
    print(f"  I. interior drain: {tr.info['inflow_exited']} of {tr.info['n_release']} inflow "
          f"particles left, {on.mean():.1%} of the paths end on the drain line; "
          f"longest trip {trips.max():.1f} display s (loop {tr.P:g})")
    if not (on.all() and tr.info["inflow_exited"] == tr.info["n_release"]):
        failures.append(f"I. interior drain: {on.mean():.1%} of the inflow paths end on it, "
                        f"{tr.info['inflow_exited']} of {tr.info['n_release']} left")
    if not trips.max() < 2 * tr.P:
        failures.append(f"I. interior drain: a trip runs {trips.max():.1f} display s")
    # I(b). a drain of one node on a no-flow face
    s = _rect(nx=40)
    n = s["nodes"]
    right = np.isclose(n[:, 0], 10.0)
    s["bc_type"][right] = 0
    s["bc_values"][right] = 0.0
    k = np.nonzero(right & np.isclose(n[:, 1], 1.0))[0]
    s["bc_type"][k] = 1
    sol = _solve(s)
    tr = build_flow_trace(s, sol, n_particles=300, inflow_share=1.0, loop_seconds=8.0)
    ends, trips = _inflow_ends(tr)
    d = np.hypot(ends[:, 0] - 10.0, ends[:, 1] - 1.0)
    print(f"  I. one-node drain: {tr.info['inflow_exited']} of {tr.info['n_release']} left; "
          f"paths end within {d.max():.1e} of the node")
    if not (d.max() < 1e-9 and tr.info["inflow_exited"] == tr.info["n_release"]):
        failures.append(f"I. one-node drain: paths end up to {d.max():.3g} from it, "
                        f"{tr.info['inflow_exited']} of {tr.info['n_release']} left")
    return failures


def _joint_check():
    from xslope.flow_trace import build_flow_trace
    from xslope.seep import joint_node_merge
    seep = _rect()
    nodes, els = seep["nodes"], seep["elements"].copy()
    col = np.nonzero(np.isclose(nodes[:, 0], 5.0))[0]
    copy_of = {int(c): len(nodes) + i for i, c in enumerate(col)}
    right = nodes[els].mean(1)[:, 0] > 5.0
    els[right] = [[copy_of.get(int(v), v) for v in e] for e in els[right]]
    n2 = np.vstack([nodes, nodes[col]])
    merge = joint_node_merge({"nodes": n2, "elements_joint": [[0, 0, 0, 0]]})
    s2 = dict(seep, nodes=n2, elements=els, node_merge=merge,
              bc_type=np.concatenate([seep["bc_type"], np.zeros(len(col), int)]),
              bc_values=np.concatenate([seep["bc_values"], np.zeros(len(col))]),
              flux_nodal=np.zeros(len(n2)))
    sol = _solve(s2)
    try:
        tr = build_flow_trace(s2, sol, n_particles=200, inflow_share=1.0, speed_scale="true")
    except Exception as e:
        print(f"  J. joint-split mesh: {type(e).__name__}: {e}")
        return [f"J. joint-split mesh: {type(e).__name__}: {e}"]
    ends, _ = _inflow_ends(tr)
    starts = np.array([tr._XY[tr._first[p]] for p in np.unique(tr.path_id)])
    crossed = (starts[:, 0] < 1e-3).all() and np.allclose(ends[:, 0], 10.0, atol=1e-9)
    print(f"  J. joint-split mesh: traced on {len(tr.field.nodes)} merged nodes "
          f"({len(n2)} split); every inflow path from x = 0 crosses x = 5 and ends on "
          f"x = 10: {crossed}")
    if len(tr.field.nodes) != len(nodes) or not crossed:
        return [f"J. joint-split mesh: {len(tr.field.nodes)} nodes, crossed {crossed}"]
    return []


def _no_flow_check():
    from xslope.flow_trace import NoFlowError, build_flow_trace
    seep = _rect()
    seep["bc_values"][:] = np.where(seep["bc_type"] == 1, 10.0, 0.0)
    sol = _solve(seep)
    vmax = np.abs(sol["velocity"]).max()
    try:
        build_flow_trace(seep, sol, n_particles=200)
        msg = "built a trace"
        ok = False
    except NoFlowError as e:
        msg = f"NoFlowError: {e}"
        ok = "Nothing flows" in str(e)
    print(f"  K. equal heads (max velocity {vmax:.1e}): {msg}")
    return [] if ok else [f"K. no-flow model: {msg}"]


def _flux_check():
    from xslope.flow_trace import TraceField, build_flow_trace, inflow_release_points
    from xslope.seep import assemble_flux_nodal
    s = _rect()
    qf, x0, x1 = 0.5, 2.0, 4.0
    s["flux_nodal"] = assemble_flux_nodal(
        s["nodes"], s["elements"], s["element_types"],
        [{"coords": [(x0, 2.0), (x1, 2.0)], "flux": qf}], 1e-6)
    sol = _solve(s)
    field = TraceField(s, sol)
    n = 300
    pts, _, q_tot = inflow_release_points(field, n)
    on = (pts[:, 1] > 2.0 - 1e-3) & (pts[:, 0] >= x0 - 1e-9) & (pts[:, 0] <= x1 + 1e-9)
    want = qf * (x1 - x0) / q_tot * n
    tr = build_flow_trace(s, sol, n_particles=n, inflow_share=1.0, seed=5, field=field)
    starts = np.array([tr._XY[tr._first[p]] for p in range(len(tr.path_end))])
    ends = np.array([tr._XY[tr._last[p]] for p in range(len(tr.path_end))])
    top = starts[:, 1] > 2.0 - 1e-3
    deep = ends[top]
    print(f"  L. flux edge: {on.sum()} of {n} release points on it (want {want:.1f}: "
          f"q L = {qf * (x1 - x0):g} of {q_tot:.6g}); inflow found vs flowrate "
          f"{q_tot:.12g} / {sol['flowrate']:.12g}; its particles end on x = 10: "
          f"{np.allclose(deep[:, 0], 10.0, atol=1e-9)} ({len(deep)} paths)")
    failures = []
    if not abs(on.sum() - want) <= 2:
        failures.append(f"L. {on.sum()} release points on the flux edge, want {want:.1f}")
    if not abs(q_tot - sol["flowrate"]) < 1e-9 * sol["flowrate"]:
        failures.append(f"L. inflow found {q_tot} != flowrate {sol['flowrate']}")
    if not (top.sum() == on.sum() and np.allclose(deep[:, 0], 10.0, atol=1e-9)):
        failures.append("L. the flux edge's particles do not all end on the outflow face")
    return failures


def _meshed(path, target=None):
    """A workbook meshed tri3 as the suite meshes it and solved (steady)."""
    from xslope.fileio import load_slope_data
    from xslope.mesh import (build_mesh_from_polygons, extract_size_regions,
                             get_material_polygons)
    from xslope.seep import build_seep_data, run_seepage_analysis
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        sd = load_slope_data(path)
        if target is None:                     # the suite's default: width / 120
            xs = [x for x, _ in sd["ground_surface"].coords]
            target = (max(xs) - min(xs)) / 120
        mesh = build_mesh_from_polygons(get_material_polygons(sd), target, "tri3",
                                        size_regions=extract_size_regions(sd))
        seep = build_seep_data(mesh, sd)
        sol = run_seepage_analysis(seep, tol=1e-4)
    return seep, sol


def _dist_to_polyline(pts, poly):
    poly = np.asarray(poly, dtype=float)
    best = np.full(len(pts), np.inf)
    for A, B in zip(poly[:-1], poly[1:]):
        d = B - A
        s = np.clip(((pts - A) * d).sum(1) / (d * d).sum(), 0, 1)
        best = np.minimum(best, np.hypot(*(A + d * s[:, None] - pts).T))
    return best


def _series_check():
    from xslope.flow_trace import build_flow_trace
    seep, sol = _meshed(os.path.join(_REPO, "docs/tutorials/files/xslope_earth_dam_drawdown.xlsx"))
    tr = build_flow_trace(seep, sol, n_particles=1500)
    q, qin = sol["flowrate"], tr.field.inflow_total_q
    pids = np.unique(tr.path_id[tr.kind == "inflow"])
    starts, ends = tr._XY[tr._first[pids]], tr._XY[tr._last[pids]]
    d_up = _dist_to_polyline(starts, [(0.0, 0.0), (42.0, 18.0)])
    below = starts[:, 1].max() <= 18.0 + 1e-9
    d_down = _dist_to_polyline(ends, [(59.0, 22.0), (105.0, 2.0), (110.0, 0.0)])
    left = tr.info["inflow_exited"] == tr.info["n_release"]
    print(f"  N. series-bound pool face: inflow found {qin:.9g} vs flowrate {q:.9g}; "
          f"release points within {d_up.max():.1e} of the pool face (below the pool: "
          f"{below}); {tr.info['inflow_exited']} of {tr.info['n_release']} left, ending "
          f"within {d_down.max():.1e} of the downstream face")
    failures = []
    if not abs(qin - q) < 1e-9 * q:
        failures.append(f"N. inflow found {qin:.6g}, flowrate {q:.6g}")
    if not (d_up.max() < 1e-2 and below):
        failures.append(f"N. a release point lies {d_up.max():.3g} off the pool face")
    if not (left and d_down.max() < 1e-6 * 110):
        failures.append(f"N. {tr.info['inflow_exited']} of {tr.info['n_release']} left; "
                        f"an end lies {d_down.max():.3g} off the downstream face")
    return failures


def _reentrant_corner_check():
    from xslope.flow_trace import build_flow_trace
    seep, sol = _meshed(os.path.join(_REPO, "docs/verification/files/rocscience_gw/gw005.xlsx"), 0.5)
    tr = build_flow_trace(seep, sol, n_particles=1500)
    f = tr.field
    pids = np.unique(tr.path_id[tr.kind == "inflow"])
    ends = tr._XY[tr._last[pids]]
    # Distance to the nearest OPEN boundary edge (the corner node is on both
    # the head face and the shelf).
    off = np.full(len(ends), np.inf)
    for A, B in zip(f.bnd_pa[f.bnd_open], f.bnd_pb[f.bnd_open]):
        d = B - A
        s = np.clip(((ends - A) * d).sum(1) / (d * d).sum(), 0, 1)
        off = np.minimum(off, np.hypot(*(A + d * s[:, None] - ends).T))
    on_exit = off < 1e-6 * f.width
    print(f"  O. GW-5 step corner: {tr.info['inflow_exited']} of {tr.info['n_release']} "
          f"inflow particles left; {on_exit.sum()} of {len(ends)} paths end on an "
          f"outflow boundary")
    if not (on_exit.all() and tr.info["inflow_exited"] == tr.info["n_release"]):
        return [f"O. GW-5: {tr.info['inflow_exited']} of {tr.info['n_release']} left, "
                f"{(~on_exit).sum()} paths end off an outflow boundary"]
    return []


def _sheet_pile_check():
    from xslope.flow_trace import build_flow_trace, _first_crossing, _nearest_edge
    failures = []
    files = os.path.join(_REPO, "docs/seep/files")
    for name, target in (("xslope_double_sheetpile.xlsx", None), ("xslope_clay_blanket.xlsx", 1.5)):
        seep, sol = _meshed(os.path.join(files, name), target)
        tr = build_flow_trace(seep, sol)
        f = tr.field
        cross = 0
        for p in range(len(tr.path_end)):
            xy = tr._XY[tr._first[p]:tr._last[p] + 1]
            if len(xy) > 1:
                e, t = _first_crossing(f, xy[:-1], xy[1:])
                cross += int(((e >= 0) & (t > 1e-6) & (t < 1 - 1e-6)).sum())
        off = 0
        for t in np.linspace(0, tr.P, 40, endpoint=False):
            q = tr.frame(t)[0].reshape(-1, 2)
            q = q[f.locate(q) < 0]
            if len(q):
                e = _nearest_edge(f, q)
                A, B = f.bnd_pa[e], f.bnd_pb[e]
                d = B - A
                s = np.clip(((q - A) * d).sum(1) / (d * d).sum(1), 0, 1)
                off += int((np.hypot(*(A + d * s[:, None] - q).T) > 1e-6 * f.width).sum())
        i = tr.info
        print(f"  P. {name}{'' if target is None else f' at {target:g}'}: {cross} steps cross "
              f"a boundary edge, {off} drawn points off the mesh; inflow {i['n_release']}: "
              f"{i['inflow_exited']} left, {i.get('inflow_jammed', 0)} jammed at a pile")
        if cross or off:
            failures.append(f"P. {name}: {cross} steps cross a boundary edge, "
                            f"{off} drawn points off the mesh")
    return failures


def _crossing_steps(tr):
    from xslope.flow_trace import _first_crossing
    n = 0
    for p in range(len(tr.path_end)):
        xy = tr._XY[tr._first[p]:tr._last[p] + 1]
        if len(xy) > 1:
            e, t = _first_crossing(tr.field, xy[:-1], xy[1:])
            n += int(((e >= 0) & (t > 1e-6) & (t < 1 - 1e-6)).sum())
    return n


def _pile_toe_check():
    from xslope.flow_trace import build_flow_trace
    failures = []
    files = os.path.join(_REPO, "docs/seep/files")
    for name, want in (("xslope_clay_blanket.xlsx", 525), ("xslope_sheetpile_s75.xlsx", 525)):
        seep, sol = _meshed(os.path.join(files, name))
        tr = build_flow_trace(seep, sol)
        i = tr.info
        cross = _crossing_steps(tr)
        print(f"  Q. {name}: {i['inflow_exited']} of {i['n_release']} inflow paths reach an "
              f"exit (want at least {want}), {i.get('inflow_jammed', 0)} jammed; {cross} steps "
              f"cross a boundary edge")
        if i["inflow_exited"] < want or cross:
            failures.append(f"Q. {name}: {i['inflow_exited']} of {i['n_release']} reach an exit, "
                            f"{cross} steps cross a boundary edge")
    return failures


def _gif_memory_checks(seep, sol):
    import matplotlib.pyplot as plt
    from xslope.anim_export import _compact_gif_writer
    from xslope.plot_seep import animate_flow_trace
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        anim = animate_flow_trace(seep, sol, n_particles=100, loop_seconds=1.0, fps=20,
                                  dpi=40, figsize=(4, 2))
        w = _compact_gif_writer(20, 64)
        seen = {}

        def held(i, total):
            if i == total - 1:
                frames = list(getattr(w, "_frames", []))
                rgb = sum(im.size[0] * im.size[1] * len(im.getbands()) for im in frames)
                rgb += sum(len(d) for _, d in getattr(w, "_packed", []))
                seen["held"], seen["raw"] = rgb, total * 3 * w.frame_size[0] * w.frame_size[1]
        gif = os.path.join(tmp, "m.gif")
        anim.save(gif, writer=w, progress_callback=held)
        frac = seen["held"] / seen["raw"]
        print(f"  M. mid-export the GIF writer holds {frac:.1%} of the frames' raw RGB size")
        if not frac < 0.25:
            failures.append(f"M. the GIF writer holds {frac:.1%} of the frames' RGB size")

        class _Cancel(Exception):
            pass

        def cancel(i, total):
            if i == 5:
                raise _Cancel()
        gif2 = os.path.join(tmp, "c.gif")
        try:
            anim.save(gif2, writer=_compact_gif_writer(20, 64), progress_callback=cancel)
        except _Cancel:
            pass
        plt.close("all")
        wrote = os.path.exists(gif2)
        print(f"  M. cancelled at frame 5: file written {wrote}")
        if wrote:
            failures.append("M. a cancelled export wrote the partial GIF")
    return failures


_TSEEP = os.path.join(_REPO, "docs/seep/files/xslope_earth_dam_tseep")


def _render(seep, frame, opts, figsize, dpi):
    """``frame`` drawn directly by plot_seep_solution, as an RGB array."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from xslope.plot_seep import plot_seep_solution, seep_solution_plot_kwargs
    fig = Figure(figsize=figsize, dpi=dpi)
    FigureCanvasAgg(fig)
    plot_seep_solution(seep, frame, fig=fig, **seep_solution_plot_kwargs(opts))
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    from PIL import Image
    return np.asarray(Image.open(buf).convert("RGB"), dtype=int)


def _gif_frame(path, k):
    from PIL import Image
    im = Image.open(path)
    im.seek(k)
    return np.asarray(im.convert("RGB"), dtype=int)


def _close_fraction(a, b):
    if a.shape != b.shape:
        return 0.0
    return float((np.abs(a - b).max(axis=2) <= 8).mean())


def _transient_checks():
    from PIL import Image
    from xslope.fileio import load_slope_data
    from xslope.seep import build_seep_data, import_transient_solution
    from xslope.plot_seep import save_transient_animation, TRANSIENT_VIEW_OPTIONS
    failures = []
    with contextlib.redirect_stdout(io.StringIO()):
        sd = load_slope_data(_TSEEP + ".xlsx")
        seep = build_seep_data(sd["mesh"], sd, seep_bc=1)
        tr = import_transient_solution(seep, _TSEEP)
    frames = tr["frames"]
    times = [fr["time"] for fr in frames]

    # G. the Python export
    with tempfile.TemporaryDirectory() as tmp:
        gif = os.path.join(tmp, "t.gif")
        info = save_transient_animation(seep, tr, gif, seconds_per_frame=0.5,
                                        figsize=(10, 6), dpi=60)
        im = Image.open(gif)
        nf, dur = im.n_frames, im.info.get("duration")
        want_titles = [f"t = {t:g} " for t in times]
        in_order = all(w in t for w, t in zip(want_titles, info["titles"])) \
            and len(info["titles"]) == len(times)
        k = len(frames) // 2
        close = _close_fraction(_gif_frame(gif, k),
                                _render(seep, frames[k], TRANSIENT_VIEW_OPTIONS, (10, 6), 60))
        print(f"  G. transient GIF: {nf} frames (want {len(frames)}), {dur} ms (want 500), "
              f"titles in time order {in_order}; frame {k} matches a direct render "
              f"at {close:.1%}")
        if nf != len(frames) or dur != 500:
            failures.append(f"G. transient GIF has {nf} frames at {dur} ms")
        if not in_order:
            failures.append(f"G. frame titles {info['titles']} do not follow times {times}")
        if not close >= 0.97:
            failures.append(f"G. a written frame matches the direct render at only {close:.1%}")

    # H. Studio
    try:
        import PySide6  # noqa: F401
    except Exception:
        print("  H. PySide6 not installed: Studio check skipped")
        return failures
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from tools import studio_settings
    failures += studio_settings.isolated(_studio_check)(seep, frames)
    return failures


def _studio_check(seep, frames):
    from PySide6.QtWidgets import QApplication
    from PIL import Image
    from studio.main_window import MainWindow
    failures = []
    src = os.path.dirname(_TSEEP)
    with tempfile.TemporaryDirectory() as tmp:
        for f in os.listdir(src):
            if f.startswith(os.path.basename(_TSEEP)):
                shutil.copy(os.path.join(src, f), tmp)
        mw = MainWindow()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                mw.doc.load(os.path.join(tmp, os.path.basename(_TSEEP) + ".xlsx"))
            for _ in range(10):
                QApplication.processEvents()
            view = mw.transient_seep_view
            if view is None or view.frame_count() != len(frames):
                return [f"H. the transient view did not load the saved frames"]
            panel = mw._display_panels[view]
            panel.fill.setChecked(True)
            view._speed.setCurrentIndex(2)             # 2x
            gif = os.path.join(tmp, "studio.gif")
            info = view.save_animation(path=gif)
            im = Image.open(gif)
            nf, dur = im.n_frames, im.info.get("duration")
            same_order = info is not None and info["times"] == view._times
            w, h = view.canvas.figure.get_size_inches()
            k = len(frames) // 2
            got = _gif_frame(gif, k)
            on = _close_fraction(got, _render(seep, view._frames[k], panel.options(), (w, h), 100))
            off_opts = dict(panel.options(), fill_contours=False)
            off = _close_fraction(got, _render(seep, view._frames[k], off_opts, (w, h), 100))
            print(f"  H. Studio: {nf} frames (want {view.frame_count()}), {dur} ms at 2x "
                  f"(want 250), view's order {same_order}; frame {k} matches the panel's "
                  f"options at {on:.1%}, the same with fill off at {off:.1%}")
            if nf != view.frame_count() or dur != 250 or not same_order:
                failures.append(f"H. Studio wrote {nf} frames at {dur} ms, order kept {same_order}")
            if not (on >= 0.97 and off < 0.9):
                failures.append(f"H. Studio frame vs panel options {on:.1%}, vs fill off {off:.1%}")
        finally:
            mw.doc._dirty = False
            mw.close()
    return failures


if __name__ == "__main__":
    f = run()
    print("\n".join(["FAILED:"] + f) if f else "\nAll flow trace checks passed.")
    sys.exit(1 if f else 0)
