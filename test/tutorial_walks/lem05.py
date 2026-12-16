"""LEM-5, A Weak Layer, Non-Circular: built in Studio from File → New, then the
page's runs.

Walked: the Studio build — the four soils pasted with LEM and FEM ticked after
Add material, the four profile lines drawn on the 2 ft grid after View…, the
piezometric line drawn on the empty Line 1, and the weak-zone generator on the
empty surface (its rows against the page's table, its ramps) — the Run LEM
dialog's fixed Surface label and dimmed circle methods, the Spencer search and
where it left each point, the run along the seam before and after, the base in
the clay, the crest point pulled in past the ramp limit and the refusal, the
circular search from the generated starting circles, and the generated surface
solved alone. Through the engine (the page reports their results, not the
clicks): the two other Movement patterns and the track elevations. Not walked:
the five-method search table (tags).
"""
import re

from tutorial_walks.harness import (StepFailed, click_preview, column, editable,
                                    field, key_preview, labels, page_rows, paste,
                                    preview_range, press, rows, set_field,
                                    set_grid_step, show_parameters_for,
                                    show_preview, tick, value, view_range)

PAGE = "lem05_weak_layer_noncircular.md"
TIMEOUT = 3600

ENGINE = (("Janbu", "janbu"), ("Corps of Engineers", "corps"), ("Lowe & Karafiath", "lowe"),
          ("Spencer", "spencer"), ("Morgenstern-Price", "mprice"))


def _bundle(st):
    b = st.results.get("lem_solution")
    if not b or not b.get("results"):
        raise StepFailed("the run left no solution")
    return b


def _num(s):
    return float(str(s).replace("−", "-"))


def _single(w, sd, method):
    """A single-surface solve of the model's non-circular surface, or None where
    the method finds no solution on it."""
    try:
        b = w.lem(sd, method, analysis="single_surface", surface="noncircular")
    except Exception:
        return None
    fs = (b.get("results") or {}).get("FS")
    return fs if fs is not None and fs == fs else None


def _base_by_mat(df, mat):
    return float(df.loc[df["mat"] == mat, "dl"].sum())


def walk(w):
    p = w.page
    st = w.studio()
    mats = p.table(r"γsat is left blank:")
    lines = [page_rows(p.table(r"\*\*Profile Line %d — material %d" % (i, i))) for i in (1, 2, 3, 4)]
    piezo = page_rows(p.table(r"\*\*Water\*\* — a level piezometric line"))
    surf = page_rows(p.table(r"\*\*The failure surface\*\* — four points"))
    names = [r[0] for r in mats[1:]]

    with w.step("File → New"):
        st.trigger("File", "New")

    with w.step("1. Materials"):
        n = p.count(r"Click\s+\*\*Add material\*\* (\w+) times and paste the four soils")

        def m_act(dlg):
            show_parameters_for(dlg, {"LEM", "FEM"})
            t = editable(dlg)
            for _ in range(n):
                press(dlg, "Add material")
            w.require(t.table.rowCount() == len(mats) - 1, "Add material %d times gives "
                      "%d rows" % (n, t.table.rowCount()))
            paste(t, page_rows(mats), 0, column(t, "name"))
        st.edit("Materials", m_act)
        got = [(m["name"], float(m["gamma"]), float(m["c"]), float(m["phi"]), m["u"])
               for m in st.data["materials"]]
        want = [(r[0], float(r[1]), float(r[4]), float(r[5]), r[13]) for r in mats[1:]]
        w.require(got == want, "the materials saved as %s" % got)

    with w.step("2. Profile lines, drawn"):
        at = p.find(r"### 2\. Profile lines").start()
        depth = p.number(r"set \*\*Max depth \(bottom boundary elevation\):\*\* to\s+`(-?\d+)`")[0]
        view = [float(p.number(r"\*\*%s\*\* to `(-?\d+)`" % k, start=at)[0])
                for k in ("x min", "x max", "y min")]
        step = p.number(r"set the step beside it to `(\d+)`", start=at)[0]
        want = [[(float(r[0]), float(r[1])) for r in pts] for pts in lines]
        offsets = [(3, -2), (-3, 2), (2, 3)]

        def p_act(dlg):
            show_preview(dlg)
            set_field(dlg, "Max depth (bottom boundary elevation)", depth)
            view_range(dlg, *view)
            (x0, x1), (y0, _y1) = preview_range(dlg)
            w.require((x0, x1, y0) == tuple(view), "View… shows x %.1f to %.1f from y %.1f"
                      % (x0, x1, y0))
            tick(dlg, "Grid", True)
            set_grid_step(dlg, step)
            for i, pts in enumerate(want, 1):
                press(dlg, "Add line")
                w.check(value(field(dlg, "Material")) == "%d: %s" % (i, names[i - 1]),
                        "line %d: Material reads %r" % (i, value(field(dlg, "Material"))))
                for (x, y), (dx, dy) in zip(pts, offsets):
                    click_preview(dlg, x, y, dx, dy)
                key_preview(dlg, "Enter")
                got = [tuple(float(v) for v in r[:2]) for r in rows(editable(dlg))]
                w.require(got == pts, "line %d: the clicks wrote %s, not %s" % (i, got, pts))
        st.edit("Profile lines", p_act)
        got = [[tuple(map(float, xy)) for xy in l["coords"]] for l in st.data["profile_lines"]]
        w.require(got == want, "the profile lines saved as %s" % got)
        w.require(float(st.data["max_depth"]) == float(depth), "max depth saved as %s"
                  % st.data["max_depth"])

    with w.step("3. Water, drawn"):
        at = p.find(r"### 3\. Water").start()
        step = p.number(r"Tick \*\*Grid\*\*\s+at step `(\d+)`", start=at)[0]
        m = p.find(r"click \((−?\d+), (−?\d+)\) and \((−?\d+), (−?\d+)\), and press `Enter`")
        pts = [(_num(m.group(1)), _num(m.group(2))), (_num(m.group(3)), _num(m.group(4)))]
        w.require(pts == [(float(r[0]), float(r[1])) for r in piezo],
                  "the clicks %s are not the water table %s" % (pts, piezo))

        def z_act(dlg):
            show_preview(dlg)
            w.check(bool(dlg._vertex_edit.drawing), "the empty Line 1 does not start drawing")
            tick(dlg, "Grid", True)
            set_grid_step(dlg, step)
            for (x, y), (dx, dy) in zip(pts, [(3, -2), (-3, 2)]):
                click_preview(dlg, x, y, dx, dy)
            key_preview(dlg, "Enter")
        st.edit("Piezometric lines", z_act)
        w.require([tuple(map(float, xy)) for xy in st.data["piezo_line"]] == pts,
                  "the piezometric line saved as %s" % st.data["piezo_line"])

    with w.step("4. The failure surface, generated"):
        seen = {}

        def act(dlg):
            w.require(all(c in ("", None) for r in rows(editable(dlg)) for c in r[:2]),
                      "the table holds points: %s" % rows(editable(dlg)))
            press(dlg, "Generate from the weak zone")
            st.settle(5)
            seen["summary"] = " ".join(" ".join(l.text().split()) for l in labels(dlg)
                                       if l.text().startswith("Generated"))
        st.edit("Non-circular pts", act)
        nc = st.data.get("non_circ") or []
        w.require([(round(q["X"], 4), round(q["Y"], 4), q["Movement"]) for q in nc] ==
                  [(round(_num(r[0]), 4), round(_num(r[1]), 4), r[2]) for r in surf],
                  "the generated rows are %s, not the page's table" % nc)
        w.check("seeding on 'Soft Clay'" in seen["summary"],
                "the generator did not pick the clay: %r" % seen["summary"])
        toe, crest = (p.number(r"here (\d+)° at the toe and (\d+)° at\s+the crest", group=g)[0]
                      for g in (1, 2))
        for word, deg in (("toe", toe), ("crest", crest)):
            w.check("a %s degree ramp to the ground at the %s" % (deg, word) in seen["summary"],
                    "the generator's %s ramp is not %s°: %r" % (word, deg, seen["summary"]))

    with w.step("Running the analysis"):
        seen = {}

        def act(dlg):
            seen["surface"] = value(field(dlg, "Surface"))
            m = field(dlg, "Method")
            seen["methods"] = {m.itemText(i): m.model().item(i).isEnabled() for i in range(m.count())}
            set_field(dlg, "Method", "Spencer")
            set_field(dlg, "Analysis", "Auto search")
        st.run_lem(act)
        w.check(seen["surface"] == "Non-circular", "Surface reads %r, not Non-circular" % seen["surface"])
        w.check(not seen["methods"].get("Ordinary Method of Slices (OMS)", True)
                and not seen["methods"].get("Bishop's Simplified", True),
                "OMS and Bishop are not dimmed")
        b = _bundle(st)
        w.expect("search FS", b["results"]["FS"], r"\*\*FS = (1\.\d+)\.\*\* The search moved")
        coords = list(b["failure_surface"].coords)
        seam = [c for c in coords if abs(c[1] + 5.8) < 1e-6]
        moved = {"toe end": coords[0], "crest end": coords[-1]}
        if seam:
            moved["seam 1"] = min(seam)
            moved["seam 2"] = max(seam)
        for key, label, nth in (("toe end", "toe end", None), ("seam 1", "seam", 0),
                                ("seam 2", "seam", 1), ("crest end", "crest end", None)):
            if key not in moved:
                w.fail("the searched surface has no vertex on the seam at y = −5.8")
                continue
            x, y = moved[key]
            pat = r"\| %s \| \([^)]*\) \| \((−?\d+\.\d+), (−?\d+\.\d+)\) \|" % label
            w.expect("%s x" % key, x, pat, nth=nth)
            w.expect("%s y" % key, y, pat, nth=nth, group=2)
        if seam:
            w.expect("run along the seam, before", _num(surf[2][0]) - _num(surf[1][0]),
                     r"stretching the run from\s+(\d+\.\d) ft")
            w.expect("run along the seam, after", max(seam)[0] - min(seam)[0],
                     r"ft to (\d+\.\d) ft, and the end points")
            run_after = max(seam)[0] - min(seam)[0]
        df = b["slice_df"]
        w.expect("base in the clay", _base_by_mat(df, 3), r"\*\*(\d+\.\d) ft of the [\d.]+ ft base is in the clay\*\*")
        w.expect("base length", float(df["dl"].sum()), r"ft of the (\d+\.\d) ft base is in the clay")
        fs_nc = b["results"]["FS"]

    sd = dict(st.data)

    with w.step("What the search found: other Movement patterns (engine)"):
        def moves(pattern):
            nc = [dict(q) for q in sd["non_circ"]]
            for q, mv in zip(nc, pattern):
                q["Movement"] = mv
            return dict(sd, non_circ=nc)
        b = w.lem(moves(["Free"] * 4), "spencer", surface="noncircular")
        w.expect("all four Free", b["results"]["FS"], r"With all four points\s+`Free`, the search reaches only \*\*(1\.\d+)\*\*")
        b = w.lem(moves(["Free", "Fixed", "Fixed", "Free"]), "spencer", surface="noncircular")
        w.expect("seam points Fixed", b["results"]["FS"], r"with the seam points `Fixed`,\s+\*\*(1\.\d+)\*\*")

    with w.step("Limit on the end-ramp angle: a steeper seed is refused"):
        # The crest point pulled in to x = 35: a 72.4° exit ramp, past the page's
        # 65° limit. Put back with Undo afterward (walk bookkeeping).
        before = float(st.data["non_circ"][-1]["X"])

        def act(dlg):
            t = editable(dlg)
            paste(t, [["35"]], len(rows(t)) - 1, column(t, "X"))
        st.edit("Non-circular pts", act)
        n_boxes = len(st.dialogs.boxes)
        st.run_lem(lambda dlg: (set_field(dlg, "Method", "Spencer"), set_field(dlg, "Analysis", "Auto search")))
        boxes = st.dialogs.boxes[n_boxes:]
        refusal = p.find(r"stops the run at once, with \*\*(.+?)\*\*").group(1).strip()
        w.check(any(refusal in msg for _k, _t, msg in boxes),
                "no box reading %r (boxes: %s)" % (refusal, boxes))
        st.trigger("Edit", "Undo")
        w.require(abs(float(st.data["non_circ"][-1]["X"]) - before) < 1e-9,
                  "Undo did not put the crest point back")

    with w.step("Where the track belongs inside the seam (engine)"):
        tbl = p.table(r"only the elevation of the two seam points:")
        got = {}
        for j in range(1, len(tbl[0])):
            y = _num(tbl[0][j])
            nc = [dict(q) for q in sd["non_circ"]]
            nc[1]["Y"] = nc[2]["Y"] = y
            fs = _single(w, dict(sd, non_circ=nc), "spencer")
            got[j] = fs
            pat = r"\| Factor of safety \(Spencer\) \|" + r" [^|]+ \|" * (j - 1) + r" \**([\d.]+)\** \|"
            w.expect("track at %s" % tbl[0][j], fs, pat)
        w.expect("top of the seam", got[1], r"from (\d\.\d+) just under the")
        w.expect("base of the seam", got[len(tbl[0]) - 1], r"to (\d\.\d+) at its base")

    with w.step("Comparison with a circular search"):
        def act(dlg):
            press(dlg, "Generate starting circles")
            st.settle(10)
        st.edit("Circles", act)
        st.run_lem(lambda dlg: (set_field(dlg, "Method", "Spencer"), set_field(dlg, "Analysis", "Auto search"),
                                set_field(dlg, "Surface", "Circular")))
        b = _bundle(st)
        crit = b["search"]["fs_cache"][0]
        w.expect("circular FS", b["results"]["FS"], r"\*\*FS = (1\.\d+)\*\*, [\d.]+% above")
        w.expect("circle above the non-circular (%)", 100 * (b["results"]["FS"] / fs_nc - 1),
                 r"(\d+\.\d)% above the non-circular")
        w.expect("circle lowest point", crit["Depth"], r"base of the clay at elevation \*\*(−\d\.\d+)\*\*")
        df = b["slice_df"]
        w.expect("circle base in the clay", _base_by_mat(df, 3), r"and (\d+\.\d) ft of its")
        w.expect("circle base", float(df["dl"].sum()), r"of its (\d+\.\d) ft base\s+lies in the seam")
        if seam:
            w.expect("polyline run along the seam", run_after, r"polyline runs (\d+\.\d) ft along it")

    with w.step("The generated surface as a starting point"):
        st.run_lem(lambda dlg: (set_field(dlg, "Method", "Spencer"), set_field(dlg, "Analysis", "Single surface"),
                                set_field(dlg, "Surface", "Non-circular")))
        w.expect("generated surface alone", _bundle(st)["results"]["FS"],
                 r"\*\*FS = (2\.\d+)\*\* on the generated surface")
