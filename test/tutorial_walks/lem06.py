"""LEM-6, Polygon Geometry: built in Studio from File → New, then the page's runs.

Walked: the Studio build — the materials pasted after Add material, the foundation ring pasted from
the page's table and the embankment drawn by clicks in the preview a few pixels
off each corner (Grid on at the page's step; the saved ring must equal the page's
table exactly), the generated circles and the deep seed typed in — the
Studio search, the solution's slices and weight, the deep circle alone, the
circle that will not fit (refused, then truncated as a composite surface), the
composite search, and the weak foundation with and without composite surfaces.
"""
from tutorial_walks.harness import (StepFailed, click_preview, column, editable, field,
                                    page_rows, paste, press, rows, set_field,
                                    set_grid_step, show_parameters_for, show_preview,
                                    tick, type_cells,
                                    view_range)

PAGE = "lem06_polygon_geometry.md"
TIMEOUT = 1800


def _radius(c):
    return c["R"] if c.get("R") is not None else c["Yo"] - c["Depth"]


def set_option(t, row, word):
    """Choose ``word`` in a circle row's Option dropdown, as a reader does."""
    from PySide6.QtWidgets import QComboBox
    w_ = t.table.cellWidget(row, column(t, "Option"))
    if isinstance(w_, QComboBox):
        w_.setCurrentText(word)
    else:
        type_cells(t, [[word]], row, column(t, "Option"))


def walk(w):
    p = w.page
    st = w.studio()
    mats = p.table(r"so the table ends at φ:")
    ring2 = page_rows(p.table(r"\*\*Polygon 1, material 2"))
    ring1_table = page_rows(p.table(r"\*\*Polygon 2, material 1"))
    # The bold names, in the order drawn, as Studio's list should read them.
    heads = ["Polygon %s (mat %s: %s)" % m.groups() for m in p.finditer(
        r"\*\*Polygon (\d+), material (\d+) \(`([^`]+)`\)\*\*")]
    circles = p.table(r"The two \*\*Starting circles\*\* are then:")

    with w.step("C: File → New"):
        st.trigger("File", "New")

    with w.step("C1: Materials"):
        n = p.count(r"Click\s+\*\*Add material\*\* (\w+) and paste the two materials")

        def act(dlg):
            show_parameters_for(dlg, {"LEM"})
            t = editable(dlg)
            for _ in range(n):
                press(dlg, "Add material")
            w.require(t.table.rowCount() == len(mats) - 1, "Add material %d time(s) gives %d rows"
                      % (n, t.table.rowCount()))
            paste(t, page_rows(mats), 0, column(t, "name"))
        st.edit("Materials", act)
        got = [(m["name"], float(m["gamma"]), float(m["c"])) for m in st.data["materials"]]
        w.require(got == [(r[0], float(r[1]), float(r[4])) for r in mats[1:]],
                  "the materials saved as %s" % got)

    with w.step("C2: Polygons"):
        step = p.number(r"set the step beside\s+it to `(\d+)`")[0]
        at = p.find(r"## Building the model").start()
        said = [float(p.number(r"%s at\s+\((-?\d+), (-?\d+)\)" % what, group=g,
                               start=at)[0])
                for what in ("the toe", "the crest break", "the back of the crest",
                             r"the\s+right-hand corner") for g in (1, 2)]
        corners = [tuple(said[i:i + 2]) for i in range(0, 8, 2)]
        ring1 = corners
        w.require(corners == [tuple(float(v) for v in r) for r in ring1_table],
                  "the embankment clicks %s are not its table %s" % (corners, ring1_table))
        shut = p.find(r"right-hand corner at\s+\(\d+, \d+\), then click \((−?\d+), (−?\d+)\) again")
        w.require(tuple(float(g.replace("−", "-")) for g in shut.groups()) == corners[0],
                  "the embankment closes on %s, not its first corner" % (shut.groups(),))
        # A hand never lands on the exact pixel: each click is a few pixels off.
        offsets = [(3, -2), (-3, 2), (2, 3), (-2, -3), (2, -2)]

        view = [float(p.number(r"\*\*%s\*\* to `(-?\d+)`" % k, start=at)[0])
                for k in ("x min", "x max", "y min")]
        pt = r"\((−?\d+), (−?\d+)\)"
        m = p.find(r"Click %s, %s, %s and %s, then click %s\s+again" % ((pt,) * 5))
        nums = [float(g.replace("−", "-")) for g in m.groups()]
        found = [tuple(nums[i:i + 2]) for i in range(0, 10, 2)]
        w.require(found[:4] == [tuple(float(v) for v in r) for r in ring2] and found[4] == found[0],
                  "the foundation clicks %s are not its table %s" % (found, ring2))

        def act(dlg):
            show_preview(dlg)
            view_range(dlg, *view)
            tick(dlg, "Grid", True)
            set_grid_step(dlg, step)
            press(dlg, "Add polygon")
            t = editable(dlg)
            w.require(t.table.rowCount() == 1 and rows(t)[0][0] in ("", None),
                      "a new polygon starts with %d row(s), not one blank row"
                      % t.table.rowCount())
            set_field(dlg, "Material", "2: foundation")
            for (x, y), (dx, dy) in zip(found, offsets):
                click_preview(dlg, x, y, dx, dy)
            got2 = [tuple(float(v) for v in r[:2]) for r in rows(editable(dlg))]
            w.require(got2 == found[:4], "the foundation clicks wrote %s" % got2)
            w.require(not dlg._vertex_edit.drawing, "the click on the first corner did not close the ring")
            w.check(field(dlg, "Type").currentText() == "material", "Type does not read material")
            press(dlg, "Add polygon")
            w.require(editable(dlg).table.rowCount() == 1,
                      "the second polygon starts with %d rows, not one blank row"
                      % editable(dlg).table.rowCount())
            set_field(dlg, "Material", "1: embankment")
            w.require(dlg._vertex_edit.drawing, "setting the Material ended the drawing")
            for (x, y), (dx, dy) in zip(corners + corners[:1], offsets):
                click_preview(dlg, x, y, dx, dy)
            got = [tuple(float(v) for v in r[:2]) for r in rows(editable(dlg))]
            w.require(got == corners, "the clicks wrote %s, not the table's %s" % (got, corners))
            w.require(not dlg._vertex_edit.drawing, "the click on the toe did not close the ring")
            w.check(field(dlg, "Type").currentText() == "material", "Type does not read material")
            from PySide6.QtWidgets import QListWidget
            lst = dlg.findChildren(QListWidget)[0]
            labels = [" ".join(lst.item(i).text().split()) for i in range(lst.count())]
            w.check(labels == heads, "the list reads %s; the page names them %s"
                    % (labels, heads))
        st.edit("Polygons", act)
        polys = st.data.get("polygons") or []
        w.require(len(polys) == 2, "%d polygons saved" % len(polys))
        w.check([pg.get("mat_id") for pg in polys] == [1, 0],
                "the polygons' materials read %s" % [pg.get("mat_id") for pg in polys])
        for pg, ring in zip(polys, (ring2, ring1)):
            got = {tuple(round(float(v), 9) for v in xy) for xy in pg["polygon"].exterior.coords}
            w.require(got == {tuple(float(v) for v in r) for r in ring},
                      "a ring saved as %s" % sorted(got))
        w.check(not st.data.get("profile_lines"), "the model has profile lines")

    with w.step("C3: Starting circles"):
        deep = p.number(r"the first circle's \*\*Option\*\* to `Depth` and its \*\*Depth\*\* to\s+`(-?[\d.]+)`")[0]

        def act(dlg):
            press(dlg, "Generate starting circles")
            st.settle(10)
            t = editable(dlg)
            got = rows(t)
            w.require(len(got) == 2, "the generator proposes %d circles, not two" % len(got))
            set_option(t, 0, "Depth")
            type_cells(t, [[deep]], 0, column(t, "Depth"))
        st.edit("Circles", act)
        c = st.data["circles"]
        want = [(float(r[0]), float(r[1]), float(r[3])) for r in circles[1:]]
        got = [(float(x["Xo"]), float(x["Yo"]), float(x["Depth"])) for x in c]
        w.check(got == want, "the circles table reads %s, not the page's %s" % (got, want))

    with w.step("What the search finds"):
        st.run_lem(lambda dlg: (set_field(dlg, "Method", "Spencer"),
                                set_field(dlg, "Analysis", "Auto search")))
        b = st.results["lem_solution"]
        crit = b["search"]["fs_cache"][0]
        w.expect("FS", b["results"]["FS"], r"\*\*FS = (1\.\d+)\*\*, on a circle centered")
        w.expect("center x", crit["Xo"], r"centered at \((\d+\.\d+), \d+\.\d+\) with a radius")
        w.expect("center y", crit["Yo"], r"centered at \(\d+\.\d+, (\d+\.\d+)\) with a radius")
        w.expect("radius", _radius(crit), r"with a radius of (\d+\.\d+)\. The")
        w.expect("lowest point", crit["Depth"], r"Its lowest point is at elevation (\d\.\d+)")
        df = b["slice_df"]
        w.check(len(df) == 40 and all(abs(float(v) - 400) < 1e-9 for v in df["c"]),
                "not all 40 slice bases carry c = 400")
        w.expect("sliding mass", float(df["w"].sum()), r"the sliding mass weighs ([\d,]+) lb/ft")
        sd = dict(st.data)
        one = w.lem(dict(sd, circles=[sd["circles"][0]]), "spencer", analysis="single_surface")
        w.expect("deep circle alone", one["results"]["FS"], r"comes to (1\.\d+), carrying")
        w.expect("deep circle weight", float(one["slice_df"]["w"].sum()), r"carrying ([\d,]+) lb/ft against")

    with w.step("Circles that will not fit"):
        new_d = p.number(r"change the first circle's \*\*Depth\*\* to `(-?\d+)`, 1\.2 ft")[0]
        st.edit("Circles", lambda dlg: type_cells(editable(dlg), [[new_d]], 0, column(editable(dlg), "Depth")))
        mark = st.mark()
        st.run_lem(lambda dlg: set_field(dlg, "Analysis", "Single surface"))
        quoted = " ".join(p.find(r"The run fails with \*(.+?)\*:").group(1).split())
        said = st.log_since(mark) + " ".join(t for _k, _ti, t in st.dialogs.boxes) + st.status()
        w.check(quoted in " ".join(said.split()), "the refusal does not read %r" % quoted)
        st.run_lem(lambda dlg: (set_field(dlg, "Analysis", "Single surface"),
                                tick(dlg, "Composite surfaces (truncate circles at the base)", True)))
        b = st.results.get("lem_solution")
        w.require(b and b.get("results"), "the composite run left no solution")
        w.expect("composite FS", b["results"]["FS"], r"\*\*FS = (1\.\d+)\.\*\* The surface follows")
        df = b["slice_df"]
        on_base = [i for i in range(len(df)) if abs(abs(float(df["alpha"].iloc[i])) - 3.366) < 0.05]
        w.expect("slices on the base", len(on_base), r"(\d+) of its \d+ slice\s+bases lie on the bedrock")
        w.expect("slices", len(df), r"\d+ of its (\d+) slice\s+bases lie on the bedrock")
        if on_base:
            x0 = float(df["x_l"].iloc[on_base[0]]) if "x_l" in df else None
            x1 = float(df["x_r"].iloc[on_base[-1]]) if "x_r" in df else None
            if x0 is not None:
                w.expect("composite meets the bedrock", x0, r"down to the bedrock at x = (\d+\.\d+)")
                w.expect("composite leaves the bedrock", x1, r"for [\d.]+ ft to x = (\d+\.\d+)")
        st.run_lem(lambda dlg: (set_field(dlg, "Analysis", "Auto search"),
                                tick(dlg, "Composite surfaces (truncate circles at the base)", True)))
        w.expect("composite search", st.results["lem_solution"]["results"]["FS"],
                 r"box ticked returns \*\*(1\.\d+)\*\*")

    with w.step("A weak foundation"):
        c_weak = p.number(r"change the foundation's \*\*c\*\* to `(\d+)`")[0]

        def mats_act(dlg):
            show_parameters_for(dlg, {"LEM"})
            t = editable(dlg)
            type_cells(t, [[c_weak]], 1, column(t, "c"))
        st.edit("Materials", mats_act)
        st.edit("Circles", lambda dlg: type_cells(editable(dlg), [[deep]], 0, column(editable(dlg), "Depth")))
        st.run_lem(lambda dlg: (set_field(dlg, "Analysis", "Auto search"),
                                tick(dlg, "Composite surfaces (truncate circles at the base)", False)))
        b = st.results["lem_solution"]
        crit = b["search"]["fs_cache"][0]
        w.expect("weak FS", b["results"]["FS"], r"\*\*FS = (0\.\d+)\*\*, and the mechanism")
        w.expect("weak lowest point", crit["Depth"], r"bottoms out at elevation (−\d+\.\d+)")
        w.expect("weak weight", float(b["slice_df"]["w"].sum()), r"with ([\d,]+) lb/ft of soil")
        st.run_lem(lambda dlg: (set_field(dlg, "Analysis", "Auto search"),
                                tick(dlg, "Composite surfaces (truncate circles at the base)", True)))
        w.expect("weak composite FS", st.results["lem_solution"]["results"]["FS"],
                 r"ticked, the search returns (0\.\d+)")
