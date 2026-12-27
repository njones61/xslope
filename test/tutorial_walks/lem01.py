"""LEM-1, Simple Embankment: built in Studio from File → New, then run.

Walked: path C (Studio) step by step, the Spencer and Bishop runs and the Log
block the page quotes, the dry and water-filled tension crack, the
minimum-crack-depth sweep (through the engine, as the page leaves the tool to
the reader), and the run with the tension cutoff on. Not walked: path A (the assistant: a provider call, see W-1) and
path B (the Excel template cell by cell; the completed workbook it produces is
the one the page's tags run).
"""
from tutorial_walks.harness import (StepFailed, click_preview, editable, field,
                                    key_preview, press, preview_range, rows,
                                    set_field, set_grid_step,
                                    show_parameters_for, show_preview, tick, value,
                                    view_range)

PAGE = "lem01_simple_embankment.md"
TIMEOUT = 1800


def _fs(st):
    b = st.results.get("lem_solution")
    if not b or not b.get("results"):
        raise StepFailed("the run left no solution")
    return b["results"]["FS"], b


def _strip(st):
    sv = st.mw.solution_canvas
    if sv is None:
        return ""
    lab = sv._warning
    return lab.text() if lab.isVisibleTo(sv) else ""


def _lem(method):
    def act(dlg):
        set_field(dlg, "Method", method)
        set_field(dlg, "Analysis", "Auto search")
    return act


def walk(w):
    p = w.page
    st = w.studio()

    with w.step("C: File → New"):
        st.trigger("File", "New")
        w.require(st.doc.is_open, "File → New opened no project")

    with w.step("C1: Global parameters, Units Imperial"):
        def glob(dlg):
            set_field(dlg, "Units", "Imperial")
            w.check(abs(float(value(field(dlg, "Unit weight of water"))) - 62.4) < 1e-9,
                    "the unit weight of water does not fill itself with 62.4")
        st.edit("Global parameters", glob)
        w.require(str(st.data.get("unit_system")).lower().startswith("imp"),
                  "Units did not become Imperial (%r)" % st.data.get("unit_system"))

    with w.step("C2: Materials, one soil in List view"):
        def mats(dlg):
            w.check(press is not None and _checked(dlg, "Table view"),
                    "the Materials editor does not open on Table view")
            show_parameters_for(dlg, {"LEM"})
            press(dlg, "List view")
            press(dlg, "Add material")
            set_field(dlg, "Name", "soil")
            set_field(dlg, "γ", "125")
            set_field(dlg, "Model (option)", "mc")
            set_field(dlg, "c (psf)", "500")
            set_field(dlg, "φ", "0")
            set_field(dlg, "Model (u)", "none")
        st.edit("Materials", mats)
        m = st.data["materials"]
        w.require(len(m) == 1, "Materials holds %d rows, not one" % len(m))
        m = m[0]
        w.require((m["name"], float(m["gamma"]), m["option"], float(m["c"]),
                   float(m["phi"]), m["u"]) == ("soil", 125.0, "mc", 500.0, 0.0, "none"),
                  "the material saved as %r" % ({k: m.get(k) for k in
                                                 ("name", "gamma", "option", "c", "phi", "u")},))

    with w.step("C3: Profile lines, the ground surface drawn on the grid"):
        at = p.find(r"### 3\. Profile lines").start()
        pts = [tuple(float(v) for v in r[:2])
               for r in p.table(r"The table fills as you click\. It should read:")[1:]]
        said = [tuple(float(p.number(r"%s at\s+\((-?\d+), (-?\d+)\)" % what,
                                     group=g, start=at)[0]) for g in (1, 2))
                for what in ("the toe", "the crest break", r"the back of the\s+crest")]
        w.require(said == pts, "the points the page clicks %s are not the geometry "
                  "table %s" % (said, pts))
        step = p.number(r"set the step beside\s+it to `(\d+)`", start=at)[0]
        view = [float(p.number(r"\*\*%s\*\* to `(-?\d+)`" % k, start=at)[0])
                for k in ("x min", "x max", "y min")]
        # A hand never lands on the exact pixel: each click is a few pixels off.
        offsets = [(3, -2), (-3, 2), (2, 3)]

        def prof(dlg):
            show_preview(dlg)
            set_field(dlg, "Max depth (bottom boundary elevation)", "0")
            view_range(dlg, *view)
            (x0, x1), (y0, _y1) = preview_range(dlg)
            w.require((x0, x1, y0) == tuple(view), "View… shows x %.1f to %.1f from "
                      "y %.1f, not the page's %s" % (x0, x1, y0, view))
            tick(dlg, "Grid", True)
            set_grid_step(dlg, step)
            press(dlg, "Add line")
            w.require(dlg._vertex_edit.drawing, "Add line did not start drawing")
            w.check(value(field(dlg, "Material")) == "1: soil",
                    "Material reads %r, not 1: soil" % value(field(dlg, "Material")))
            for (x, y), (dx, dy) in zip(said, offsets):
                click_preview(dlg, x, y, dx, dy)
            key_preview(dlg, "Enter")
            w.require(not dlg._vertex_edit.drawing, "Enter did not finish the line")
            got = [tuple(float(v) for v in r[:2]) for r in rows(editable(dlg))]
            w.require(got == pts, "the clicks wrote %s, not the table's %s" % (got, pts))
        st.edit("Profile lines", prof)
        lines = st.data.get("profile_lines") or []
        w.require(len(lines) == 1, "%d profile lines saved" % len(lines))
        got = [tuple(map(float, xy)) for xy in lines[0]["coords"]]
        w.require(got == pts, "the profile line saved as %s" % (got,))
        w.require(float(st.data.get("max_depth")) == 0.0, "Max depth did not save as 0")

    with w.step("C4: Circles, Generate starting circles"):
        said = [float(p.number(r"It makes a circle\s+centered at \((\d+), (\d+)\) with "
                               r"R = (\d+)", group=g)[0]) for g in (1, 2, 3)]

        def circ(dlg):
            press(dlg, "Generate starting circles")
            st.settle(10)
        st.edit("Circles", circ)
        c = st.data.get("circles") or []
        w.require(len(c) == 1, "the generator left %d circles, not one" % len(c))
        c = c[0]
        got = [float(c["Xo"]), float(c["Yo"]),
               float(c.get("R") or (float(c["Yo"]) - float(c["Depth"])))]
        w.check(all(abs(a - b) < 1e-6 for a, b in zip(got, said)),
                "the generated circle is center (%g, %g), R %g, not the page's "
                "(%g, %g), R %g" % tuple(got + said))
        w.check(abs(float(c["Yo"]) - float(c["R"]) - float(st.data["max_depth"])) < 1e-6,
                "the generated circle does not touch the rigid base")

    with w.step("Running the analysis: Spencer, Auto search"):
        def run_dlg(dlg):
            w.check(value(field(dlg, "Method")) == "Spencer",
                    "Run LEM does not open on Spencer")
            w.check(int(value(field(dlg, "Number of slices"))) == 40,
                    "the slice count does not default to 40")
            set_field(dlg, "Analysis", "Auto search")
        _secs, log = st.run_lem(run_dlg)
        fs, b = _fs(st)
        w.expect("Spencer's FS", fs, r"\*\*FS = (1\.\d+)\*\*\. In Studio")
        strip = _strip(st)
        w.check(strip != "", "no amber warning strip after the Spencer run")
        block = p.code_block(r"Studio's \*\*Log\*\* pane show this")
        for line in block:
            w.check(line.strip() in log, "the Log does not print the page's line %r" % line.strip())
        crit = b["search"]["fs_cache"][0]
        w.expect("Spencer's radius", crit["R"] if "R" in crit else crit["Yo"] - crit["Depth"],
                 r"radius 33\.4 against Spencer's (\d+\.\d)")
        xs = [x for x, _ in b["failure_surface"].coords]
        w.expect("Spencer's exit x", max(xs), r"rather than x = (\d+)")
        w.check(abs(crit["Xo"] - 10) < 1e-6 and abs(crit["Yo"] - 40) < 1e-6,
                "the center left (10, 40): (%.2f, %.2f)" % (crit["Xo"], crit["Yo"]))

    with w.step("Comparing with Bishop's method"):
        st.run_lem(_lem("Bishop's Simplified"))
        fs, b = _fs(st)
        w.expect("Bishop's FS", fs, r"Bishop finds \*\*FS = (1\.\d+)\*\*")
        crit = b["search"]["fs_cache"][0]
        w.expect("Bishop's radius", crit["R"] if "R" in crit else crit["Yo"] - crit["Depth"],
                 r"radius (\d+\.\d) against Spencer's")
        xs = [x for x, _ in b["failure_surface"].coords]
        w.expect("Bishop's exit x", max(xs), r"crest at x = (\d+) rather")

    with w.step("Adding a tension crack (dry, 8 ft)"):
        depth = p.number(r"set \*\*Tension crack depth\*\* to\s+`(\d+)`, leave")[0]

        def crack(dlg):
            set_field(dlg, "Tension crack depth", depth)
            set_field(dlg, "Water in crack", "0")
        st.edit("Global parameters", crack)
        _s, log = st.run_lem(_lem("Spencer"))
        fs, _b = _fs(st)
        w.expect("cracked Spencer FS", fs, r"\*\*FS = (1\.\d+)\*\*, and this time the solution is clean")
        w.check(_strip(st) == "", "the cracked run still shows the amber strip: %r" % _strip(st))
        n_bad, n_all = p.number(r"Log still reports (\d+) of the \d+ trial")[0], \
            p.number(r"Log still reports \d+ of the (\d+) trial")[0]
        w.check("could not solve %s of %s trial surfaces" % (n_bad, n_all) in log,
                "the Log does not report %s of %s unsolved" % (n_bad, n_all))
        for meth in ("Bishop's Simplified", "Morgenstern-Price"):
            st.run_lem(_lem(meth))
            fs2, _b = _fs(st)
            w.expect("cracked %s FS" % meth, fs2, r"\*\*FS = (1\.\d+)\*\*, and this time the solution is clean")

    with w.step("Filling the crack with water"):
        wd = p.number(r"set \*\*Water in crack\*\*\s+to `(\d+)`")[0]
        st.edit("Global parameters", lambda dlg: set_field(dlg, "Water in crack", wd))
        st.run_lem(_lem("Spencer"))
        fs, b = _fs(st)
        w.expect("water-filled Spencer FS", fs, r"\*\*FS = (1\.\d+)\*\*, 6\.5% below")
        df = b["slice_df"]
        sig = (df["n_eff"] / df["dl"]).values
        neg = [s for s in sig if s < 0]
        w.check(len(neg) == 1, "%d base-stress bars are red, not one" % len(neg))
        if neg:
            w.expect("tension on the slice against the crack", neg[0],
                     r"about (−\d+) psf of\s+tension")
        w.expect("P_w on the crack face", float(df["t"].values[-1]),
                 r"times 8\^2 = (\d\{,\}\d+) \\text")
        for meth in ("Bishop's Simplified", "Morgenstern-Price"):
            st.run_lem(_lem(meth))
            fs2, _b = _fs(st)
            w.expect("water-filled %s FS" % meth, fs2, r"\*\*FS = (1\.\d+)\*\*, 6\.5% below")
        st.edit("Global parameters", lambda dlg: set_field(dlg, "Water in crack", "0"))
        w.require(float(st.data.get("tcrack_water") or 0) == 0.0, "Water in crack did not go back to 0")

    with w.step("Finding the minimum crack depth"):
        sd = dict(st.data)
        sd.pop("mesh", None)
        for depth, pattern in (("4", r"(\d+)% of the interior boundaries are in tension at a 4 ft"),
                               ("6", r"(\d+)% at 6 ft"), ("7", r"(\d+)% at 7 ft"),
                               ("7.4", r"still (\d+)% at 7\.4 ft")):
            b = w.lem(dict(sd, tcrack_depth=float(depth), tcrack_water=0.0), "spencer")
            pct = _tension_pct(b)
            w.expect("tension at a %s ft crack (%%)" % depth, pct, pattern)
        b = w.lem(dict(sd, tcrack_depth=7.5, tcrack_water=0.0), "spencer")
        w.check(_tension_pct(b) in (None, 0), "the 7.5 ft crack still has tension")
        w.expect("FS at a 7.5 ft crack", b["results"]["FS"], r"factor of safety\s+at 7½ ft is \*\*(1\.\d+)\*\*")

    with w.step("Using the tension cutoff"):
        st.edit("Global parameters", lambda dlg: set_field(dlg, "Tension crack depth", "0"))
        st.edit("Materials", lambda dlg: set_field(dlg, "t_cut", "0"))
        w.require(st.data["materials"][0].get("t_cut") == 0.0, "t_cut did not save as 0")

        def cutoff(dlg):
            _lem("Spencer")(dlg)
            tick(dlg, "Tension cutoff", True)
        _s, log = st.run_lem(cutoff)
        fs, b = _fs(st)
        w.expect("FS with the tension cutoff", fs, r"\*\*FS = (1\.\d+)\*\*, 2\.0% above")
        crack = b["results"]["tension_cutoff"]
        w.expect("the cutoff's crack depth", crack["depth"], r"At (\d\.\d+) ft the red bars are gone")
        for line in p.code_block(r"the Log gives its depth and position"):
            w.check(line.strip() in log, "the Log does not print the page's line %r" % line.strip())
        w.check((b["slice_df"]["n_eff"] >= 0).all(), "a slice still has tension on its base")
        w.expect("tension between the slices (%)", _tension_pct(b), r"on (\d+)% of the interior boundaries, and the line")
        w.check(_strip(st) != "", "no amber strip after the cutoff run")


def _checked(dlg, text):
    from tutorial_walks.harness import button
    return button(dlg, text).isChecked()


def _tension_pct(bundle):
    """The share of interior boundaries in tension, as the warning strip words it."""
    import re
    for wtxt in (bundle["results"].get("warnings") or []):
        m = re.search(r"(\d+(?:\.\d+)?)% of", str(wtxt))
        if m and "tension" in str(wtxt).lower() and "base" not in str(wtxt).lower():
            return float(m.group(1))
    return None
