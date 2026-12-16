"""LEM-3, A Layered Slope: built in Studio, then the page's runs on the file.

Walked: path C (Studio) from File → New — the two materials pasted from the
page's table after Add material, the two profile lines drawn on the grid
(the second after one Zoom out), and the generated circles — and the Studio
search from those three circles, against the page's note on them. Then the
page's runs on the completed file's two circles: the search and its warnings,
the tension crack, the starts that all agree, the weak foundation and the
three force-equilibrium radii. Not walked: path A (the assistant), path B
(the template cell by cell; its workbook is the completed file), and the
far-out starting circle of "Guarding against local minima", whose
coordinates the page gives only roughly.
"""
import re

from tutorial_walks.harness import (StepFailed, button, click_preview, column, editable,
                                    field, key_preview, page_rows, paste, press,
                                    preview_range, rows, set_field, set_grid_step,
                                    show_parameters_for, show_preview, tick, value)

PAGE = "lem03_layered_slope.md"
TIMEOUT = 1800
DONE = "docs/lem/files/xslope_simple_mult_layers.xlsx"


def _radius(c):
    return c["R"] if c.get("R") is not None else c["Yo"] - c["Depth"]


def walk(w):
    p = w.page
    st = w.studio()
    lit = p.lit

    mats = p.table(r"## The problem")
    line1 = p.table(lit("**Profile Line 1 — material 1"))
    line2 = p.table(lit("**Profile Line 2 — material 2"))

    with w.step("C: File → New"):
        st.trigger("File", "New")

    with w.step("C1: Materials, Add material and paste the two materials"):
        n = p.count(r"Click\s+\*\*Add material\*\* (\w+) and paste the two materials")

        def act(dlg):
            w.check(button(dlg, "Table view").isChecked(),
                    "the materials editor does not open on Table view")
            show_parameters_for(dlg, {"LEM"})
            t = editable(dlg)
            for _ in range(n):
                press(dlg, "Add material")
            w.require(t.table.rowCount() == len(mats) - 1,
                      "Add material %d time(s) gives %d rows for %d materials"
                      % (n, t.table.rowCount(), len(mats) - 1))
            paste(t, page_rows(mats), 0, column(t, "name"))
        st.edit("Materials", act)
        got = [(m["name"], float(m["gamma"]), m["option"], float(m["c"]), float(m["phi"]))
               for m in st.data["materials"]]
        want = [(r[0], float(r[1]), r[3], float(r[4]), float(r[5])) for r in mats[1:]]
        w.require(got == want, "the materials saved as %s, not the page's %s" % (got, want))

    with w.step("C2: Profile lines, both drawn on the grid"):
        at = p.find(r"### 2\. Profile lines").start()
        depth = p.number(r"set \*\*Max depth \(bottom boundary elevation\):\*\* to\s+`(-?\d+)`")[0]
        step = p.number(r"set the step beside\s+it to `(\d+)`", start=at)[0]
        pt = r"\((−?\d+), (−?\d+)\)"
        said1 = [tuple(float(p.number(r"%s at\s+%s" % (what, pt), group=g, start=at)[0])
                       for g in (1, 2))
                 for what in ("the toe", "the crest break", r"the back of the\s+crest")]
        m = p.find(r"6\. Click %s and %s\. Press `Enter`" % (pt, pt))
        said2 = [(float(m.group(1).replace("−", "-")), float(m.group(2).replace("−", "-"))),
                 (float(m.group(3).replace("−", "-")), float(m.group(4).replace("−", "-")))]
        want = [[tuple(float(v) for v in r) for r in page_rows(t)] for t in (line1, line2)]
        w.require([said1, said2] == want, "the points the page clicks %s are not the "
                  "geometry tables %s" % ([said1, said2], want))
        w.require(p.says("1. Click **Zoom out** on the preview's toolbar once"),
                  "the page no longer zooms out before drawing")
        offsets = [(3, -2), (-3, 2), (2, 3)]

        def act(dlg):
            show_preview(dlg)
            set_field(dlg, "Max depth (bottom boundary elevation)", depth)
            far = said2[0][0]
            (x0, _x1), _ = preview_range(dlg)
            w.check(x0 > far, "x = %g is already in view" % far)
            dlg._vertex_edit.bar._canvas_tools["zoom_out"].click()
            for _ in range(30):
                st.settle(1)
            (x0, _x1), _ = preview_range(dlg)
            w.require(x0 < far, "one Zoom out leaves x from %.1f, so x = %g is not in "
                      "view" % (x0, far))
            tick(dlg, "Grid", True)
            set_grid_step(dlg, step)
            for n, (mat, pts) in enumerate((("1: embankment", said1), ("2: foundation", said2))):
                press(dlg, "Add line")
                w.require(dlg._vertex_edit.drawing, "Add line did not start drawing")
                w.check(value(field(dlg, "Material")) == mat,
                        "Material reads %r, not %s" % (value(field(dlg, "Material")), mat))
                for (x, y), (dx, dy) in zip(pts, offsets):
                    click_preview(dlg, x, y, dx, dy)
                key_preview(dlg, "Enter")
                w.require(not dlg._vertex_edit.drawing, "Enter did not finish line %d" % (n + 1))
                got = [tuple(float(v) for v in r[:2]) for r in rows(editable(dlg))]
                w.require(got == pts, "the clicks wrote %s, not %s" % (got, pts))
        st.edit("Profile lines", act)
        lines = st.data["profile_lines"]
        w.require([[tuple(map(float, xy)) for xy in l["coords"]] for l in lines] == want,
                  "the profile lines saved as %s" % [l["coords"] for l in lines])
        w.require(float(st.data["max_depth"]) == float(depth),
                  "max depth saved as %s" % st.data["max_depth"])

    with w.step("C3: Circles, Generate starting circles"):
        w.require(p.says("The generator also adds a circle through the toe (row 1)"),
                  "the page no longer says the generator adds the toe circle")

        def act(dlg):
            press(dlg, "Generate starting circles")
            st.settle(10)
        st.edit("Circles", act)
        depths = p.table(r"Read the \*\*Depth\*\* column")
        got = [float(c["Depth"]) for c in st.data["circles"]]
        for i, r in enumerate(depths[1:]):
            if i < len(got):
                w.expect("generated circle %d depth" % (i + 1), got[i],
                         r"\| %d \| (−?[\d.]+) \|" % (i + 1))
        w.check(len(got) == len(depths) - 1, "the generator made %d circles" % len(got))

    with w.step("Running the analysis from Studio's three circles"):
        def act(dlg):
            set_field(dlg, "Method", "Spencer")
            set_field(dlg, "Analysis", "Auto search")
        st.run_lem(act)
        b = st.results.get("lem_solution")
        w.require(b and b.get("results"), "the run left no solution")
        crit = b["search"]["fs_cache"][0]
        w.expect("FS from Studio's circles", b["results"]["FS"],
                 r"The search still finds FS = (1\.\d+), on a circle")
        studio_crit = crit

    sd = w.load(w.copy_model(DONE))
    toe = dict(st.data["circles"][0])

    with w.step("The search result"):
        b = w.lem(sd, "spencer")
        crit = b["search"]["fs_cache"][0]
        w.expect("FS", b["results"]["FS"], r"\*\*FS = (1\.\d+)\*\*, on a circle centered")
        w.expect("x of the center", crit["Xo"], r"on a circle centered at \((\d+\.\d), ")
        w.expect("y of the center", crit["Yo"], r"on a circle centered at \(\d+\.\d, (\d+\.\d)\)")
        w.expect("radius", _radius(crit), r"\) with a radius of (\d+\.\d)\. Its")
        off = max(abs(studio_crit["Xo"] - crit["Xo"]), abs(studio_crit["Yo"] - crit["Yo"]),
                  abs(_radius(studio_crit) - _radius(crit)))
        w.check(off < 1.0, "Studio's three circles end %.2f ft from the file's circle, "
                "not within a fraction of a foot" % off)
        w.expect("lowest point", crit["Depth"], r"lowest point is at elevation (\d\.\d+)")
        warn = " ".join(str(x) for x in (b["results"].get("warnings") or []))
        w.say("warnings:", warn)
        df = b["slice_df"]
        w.check(len(df) == 40 and all(abs(float(c) - 400) < 1e-9 for c in df["c"]),
                "not every one of the 40 slice bases carries c = 400")
        for label, pat in (("most tensile interslice force", r"most tensile (−\d+) lb/ft"),
                           ("largest interslice compression", r"largest compression of (\d+)"),
                           ("thrust outside (%)", r"outside the slice on (\d+)% of the boundaries"),
                           ("slices with base tension", r"tension on the base of (\d+) slices near")):
            got = _from_warnings(label, warn, b)
            w.expect(label, got, pat)
        uns = b["search"]["unsolved"]
        w.check(uns["unsolved"] == 0, "Spencer left %d trial surfaces unsolved" % uns["unsolved"])
        w.expect("trial surfaces solved", uns["attempted"], r"Spencer answered on all (\d+) trial")
        zc = p.number(r"z<sub>c</sub> = 2c/γ = (\d+\.\d+) ft")[0]
        bc = w.lem(dict(sd, tcrack_depth=float(zc), tcrack_water=0.0), "spencer")
        w.expect("cracked FS", bc["results"]["FS"], r"clean solution at \*\*FS = (1\.\d+)\*\*")
        w.check(not bc["results"].get("warnings"), "the cracked run is not clean: %s"
                % bc["results"].get("warnings"))
        w.check(abs(bc["search"]["fs_cache"][0]["Depth"]) < 1e-6,
                "the cracked circle is not tangent to the contact (lowest point %.3f)"
                % bc["search"]["fs_cache"][0]["Depth"])

    with w.step("Guarding against local minima"):
        w.require(p.says("Here every one of them leads the search to the same surface, "
                         "tangent to the contact"),
                  "the page no longer says every start finds the contact surface")
        for c in list(sd["circles"]) + [toe]:
            bb = w.lem(dict(sd, circles=[c]), "spencer")
            w.expect("search from Depth %s" % c["Depth"], bb["results"]["FS"],
                     r"\*\*FS = (1\.\d+)\*\*, on a circle centered")
            w.check(abs(bb["search"]["fs_cache"][0]["Depth"]) < 0.01,
                    "the search from Depth %s ends at elevation %.3f, not on the contact"
                    % (c["Depth"], bb["search"]["fs_cache"][0]["Depth"]))

    with w.step("Factor of safety by method: the force-equilibrium radii"):
        for meth, label in (("janbu", "Janbu"), ("lowe", "Lowe"), ("corps", "Corps")):
            b = w.lem(sd, meth)
            w.expect("%s radius" % label, _radius(b["search"]["fs_cache"][0]),
                     r"%s(?: R =)? (\d+\.\d)" % label)

    with w.step("A weak foundation"):
        weak = dict(sd, materials=[dict(m) for m in sd["materials"]])
        weak["materials"][1]["c"] = float(
            p.number(r"change the\s+foundation's \*\*c\*\* to `(\d+)`")[0])
        b = w.lem(weak, "spencer")
        w.expect("weak-foundation FS", b["results"]["FS"], r"\*\*FS = (0\.\d+)\.\*\* The critical")
        xs = [x for x, _y in b["failure_surface"].coords]
        w.expect("depth tangent to the rock", b["search"]["fs_cache"][0]["Depth"],
                 r"runs down to the rock at elevation (−\d+)")
        w.expect("exit beyond the toe", -min(xs), r"exits (\d+) ft beyond the toe")
        w.check(any(float(c) == 300.0 for c in b["slice_df"]["c"]) and
                any(float(c) == 400.0 for c in b["slice_df"]["c"]),
                "the weak-foundation circle does not pass through both soils")
        b0 = w.lem(sd, "spencer")
        c0 = b0["search"]["fs_cache"][0]
        circ = {"Xo": c0["Xo"], "Yo": c0["Yo"], "Option": "Depth", "Depth": c0["Depth"],
                "R": _radius(c0)}
        b1 = w.lem(dict(weak, circles=[circ]), "spencer", analysis="single_surface")
        w.expect("contact circle, weak foundation", b1["results"]["FS"],
                 r"so it still has FS = (1\.\d+)")


def _from_warnings(label, text, bundle):
    """A number the warning strip prints."""
    t = text.replace("−", "-")
    if label.startswith("most tensile"):
        m = re.search(r"(-\d[\d,]*(?:\.\d+)?)", t)
    elif label.startswith("largest interslice"):
        m = re.search(r"compression[^\d-]*(\d[\d,]*(?:\.\d+)?)", t)
    elif label.startswith("thrust"):
        m = re.search(r"thrust outside the slice on (\d+(?:\.\d+)?)%", t)
    else:
        m = re.search(r"(\d+) slices? near the crest", t) or re.search(r"base of (\d+) slice", t)
    if not m:
        raise StepFailed("the warnings do not give the %s: %r" % (label, text))
    return float(m.group(1).replace(",", ""))
