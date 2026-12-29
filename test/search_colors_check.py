"""Checks for coloring a search's trial surfaces by factor of safety.

What this file locks:

  1. OFF BY DEFAULT. Without ``color_by_fs`` a search plot is what it was: gray
     trial surfaces, black circle centers, no color bar.

  2. THE COLORS. With it, every trial surface and circle center takes the color of
     its place in the order of factor of safety, computed here from the search's own
     values. The surface with the lowest factor of safety is drawn last, a trial with
     no solution is gray, and the critical surface stays red and on top.

  3. THE COLOR BAR reads the search's lowest and highest factors of safety at its
     ends, and rises between them.

  4. STUDIO. The LEM · Search Display panel has Color search results (off by default)
     and Color ramp (Spectral, dimmed while the box is off), and the view passes both
     to the circular and the non-circular plot.
"""

import contextlib
import io
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib                                                   # noqa: E402
import numpy as np                                                  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg         # noqa: E402
from matplotlib.colors import to_rgba                               # noqa: E402
from matplotlib.figure import Figure                                # noqa: E402

CIRCULAR = os.path.join(_REPO, "docs", "lem", "files", "xslope_simple_embankment.xlsx")
NONCIRC = os.path.join(_REPO, "docs", "lem", "files", "xslope_noncircular.xlsx")

FAILURES = []


def check(name, cond, detail=""):
    if cond:
        print(f"  ok    {name}")
    else:
        print(f"  FAIL  {name}" + (f": {detail}" if detail else ""))
        FAILURES.append(name + (f" ({detail})" if detail else ""))


def _searches():
    from xslope.fileio import load_slope_data
    from xslope.search import run_lem_analysis
    out = {}
    for kind, path, method in (("circular", CIRCULAR, "spencer"),
                               ("noncircular", NONCIRC, "spencer")):
        with contextlib.redirect_stdout(io.StringIO()):
            sd = load_slope_data(path)
            out[kind] = (sd, run_lem_analysis(sd, method, analysis="auto_search",
                                              surface=kind)["search"])
    return out


def _draw(kind, sd, search, **kw):
    from xslope import plot
    fig = Figure(figsize=(12, 7))
    FigureCanvasAgg(fig)
    if kind == "circular":
        plot.plot_circular_search_results(
            sd, search["fs_cache"], search_path=search["search_path"],
            circle_cache=search["circle_cache"], fig=fig, **kw)
    else:
        plot.plot_noncircular_search_results(
            sd, search["fs_cache"], search_path=search["search_path"], fig=fig, **kw)
    return fig


def _lines(fig, gid):
    return [a for a in fig.axes[0].lines if a.get_gid() == gid]


def _solved(fs):
    return fs is not None and np.isfinite(fs) and fs < 9999


def _expected(values, cmap):
    """Each solved value's color by its place in the sorted list, worked out apart
    from the plot's own code: the share of the other surfaces that are lower."""
    solved = sorted(v for v in values if _solved(v))
    ramp = matplotlib.colormaps[cmap]
    return {v: ramp(sum(s < v for s in solved) / (len(solved) - 1)) for v in set(solved)}


def _same(a, b):
    return np.allclose(to_rgba(a)[:3], to_rgba(b)[:3], atol=1e-6)


def check_plots(searches):
    for kind, (sd, search) in searches.items():
        plain = _draw(kind, sd, search)
        check(f"{kind}: off, one axes and gray surfaces",
              len(plain.axes) == 1
              and all(_same(a.get_color(), "gray") for a in _lines(plain, "TESTED_SURFACES")))
        for cmap in ("Spectral", "BGYR_r"):
            fig = _draw(kind, sd, search, color_by_fs=True, cmap=cmap)
            trials = (search["circle_cache"] if kind == "circular"
                      else search["fs_cache"][1:])
            values = [r["FS"] for r in (search["circle_cache"] if kind == "circular"
                                        else search["fs_cache"])]
            colors = _expected(values, cmap)
            by_shape = {}
            for r in trials:
                key = np.round(np.array(r["failure_surface"].coords), 9).tobytes()
                by_shape.setdefault(key, []).append(r["FS"])
            lines, wrong = _lines(fig, "TESTED_SURFACES"), 0
            for a in lines:
                key = np.round(np.column_stack(a.get_data()).astype(float), 9).tobytes()
                want = [colors[v] if _solved(v) else "0.75" for v in by_shape.get(key, [])]
                wrong += not any(_same(a.get_color(), w) for w in want)
            check(f"{kind}, {cmap}: every trial surface has its color",
                  len(lines) == len(trials) and not wrong,
                  f"{len(lines)} of {len(trials)} drawn, {wrong} wrong")
            crit = _lines(fig, "CRITICAL_SURFACE")
            order = list(fig.axes[0].lines)
            check(f"{kind}, {cmap}: the critical surface is red, over the trials",
                  len(crit) == 1 and _same(crit[0].get_color(), "red")
                  and order.index(crit[0]) > max(order.index(a) for a in lines))
            if kind == "circular":
                check(f"{kind}, {cmap}: the lowest surface is drawn last",
                      _same(lines[-1].get_color(), colors[min(colors)]))
                fs = [r["FS"] for r in search["fs_cache"]]
                check(f"{kind}: this search has centers with no solution",
                      any(not _solved(v) for v in fs))
                at = {}
                for r in search["fs_cache"]:
                    at.setdefault((r["Xo"], r["Yo"]), r["FS"])
                bad = 0
                for a in _lines(fig, "CIRCLE_CENTERS"):
                    v = at.get((a.get_xdata()[0], a.get_ydata()[0]))
                    if _same(a.get_color(), "red"):
                        continue
                    want = colors.get(v) if _solved(v) else "0.75"
                    bad += want is None or not _same(a.get_color(), want)
                check(f"{kind}, {cmap}: every circle center has its color", not bad,
                      f"{bad} wrong")
            check(f"{kind}, {cmap}: a color bar", len(fig.axes) == 2)
            if len(fig.axes) == 2:
                fig.canvas.draw()
                ticks = [float(t.get_text()) for t in fig.axes[1].get_yticklabels()]
                solved = [v for v in values if _solved(v)]
                check(f"{kind}, {cmap}: the color bar runs from lowest to highest",
                      ticks == sorted(ticks)
                      and abs(ticks[0] - min(solved)) < 6e-4
                      and abs(ticks[-1] - max(solved)) < 6e-4, f"{ticks}")
                check(f"{kind}, {cmap}: the color bar is clear of the plot",
                      fig.axes[1].get_position().x0 > fig.axes[0].get_position().x1
                      and fig.axes[1].get_tightbbox(fig.canvas.get_renderer()).x1
                      <= fig.bbox.x1)


def check_studio(searches):
    from PySide6.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from tools.studio_settings import redirected
    from xslope.colormaps import FS_RAMP_CHOICES
    with redirected():
        from studio import canvas
        from studio.display_panels import SearchDisplayPanel
        panel = SearchDisplayPanel()
        opts = panel.options()
        check("panel: off, Spectral and the ramp dimmed",
              opts["color_by_fs"] is False and opts["cmap"] == "Spectral"
              and not panel.cmap.isEnabled(), f"{opts}")
        box = panel._boxes["color_by_fs"]
        check("panel: the box's words", box.text() == "Color search results", box.text())
        box.setChecked(True)
        check("panel: the box turns the ramp on",
              panel.options()["color_by_fs"] is True and panel.cmap.isEnabled())
        check("panel: every ramp is offered and exists",
              [panel.cmap.itemData(i) for i in range(panel.cmap.count())]
              == [name for name, _ in FS_RAMP_CHOICES]
              and all(name in matplotlib.colormaps for name, _ in FS_RAMP_CHOICES))
        panel.cmap.setCurrentIndex(panel.cmap.findText("Viridis"))
        seen = {}
        names = {"circular": "plot_circular_search_results",
                 "noncircular": "plot_noncircular_search_results"}
        view = canvas.MplCanvas()
        view._draw = lambda fn, *a, **k: fn(Figure())
        for kind, (sd, search) in searches.items():
            real = getattr(canvas, names[kind])
            setattr(canvas, names[kind],
                    lambda *a, _k=kind, **kw: seen.__setitem__(_k, kw))
            try:
                view.render_search(sd, search, panel.options())
            finally:
                setattr(canvas, names[kind], real)
            kw = seen.get(kind) or {}
            check(f"view: {kind} gets the box and the ramp",
                  kw.get("color_by_fs") is True and kw.get("cmap") == "viridis",
                  f"{ {k: kw.get(k) for k in ('color_by_fs', 'cmap')} }")


def run():
    FAILURES.clear()
    searches = _searches()
    print("Search plots")
    check_plots(searches)
    print("Studio")
    check_studio(searches)
    return list(FAILURES)


if __name__ == "__main__":
    bad = run()
    print("\nsearch colors: " + ("all checks pass" if not bad else f"{len(bad)} FAILED"))
    sys.exit(1 if bad else 0)
