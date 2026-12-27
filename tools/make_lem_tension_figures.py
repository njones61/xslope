"""Render the two tension crack figures of the limit equilibrium overview.

Both show one circle in an 8 m slope of cohesive soil, solved with Bishop's method.
The circle is the critical one of the search with the tension cutoff on.

- docs/lem/images/tension_crack_water.png: a crack of a depth the user enters, dry on the
  left and full of water on the right.
- docs/lem/images/tension_cutoff.png: no crack on the left, where the slices at the
  crest have tension on their bases, and the tension cutoff on, with a tensile
  strength of zero, on the right.

Run from the repo root:
    PYTHONPATH=. python3 tools/make_lem_tension_figures.py
"""
import contextlib
import copy
import io
import os
import sys
import tempfile
import warnings

warnings.filterwarnings("ignore")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, ROOT)

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from PIL import Image  # noqa: E402

from xslope.fileio import load_slope_data, save_slope_data_to_xlsx  # noqa: E402
from xslope.plot import plot_solution  # noqa: E402
from xslope.search import circular_search, file_search_window, run_lem_analysis  # noqa: E402

BASE = os.path.join(ROOT, "docs", "lem", "files", "xslope_simple_embankment.xlsx")
IMAGES = os.path.join(ROOT, "docs", "lem", "images")

HEIGHT, CREST = 8.0, 14.0               # m
SOIL = {"name": "clay", "gamma": 19.0, "c": 20.0, "phi": 15.0, "t_cut": 0.0}
SLICES = 30
CRACK = 1.6                             # m; the smallest, to 0.1 m, with no base tension


def model():
    """The slope, built on the simple embankment's workbook and read back."""
    sd = load_slope_data(BASE)
    sd["unit_system"], sd["gamma_water"] = "si", 9.81
    sd["materials"][0].update(SOIL)
    sd["profile_lines"][0]["coords"] = [(0.0, 0.0), (HEIGHT, HEIGHT), (HEIGHT + CREST, HEIGHT)]
    sd["circles"] = [{"Xo": HEIGHT / 2, "Yo": 2 * HEIGHT, "Depth": 0.0, "R": 2 * HEIGHT}]
    with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()):
        path = os.path.join(folder, "slope.xlsx")
        save_slope_data_to_xlsx(sd, path)
        return load_slope_data(path)


def panel(sd, res, slices, surface, title, path):
    fig = plt.figure(figsize=(8.0, 6.6))
    plot_solution(sd, slices, surface, res, fig=fig, frame="slices", show_title=True)
    ax = fig.axes[0]
    # One frame for both panels, so the two circles can be laid side by side.
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-0.6, HEIGHT + 4.6)
    ax.set_ylim(-1.8, HEIGHT + 0.7)
    ax.set_title(f"{title}: FS = {res['FS']:.3f}")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def pair(sd, circle, name, cases):
    """Solve the circle for each (title, settings) case; draw them side by side."""
    images = []
    with tempfile.TemporaryDirectory() as folder:
        for i, (title, settings) in enumerate(cases):
            one = copy.deepcopy(sd)
            one.update(settings, circles=[circle])
            with contextlib.redirect_stdout(io.StringIO()):
                run = run_lem_analysis(one, "bishop", analysis="single_surface",
                                       num_slices=SLICES)
            part = os.path.join(folder, f"{i}.png")
            panel(one, run["results"], run["slice_df"], run["failure_surface"], title, part)
            images.append(Image.open(part).convert("RGB"))
            tension = int((run["slice_df"]["n_eff"] < 0).sum())
            print(f"{title}: F = {run['results']['FS']:.3f}, {tension} slices in tension, "
                  f"{run['results'].get('tension_cutoff')}")
    both = Image.new("RGB", (sum(im.width for im in images), images[0].height), "white")
    x = 0
    for im in images:
        both.paste(im, (x, 0))
        x += im.width
    out = os.path.join(IMAGES, name)
    both.save(out)
    print("->", os.path.relpath(out, ROOT))


def main():
    sd = model()
    sd["tension_cutoff"] = True
    with contextlib.redirect_stdout(io.StringIO()):
        cache, *_ = circular_search(sd, "bishop", num_slices=SLICES, **file_search_window(sd))
    best = cache[0]
    circle = {"Xo": best["Xo"], "Yo": best["Yo"], "Depth": best["Depth"],
              "R": best["Yo"] - best["Depth"]}
    off = {"tension_cutoff": False}
    pair(sd, circle, "tension_crack_water.png", [
        ("Dry crack", {**off, "tcrack_depth": CRACK, "tcrack_water": 0.0}),
        ("Crack full of water", {**off, "tcrack_depth": CRACK, "tcrack_water": CRACK})])
    pair(sd, circle, "tension_cutoff.png", [
        ("No crack", off), ("Tension cutoff on", {"tension_cutoff": True})])


if __name__ == "__main__":
    main()
