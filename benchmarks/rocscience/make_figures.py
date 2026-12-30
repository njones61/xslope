"""Render the side-by-side (inputs | solution) figures for the verification
corpus pages (docs/verification/rocscience.md).

For every built corpus file this renders plot_inputs (with coordinate labels,
verification-manual style) and a representative solved surface, then stitches
the two panels into one PNG in docs/verification/images/. Search problems are
re-solved here so the figure shows the critical surface, not the stored seed,
with the settings the file's test tag runs it with, so the factor of safety in
the figure's title is the one the page locks.

Run from the repo root:  python benchmarks/rocscience/make_figures.py [vpNNN ...]
"""

import glob
import io
import os
import re
import sys
import warnings
import contextlib

warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

from xslope.fileio import load_slope_data
from xslope.slice import generate_slices
from xslope import solve
from xslope.plot import plot_inputs, plot_solution

SRC = os.path.join(os.path.dirname(__file__), '..', '..', 'docs', 'verification', 'files', 'rocscience')

# Talbingo (vp005/vp006) has 26 vertices, half of them within a few metres at
# the crest - no readable label layout exists at panel size, so those two
# figures skip the coordinate labels (the manual's Table 5.2 carries them).
NO_COORD_LABELS = {'vp005', 'vp006', 'vp109'}
# Geometries with tight vertex clusters where the leader-line layout helps;
# everywhere else labels sit plainly beside their vertices (coord_arrows=False).
COORD_ARROWS = {'vp051'}
OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'docs', 'verification', 'images')

# (file stem, surface kind, method) — kind: circle = the stored circle is the
# critical one (single_circle problems and searches whose critical circle was
# stored back); csearch/ncsearch = re-run the search; noncirc = the stored
# non-circular surface; rapid = rapid drawdown on the stored circle / search.
CASES = [
    ('xslope_acads_simple', 'csearch', 'bishop', 'lem'),
    ('xslope_arai_tagyo', 'csearch', 'bishop', 'lem'),
    ('xslope_acads_weak_layer', 'ncsearch', 'spencer', 'lem'),
    ('vp002', 'csearch', 'bishop'),
    ('vp003', 'csearch', 'spencer'),
    ('vp004', 'csearch', 'spencer'),
    ('vp005', 'circle', 'spencer'),
    ('vp006', 'circle', 'spencer'),
    ('vp008', 'noncirc', 'spencer'),
    ('vp009', 'ncsearch', 'spencer'),
    ('vp010', 'csearch', 'bishop'),
    ('vp015', 'csearch', 'spencer'),
    ('vp016', 'csearch', 'spencer'),
    ('vp017', 'csearch', 'spencer'),
    ('vp018', 'ncsearch', 'spencer'),
    ('vp019', 'ncsearch', 'spencer'),
    ('vp020', 'ncsearch', 'spencer'),
    ('vp021a', 'circle', 'spencer'),
    ('vp021b', 'circle', 'spencer'),
    ('vp021c', 'circle', 'spencer'),
    ('vp022a', 'circle', 'spencer'),
    ('vp022b', 'circle', 'spencer'),
    ('vp023', 'csearch', 'bishop'),
    ('vp024', 'csearch', 'bishop'),
    ('vp025', 'noncirc', 'spencer'),
    ('vp026', 'noncirc', 'spencer'),
    ('vp027', 'circle', 'spencer'),
    ('vp028a', 'circle', 'bishop'),
    ('vp028b', 'circle', 'bishop'),
    ('vp028c', 'circle', 'bishop'),
    ('vp029', 'circle', 'spencer'),
    ('vp030a', 'circle', 'bishop'),
    ('vp030b', 'circle', 'bishop'),
    ('vp032a', 'circle', 'bishop'),
    ('vp032b', 'circle', 'bishop'),
    ('vp032c', 'circle', 'bishop'),
    ('vp033', 'circle', 'bishop'),
    ('vp034', 'noncirc', 'spencer'),
    ('vp035', 'csearch', 'bishop'),
    ('vp037', 'circle', 'bishop'),
    ('vp038a', 'circle', 'bishop'),
    ('vp038b', 'circle', 'bishop'),
    ('vp038c', 'circle', 'bishop'),
    ('vp039a', 'circle', 'spencer'),
    ('vp039b', 'circle', 'spencer'),
    ('vp039c', 'circle', 'spencer'),
    ('vp039d', 'circle', 'spencer'),
    ('vp049', 'noncirc', 'janbu'),
    ('vp058', 'circle', 'bishop'),
    ('vp059', 'noncirc', 'janbu'),
    ('vp060', 'noncirc', 'spencer'),
    ('vp060_four_nails', 'noncirc', 'spencer'),
    ('vp106a', 'csearch', 'bishop'),
    ('vp106b', 'csearch', 'bishop'),
    ('vp106c', 'csearch', 'bishop'),
    ('vp106d', 'csearch', 'bishop'),
    ('vp106e', 'csearch', 'bishop'),
    ('vp107a', 'circle', 'bishop'),
    ('vp107b', 'circle', 'bishop'),
    ('vp108a', 'circle', 'bishop'),
    ('vp108b', 'circle', 'bishop'),
    ('vp109', 'circle', 'bishop'),
    ('vp036', 'csearch', 'bishop'),
    ('vp040', 'noncirc', 'janbu'),
    ('vp041', 'csearch', 'bishop'),
    ('vp042', 'circle', 'spencer'),
    ('vp044a', 'csearch', 'spencer'),
    ('vp044b', 'csearch', 'spencer'),
    ('vp044c', 'csearch', 'spencer'),
    ('vp045a', 'csearch', 'spencer'),
    ('vp045b', 'csearch', 'spencer'),
    ('vp046', 'csearch', 'spencer'),
    ('vp046b', 'csearch', 'spencer'),
    ('vp047', 'noncirc', 'janbu'),
    ('vp048', 'noncirc', 'janbu'),
    ('vp050', 'noncirc', 'janbu'),
    ('vp051', 'circle', 'spencer'),
    ('vp052a', 'csearch', 'spencer'),
    ('vp052b', 'csearch', 'spencer'),
    ('vp054a', 'circle', 'bishop'),
    ('vp054b', 'circle', 'bishop'),
    ('vp053', 'noncirc', 'spencer'),
    ('vp055', 'csearch', 'spencer'),
    ('vp056', 'csearch', 'spencer'),
    ('vp057', 'circle', 'spencer'),
    ('vp061a', 'csearch', 'spencer'),
    ('vp061b', 'csearch', 'spencer'),
    ('vp062a', 'csearch', 'spencer'),
    ('vp062b', 'csearch', 'spencer'),
    ('vp063', 'ncsearch', 'spencer'),
    ('vp064', 'circle', 'spencer'),
    ('vp065', 'circle', 'bishop'),
    ('vp066', 'circle', 'spencer'),
    ('vp067', 'circle', 'spencer'),
    ('vp068', 'circle', 'bishop'),
    # VP103's two competing mechanisms: vp103a/c are seeded on the DEEP surface,
    # vp103d on the SHALLOW one, so the non-circular search in each file renders
    # the mode that file is about.
    ('vp103a', 'ncsearch', 'spencer'),
    ('vp103c', 'ncsearch', 'spencer'),
    ('vp103d', 'ncsearch', 'spencer'),
    ('vp104a', 'csearch', 'spencer'),
    ('vp104b', 'csearch', 'spencer'),
    ('vp069', 'circle', 'spencer'),
    ('vp070a', 'csearch', 'spencer'),
    ('vp070b', 'csearch', 'spencer'),
    ('vp071a', 'csearch', 'spencer'),
    ('vp071b', 'csearch', 'spencer'),
    ('vp072a', 'circle', 'spencer'),
    ('vp072b', 'circle', 'spencer'),
    ('vp073', 'csearch', 'spencer'),
    ('vp074', 'csearch', 'spencer'),
    ('vp075', 'csearch', 'spencer'),
    ('vp076a', 'csearch', 'spencer'),
    ('vp076b', 'csearch', 'spencer'),
    ('vp077a', 'csearch', 'spencer'),
    ('vp077b', 'csearch', 'spencer'),
    ('vp078', 'csearch', 'bishop'),
    ('vp079', 'csearch', 'spencer'),
    ('vp080a', 'circle', 'spencer'),
    ('vp080b', 'circle', 'spencer'),
    ('vp081', 'csearch', 'spencer'),
    ('vp082', 'csearch', 'spencer'),
    ('vp083a', 'csearch', 'spencer'),
    ('vp083b', 'csearch', 'spencer'),
    ('vp084a', 'csearch', 'spencer'),
    ('vp084b', 'csearch', 'spencer'),
    ('vp084c', 'csearch', 'spencer'),
    ('vp084d', 'csearch', 'spencer'),
    ('vp085a', 'circle', 'bishop'),
    ('vp085b', 'circle', 'bishop'),
    ('vp086', 'csearch', 'spencer'),
    ('vp087', 'circle', 'bishop'),
    ('vp088', 'circle', 'spencer'),
    ('vp089', 'circle', 'spencer'),
    ('vp090', 'circle', 'bishop'),
    ('vp091', 'circle', 'spencer'),
    ('vp092', 'circle', 'bishop'),
    ('vp093', 'circle', 'bishop'),
    ('vp094', 'circle', 'bishop'),
    ('vp096', 'rapid_circle', 'spencer'),
    ('vp097', 'rapid_csearch', 'spencer'),
    ('vp098', 'rapid_csearch', 'spencer'),
    ('vp099', 'rapid_csearch', 'spencer'),
    ('vp102a', 'csearch', 'spencer'),
    ('vp102b', 'csearch', 'spencer'),
    ('vp100', 'csearch', 'bishop'),
    ('vp101', 'csearch', 'bishop'),
]


# Opt-in matric-suction apparent-cohesion angle phi_b per file (extended
# Mohr-Coulomb), for the unsaturated-seepage cases whose published FS credits
# suction — the figure must solve the SAME way the lock does. Empty for every
# other file, so no existing figure changes.
SUCTION = {
    'vp038a': {'Cut soil': 15.0},
    'vp038b': {'Cut soil': 15.0},
    'vp038c': {'Cut soil': 15.0},
}


# A level-ground surface has no uphill side to read the facing from, so the figure
# takes the facing the file's test tag sets.
RIGHT_FACING = {'vp026': True}

DOCS = os.path.join(os.path.dirname(__file__), '..', '..', 'docs')
TAG = re.compile(r'<!--\s*test:\s*(.*?)\s*-->')


def _search_settings(xlsx, kind):
    """The search settings the docs' test tag runs ``xlsx`` with, as keyword
    arguments for the search, read the way run_tests.py reads them. A file with
    no search tag, or with tags that disagree, keeps the 50-slice default."""
    want = 'noncircular_search' if kind == 'ncsearch' else 'circular_search'
    target = os.path.realpath(xlsx)
    found = set()
    for md in glob.glob(os.path.join(DOCS, '**', '*.md'), recursive=True):
        with open(md, encoding='utf-8') as f:
            for line in f:
                m = TAG.search(line)
                if not m:
                    continue
                kv = {k.strip(): v.strip() for k, v in
                      (p.split('=', 1) for p in m.group(1).split(',') if '=' in p)}
                rapid = kv.get('rapid', 'false').lower() in ('true', '1', 'yes')
                if (kv.get('type') != want or rapid != (kind == 'rapid_csearch')
                        or os.path.realpath(os.path.join(os.path.dirname(md),
                                                         kv.get('file', ''))) != target):
                    continue
                opts = {'num_slices': int(kv.get('num_slices', 30))}
                if want == 'circular_search':
                    opts['seed'] = kv.get('seed', 'circles').lower()
                    opts['composite'] = kv.get('composite', 'false').lower() in ('true', '1', 'yes')
                    for key in ('center_box', 'entry_range', 'exit_range', 'tangent_depth'):
                        if kv.get(key):
                            opts[key] = tuple(float(v) for v in kv[key].split(';') if v.strip())
                found.add(tuple(sorted(opts.items())))
    return dict(found.pop()) if len(found) == 1 else {'num_slices': 50}


def _solve_case(sd, kind, method, suction_phi_b=None, search=None, right_facing=None):
    """Return (slice_df, failure_surface, results) for the representative surface."""
    search = search or {'num_slices': 50}
    fn = getattr(solve, method)
    if kind in ('circle', 'rapid_circle'):
        # VP22's circle dips below the model base: it is a composite surface.
        composite = sd['circles'][0]['Depth'] < sd['domain_polygon'].bounds[1]
        ok, res = generate_slices(sd, circle=sd['circles'][0], num_slices=60,
                                  composite=composite, suction_phi_b=suction_phi_b,
                                  rapid=(kind == 'rapid_circle'))
        if not ok:
            raise RuntimeError(res)
        df, fs = res
        if kind == 'rapid_circle':
            from xslope.advanced import rapid_drawdown
            s, r = rapid_drawdown(df, method, debug_level=0)
        else:
            s, r = fn(df)
        if not s:
            raise RuntimeError(r)
        return df, fs, r
    if kind == 'noncirc':
        ok, res = generate_slices(sd, non_circ=sd['non_circ'], num_slices=60,
                                  right_facing=right_facing)
        if not ok:
            raise RuntimeError(res)
        df, fs = res
        s, r = fn(df)
        if not s:
            raise RuntimeError(r)
        return df, fs, r
    if kind in ('csearch', 'rapid_csearch'):
        from xslope.search import circular_search
        cache, _, _, _ = circular_search(sd, method, rapid=(kind == 'rapid_csearch'),
                                         **search)
        best = cache[0]
        return best['slices'], best['failure_surface'], best['solver_result']
    if kind == 'ncsearch':
        from xslope.search import noncircular_search
        cache, _, _ = noncircular_search(sd, method, **search)
        best = cache[0]
        return best['slices'], best['failure_surface'], best['solver_result']
    raise ValueError(kind)


def make_figure(stem, kind, method, src=None, panel_size=(8.0, 5.0), dpi=150):
    base = SRC if src is None else os.path.join(os.path.dirname(__file__), '..', '..', 'docs', src, 'files')
    xlsx = os.path.join(base, f'{stem}.xlsx')
    sd = load_slope_data(xlsx)
    with contextlib.redirect_stdout(io.StringIO()):
        df, fs, results = _solve_case(sd, kind, method, suction_phi_b=SUCTION.get(stem),
                                      search=_search_settings(xlsx, kind),
                                      right_facing=RIGHT_FACING.get(stem))

    paths = []
    for which in ('inputs', 'solution'):
        fig = plt.figure(figsize=panel_size)
        if which == 'inputs':
            # A file can store a starting circle beside its non-circular start; the
            # inputs panel draws the one the solution beside it was searched from.
            shown = dict(sd, circular=False) if kind == 'ncsearch' else sd
            plot_inputs(shown, fig=fig, show_title=True,
                        title=f'{stem} — inputs',
                        label_coordinates=stem not in NO_COORD_LABELS,
                        coord_arrows=stem in COORD_ARROWS,
                        coord_label_size=6)
        else:
            plot_solution(sd, df, fs, results, fig=fig, show_title=True)
        p = os.path.join(OUT, f'_{stem}_{which}.png')
        fig.savefig(p, dpi=dpi, bbox_inches='tight')
        plt.close(fig)
        paths.append(p)

    # stitch horizontally at equal height
    imgs = [Image.open(p) for p in paths]
    h = min(im.height for im in imgs)
    imgs = [im.resize((int(im.width * h / im.height), h)) for im in imgs]
    combo = Image.new('RGB', (sum(im.width for im in imgs) + 20, h), 'white')
    x = 0
    for im in imgs:
        combo.paste(im, (x, 0))
        x += im.width + 20
    out = os.path.join(OUT, f'{stem}.png')
    combo.save(out)
    for p in paths:
        os.remove(p)
    return out


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    only = set(sys.argv[1:])
    for case in CASES:
        stem, kind, method = case[:3]
        src = case[3] if len(case) > 3 else None
        if only and stem not in only:
            continue
        try:
            out = make_figure(stem, kind, method, src=src)
            print('ok ', stem)
        except Exception as e:
            print('FAIL', stem, ':', repr(e)[:100])
