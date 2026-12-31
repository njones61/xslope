"""Builders for the Rocscience Slide2 verification corpus (docs/verification.md).

Each vpNNN() function reproduces one manual problem as an XSLOPE input file in
docs/verification/files/rocscience/, from the manual's tabulated data and coordinate-labeled
figures (see the corpus section of docs/verification.md for the methodology and
status table). Run this script to regenerate every built problem.

Extraction pipeline for new problems:
  1. text: pdftotext -layout Slide_SlopeStabilityVerification.pdf (properties,
     search settings, results tables)
  2. figures: pdftoppm -png -r 150 -f <page> -l <page> ... then read the
     coordinate labels off the geometry figure (printed page == pdf page)
  3. build via xslope.fileio.save_slope_data_to_xlsx, verify against the
     manual's Slide2/reference values, add a test tag in docs/verification.md
"""

import math
import os
import sys
import warnings

warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(__file__))

from xslope.fileio import load_slope_data as _load_slope_data  # noqa: E402
from xslope.fileio import save_slope_data_to_xlsx as _write_xlsx  # noqa: E402
from benchmarks._xlsx_writer import emit_water_mode  # noqa: E402
from elastic_props import assign_elastic_props, resolve_unit_system  # noqa: E402
from vendor_tcut import apply_vendor_t_cut, apply_vendor_e_nu  # noqa: E402
from benchmarks.tag_k0 import apply_tag_k0  # noqa: E402
from tools.fill_reinforce_formula_cache import fill_reinforce_cache  # noqa: E402

# Files these builders load purely as a GEOMETRY/FORMAT donor, then overwrite with
# their own problem. Their elastic constants belong to THEIR problem, so they are
# stripped on the way in — see load_slope_data below.
_GEOMETRY_DONORS = {'xslope_acads_simple.xlsx', 'xslope_acads_weak_layer.xlsx',
                    'xslope_levee_poly.xlsx'}

# Reliability standard deviations (fileio.MAT_NUM_HEADERS s(g), s(c), s(f), s(c/p),
# s(d), s(psi)). Donor-carried, like E/nu, and cleared for the same reason — see
# load_slope_data.
_SIGMA_KEYS = ('sigma_gamma', 'sigma_c', 'sigma_phi',
               'sigma_cp', 'sigma_d', 'sigma_psi')


def load_slope_data(path):
    """Load a base file, clearing E/nu and the sigmas when it is a geometry donor.

    Nearly every builder here starts from a donor file and rewrites the geometry and
    strengths, so the donor's elastic constants are a leftover, not a choice. They
    used to be harmless because the donor carried the unit-blind default that
    assign_elastic_props recognises and replaces — but the donor now carries its own
    VENDOR constants (it is RS2-1), which would read as "set deliberately" and be
    copied verbatim into ~90 unrelated problems. Clearing them at the door makes the
    invariant explicit: after this, a material with a non-zero E is one THIS builder
    set on purpose.

    The same argument applies to the reliability standard deviations. ACADS 1(a) is
    also the design/reliability sample and carries s(g)=1.2, s(c)=1.8, s(f)=2.744 —
    the ACADS soil's dispersion, describing no other problem. A copied sigma is inert
    on a deterministic FS row but not harmless: it offers list_params a bogus one-click
    ±sigma range, and any probabilistic run on the file would be meaningless. The
    probabilistic problems here (VP28/29/33-36) set their published sigmas explicitly
    after this call, so clearing at the door costs them nothing.
    """
    sd = _load_slope_data(path)
    if os.path.basename(str(path)) in _GEOMETRY_DONORS:
        for m in sd.get('materials', []):
            m['E'] = 0.0
            m['nu'] = 0.0
            for k in _SIGMA_KEYS:
                m[k] = 0.0
    return sd

OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'docs', 'verification', 'files', 'rocscience')
ACADS_1A = os.path.join(os.path.dirname(__file__), '..', '..',
                        'docs', 'lem', 'files', 'xslope_acads_simple.xlsx')


# NOTE ON t_res: none of the manual problems publish a RESIDUAL tensile capacity
# for their reinforcement, so every builder leaves t_res unset (NaN). Unset means
# "no post-peak drop": the bar is elastic-perfectly-plastic and holds t_max once
# it yields, which is what the published analyses assume. Do NOT write 0.0 there —
# zero is a real, and very aggressive, value meaning the bar ruptures brittly and
# carries nothing afterwards.


def save_slope_data_to_xlsx(slope_data, path):
    """Write an input file, assigning physically reasonable FEM elastic constants
    (E, nu) by soil type to any material that does not carry deliberately-set values.

    The corpus files are LEM-first, so most builders never mention E/nu/psi — but the
    FEM refuses to run without E > 0. Historically these were filled with a single
    unit-blind default (E = 100,000, nu = 0.3): a reasonable METRIC value (100 MPa)
    that on an English-unit file (gamma in pcf) reads as 100,000 psf ~ 4.8 MPa —
    ~10x too soft, producing absurd displacements. It does NOT change the SSRM factor
    of safety, which is invariant to the elastic constants, but it corrupts the
    deformation output and the displacement-vector figure panels.

    Where the problem HAS a vendor model, though, that model specifies E and nu and
    RS2 solved its published SSR with them: those transcribe verbatim
    (apply_vendor_e_nu / vendor_tcut.VENDOR_E_NU) and the classifier never sees the
    material. The classifier is the fallback for the rows with no vendor model behind
    them, not the default.

    assign_elastic_props() (elastic_props.py) picks E and nu from the
    docs/fem/overview table by soil type, in the file's OWN unit system (unit detected
    from the unit weights: pcf ~ 90-160 vs kN/m3 ~ 15-25). A material that carries a
    deliberately-set, non-default E/nu (e.g. the Pruska cases, which publish theirs,
    or a vendor .fez model) is left alone. psi is deliberately untouched: it doubles
    as the modified-envelope angle for the 'cp' strength option, and fileio already
    reads a blank cell as zero.

    It also transcribes the RS2 vendor tensile caps (vendor_tcut.VENDOR_T_CUT) onto
    the materials, keyed by the output file name. That step CLEARS t_cut first: most
    builders here start from load_slope_data(ACADS_1A) and copy its material dict, so
    without the clear that base file's cap would ride into every derived problem.

    The unit-system LABEL is re-derived the same way and for the same reason: the
    donor is metric, most of these problems are not, and the v18 Units selector
    persists whatever label the data carries (resolve_unit_system, elastic_props.py).

    The K0 initial stress goes on the same way (apply_tag_k0, benchmarks/tag_k0.py),
    keyed by output file name and read from the doc page's own test tag: this corpus is
    scored under RS2's isotropic at-rest field stress, and until the builders wrote
    main!D16 that convention lived only on the tag, so the locked SSRM numbers were not
    reproducible from the FILE. It CLEARS k0 first, for the same reason t_cut is
    cleared -- ACADS 1(a) is the geometry donor for nearly every problem here and is
    itself a K0 = 1 model, so an uncleared K0 would ride into every problem derived
    from it.

    Finally the water goes out in v22's automatic form (emit_water_mode). A builder
    here transcribes the published figure, and published figures draw ponded water
    as a hydrostatic block on the submerged face — that transcription stays, because
    it is the evidence that the figure was read correctly. What emit_water_mode does
    is check it: the block is removed from the FILE only where the load derived from
    the model's own water definition reproduces it on pressure, resultant and reach,
    so every rebuild re-proves the equivalence rather than assuming it. A block over
    the pool that the derivation does NOT reproduce raises. vp068 is the recorded
    exception and sets water_loads='manual' with its reason.

    The reinforce sheet's Dir/Appl cells are formulas on the row's Type; the
    writer leaves them without a stored result, so every reader but Excel (the
    docs sheet renders among them) would see them blank. fill_reinforce_cache
    stores the results the formulas give (tools/fill_reinforce_formula_cache.py).
    """
    resolve_unit_system(slope_data)
    _vendor_set = apply_vendor_e_nu(slope_data.get('materials', []), path)
    assign_elastic_props(slope_data.get('materials', []), pinned=_vendor_set)
    apply_vendor_t_cut(slope_data.get('materials', []), path)
    apply_tag_k0(slope_data, path)
    out = _write_xlsx(emit_water_mode(slope_data, os.path.basename(path)), path)
    fill_reinforce_cache(path)
    return out


def vp002():
    """ACADS 1(b) (Giam & Donald 1989): the 1(a) slope with c'=32, phi'=10,
    gamma=20 and a water-filled tension crack of depth 2c/(gamma*sqrt(ka))
    [Craig 1997]. Slide2: Bishop 1.596, Spencer 1.592, Janbu corrected 1.489,
    GLE 1.592; Giam reference 1.65."""
    ka = (1 - math.sin(math.radians(10.0))) / (1 + math.sin(math.radians(10.0)))
    depth = 2 * 32.0 / (20.0 * math.sqrt(ka))     # 3.8136 m
    sd = load_slope_data(ACADS_1A)                 # ACADS 1(a) geometry
    m = sd['materials'][0]
    m.update(c=32.0, phi=10.0, gamma=20.0, name='ACADS 1(b) soil')
    crack = dict(m)
    crack['name'] = 'ACADS 1(b) soil (crack zone)'
    sd['materials'] = [crack, m]
    # RS2 #002 models the tension crack PHYSICALLY, as a near-surface zone with
    # tensile strength T = 0 over a T = 32 substrate, its base parallel to the
    # ground surface. The vendor .fez puts that base at el 21.13 / 31.13, i.e.
    # 3.87 m down; the Craig depth this file's LEM crack uses is 3.814 m. The two
    # are the same crack read to different precision, so the zone is laid at the
    # file's OWN crack depth and the FEM zone and the LEM crack cut at one
    # elevation -- 0.056 m apart they would instead leave a sliver band that the
    # slicer cannot resolve. tcrack_depth stays: the LEM reads it, the FEM reads
    # the zone.
    dz = round(depth, 3)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 25.0), (30.0, 25.0), (50.0, 35.0), (90.0, 35.0)]},
        {'mat_id': 1, 'coords': [(0.0, 25.0 - dz), (30.0, 25.0 - dz),
                                 (50.0, 35.0 - dz), (90.0, 35.0 - dz)]},
    ]
    sd['tcrack_depth'] = dz
    sd['tcrack_water'] = dz
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp002.xlsx'))
    return 'vp002.xlsx'




LEVEE_POLY = os.path.join(os.path.dirname(__file__), '..', '..',
                          'docs', 'seep', 'files', 'xslope_levee_poly.xlsx')

# Talbingo Dam (ACADS 2(a)/2(b)) — Table 5.2 point coordinates, connectivity
# read from Figures 5.1/5.2 (upstream shell | transition | core | filter seam |
# downstream transition | downstream shell).
_T = {1: (0, 0), 2: (315.5, 162), 3: (319.5, 162), 4: (321.6, 162), 5: (327.6, 162),
      6: (386.9, 130.6), 7: (394.1, 130.6), 8: (453.4, 97.9), 9: (460.6, 97.9),
      10: (515, 65.3), 11: (521.1, 65.3), 12: (577.9, 31.4), 13: (585.1, 31.4),
      14: (648, 0), 15: (168.1, 0), 16: (302.2, 130.6), 17: (200.7, 0),
      18: (311.9, 130.6), 19: (307.1, 0), 20: (331.3, 130.6), 21: (328.8, 146.1),
      22: (310.7, 0), 23: (333.7, 130.6), 24: (331.3, 146.1), 25: (372.4, 0),
      26: (347, 130.6)}

_TALBINGO_ZONES = [  # (mat_id, point numbers, ccw or cw — shapely doesn't care)
    (0, [1, 2, 16, 15]),                          # upstream rockfill shell
    (1, [2, 3, 18, 17, 15, 16]),                  # upstream transition
    (3, [3, 4, 21, 20, 19, 17, 18]),              # core (inclined)
    (2, [4, 5, 24, 23, 22, 19, 20, 21]),          # filter (very thin seam)
    (1, [5, 26, 25, 22, 23, 24]),                 # downstream transition
    (0, [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 25, 26]),  # downstream rockfill shell
]


def _talbingo_slope_data():
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)   # polygon-mode base
    base_mat = dict(sd['materials'][0])
    props = [('Rockfill', 0.0, 45.0, 20.4), ('Transitions', 0.0, 45.0, 20.4),
             ('Filter', 0.0, 45.0, 20.4), ('Core', 85.0, 23.0, 18.1)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base_mat)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='none')
        sd['materials'].append(m)
    sd['polygons'] = [{'polygon': Polygon([_T[i] for i in pts]), 'mat_id': mid}
                      for mid, pts in _TALBINGO_ZONES]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['circular'] = True
    return sd


def _vp005_slope_data():
    """vp005's model: the Talbingo dam with ACADS 2(a)'s critical circle."""
    sd = _talbingo_slope_data()
    # ACADS 2(a) asks for the CRITICAL circle, not a specified one: this is the
    # shallow face-parallel minimum recovered by a circular search and locked at
    # Bishop 1.955. (Do not "simplify" this to the round Xc=100, Yc=290, R=278 —
    # that is 2(b)'s specified circle, which belongs to vp006 and reads 2.208.)
    sd['circles'] = [{'Xo': -70.6372664912, 'Yo': 525.7912504813,
                      'Depth': 23.7912504813, 'R': 502.0}]
    return sd


def vp005():
    """ACADS 2(a) (Giam & Donald 1989): Talbingo Dam at end of construction,
    4 zones, critical circular surface. Slide2: Bishop 1.948, Spencer 1.948,
    GLE 1.948, Janbu corrected 1.949; Giam reference 1.95. The minimum is a
    shallow slide parallel to the (steeper) upstream face."""
    sd = _vp005_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp005.xlsx'))
    return 'vp005.xlsx'


# RS2 Part 4's own SSR rings for the Talbingo dam, read verbatim from the vendor
# models' SSR_polygonal_zones block (benchmarks/rocscience/rs2_ssr_zones.py) and
# hard-coded so the corpus rebuilds without them. #005 is an Exclusion Area over the
# downstream shell (its ring repeats no closing vertex; shapely closes it); #006 is
# a Search Area around the upstream circle.
_VP005_SSR_EXCLUSION = [
    (386.9, 130.6), (386.9, -2.22045e-16), (648.0, 0.0), (585.1, 31.4), (577.9, 31.4),
    (521.1, 65.3), (515.0, 65.3), (460.6, 97.9), (453.4, 97.9), (394.1, 130.6)]
_VP006_SSR_SEARCH = [
    (337.693, 156.655), (332.733, 149.028), (321.296, 131.643), (301.471, 106.786),
    (282.104, 86.9617), (253.282, 65.612), (218.97, 44.5673), (191.673, 33.2825),
    (160.106, 24.1326), (129.302, 18.6427), (106.884, 16.5077), (82.3323, 16.5077),
    (59.6101, 20.1677), (46.2384, 23.742), (43.4453, 27.1826), (26.5181, 18.6427),
    (29.4837, 15.139), (45.1228, 9.79785), (62.5076, 7.05289), (90.1096, 5.22292),
    (107.647, 5.22292), (124.269, 5.22292), (147.754, 7.66288), (167.883, 10.8653),
    (189.996, 16.9652), (206.923, 22.7602), (226.464, 30.2593), (250.08, 42.5849),
    (274.937, 59.2071), (299.184, 79.9468), (312.146, 94.4341), (328.442, 115.178),
    (340.663, 132.406), (348.593, 150.686), (350.477, 154.416), (339.88, 160.039),
    (337.693, 156.655)]


def vp005_zone():
    """RS2-4 under RS2 Part 4's SSR Exclusion Area: vp005's model with
    the ring of 'slope stability #005.fez' over the downstream shell carried as an
    'ssr elastic' zone, RS2's own treatment of an exclusion area (the importer's
    mapping, rs2_ssr_zones.ssr_overlays). A sibling of vp005.xlsx rather than a
    change to it, because vp005.xlsx also carries the unconstrained RS2-4 row and
    the VP5 limit-equilibrium row."""
    from rs2_ssr_zones import ssr_overlays
    sd = _vp005_slope_data()
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP005_SSR_EXCLUSION, True)])
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp005_zone.xlsx'))
    return 'vp005_zone.xlsx'


def vp006():
    """ACADS 2(b): Talbingo Dam, single specified circle Xc=100.3, Yc=291.0,
    R=278.8 (Table 6.1). Slide2: Bishop 2.208, Spencer 2.292, GLE 2.301,
    Janbu corrected 2.073; Giam reference 2.29.

    Carries RS2 Part 4 VP6's own SSR Search Area ('slope stability #006.fez',
    verbatim) as an 'ssr reduce' zone with 'ssr elastic' zones over the rest of the
    model, RS2's own treatment (rs2_ssr_zones.ssr_overlays). The overlays are
    finite element only: they are never meshed and never sliced."""
    from rs2_ssr_zones import ssr_overlays
    sd = _talbingo_slope_data()
    sd['circles'] = [{'Xo': 100.3, 'Yo': 291.0, 'Depth': 291.0 - 278.8, 'R': 278.8}]
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP006_SSR_SEARCH, False)])
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp006.xlsx'))
    return 'vp006.xlsx'


def _acads_nonhom_slope_data(k_seismic=0.0):
    """ACADS 1(c)/1(d) three-layer slope. Geometry from the GeoStudio
    verification manual Figure 7 (fully coordinate-labeled); identical problem
    in the Slide2 manual (#3/#4) whose figure has unlabeled interface nodes.
    Domain extended to x=0..90 (interfaces flat beyond their last point) to
    give the circular search room, matching the ACADS 1(a) sample extents."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Soil #1', 0.0, 38.0), ('Soil #2', 5.3, 23.0), ('Soil #3', 7.2, 20.0)]
    sd['materials'] = []
    for name, c, phi in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=19.5, option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 25.0), (30.0, 25.0), (50.0, 35.0), (90.0, 35.0)]},
        {'mat_id': 1, 'coords': [(0.0, 25.0), (30.0, 25.0), (50.0, 29.0), (54.0, 31.0), (90.0, 31.0)]},
        # Soil 3's surface coincides with soil 1's base from x=30 to the (40,27)
        # hump (soil 2 pinches out there), then drops to (52,24) — see the Slide
        # manual Figure 3.1 axes and the GeoStudio Figure 7 labels.
        {'mat_id': 2, 'coords': [(0.0, 25.0), (30.0, 25.0), (40.0, 27.0), (52.0, 24.0), (90.0, 24.0)]},
    ]
    sd['max_depth'] = 20.0
    sd['k_seismic'] = k_seismic
    return sd


def vp003():
    """ACADS 1(c): non-homogeneous three-layer slope, critical circle.
    Slide2: Bishop 1.405, Spencer 1.375, GLE 1.374, Janbu corrected 1.357;
    SLOPE/W: Bishop 1.414, M-P 1.382; ACADS reference 1.39."""
    sd = _acads_nonhom_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp003.xlsx'))
    return 'vp003.xlsx'


def vp004():
    """ACADS 1(d): problem #3 plus horizontal seismic coefficient 0.15.
    Slide2: Bishop 1.016, Spencer 0.991, GLE 0.989, Janbu corrected 0.965;
    SLOPE/W: Bishop 1.02, M-P 0.989; ACADS reference 1.00. k is entered
    NEGATIVE per the FEM sign convention (this is a left-facing slope, so
    the pseudo-static force acts in -x; see the FEM overview page) - the
    LEM takes abs(k) and gets the direction from the failure surface, so
    its locks are unaffected. The RS2-3 SSR tag runs on this file."""
    sd = _acads_nonhom_slope_data(k_seismic=-0.15)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp004.xlsx'))
    return 'vp004.xlsx'


WEAK_LAYER = os.path.join(os.path.dirname(__file__), '..', '..',
                          'docs', 'lem', 'files', 'xslope_acads_weak_layer.xlsx')


def vp008():
    """ACADS 3(b): the weak-layer slope (= LEM sample 13 / Slide #7) with the
    fully specified non-circular surface of Table 8.2. Slide2: Spencer 1.277,
    GLE 1.262, Janbu corrected 1.294; SLOPE/W: Bishop 1.259, M-P 1.261;
    Giam reference 1.34."""
    sd = load_slope_data(WEAK_LAYER)
    pts = [(41.85, 27.75, 'Free'), (44.0, 26.5, 'Horiz'),
           (63.5, 27.0, 'Horiz'), (73.31, 40.0, 'Free')]
    sd['non_circ'] = [{'X': x, 'Y': y, 'Movement': m} for x, y, m in pts]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp008.xlsx'))
    return 'vp008.xlsx'


def vp009():
    """ACADS 4 (Slide #9): weak-layer slope + piezometric surface (Table 9.3)
    + two surcharge strips (Table 9.2: 20 kPa on the lower bench x=23-43,
    20->40 kPa ramp on the crest x=70-80). Non-circular search. Slide2 (block
    search, no optimization): Spencer 0.760, GLE 0.720, Janbu corrected 0.734;
    with optimization 0.683-0.707; SLOPE/W: Bishop 0.699, M-P 0.689; Giam
    reference 0.78; Slope 2000 GLE reference 0.6878. The published spread is
    wide - this is a search-difficulty benchmark."""
    sd = load_slope_data(WEAK_LAYER)
    # ACADS 4's weak layer is NOT problem 3's horizontal seam: it is a 0.6 m
    # band inclined roughly parallel to the face, (20,18.28-18.88) up to
    # (84,36.2-36.8) - read from the labeled GeoStudio Figure 25 (the Slide
    # figure shows the same diagonal seam). The bedrock floor drops to y=15.
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(20.0, 27.75), (43.0, 27.75), (67.5, 40.0), (84.0, 40.0)]},
        {'mat_id': 1, 'coords': [(20.0, 18.88), (84.0, 36.8)]},
        {'mat_id': 0, 'coords': [(20.0, 18.28), (84.0, 36.2)]},
    ]
    sd['max_depth'] = 15.0
    sd['piezo_line'] = [(20.0, 27.75), (43.0, 27.75), (49.0, 29.8), (60.0, 34.0),
                        (66.0, 35.8), (74.0, 37.6), (80.0, 38.4), (84.0, 38.4)]
    sd['dloads'] = [
        [{'X': 23.0, 'Y': 27.75, 'Normal': 20.0}, {'X': 43.0, 'Y': 27.75, 'Normal': 20.0}],
        [{'X': 70.0, 'Y': 40.0, 'Normal': 20.0}, {'X': 80.0, 'Y': 40.0, 'Normal': 40.0}],
    ]
    # The search seed matters here — this is a search-difficulty benchmark, and
    # the non-circular result depends on where it starts. This seed drops into
    # the inclined seam and converges to Spencer 0.724 / Janbu 0.718, mid-band
    # against a published 0.68-0.81. Do not inherit the template's seed: it
    # misses the seam and the search settles near 1.47, off the band entirely.
    sd['non_circ'] = [
        {'X': 42.5, 'Y': 27.75, 'Movement': 'Free'},
        {'X': 46.0, 'Y': 25.86, 'Movement': 'Horiz'},
        {'X': 72.0, 'Y': 33.14, 'Movement': 'Horiz'},
        {'X': 80.4, 'Y': 40.0, 'Movement': 'Free'},
    ]
    sd['circular'] = False
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp009.xlsx'))
    return 'vp009.xlsx'


def _fk_slope_data():
    """Fredlund & Krahn (1977) homogeneous slope (Slide #21), imperial units:
    ground (0,60)-(60,60)-(140,20)-(180,20), bedrock at y=0, c'=600 psf,
    phi'=20, gamma=120 pcf, specified circle xc=120, yc=90, R=80."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='F&K soil', c=600.0, phi=20.0, gamma=120.0, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 60.0), (60.0, 60.0), (140.0, 20.0), (180.0, 20.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circles'] = [{'Xo': 120.0, 'Yo': 90.0, 'Depth': 10.0, 'R': 80.0}]
    return sd


def vp021a():
    """Slide #21 case 1 (dry). F&K: OMS 1.928, Bishop 2.080, Spencer 2.073,
    M-P 2.076; Slide: 1.931 / 2.079 / 2.075 / 2.075."""
    sd = _fk_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp021a.xlsx'))
    return 'vp021a.xlsx'


def vp021b():
    """Slide #21 case 2 (ru = 0.25). F&K: OMS 1.607, Bishop 1.766, Spencer
    1.761, M-P 1.764; Slide: 1.687 / 1.763 / 1.760 / 1.760. Exercises the
    template v12 ru pore-pressure option."""
    sd = _fk_slope_data()
    sd['materials'][0].update(u='ru', ru=0.25)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp021b.xlsx'))
    return 'vp021b.xlsx'


def vp021c():
    """Slide #21 case 3 (water table). F&K: OMS 1.693, Bishop 1.834, Spencer
    1.830, M-P 1.832; Slide: 1.716 / 1.833 / 1.831 / 1.831 (Slide2 manual
    Table 21.2). The phreatic line is read from the vendor Slide2 model
    (RS2 "Slide2 Import" of Slide #21, file "slope stability #021-3.fez",
    piezos block): (0, 40) - (140, 20) - (180, 20), i.e. it enters the crest
    face at el. 40, descends to meet the ground at the slope toe (140, 20) and
    runs along the toe bench. Exercises the template piezometric-surface
    option on the F&K homogeneous slope."""
    sd = _fk_slope_data()
    sd['materials'][0].update(u='piezo')
    sd['piezo_line'] = [(0.0, 40.0), (140.0, 20.0), (180.0, 20.0)]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp021c.xlsx'))
    return 'vp021c.xlsx'


def _fk_weak_slope_data():
    """Fredlund & Krahn (1977) slope with the weak layer (Slide #22): the same
    ground as #21, (0,60)-(60,60)-(140,20)-(180,20), but with a 1-ft weak seam
    between el 16 and el 15 (the model base). Upper soil c'=600 psf, phi'=20;
    weak soil c'=0, phi'=10; both gamma=120 pcf. The F&K circle (120, 90, R=80)
    dips below the seam, so the surface is composite -- it follows the circle
    down to the weak layer and runs along it."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Upper soil', c=600.0, phi=20.0, gamma=120.0,
                               gamma_sat=120.0, option='mc', u='none')
    m1 = dict(base); m1.update(name='Weak soil', c=0.0, phi=10.0, gamma=120.0,
                               gamma_sat=120.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 60.0), (60.0, 60.0), (140.0, 20.0), (180.0, 20.0)]},
        {'mat_id': 1, 'coords': [(0.0, 16.0), (180.0, 16.0)]},
    ]
    sd['max_depth'] = 15.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 120.0, 'Yo': 90.0, 'Depth': 10.0, 'R': 80.0}]
    sd['non_circ'] = []
    return sd


def vp022a():
    """Slide #22 case 1 (dry). Slide: OMS 1.300 / Bishop 1.382 / Spencer 1.382 /
    GLE 1.372. F&K: 1.288 / 1.377 / 1.373 / 1.370."""
    sd = _fk_weak_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp022a.xlsx'))
    return 'vp022a.xlsx'


def vp022b():
    """Slide #22 case 2 (ru = 0.25 in both materials). Slide: OMS 1.121 /
    Bishop 1.124 / Spencer 1.124 / GLE 1.114. F&K: 1.029 / 1.124 / 1.118 /
    1.118."""
    sd = _fk_weak_slope_data()
    for m in sd['materials']:
        m.update(u='ru', ru=0.25)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp022b.xlsx'))
    return 'vp022b.xlsx'


def vp053():
    """Slide #53: Priest (1993) rigid-block example — planar failure at 30 deg
    from the toe (0,0), 15-m dry... no: WATER-BEARING tension crack at the crest
    (crack bottom y=15, 25% filled -> 3.75 m of water, tcrack_water). WT
    horizontal at el. 18.75 from the right until above the crack/plane
    intersection (25.981, 15), then linear to the toe — Priest's triangular
    uplift on the plane. c'=20 kPa, phi'=30, gamma=25 kN/m3, gamma_w=9.81.
    Slide Janbu simplified 1.049 = RocPlane 1.049 = Priest 1.049."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Priest block', c=20.0, phi=30.0, gamma=25.0, gamma_sat=25.0,
             option='mc', u='piezo')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-25.0, 0.0), (0.0, 0.0), (17.0, 30.0), (60.0, 30.0)]},
    ]
    sd['max_depth'] = -15.0
    sd['gamma_water'] = 9.81
    sd['piezo_line'] = [(-25.0, 0.0), (0.0, 0.0), (25.981, 18.75), (60.0, 18.75)]
    sd['tcrack_depth'] = 15.0
    sd['tcrack_water'] = 3.75
    sd['circular'] = False
    sd['circles'] = []
    # 30-deg plane from the toe, extended to the crest so it crosses the ground;
    # the tension-crack surface then truncates it at (25.981, 15).
    sd['non_circ'] = [
        {'X': 0.0, 'Y': 0.0, 'Movement': 'Free'},
        {'X': 51.962, 'Y': 30.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp053.xlsx'))
    return 'vp053.xlsx'


def vp055():
    """Slide #55: Pockoski & Duncan (2000) test slope 1 — homogeneous sandy clay
    (c'=300 psf, phi'=30, gamma=120 pcf), water table at ground on the lower
    plateau rising to 10 ft below the crest. No tension crack. Free circular
    search (Slide ran an 80x80 grid at tol 1e-4). Slide: Spencer 1.300 / Bishop
    1.293 / Janbu simplified 1.151 / Lowe 1.318; UTEXAS4 1.30 / 1.29 / 1.15 /
    1.32. Seed = Slide's printed critical (center (24.103, 195.256), R=100.266,
    endpoints (-7.197, 100) -> (113.575, 150))."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Sandy clay', c=300.0, phi=30.0, gamma=120.0, gamma_sat=120.0,
             option='mc', u='piezo')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-75.0, 100.0), (0.0, 100.0), (100.0, 150.0), (170.0, 150.0)]},
    ]
    sd['max_depth'] = 75.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-75.0, 100.0), (0.0, 100.0), (100.0, 140.0), (170.0, 140.0)]
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [{'Xo': 24.103, 'Yo': 195.256, 'Depth': 195.256 - 100.266, 'R': 100.266}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp055.xlsx'))
    return 'vp055.xlsx'


def vp056():
    """Slide #56: Pockoski & Duncan (2000) test slope 2 — the #55 slope (left
    plateau from x=-70, crest bend at (100,150)) plus a DRY 5.5-ft tension crack
    (Slide's critical exits at y=144.5 with slope intercept 150). Slide: Spencer
    1.290 / Bishop 1.285 / Janbu simplified 1.141 / Lowe 1.304. Seed = Slide's
    printed critical (center (24.662, 197.656), R=100.790)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Sandy clay', c=300.0, phi=30.0, gamma=120.0, gamma_sat=120.0,
             option='mc', u='piezo')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-70.0, 100.0), (0.0, 100.0), (100.0, 150.0), (170.0, 150.0)]},
    ]
    sd['max_depth'] = 75.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-70.0, 100.0), (0.0, 100.0), (100.0, 140.0), (170.0, 140.0)]
    sd['tcrack_depth'] = 5.5
    sd['tcrack_water'] = 0.0
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [{'Xo': 24.662, 'Yo': 197.656, 'Depth': 197.656 - 100.790, 'R': 100.790}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp056.xlsx'))
    return 'vp056.xlsx'


def vp057():
    """Slide #57: Pockoski & Duncan (2000) test slope 3 — sandy clay (c'=300 psf,
    phi'=35) over a 5-ft highly plastic clay seam (c'=0, phi'=25) on the model
    base at el. 85; water table at ground on the lower plateau rising to 10 ft
    below the crest; dry 6-ft tension crack. Analyzed BOTH ways in the manual:
    composite surfaces (Slide Spencer 1.400 / Bishop 1.392 / Janbu 1.222 /
    Lowe 1.385 / OMS 1.257) and circles only (1.422 / 1.417 / 1.263 / 1.414 /
    1.319). circles[0] is Slide's printed composite critical (its arc bottoms at
    el. 82.5, below the base -> truncated); circles[1] is Slide's circles-only
    critical (bottom el. 85.02 — tangent to the base, as a clamped search must)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Sandy clay', c=300.0, phi=35.0, gamma=130.0,
                               gamma_sat=130.0, option='mc', u='piezo')
    m1 = dict(base); m1.update(name='Highly plastic clay', c=0.0, phi=25.0, gamma=130.0,
                               gamma_sat=130.0, option='mc', u='piezo')
    mc = dict(m0); mc['name'] = 'Sandy clay (crack zone)'
    sd['materials'] = [mc, m0, m1]
    # The vendor .fez models the tension crack physically, as a T = 0 twin of the
    # sandy clay filling the wedge between the ground surface and the crack line
    # (0,100)-(125,144)-(200,144): 6 ft deep under the crest, tapering to nothing
    # at the base of the slope. tcrack_depth stays for the LEM.
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-70.0, 100.0), (0.0, 100.0), (125.0, 150.0), (200.0, 150.0)]},
        {'mat_id': 1, 'coords': [(-70.0, 100.0), (0.0, 100.0), (125.0, 144.0), (200.0, 144.0)]},
        {'mat_id': 2, 'coords': [(-70.0, 90.0), (200.0, 90.0)]},
    ]
    sd['max_depth'] = 85.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-70.0, 100.0), (0.0, 100.0), (125.0, 140.0), (200.0, 140.0)]
    sd['tcrack_depth'] = 6.0
    sd['tcrack_water'] = 0.0
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [
        {'Xo': 37.547, 'Yo': 191.192, 'Depth': 191.192 - 108.668, 'R': 108.668},
        {'Xo': 36.451, 'Yo': 201.910, 'Depth': 201.910 - 116.891, 'R': 116.891},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp057.xlsx'))
    return 'vp057.xlsx'


def vp018():
    """Slide #18: Spencer (1969) / Baker (1980) homogeneous slope with ru=0.5,
    non-circular critical surface. The slope descends left-to-right (a
    right-facing case). Slide2 (random search + Monte Carlo optimization):
    Spencer 1.010; Baker reference 1.02; Spencer (1969) 1.08."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Spencer 1969 soil', c=10.8, phi=40.0, gamma=18.0,
             option='mc', u='ru', ru=0.5, E=1e5, nu=0.3, psi=0.0)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 40.0), (10.0, 40.0), (70.0, 10.0), (80.0, 10.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = []
    sd['circular'] = False
    sd['non_circ'] = [
        {'X': 12.0, 'Y': 39.0, 'Movement': 'Free'},
        {'X': 25.0, 'Y': 24.0, 'Movement': 'Horiz'},
        {'X': 45.0, 'Y': 13.0, 'Movement': 'Horiz'},
        {'X': 60.0, 'Y': 10.5, 'Movement': 'Horiz'},
        {'X': 70.0, 'Y': 10.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp018.xlsx'))
    return 'vp018.xlsx'


def vp010():
    """Slide #10 / ACADS #5 (Giam & Donald 1989): slope excavated 1:2 below
    initially horizontal ground, long-term steady seepage, 1 m pond over the
    excavation floor. Slide interpolates a pore-pressure grid; the manual
    says the pressures may equally come from the given boundary conditions
    (Fig 10.2 flow net), so xslope solves the seepage directly (u='seep',
    sidecars vp010_mesh.json/vp010_seep.csv; head 26 on the submerged
    boundary, head 32 on the right edge = the labeled far-field WT, exit
    face above the waterline; homogeneous k, so the head field is
    k-independent). Solved phreatic matches the Fig 10.2 flow net within
    ~0.1 m. Targets: Slide Bishop 1.498 / Spencer 1.500 / Janbu corr 1.457;
    ACADS reference 1.53, survey mean 1.464. xslope 1.500/1.501/1.440."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Soil', c=11.0, phi=28.0, gamma=20.0, gamma_sat=20.0,
             option='mc', u='seep', k1=1.0, k2=1.0, alpha=0.0, kr0=0.001,
             h0=-1.0)
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(15.0, 25.0), (30.0, 25.0), (50.0, 35.0),
                                 (65.0, 35.0)]},
    ]
    sd['max_depth'] = 20.0
    sd['gamma_water'] = 9.81
    sd['dloads'] = [[{'X': 15.0, 'Y': 25.0, 'Normal': 9.81},
                     {'X': 30.0, 'Y': 25.0, 'Normal': 9.81},
                     {'X': 32.0, 'Y': 26.0, 'Normal': 0.0}]]
    sd['piezo_line'] = []
    sd['seepage_bc'] = {
        'specified_heads': [
            {'head': 26.0, 'coords': [(15.0, 25.0), (30.0, 25.0), (32.0, 26.0)]},
            {'head': 32.0, 'coords': [(65.0, 20.0), (65.0, 32.0)]},
        ],
        'exit_face': [(32.0, 26.0), (50.0, 35.0)],
    }
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [{'Xo': 38.0, 'Yo': 42.0, 'Depth': 24.0, 'R': 18.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp010.xlsx'))
    return 'vp010.xlsx'


def vp015():
    """Slide #15: Arai & Tagyo (1985) example 2 - three layers with a weak
    (c=9.8, phi=5) middle band, no water. Circular search. Slide2 (auto
    refine): Bishop 0.420, Spencer 0.409, GLE 0.437, Janbu corrected 0.423;
    A&T Bishop 0.417; Kim et al. 0.43."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Upper Layer', 29.4, 12.0), ('Middle Layer', 9.8, 5.0),
             ('Lower Layer', 294.0, 40.0)]
    sd['materials'] = []
    for name, c, phi in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=18.82, option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 15.0), (18.0, 15.0), (48.0, 35.0), (96.0, 35.0)]},
        {'mat_id': 1, 'coords': [(0.0, 15.0), (18.0, 15.0), (24.0, 19.0), (72.0, 35.0), (96.0, 35.0)]},
        {'mat_id': 2, 'coords': [(0.0, 3.0), (96.0, 35.0)]},
    ]
    sd['max_depth'] = 3.0
    sd['circles'] = [{'Xo': 30.0, 'Yo': 40.0, 'Depth': 12.0, 'R': 28.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp015.xlsx'))
    return 'vp015.xlsx'


def vp016():
    """Slide #16: Arai & Tagyo (1985) example 3 - homogeneous slope with a
    water table. Circular search. Slide2 (auto refine): Bishop 1.118,
    Janbu simplified 1.046, Janbu corrected 1.131, Spencer 1.118;
    A&T Bishop 1.138."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='A&T ex3 soil', c=41.65, phi=15.0, gamma=18.82,
             option='mc', u='piezo')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 15.0), (18.0, 15.0), (48.0, 35.0), (66.0, 35.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['piezo_line'] = [(0.0, 15.0), (18.0, 15.0), (30.0, 23.0), (48.0, 29.0), (66.0, 32.0)]
    sd['circles'] = [{'Xo': 30.0, 'Yo': 45.0, 'Depth': 10.0, 'R': 35.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp016.xlsx'))
    return 'vp016.xlsx'


def vp019():
    """Slide #19: Greco (1996) ex. 4 / Yamagami & Ueta (1988) four-layer
    slope, no water, non-circular critical surface. Slide2 (random search +
    Monte-Carlo optimization, convex): Spencer 1.398; Greco and Yamagami &
    Ueta references 1.40-1.42."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Upper Layer', 49.0, 29.0, 20.38), ('Layer 2', 0.0, 30.0, 17.64),
             ('Layer 3', 7.84, 20.0, 20.38), ('Bottom Layer', 0.0, 30.0, 17.64)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 40.0), (60.0, 40.0), (180.0, 100.0), (200.0, 100.0), (260.0, 70.0)]},
        {'mat_id': 1, 'coords': [(0.0, 40.0), (260.0, 40.0)]},
        {'mat_id': 2, 'coords': [(0.0, 35.0), (260.0, 35.0)]},
        {'mat_id': 3, 'coords': [(0.0, 26.0), (260.0, 26.0)]},
    ]
    sd['max_depth'] = 0.0
    # Both search families are stored. The non-circular points are all Free:
    # there is no seam for them to follow, and holding the interior ones to
    # horizontal movement stops the search at 1.449. Free, it reaches 1.410
    # against Slide2's 1.398, inside the published 1.40-1.42. On the surface
    # Slide2 publishes (Figure 19.2) XSLOPE's Spencer is 1.401.
    sd['circular'] = True
    sd['circles'] = [{'Xo': 86.0, 'Yo': 134.0, 'Depth': 30.0, 'R': 104.0}]
    sd['non_circ'] = [
        {'X': 40.0, 'Y': 40.0, 'Movement': 'Free'},
        {'X': 70.0, 'Y': 28.0, 'Movement': 'Free'},
        {'X': 100.0, 'Y': 28.0, 'Movement': 'Free'},
        {'X': 130.0, 'Y': 28.0, 'Movement': 'Free'},
        {'X': 160.0, 'Y': 45.0, 'Movement': 'Free'},
        {'X': 180.0, 'Y': 75.0, 'Movement': 'Free'},
        {'X': 196.0, 'Y': 100.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp019.xlsx'))
    return 'vp019.xlsx'


def vp020():
    """Slide #20: Greco (1996) ex. 5 / Chen & Shao (1988): four layers with a
    0.5 m weak seam along the inclined model base, water table. Polygon-zone
    geometry (the base is not horizontal). Slide2: circular (toe focus grid)
    Bishop 1.087, Spencer 1.093; non-circular (block search in seam + MC
    optimization) Spencer 1.010; Chen & Shao 1.01-1.03; Greco 0.973-1.1."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)   # polygon-mode base
    base_mat = dict(sd['materials'][0])
    props = [('Layer 1', 9.8, 35.0, 20.0), ('Layer 2', 58.8, 25.0, 19.0),
             ('Layer 3', 19.8, 30.0, 21.5), ('Layer 4 (seam)', 9.8, 16.0, 21.5)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base_mat)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='piezo',
                 E=1e5, nu=0.3, psi=0.0)
        sd['materials'].append(m)
    zones = [
        (0, [(100,40),(145,70),(240,70),(240,55),(190,55)]),
        (1, [(75,30),(95,40),(100,40),(190,55),(240,55),(240,30)]),
        (2, [(0,20),(55,20),(75,30),(240,30),(240,16.5),(150,15.5),(0,0.5)]),
        (3, [(0,0.5),(150,15.5),(240,16.5),(240,16),(150,15),(0,0)]),
    ]
    sd['polygons'] = [{'polygon': Polygon(pts), 'mat_id': mid} for mid, pts in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['piezo_line'] = [(0.0,20.0),(55.0,20.0),(75.0,30.0),(95.0,40.0),(100.0,40.0),(190.0,55.0),(240.0,55.0)]
    sd['circular'] = True
    # Starting circle for the toe-focus search: center (90, 100), tangent at
    # y = 15, daylighting at (57.7, 21.4) on the lower bench and (169.5, 70) on the
    # crest — both crossings below the center, so the slicer can build it. The
    # earlier (90, 60, tangent y = 15) met the face at (134.9, 63.25), above its own
    # center: an arc longer than a semicircle, which produces no failure surface,
    # so the search ran from that circle's launch grid rather than from the circle.
    # See preflight rule surface.circle_daylights_above_center.
    sd['circles'] = [{'Xo': 90.0, 'Yo': 100.0, 'Depth': 15.0, 'R': 85.0}]
    # Non-circular start for the seam block: along the middle of the seam from
    # x = 65 to 130, out to the ground at the passive wedge angle of Layer 3
    # (45 - phi/2 = 30 degrees) and up to the crest at its active one (60
    # degrees), with one point partway up the back. The search reaches 1.018
    # against Slide2's 1.010; starts between x = 60-125 and 70-120 reach 1.017 to
    # 1.032. A start with the toe on the face and the back at 39 degrees stops at
    # 1.082. On the surface Slide2 publishes (Figure 20.4) Spencer is 1.015.
    sd['non_circ'] = [
        {'X': 42.1, 'Y': 20.0, 'Movement': 'Free'},
        {'X': 65.0, 'Y': 6.75, 'Movement': 'Free'},
        {'X': 130.0, 'Y': 13.25, 'Movement': 'Free'},
        {'X': 146.4, 'Y': 41.6, 'Movement': 'Free'},
        {'X': 162.8, 'Y': 70.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp020.xlsx'))
    return 'vp020.xlsx'


def vp017():
    """Slide #17: Yamagami & Ueta (1988) homogeneous slope, dry. Circular:
    Slide Bishop 1.344, Ordinary 1.278 (Y&U 1.348 / 1.282). Non-circular:
    Slide Spencer 1.325 (Y&U 1.339, Greco 1.33)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Y&U soil', c=9.8, phi=10.0, gamma=17.64, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 5.0), (5.0, 5.0), (15.0, 10.0), (25.0, 10.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = [{'Xo': 10.0, 'Yo': 14.0, 'Depth': 3.0, 'R': 11.0}]
    sd['non_circ'] = [
        {'X': 4.5, 'Y': 5.0, 'Movement': 'Free'},
        {'X': 8.0, 'Y': 4.3, 'Movement': 'Horiz'},
        {'X': 12.0, 'Y': 5.0, 'Movement': 'Horiz'},
        {'X': 16.5, 'Y': 10.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp017.xlsx'))
    return 'vp017.xlsx'


def vp024():
    """Slide #24: Low (1989) Example 1, a 6 m cut in three undrained layers (phi=0).
    Circular search. Slide2: Ordinary 1.439, Bishop 1.439. Low's own method gives
    1.45 (Fig. 10, p. 220); the 1.44 the vendor manuals attribute to Low is the
    STABR circle search (Duncan & Wong 1984) that Low printed for comparison.

    Geometry from the RS2 vendor .fez (`slope stability #019.fez`): three EQUAL
    4.5 m layers (crest at y=13.5, bench at y=7.5, internal boundaries at y=9
    and y=4.5, slope break at x=33.5), which is Low's own statement of the
    example: "three horizontal clay layers each 4.5 m thick", c = 30/20/150.

    The Middle layer (c = 20) carries a local element size of 0.25 m (profile
    Size). The strength-reduction row RS2-19 runs on this file, and its
    mechanism shears the 3 m of c = 20 clay below the base of the cut: at the
    1.0 m global size that band is about three element rows, and the six-node
    triangles overshoot the collapse load there (1.488 against a best circle of
    1.435, which for a purely cohesive soil is a ceiling). At 0.25 m the band is
    about twelve rows. The size is a mesh input only; the limit-equilibrium row
    VP24 does not read it."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Upper Layer', 30.0), ('Middle Layer', 20.0), ('Bottom Layer', 150.0)]
    sd['materials'] = []
    for name, c in props:
        m = dict(base)
        m.update(name=name, c=c, phi=0.0, gamma=18.0, option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 13.5), (20.0, 13.5), (33.5, 9.0), (38.0, 7.5), (60.0, 7.5)]},
        {'mat_id': 1, 'coords': [(0.0, 9.0), (33.5, 9.0), (38.0, 7.5), (60.0, 7.5)],
         'size': 0.25},
        {'mat_id': 2, 'coords': [(0.0, 4.5), (60.0, 4.5)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = [{'Xo': 28.0, 'Yo': 20.0, 'Depth': 5.0, 'R': 15.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp024.xlsx'))
    return 'vp024.xlsx'


def vp023():
    """Slide #23: Low (1989) slope over two undrained layers; the lower
    layer's cu grows linearly 15->30 kPa from y=4 to y=0 (xslope 'cp'
    option: Su = c + cp*(r_elev - y)). Circular search. Slide2:
    Ordinary 1.370, Bishop 1.192; Low 1.36 / 1.14; Kim (2002) 1.17.

    Two circles. The first is the search seed. The second carries both of
    Slide2's published values at once -- Ordinary and Bishop within half a
    percent of 1.370 and 1.192 on this model -- which is how it was identified:
    the manual prints no radius for its critical circle, and a circle
    reproducing two independent published factors together is a far tighter
    identification than one reproducing a single factor. It is analysed
    directly (circle_index=1) and adding it does not move the search, which
    returns the same Ordinary 1.357 and Bishop 1.130 from either seed set."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    m = dict(base); m.update(name='Upper Soil', c=95.0, phi=15.0, gamma=20.0, option='mc', u='none')
    sd['materials'].append(m)
    m = dict(base); m.update(name='Middle Soil', c=15.0, phi=0.0, gamma=20.0, option='mc', u='none')
    sd['materials'].append(m)
    m = dict(base); m.update(name='Lower Soil', c=15.0, phi=0.0, gamma=20.0, option='cp',
                             cp=3.75, r_elev=4.0, u='none')
    sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 8.0), (10.0, 8.0), (26.0, 16.0), (40.0, 16.0)]},
        {'mat_id': 1, 'coords': [(0.0, 8.0), (10.0, 8.0), (40.0, 8.0)]},
        {'mat_id': 2, 'coords': [(0.0, 4.0), (40.0, 4.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = [{'Xo': 18.0, 'Yo': 20.0, 'Depth': 2.0, 'R': 18.0},
                     {'Xo': 19.0, 'Yo': 18.5, 'Depth': 0.5, 'R': 18.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp023.xlsx'))
    return 'vp023.xlsx'


def _dw634_slope_data(appl):
    """Duncan & Wright (2005) Fig. 6.34 (Slide #85): 20-ft undrained clay
    slope (c=350 psf, phi=0, gamma=98 pcf), one horizontal 9,000 lb/ft
    tieback at mid-height, fully anchored (Lp=0 -> constant capacity)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='saturated clay', c=350.0, phi=0.0, gamma=98.0, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(15.0, 10.0), (25.0, 30.0), (57.0, 30.0)]},
    ]
    sd['max_depth'] = 10.0
    sd['gamma_water'] = 62.4
    # Slide's printed critical circles (GLE fig 85.2 for active, Bishop
    # fig 85.3 for passive) are stored by the vp085* builders below so the
    # regression tags evaluate a deterministic surface.
    sd['circles'] = [{'Xo': 30.0, 'Yo': 40.0, 'Depth': 12.0, 'R': 28.0}]
    sd['reinforcement_lines'] = [{
        'x1': 20.0, 'y1': 20.0, 'x2': 57.0, 'y2': 20.0,
        't_max': 9000.0, 't_res': float('nan'), 'lp1': 0.0, 'lp2': 0.0,
        'E': float('nan'), 'area': float('nan'), 'label': 'Tieback',
        'type': 'anchor', 'dir': 'axial', 'appl': appl,
        'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0,
    }]
    sd['reinforce_lines'] = sd['reinforcement_lines']
    return sd


def vp058():
    """Slide #58 / Pockoski & Duncan (2000) test slope 4: tied-back wall in
    8 horizontal layers, evaluated on Slide's printed critical circle
    (center (208.313, 148.638), R 124.638, tangent to the glaciomarine
    contact at el 24). Layer elevations from the figure's vertex dots
    anchored on the printed grade (69.000) and domain base; the LM/GD
    contact is 24.0, confirmed by the tangency. WT at grade in front,
    el 102.5 behind the wall, stepped at the face. Three identical tieback
    rows (Table 58.2): heads (200,104)/(200,89.5)/(200,75), 20 deg, 88 ft
    (48 free + 40 bond); bond-governed capacity 4000*40/4 = 40,000 lb/ft,
    lp2 = 40. Targets: Slide Bishop 1.147 / Spencer 1.145 / Ordinary 1.129;
    UTEXAS4 1.14 / 1.14. xslope 1.142 / 1.140 / 1.119."""
    import math
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    mats = []
    for name, c, phi, gam in [
            ('Granular Fill', 0.0, 30.0, 120.4),
            ('Cohesive Fill', 0.0, 30.0, 114.7),
            ('Organic Silt', 900.0, 0.0, 110.2),
            ('OC Crust', 2485.0, 0.0, 117.8),
            ('Upper Marine Clay', 1670.0, 0.0, 117.8),
            ('Middle Marine Clay', 960.0, 0.0, 117.8),
            ('Lower Marine Clay', 1085.0, 0.0, 117.8),
            ('Glaciomarine Deposits', 1500.0, 0.0, 147.1)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gam, gamma_sat=gam,
                 option='mc', u='piezo')
        mats.append(m)
    sd['materials'] = mats
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(200.0, 113.0), (350.0, 113.0)]},
        {'mat_id': 1, 'coords': [(200.0, 109.0), (350.0, 109.0)]},
        {'mat_id': 2, 'coords': [(200.0, 93.0), (350.0, 93.0)]},
        {'mat_id': 3, 'coords': [(200.0, 86.0), (350.0, 86.0)]},
        {'mat_id': 4, 'coords': [(200.0, 82.5), (350.0, 82.5)]},
        {'mat_id': 5, 'coords': [(50.0, 69.0), (200.0, 69.0), (350.0, 69.0)]},
        {'mat_id': 6, 'coords': [(50.0, 40.0), (350.0, 40.0)]},
        {'mat_id': 7, 'coords': [(50.0, 24.0), (350.0, 24.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(50.0, 69.0), (200.0, 69.0), (200.0, 102.5),
                        (350.0, 102.5)]
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [{'Xo': 208.313, 'Yo': 148.638, 'Depth': 24.0,
                      'R': 124.638}]
    c20, s20 = math.cos(math.radians(20)), math.sin(math.radians(20))
    lines = []
    for hy in (104.0, 89.5, 75.0):
        lines.append({'x1': 200.0, 'y1': hy, 'x2': 200.0 + 88.0 * c20,
                      'y2': hy - 88.0 * s20,
                      't_max': 4000.0 * 40.0 / 4.0, 't_res': float('nan'), 'lp1': 0.0,
                      'lp2': 40.0, 'E': float('nan'), 'area': float('nan'),
                      'label': f'tieback y={hy:g}', 'type': 'anchor',
                      'dir': 'axial', 'appl': 'active',
                      'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0})
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp058.xlsx'))
    return 'vp058.xlsx'


def vp059():
    """Slide #59 / Pockoski & Duncan (2000) test slope 5: one-row tieback
    wall in homogeneous sand with a drawdown water table, FS < 1 by design.
    Slide's printed circle (center (-30.872, 31.315), R 43.975) daylights on
    the lower slope as well as at the toe (the manual pins the toe with a
    focus point), so the toe-to-exit arc is stored as a non_circ polyline
    (endpoints printed: (0,0) -> (12.583, 24.580)). WT: at ground in front,
    tick-calibrated drawdown trace behind the wall, Type=phreatic (the
    Slide/XSTABL Hu inclination correction; with vertical-head u the
    near-wall slice bases go into tension). Tieback head (0,9), 10 deg,
    31.7 ft, bond-governed 5000*22/8 = 13,750 lb/ft, lp2=22. Published
    spread is wide (Bishop 0.56-0.74 across four programs; Slide's own
    Ordinary reads 0.859 vs its Spencer 0.596). Targets: Slide Janbu
    simplified 0.583 / L-K 0.588. xslope: Janbu 0.566 simplified / 0.579
    corrected, Corps 0.577; Spencer and M-P report inadmissible interslice
    solutions on this surface."""
    import math
    import numpy as np
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Sand', c=0.0, phi=30.0, gamma=120.0, gamma_sat=120.0,
             option='mc', u='piezo')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-50.0, -15.0), (-10.0, 0.0), (0.0, 0.0),
                                 (0.0, 20.0), (40.0, 35.0)]},
    ]
    sd['max_depth'] = -30.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-50.0, -15.0), (-10.0, 0.0), (0.0, 0.0), (0.0, 16.6),
                        (8.0, 22.7), (20.0, 27.1), (40.0, 34.4)]
    sd['piezo_phreatic'] = True
    sd['circular'] = False
    sd['circles'] = []
    Xo, Yo, R = -30.872, 31.315, 43.975
    a1 = math.atan2(0.0 - Yo, 0.0 - Xo)
    a2 = math.atan2(28.3 - Yo, 13.0 - Xo)  # past ground; Slide exit (12.583, 24.58)
    pts = [(Xo + R * math.cos(t), Yo + R * math.sin(t))
           for t in np.linspace(a1, a2, 40)]
    pts[0] = (0.0, 0.0)
    sd['non_circ'] = [{'X': x, 'Y': y, 'Movement': 'Free'} for x, y in pts]
    c10, s10 = math.cos(math.radians(10)), math.sin(math.radians(10))
    lines = [{'x1': 0.0, 'y1': 9.0, 'x2': 31.7 * c10, 'y2': 9.0 - 31.7 * s10,
              't_max': 5000.0 * 22.0 / 8.0, 't_res': float('nan'), 'lp1': 0.0,
              'lp2': 22.0, 'E': float('nan'), 'area': float('nan'),
              'label': 'tieback', 'type': 'anchor', 'dir': 'axial',
              'appl': 'active', 'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0}]
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp059.xlsx'))
    return 'vp059.xlsx'


def _vp060_slope_data():
    """Slide #60 / Pockoski & Duncan (2000) test slope 7: soil-nailed wall in
    undrained sandy clay (c=800, phi=0), dry 7-ft tension crack (printed
    right endpoint (17.157, 18.003) vs crest 25), and OVERLAPPING crest
    surcharges: 250 psf across the whole crest plus 500 psf over the first
    7.3 ft (the overlapping reading reproduces Slide's Spencer and Janbu
    simultaneously to 0.2%; adjacent strips read +4%). Slide's printed
    circle (center (-38.803, 54.156), R 66.622) also daylights on the front
    bench, so the toe arc is stored as non_circ, extended to ground and
    truncated by tcrack_depth. Five nail rows: heads (0,23)..(0,3) at 5-ft
    spacing, 15 deg, axial+passive (Slide's nail default). The top nail
    crosses the tension crack 0.4 ft above the end of the slip surface, and
    XSLOPE counts its force there. t_max = 25918.14/5 = 5183.6 lb/ft,
    lp2 = 17.19 ft (bond 1508/5). Targets: Slide Spencer 1.009 / Janbu
    simplified 1.041 (UTEXAS4 1.02 / 1.08)."""
    import math
    import numpy as np
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, phi, gam in [('Sandy clay', 800.0, 0.0, 120.0),
                              ('Firm soil', 5000.0, 35.0, 130.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gam, gamma_sat=gam,
                 option='mc', u='none')
        sd['materials'].append(m)
    # NOTE ON THE VENDOR TENSION ZONE: '#060-slope7.fez' splits the sandy clay in
    # two, a T = 0 twin (rock3) over the T = 800 body (rock1), the boundary running
    # from the wall face at (0, 22.5) 40 ft down at the 15 deg nail declination to
    # (38.637, 12.147) and then flat to the right edge -- Slide's inclined tension
    # crack, on which its printed truncation point (17.157, 18.003) lies. That zone
    # is 23% of the domain, and on a phi = 0 / c = 800 clay a T = 0 cutoff there
    # costs 7.6% of the SSRM factor (0.916 against the 0.991 locked below), moving
    # the row AWAY from RS2's own SSR 0.98 rather than toward it. It is recorded
    # here and in rs2.md rather than carried; the crack stays stated the LEM way,
    # through tcrack_depth.
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-14.0, 0.0), (0.0, 0.0), (0.0, 25.0),
                                 (50.0, 25.0)]},
        {'mat_id': 1, 'coords': [(-14.0, 0.0), (50.0, 0.0)]},
    ]
    sd['max_depth'] = -10.0
    sd['gamma_water'] = 62.4
    sd['tcrack_depth'] = 7.0
    sd['dloads'] = [
        [{'X': 0.0, 'Y': 25.0, 'Normal': 500.0},
         {'X': 7.3, 'Y': 25.0, 'Normal': 500.0}],
        [{'X': 0.0, 'Y': 25.0, 'Normal': 250.0},
         {'X': 50.0, 'Y': 25.0, 'Normal': 250.0}],
    ]
    sd['circular'] = False
    sd['circles'] = []
    Xo, Yo, R = -38.803, 54.156, 66.622
    a1 = math.atan2(0.0 - Yo, 0.0 - Xo)
    # aim past the crest so the polyline CROSSES ground (a tail ending on
    # y=25 exactly is a tangent, not an intersection); the tension-crack
    # truncation discards everything beyond (17.157, 18.003) regardless
    a2 = math.atan2(26.0 - Yo, 21.5 - Xo)
    pts = [(Xo + R * math.cos(t), Yo + R * math.sin(t))
           for t in np.linspace(a1, a2, 40)]
    pts[0] = (0.0, 0.0)
    sd['non_circ'] = [{'X': x, 'Y': y, 'Movement': 'Free'} for x, y in pts]
    c15, s15 = math.cos(math.radians(15)), math.sin(math.radians(15))
    # FEM axial rigidity for the grouted steel nails (the LEM ignores E/Area — it
    # applies the tensile/pullout envelope directly — but the FEM models each nail as
    # a bar and needs EA). E is steel (29e6 psi = 4.176e9 psf); Area is set per unit
    # width to EA/Tmax ~ 2000, the mid-range of the grouted-soil-nail convention in
    # docs/reinforcement/fem.md (well above the ~100-200x mobilization plateau, at the
    # stiff end wished-in-place SSRM needs). t_max is already the per-unit-width value
    # (per-nail 25918.14 lb/ft over the 5 ft spacing), so Area is per unit width too.
    E_nail = 4.176e9
    tmax_nail = 25918.14 / 5.0
    area_nail = 2000.0 * tmax_nail / E_nail
    lines = []
    for k, L in enumerate((40.0, 40.0, 40.0, 33.0, 25.5)):
        hy = 23.0 - 5.0 * k
        lines.append({'x1': 0.0, 'y1': hy, 'x2': L * c15, 'y2': hy - L * s15,
                      't_max': tmax_nail, 't_res': float('nan'), 'lp1': 0.0,
                      'lp2': 25918.14 / 1508.0, 'E': E_nail,
                      'area': area_nail, 'label': f'nail {k+1}',
                      'type': 'nail', 'dir': 'axial', 'appl': 'passive',
                      'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0})
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    return sd


def vp060():
    """The nailed wall with all five nails (_vp060_slope_data). Spencer 1.062."""
    save_slope_data_to_xlsx(_vp060_slope_data(), os.path.join(OUT, 'vp060.xlsx'))
    return 'vp060.xlsx'


def vp060_four_nails():
    """The nailed wall without its top nail, the case the published factors match:
    Spencer 1.010 against Slide's 1.009. The top nail crosses the tension crack and
    not the slip surface, and the published programs appear to give it no force."""
    sd = _vp060_slope_data()
    sd['reinforcement_lines'] = sd['reinforce_lines'] = sd['reinforcement_lines'][1:]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp060_four_nails.xlsx'))
    return 'vp060_four_nails.xlsx'


def vp085a():
    """Slide #85 case 1 (active). D&W reference 1.51; Slide circular Bishop
    1.531."""
    sd = _dw634_slope_data('active')
    sd['circles'] = [{'Xo': 15.446, 'Yo': 37.624, 'Depth': 37.624 - 27.594, 'R': 27.594}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp085a.xlsx'))
    return 'vp085a.xlsx'


def vp085b():
    """Slide #85 case 2 (passive). D&W reference 1.32; Slide circular Bishop
    1.324."""
    sd = _dw634_slope_data('passive')
    sd['circles'] = [{'Xo': 17.169, 'Yo': 34.480, 'Depth': 34.480 - 24.465, 'R': 24.465}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp085b.xlsx'))
    return 'vp085b.xlsx'


def _yamagami_pile_slope(with_pile):
    """Yamagami (2000) micro-pile slope (Slide #54): homogeneous c=4.9,
    phi=10, gamma=15.68; single vertical micro-pile row at x=9 (crest),
    10.7 kN shear per pile at 1 m spacing."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Material 1', c=4.9, phi=10.0, gamma=15.68, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-6.0, 0.0), (0.0, 0.0), (8.0, 4.0), (12.0, 4.0)]},
    ]
    sd['max_depth'] = -5.0
    sd['circles'] = [{'Xo': 2.674, 'Yo': 7.573, 'Depth': 7.573 - 8.031, 'R': 8.031}]
    if with_pile:
        sd['pile_lines'] = [{
            'x1': 9.0, 'y1': 4.0, 'x2': 9.0, 'y2': -2.0,
            'H': None, 'theta_p': 0.0, 'D_pile': 0.3, 'S': 1.0,
            'E': None, 'I': None, 'area': None,
            'V_cap': 10.7, 'M_cap': 1.0e6, 'head_fixity': 'free',   # shear governs; Mcap>0 required
            # Slide applies the micro-pile shear in the ACTIVE sense (added
            # to the resisting sum un-factored): active reproduces its 1.193
            # on the printed circle (1.185); passive-(/F) gives 1.172.
            'appl': 'active', 'label': 'micro-pile',
        }]
    return sd


def vp054a():
    """Slide #54, unreinforced case on the printed critical circle
    (2.674, 7.573, R=8.031). Slide Bishop 1.102; Yamagami 1.10."""
    sd = _yamagami_pile_slope(False)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp054a.xlsx'))
    return 'vp054a.xlsx'


def vp054b():
    """Slide #54 with the micro-pile row. Slide 1.193; Yamagami 1.20."""
    sd = _yamagami_pile_slope(True)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp054b.xlsx'))
    return 'vp054b.xlsx'


def vp040():
    """Slide #40 / Perry (1994) Fig. 6: homogeneous dry slope, power-curve
    strength tau = A*sigma'^b (A=2, b=0.7, gamma=20), specified noncircular
    surface (all vertices printed in Fig 40.1, as rounded labels: the toe
    (105, 3) and the vertex (80, 1) are Perry's (105, 2.8) and (80, 0.5)).
    The benchmark is BOTH the fixed-surface FS and the published sensitivity study: A and b are swept
    +-15% (Slide's "Rel. max/min" 0.3 and 0.105 are the absolute deltas =
    15% of the means, matching Perry's Fig 40.4 axis). FS is exactly linear
    in A on a fixed dry surface; the b-sweep is strongly nonlinear. Targets:
    Slide Janbu 0.944, Perry 0.98; xslope Janbu corrected 1.003 (fo=1.078,
    the c-phi correction curve; simplified 0.930 - the offset to Slide is
    the fo convention for a power-curve soil). Relative sensitivities:
    xslope dFS -45%/+82% over the b range vs Slide -44%/+81%; A exactly
    +-15% in both. Locked via type=sensitivity tags (search=false: the
    surface is specified).

    Limit equilibrium only. The strength-reduction row RS2-30 runs on its own
    two files at Perry's toe (build_rs2.rs2_30 / rs2_30_split), so this file
    carries none of the vendor's SSR exclusion areas."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Soil', c=0.0, phi=0.0, gamma=20.0, gamma_sat=20.0,
             option='pow', pow_a=2.0, pow_b=0.7, pow_c=0.0, pow_d=0.0,
             u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 53.0), (4.0, 53.0), (105.0, 3.0),
                                 (115.0, 3.0)]},
    ]
    sd['max_depth'] = -10.0
    sd['gamma_water'] = 9.81
    sd['dloads'] = []
    sd['circular'] = False
    sd['circles'] = []
    sd['non_circ'] = [
        {'X': 4.0, 'Y': 53.0, 'Movement': 'Free'},
        {'X': 20.0, 'Y': 16.0, 'Movement': 'Free'},
        {'X': 40.0, 'Y': 8.0, 'Movement': 'Free'},
        {'X': 60.0, 'Y': 4.0, 'Movement': 'Free'},
        {'X': 80.0, 'Y': 1.0, 'Movement': 'Free'},
        {'X': 105.0, 'Y': 3.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp040.xlsx'))
    return 'vp040.xlsx'


def vp041():
    """Slide #41: Jiang, Baker & Yamagami (2003) homogeneous clay slope with
    power-curve strength tau = 1.4*(sigma')^0.8 and ru = 0.3 - exercises the
    v12 pow option and ru together. Slide2: Bishop 1.656, Janbu simplified
    1.563; Charles & Soares 1.66; Baker 1.56-1.60; Perry 1.67."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='clay (power curve)', c=0.0, phi=0.0, gamma=20.0,
             option='pow', pow_a=1.4, pow_b=0.8, pow_c=0.0, pow_d=0.0,
             u='ru', ru=0.3)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 30.0), (5.0, 30.0), (85.0, 10.0), (93.0, 10.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = [{'Xo': 45.0, 'Yo': 45.0, 'Depth': 8.0, 'R': 37.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp041.xlsx'))
    return 'vp041.xlsx'


def _baker2_slope_data():
    """Baker (2003) example 2 (Slide #45): gentle 4:1 clay slope, 12 m high,
    ground (0,0)-(48,12)-(100,12), bedrock at y=0."""
    sd = load_slope_data(ACADS_1A)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (48.0, 12.0), (100.0, 12.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circles'] = [{'Xo': 25.0, 'Yo': 25.0, 'Depth': 2.0, 'R': 23.0}]
    return sd


def vp045a():
    """Slide #45, Mohr-Coulomb case: c'=11.64, phi'=24.7, gamma=18.
    Slide2: Janbu simplified 2.662, Spencer 2.794."""
    sd = _baker2_slope_data()
    sd['materials'][0].update(name='clay (MC)', c=11.64, phi=24.7, gamma=18.0,
                              option='mc', u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp045a.xlsx'))
    return 'vp045a.xlsx'


def vp045b():
    """Slide #45, power-curve case: tau = 1.107*(sigma')^0.86 (Baker's
    A=0.58, n=0.86, T=0). Slide2: Janbu simplified 2.559, Spencer 2.662;
    Baker's accepted values for this example are of the same order."""
    sd = _baker2_slope_data()
    sd['materials'][0].update(name='clay (power)', c=0.0, phi=0.0, gamma=18.0,
                              option='pow', pow_a=1.107, pow_b=0.86,
                              pow_c=0.0, pow_d=0.0, u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp045b.xlsx'))
    return 'vp045b.xlsx'


def vp046():
    """Slide #46 / Baker (1993) three-stage validation dam, STAGE 1 (dry /
    end-of-construction, empty reservoir).

    A small compacted-clay embankment (crest el 101, upstream toe x=80,
    downstream toe x=128, both el 95) sits on a deep natural-clay foundation;
    downstream of the embankment the natural-clay ground drops on a 4H:1V face
    from (128,95) to the toe bench (148,90) and runs flat out to x=220. Geometry
    from Figure 46.1 (axis-tick-calibrated vertex extraction; the 4H:1V
    downstream face is the value that makes the closed-form check below exact).
    Materials (Table 46.1): compacted clay c'=6.5 kPa, phi'=40, gamma=18;
    natural clay c'=0, phi'=32, gamma=18. Dry — no water table this stage.

    The critical mechanism is the cohesionless (c'=0) downstream natural-clay
    face. For c'=0 the infinite-slope factor of safety FS = tan(phi')/tan(beta)
    is depth-independent; on the 4H:1V face (beta = atan(1/4) = 14.04 deg) that
    is tan(32)/tan(14.04) = 2.50 exactly — the manual's "Theoretical FS = 2.5".
    XSLOPE's circular search rides that face (every slice base ~14 deg) and lands
    on 2.50 for every method (Spencer/Bishop/Corps/Lowe 2.4995, Janbu 2.502).
    Slide's published Spencer 2.534 is a minimum-depth-5m noncircular random
    search that sits ~1.4% above the pure infinite-slope minimum; Baker (1993)
    2.41; theory 2.5.

    Stage 2 (steady seepage, full reservoir) is now BUILT — see build_vp046.py,
    which solves its own FE seepage (u='seep') from the conductivity ratios Baker
    publishes (equal clays, 10:1 anisotropy; the absolute Ks is FS-irrelevant) and
    gives Spencer 7.086 / Bishop 7.093 vs Slide 7.003, Baker 6.98.

    Stage 3 (rapid drawdown, Slide Spencer 2.181; Baker Fs=2.18) stays gated: its
    undrained strength is Baker's Fig. 14 (generated by the STRNGH routine from the
    Fig. 11 stress paths), a genuinely 2-D contour field whose near-surface value
    varies ~6x with the embankment surcharge. Reduced to a per-material 1-D
    cu-vs-elevation function (all XSLOPE or Slide's <.fn6> can carry), the factor of
    safety swings 1.10-3.11 with the anchor choice (2.40-2.70 for stepped zones), so
    2.181 cannot be reached without tuning to the target -- an honest stop, not a
    lock. (The <.fn6> files ship only with a Slide2 install; absent from every held
    archive -- the RS2 .fez "Slide2 Import" set skips #046.)"""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Compacted clay', c=6.5, phi=40.0, gamma=18.0,
                               gamma_sat=18.0, option='mc', u='none')
    m1 = dict(base); m1.update(name='Natural clay', c=0.0, phi=32.0, gamma=18.0,
                               gamma_sat=18.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(80.0, 95.0), (100.0, 101.0), (128.0, 95.0)]},
        {'mat_id': 1, 'coords': [(0.0, 95.0), (80.0, 95.0), (128.0, 95.0),
                                 (148.0, 90.0), (220.0, 90.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['circular'] = True
    sd['circles'] = [{'Xo': 145.0, 'Yo': 120.0, 'Depth': 85.0, 'R': 35.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp046.xlsx'))
    return 'vp046.xlsx'


def _vp028_ex1_slope_data():
    """Slide #28 Ex 1 geometry/materials (Congress St. Cut, Ireland 1954)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    # all frictionless; sand strength excluded per C&X. Sand gamma is not
    # stated anywhere; 22 reproduces the printed deterministic FS (the manual
    # states its own clay gammas were chosen the same way). Material 5 never
    # carries the locked surface.
    for name, c, sc, g in [('Sand', 0.0, 0.0, 22.0),
                           ('Clay 1', 55.0, 20.4, 21.0),
                           ('Clay 2', 43.0, 8.2, 22.0),
                           ('Clay 3', 56.0, 13.2, 22.0),
                           ('Material 5', 56.0, 0.0, 22.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=0.0, gamma=g, gamma_sat=g, option='mc',
                 u='none', sigma_c=sc, sigma_phi=0.0, sigma_gamma=0.0)
        sd['materials'].append(m)
    face = [(-8.0, -9.0), (-7.0, -10.0), (5.0, -10.0)]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-57.0, 5.0), (-36.0, 5.0), (-31.0, 1.0),
                                 (-28.0, -1.0), (-22.0, -3.0)] + face},
        {'mat_id': 1, 'coords': [(-57.0, 1.0), (-31.0, 1.0), (-28.0, -1.0),
                                 (-22.0, -3.0)] + face},
        {'mat_id': 2, 'coords': [(-57.0, -3.0), (-22.0, -3.0)] + face},
        {'mat_id': 3, 'coords': [(-57.0, -9.0), (-8.0, -9.0), (-7.0, -10.0),
                                 (5.0, -10.0)]},
        {'mat_id': 4, 'coords': [(-57.0, -12.0), (5.0, -12.0)]},
    ]
    sd['max_depth'] = -15.0
    sd['circular'] = True
    sd['non_circ'] = []
    sd['dloads'] = []
    return sd


def _vp028_ex5_slope_data():
    """Slide #28 Ex 5 geometry/materials (embankment on soft clay)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, sc, phi, sp, g in [('Layer 1', 10.0, 2.0, 12.0, 3.0, 20.0),
                                    ('Layer 2', 40.0, 8.0, 0.0, 0.0, 18.0),
                                    ('Hard layer', 1000.0, 0.0, 0.0, 0.0, 20.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=g, gamma_sat=g, option='mc',
                 u='none', sigma_c=sc, sigma_phi=sp, sigma_gamma=0.0)
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 15.0), (30.0, 15.0), (55.0, 25.0),
                                 (60.0, 25.0), (80.0, 15.0), (90.0, 15.0)]},
        {'mat_id': 1, 'coords': [(0.0, 15.0), (90.0, 15.0)]},
        {'mat_id': 2, 'coords': [(0.0, 5.0), (90.0, 5.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circular'] = True
    sd['non_circ'] = []
    sd['dloads'] = []
    return sd


def vp028a():
    """Slide #28 / Chowdhury & Xu (1995) Example 1, shallow mode: Congress St.
    Cut (Ireland 1954), three frictionless clays under a strengthless sand cap,
    critical circle tangent to the clay-2 base as printed in Slide's Figure
    28.3. Slide Bishop 1.128 / RI_ln 0.650 / MC PF 24.6%; C&X 1.128 / PF 26.6%.
    All Slide/C&X unit weights are calibration values (the paper states none);
    sand gamma = 22 here on the same basis."""
    sd = _vp028_ex1_slope_data()
    sd['circles'] = [{'Xo': -22.151, 'Yo': 20.872, 'Depth': 20.872 - 30.012,
                      'R': 30.012}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp028a.xlsx'))
    return 'vp028a.xlsx'


def vp028b():
    """Slide #28 / Chowdhury & Xu (1995) Example 5, shallow mode: embankment on
    soft clay, circle tangent to the interface (Slide Figure 28.11). Slide
    Bishop 1.160 / RI_ln 0.799 / MC PF 21.2%; C&X 1.1625 / PF 20.2%. No free
    parameters."""
    sd = _vp028_ex5_slope_data()
    sd['circles'] = [{'Xo': 37.369, 'Yo': 42.429, 'Depth': 15.0, 'R': 27.429}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp028b.xlsx'))
    return 'vp028b.xlsx'


def vp028c():
    """Slide #28 / Chowdhury & Xu (1995) Example 5, deep mode: circle tangent
    to the soft-foundation base (Slide Figure 28.12). Slide Bishop 1.185 /
    RI_ln 0.820 / MC PF 19.9%; C&X 1.1479 / PF 19.7%."""
    sd = _vp028_ex5_slope_data()
    sd['circles'] = [{'Xo': 40.256, 'Yo': 29.437, 'Depth': 5.0, 'R': 24.437}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp028c.xlsx'))
    return 'vp028c.xlsx'


def vp029():
    """Slide #29 / Duncan (2000): the LASH terminal underwater slope (Port of San
    Francisco) — the canonical Taylor-series (TSPM) reliability example, which is
    exactly the method xslope's reliability() implements. San Francisco Bay Mud,
    Su = 100 psf at el. -20 growing 9.8 psf/ft with depth (the `cp` option),
    gamma = 100 pcf, fully submerged below el. 0. Probabilistic inputs (Table
    29.2): sigma_gamma = 3.3, sigma_cp = 1.2. The slip surface is Duncan's
    estimated surface; Slide prints its axis (131.484, 148.399) and endpoints,
    and the center-to-endpoint distances are equal (268.72) — a true circle,
    stored as circles[0]. Targets: Slide (Latin hypercube, 10000) Spencer det
    1.157 / mean 1.166 / PF 13.96% / RI_ln 1.088; Duncan's own TSPM: FS 1.17,
    PF 18%."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='San Francisco Bay Mud', c=100.0, phi=0.0, gamma=100.0,
             gamma_sat=100.0, option='cp', cp=9.8, r_elev=-20.0, u='piezo',
             sigma_c=0.0, sigma_phi=0.0, sigma_gamma=3.3, sigma_cp=1.2)
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-28.0, -40.0), (0.0, -40.0), (71.0, -120.0),
                                 (138.0, -120.0), (228.0, -18.0), (283.0, -17.0),
                                 (350.0, -8.0), (389.0, 22.0), (461.0, 22.0)]},
    ]
    sd['max_depth'] = -143.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-28.0, 0.0), (461.0, 0.0)]
    # free water above the submerged ground (el 0 pool; waterline meets the
    # slope at (360.4, 0))
    gw = 62.4
    pts = [(-28.0,-40.0),(0.0,-40.0),(71.0,-120.0),(138.0,-120.0),(228.0,-18.0),
           (283.0,-17.0),(350.0,-8.0),(360.4,0.0)]
    sd['dloads'] = [[{'X': x, 'Y': y, 'Normal': gw*max(0.0, -y)} for x, y in pts]]
    sd['circular'] = True
    # Duncan's estimated surface as a SMOOTH ARC: least-squares circle through
    # the pixel trace of Slide's Figure 29.1 (the "(138,-120)" label box
    # occludes the drawn line near its entry; that span was re-read at the
    # label's edges) plus the printed endpoints weighted 5x. Fit quality: RMS
    # 1.1 ft, max 2.0 ft — faithful within drawing accuracy, and both sources
    # describe the surface as nearly circular; the raw trace's wiggles were
    # digitization noise. Slide's printed "Axis Location" (131.484, 148.399) is
    # the noncircular moment axis, NOT this geometric center. The lower end
    # connects to Slide's model floor at el. -120 (design depth); the book's
    # figure exits at the shallower depth-at-time-of-failure floor, a geometry
    # Slide did not model.
    sd['non_circ'] = []
    # (fit anchored at the trench corner (138,-120) — Slide's printed endpoint
    # is inside-pulled 0.25 ft below the floor and an arc through it grazes
    # under the corner without crossing the ground)
    sd['circles'] = [{'Xo': -6.589, 'Yo': 410.231, 'Depth': 410.231 - 549.583, 'R': 549.583}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp029.xlsx'))
    return 'vp029.xlsx'


# RS2 #23's own "can't fail" region, read off the vendor model instead of its prose.
# 'slope stability #023.fez' assigns rock1 (Mohr-Coulomb) to 471 elements and rock2
# ("Plasticity Specifications: Non") to 498, and the Mohr-Coulomb elements union to a
# SEVEN-vertex polygon that is identical from a 0.05 ft to a 2 ft simplify tolerance:
#   (350.17,-142.98) (70.76,-142.98) (70.76,-120.24) (137.77,-120.24)
#   (228.11,-17.93)  (282.56,-16.74) (350.17,-7.76)
# Its top edge is the ground surface and its two sides are clean vertical cuts at the
# x values the '.fez' also carries as internal `material` boundary lines. So the region
# is a full-depth vertical band, not the manual's "above elevation -20 and right of the
# bench" and not a figure reading.
_VP29_SPLIT_X = (70.755, 350.168)


def vp029_split():
    """RS2-23 with RS2's own elastic partition, for the constrained-SSRM head-to-head
    against its published SSR 1.12.

    Geometrically and materially IDENTICAL to vp029 -- same submerged Bay Mud
    (c = 100 psf at el -20 growing 9.8 psf/ft, gamma = 100 pcf), same piezometric
    line and free-water load -- except the domain carries no failure surface
    (strength reduction only) and is cut into the
    vendor's Mohr-Coulomb band (70.755 <= x <= 350.168, 48.8% of the domain against
    the vendor's 48.9% element fraction) and the two elastic pieces outside it, which
    carry the SAME properties and are named so the runner can pass them to
    solve_ssrm(elastic_materials=...). The split is INERT to a normal Mohr-Coulomb
    solve; it exists only to give the constraint two addressable zones.
    E/nu are the vendor's own (nu 0.4, E 1e6 psf) and the
    Mohr-Coulomb band carries rock1's cap T = 100 psf. vp029.xlsx and its LEM locks
    are untouched."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(os.path.join(OUT, 'vp029.xlsx'))
    gs = list(sd['ground_surface'].coords)
    y_floor = float(sd['max_depth'])
    dom = Polygon(gs + [(gs[-1][0], y_floor), (gs[0][0], y_floor)])
    xl, xr = _VP29_SPLIT_X
    band = Polygon([(xl, y_floor - 10.0), (xr, y_floor - 10.0),
                    (xr, 1.0e4), (xl, 1.0e4)])
    corr = dom.intersection(band)
    rest = dom.difference(band)
    pieces = list(rest.geoms) if rest.geom_type == 'MultiPolygon' else [rest]
    pieces = [p for p in pieces if p.area > 1e-6 * dom.area]
    pieces.sort(key=lambda p: p.bounds[0])
    base = dict(sd['materials'][0])
    # vp029.xlsx is an LEM file whose E/nu came from the soil-type classifier; this
    # row has a vendor model behind it, so clear them and let apply_vendor_e_nu speak.
    base['E'], base['nu'] = 0.0, 0.0
    mats = [dict(base, name='Bay Mud')]
    polys = [{'mat_id': 0, 'polygon': corr}]
    for i, p in enumerate(pieces):
        mats.append(dict(base, name=f'Bay Mud (elastic outer {i + 1})'))
        polys.append({'mat_id': i + 1, 'polygon': p})
    sd['materials'] = mats
    sd['polygons'] = polys
    sd['profile_lines'] = []
    sd['max_depth'] = None
    gsl, domp = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gsl, domp
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp029_split.xlsx'))
    return 'vp029_split.xlsx'


def _vp030_slope_data():
    """Slide #30 / Borges & Cardoso (2002) case 1 shared geometry. The manual
    prints the materials (Table 30.2) and the reinforcement but leaves the
    geometry to an unlabeled figure; the paper supplies it (§4.1): a 2 m
    embankment, 10.6 m crest, 2:3 (V/H) faces, on 5 m of soft clay over a
    rigid stratum — and Table 10 lists both published circles outright,
    center (1.0, 1.0), R 5.74 / 5.24, with MRR = 200.00 on a 1.0 m arm
    pinning the geosynthetic at y = 0. Clay su: 8.49 to el -1.0, then
    DECREASING to 4.725 at -1.8 (the paper's construction-consolidated top
    metre), then increasing at 2.625/m below. Geosynthetic axial/passive per
    B&C ("acting horizontally ... the most conservative assumption"),
    unanchored (lp 0 — no pullout ramp, full capacity available at any
    crossing). Both circles daylight above their equator, so the files
    carry the principled tension crack tcrack_depth = y_crest - Yo = 1.0 m
    (see the VP30 corpus section for why, and for the Spencer caveat)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    def mat(name, c, phi, g, option='mc', cp=0.0, r_elev=0.0):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=g, gamma_sat=g, option=option,
                 cp=cp, r_elev=r_elev, u='none', E=1e5, nu=0.3, psi=0.0)
        return m
    sd['materials'] = [
        mat('Embankment', 0.0, 35.0, 20.0),
        mat('Upper Clay', 8.49, 0.0, 17.0),
        mat('Middle Clay', 8.49, 0.0, 17.0, option='cp', cp=-4.70625, r_elev=-1.0),
        mat('Lower Clay', 4.725, 0.0, 17.0, option='cp', cp=2.625, r_elev=-1.8),
    ]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-25.0, 0.0), (-13.6, 0.0), (-10.6, 2.0),
                                 (0.0, 2.0), (3.0, 0.0), (15.0, 0.0)]},
        {'mat_id': 1, 'coords': [(-25.0, 0.0), (15.0, 0.0)]},
        {'mat_id': 2, 'coords': [(-25.0, -1.0), (15.0, -1.0)]},
        {'mat_id': 3, 'coords': [(-25.0, -1.8), (15.0, -1.8)]},
    ]
    sd['max_depth'] = -5.0
    sd['gamma_water'] = 9.81
    sd['tcrack_depth'] = 1.0
    sd['tcrack_water'] = 0.0
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    lines = [{'x1': -13.6, 'y1': 0.0, 'x2': 3.0, 'y2': 0.0,
              't_max': 200.0, 't_res': float('nan'), 'lp1': 0.0, 'lp2': 0.0,
              'E': 2e4, 'area': 0.1, 'label': 'geosynthetic',
              'type': 'geosynthetic', 'dir': 'axial', 'appl': 'passive',
              'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0}]
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    return sd


def vp030a():
    """Slide #30 circle A ((1,1) R 5.74): Bishop 1.679 vs Slide2 1.69 and
    Borges & Cardoso 1.77 (their uncracked overhang; see the corpus section)."""
    sd = _vp030_slope_data()
    sd['circles'] = [{'Xo': 1.0, 'Yo': 1.0, 'Depth': 1.0 - 5.74, 'R': 5.74}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp030a.xlsx'))
    return 'vp030a.xlsx'


def vp030b():
    """Slide #30 circle B ((1,1) R 5.24): Bishop 1.650 vs Slide2 1.66 and
    Borges & Cardoso 1.74."""
    sd = _vp030_slope_data()
    sd['circles'] = [{'Xo': 1.0, 'Yo': 1.0, 'Depth': 1.0 - 5.24, 'R': 5.24}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp030b.xlsx'))
    return 'vp030b.xlsx'


def _vp032_slope_data(case):
    """Slide #32 / Borges & Cardoso (2002) case 3 shared geometry. Slide2's
    own figures are unlabeled; the geometry comes from the RS2 manual's fully
    labeled Figures for its problem #24 (Part1 p. 60), which prints every
    vertex, the foundation layer tops (0/-1/-3/-7/-18, base -24), and all
    three published circles. Clays Cu 43/31/30/32/32 (phi=0), embankment
    upper (el>=1) 0/35/21.9 over lower 0/33/17.2. Geosynthetic at el 0.9
    spanning the fill base, T=200, interface friction 30.96 deg -> pullout
    1.3 m, axial/passive per B&C. Elastic constants are the vendor model's own;
    the RS2 SSR rows for this problem are not attempted (RS2 meshes it as two
    bodies joined by a slip interface), so these files carry the Slide2 LEM
    locks only."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    def mat(name, c, phi, g):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=g, gamma_sat=g, option='mc',
                 u='none', E=1e5, nu=0.3, psi=0.0)
        return m
    sd['materials'] = [
        mat('Upper embankment', 0.0, 35.0, 21.9),
        mat('Lower embankment', 0.0, 33.0, 17.2),
        mat('Clay 1', 43.0, 0.0, 18.0),
        mat('Clay 2', 31.0, 0.0, 16.6),
        mat('Clay 3', 30.0, 0.0, 13.5),
        mat('Clay 4', 32.0, 0.0, 17.0),
        mat('Clay 5', 32.0, 0.0, 17.5),
    ]
    def x_at(y, pt, q):
        return pt[0] + (q[0] - pt[0]) * (y - pt[1]) / (q[1] - pt[1])
    if case == 1:
        ground = [(-50.0, 4.0), (-35.605, 4.0), (-31.915, 7.0), (-8.61, 7.0),
                  (-1.23, 1.0), (-1.107, 0.9), (0.0, 0.0), (40.0, 0.0)]
        xr1 = x_at(1.0, (-8.61, 7.0), (-1.23, 1.0))
    else:
        ground = [(-50.0, 4.0), (-35.605, 4.0), (-29.7625, 8.75),
                  (-10.7625, 8.75), (0.0, 0.0), (40.0, 0.0)]
        xr1 = x_at(1.0, (-10.7625, 8.75), (0.0, 0.0))
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': ground},
        {'mat_id': 1, 'coords': [(-50.0, 1.0), (xr1, 1.0), (0.0, 0.0),
                                 (40.0, 0.0)]},
        {'mat_id': 2, 'coords': [(-50.0, 0.0), (40.0, 0.0)]},
        {'mat_id': 3, 'coords': [(-50.0, -1.0), (40.0, -1.0)]},
        {'mat_id': 4, 'coords': [(-50.0, -3.0), (40.0, -3.0)]},
        {'mat_id': 5, 'coords': [(-50.0, -7.0), (40.0, -7.0)]},
        {'mat_id': 6, 'coords': [(-50.0, -18.0), (40.0, -18.0)]},
    ]
    sd['max_depth'] = -24.0
    sd['gamma_water'] = 9.81
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    # Vendor .fez (#024_01 / #024_02): the geotextile (cbeam1) runs the full
    # 48.9 m from x=-50 to x=-1.107, EA=200,000 kN/m, Ft=200. (Its residual
    # Ftr=0 -- brittle rupture -- is not carried here: t_res stays unset, i.e.
    # elastic-perfectly-plastic. XSLOPE's reinforcement does take a residual
    # (t_res); this row was built and locked without it, a documented
    # residual-law difference.)
    lines = [{'x1': -50.0, 'y1': 0.9, 'x2': -1.107, 'y2': 0.9,
              't_max': 200.0, 't_res': float('nan'), 'lp1': 1.3, 'lp2': 1.3,
              'E': 2e6, 'area': 0.1, 'label': 'geosynthetic',
              'type': 'geosynthetic', 'dir': 'axial', 'appl': 'passive',
              'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0}]
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    return sd


def vp032a():
    """Slide #32 case 1 (H=7), circle A (printed: (-4.8, 8) R 21.83):
    Bishop/Spencer 1.218 vs Slide2 1.23 / Borges & Cardoso 1.25."""
    sd = _vp032_slope_data(1)
    sd['circles'] = [{'Xo': -4.8, 'Yo': 8.0, 'Depth': 8.0 - 21.83, 'R': 21.83}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp032a.xlsx'))
    return 'vp032a.xlsx'


def vp032b():
    """Slide #32 case 1 (H=7), circle B (printed: (-3.8, 15) R 31.47):
    Bishop/Spencer 1.216 vs Slide2 1.22 / Borges & Cardoso 1.19."""
    sd = _vp032_slope_data(1)
    sd['circles'] = [{'Xo': -3.8, 'Yo': 15.0, 'Depth': 15.0 - 31.47, 'R': 31.47}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp032b.xlsx'))
    return 'vp032b.xlsx'


def vp032c():
    """Slide #32 case 2 (H=8.75), circle C (printed: (-4.8, 14) R 28.8):
    Bishop/Spencer 0.981 vs Slide2 0.98 / Borges & Cardoso 0.99."""
    sd = _vp032_slope_data(2)
    sd['circles'] = [{'Xo': -4.8, 'Yo': 14.0, 'Depth': 14.0 - 28.8, 'R': 28.8}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp032c.xlsx'))
    return 'vp032c.xlsx'


# The Borges & Cardoso embankment as RS2 models it (RS2-24), for the SSRM rows.
#
# Vendor `slope stability #024_01.fez` (crest el 7.0) and `#024_02.fez` (crest el
# 8.75) are the two Part I models. They carry the same seven strengths the vp032
# corpus files carry, and two things the profile-line files do not:
#
#   * The geotextile is not embedded in the solid mesh. Its nodes are a separate
#     set, tied to the ground only through zero-thickness joint elements above and
#     below it (Ks 10 000, Kn 100 000, Cjo 0, Ajo 30.96 deg, Tjo 0); its two end
#     nodes appear in no 2-D element, so both ends are free to slide. That is
#     `Joint = Yes` with those four columns and both end anchorages left blank.
#   * A band of the embankment face cannot yield. Vendor materials `rock8` and
#     `rock9` carry the same density and elastic constants as the lower and upper
#     fill but no plasticity at all, and they occupy a ~1 m (horizontal) skin
#     running from the toe up the face to the crest: 0.99 m2 below el 1 and
#     5.62 m2 above it in `#024_01`, 1.00 and 7.48 m2 in `#024_02`. The file
#     carries them as their own zones so a tag can name them, exactly as
#     vp029_split carries RS2-23's elastic partition.
#
# The limit-equilibrium build of the same problem is vp032a / vp032b / vp032c,
# whose locks are untouched: those files keep their profile lines, their bonded
# sheet and their published circles.
_RS2_24_SKIN = {
    # case: (toe, face-at-el-1, skin-at-el-1, skin-at-toe-el, crest, skin-at-crest)
    1: ((0.0, 0.0), (-1.23, 1.0), (-2.2143, 1.0), (-1.0, 0.0),
        (-8.61, 7.0), (-9.5, 7.0)),
    2: ((0.0, 0.0), (-1.23, 1.0), (-2.2229, 1.0), (-1.0, 0.0),
        (-10.7625, 8.75), (-11.7, 8.75)),
}


def _rs2_24_slope_data(case):
    """The vp032 section rebuilt as zones, with the elastic face skin and the
    jointed geotextile the vendor `#024` models carry."""
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    from xslope.mesh import get_material_polygons
    from xslope.fileio import build_ground_surface_from_polygons
    sd = _vp032_slope_data(case)
    toe, face1, skin1, skin0, crest, skinc = _RS2_24_SKIN[case]
    # The skin: the strip between the face and a line about 1 m inside it, from
    # the toe to the crest. Split at el 1, where the fill's own two materials meet.
    upper_skin = Polygon([face1, crest, skinc, skin1])
    lower_skin = Polygon([toe, face1, skin1, skin0])

    zones = get_material_polygons(sd)
    mats = [dict(m) for m in sd['materials']]
    polys, names = [], [m['name'] for m in mats]
    for z in zones:
        poly = Polygon(z['coords'])
        keep = poly.difference(unary_union([upper_skin, lower_skin]))
        for part in (keep.geoms if keep.geom_type == 'MultiPolygon' else [keep]):
            if part.area > 1e-9:
                polys.append({'mat_id': z['mat_id'], 'polygon': part})
    for skin, src, label in ((upper_skin, 0, 'Upper embankment (elastic face)'),
                             (lower_skin, 1, 'Lower embankment (elastic face)')):
        mats.append(dict(mats[src], name=label))
        polys.append({'mat_id': len(mats) - 1, 'polygon': skin})
    sd['materials'] = mats
    sd['polygons'] = polys
    sd['profile_lines'] = []
    sd['max_depth'] = None
    gs, dom = build_ground_surface_from_polygons(polys)
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    for r in sd['reinforcement_lines']:
        # Vendor joint1 / cjoint1: Ks 10000, Kn 100000, Cjo 0, Ajo 30.96, Tjo 0,
        # reduced with the soil (CoupledSSR). Both ends free: the vendor's beam
        # end nodes belong to no 2-D element.
        r.update(joint='Yes', kn=1.0e5, ks=1.0e4, adhesion=0.0, delta=30.96,
                 jred='', tend1=0.0, tend2=0.0)
    sd['reinforce_lines'] = sd['reinforcement_lines']
    return sd


def vp032a_fem():
    """RS2-24, Part I case 1 — the 7 m embankment as vendor `#024_01.fez` builds
    it. RS2 SSR 1.15; Borges & Cardoso 1.25 / 1.19 on the two circles the
    limit-equilibrium files vp032a / vp032b carry."""
    sd = _rs2_24_slope_data(1)
    sd['circles'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp032a_fem.xlsx'))
    return 'vp032a_fem.xlsx'


def vp032c_fem():
    """RS2-24, Part I case 2 — the 8.75 m embankment as vendor `#024_02.fez`
    builds it. RS2 SSR 0.95; Borges & Cardoso 0.99."""
    sd = _rs2_24_slope_data(2)
    sd['circles'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp032c_fem.xlsx'))
    return 'vp032c_fem.xlsx'


def _vp033_slope_data():
    """The vp033 model (see vp033), returned unsaved so the RS2-25 search file
    (rs2_25_noncirc) is the same model by construction."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)   # polygon-mode base (diagonal wedge needs it)
    base = dict(sd['materials'][0])
    mats = []
    def mat(name, gamma, phi, sigma_phi=0.0):
        m = dict(base)
        m.update(name=name, c=0.0, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='piezo', sigma_c=0.0, sigma_phi=sigma_phi,
                 sigma_gamma=0.0)
        return m
    mats.append(mat('Tailing sand (TS)', 20.0, 34.0))
    mats.append(mat('Glacio-fluvial sand (Pf4)', 17.0, 34.0))
    mats.append(mat('Sandy till (Pgs)', 17.0, 34.0, sigma_phi=2.0))
    mats.append(mat('Clayey till (Pgc)', 17.0, 7.5, sigma_phi=2.1))
    mats.append(mat('Disturbed clay-shale (Kca)', 17.0, 7.5, sigma_phi=2.1))
    sd['materials'] = mats
    # Vendor .fez v6 geometry: 15-vertex external boundary + 4 internal material
    # interfaces, incl. the DIAGONAL Pgc/Kca wedge (233.679,288.999)->(249.262,295.287).
    # TS pinches out at x=394.557; base slopes (125,288.558)->(475,289.978).
    ts  = [(125.0, 348.294), (274.714, 333.179), (360.008, 318.063),
           (372.244, 318.063), (394.557, 308.346), (125.0, 302.611)]
    pf4 = [(125.0, 302.611), (394.557, 308.346), (475.0, 309.0),
           (475.0, 306.164), (125.0, 299.722)]
    pgs = [(125.0, 299.722), (475.0, 306.164), (475.0, 295.748),
           (249.262, 295.287), (125.0, 295.033)]
    pgc = [(125.0, 295.033), (249.262, 295.287), (233.679, 288.999),
           (125.0, 288.558)]
    kca = [(249.262, 295.287), (475.0, 295.748), (475.0, 289.978),
           (233.679, 288.999)]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': i}
                      for i, p in enumerate([ts, pf4, pgs, pgc, kca])]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['gamma_water'] = 9.81
    # vendor piezo line 5 (assigned to Pf4/Pgs/Pgc/Kca; the controlling band)
    sd['piezo_line'] = [(124.28, 319.503), (394.557, 308.346), (475.0, 309.0)]
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [{'Xo': 327.5, 'Yo': 394.0, 'Depth': 270.0, 'R': 124.0}]
    return sd




def vp033():
    """Slide #33 / El-Ramly, Morgenstern & Cruden (2003): the Syncrude
    tailings dike (simplified probabilistic case). Cohesionless section over a
    presheared disturbed clay-shale (Kca, phi 7.5 +- 2.1); the critical
    surface is COMPOSITE - Slide's drawn circle (center (327.5, 394), R 124)
    is tangent to el 270, ~19 m below the model base (~289), so it truncates at
    the base and runs flat inside the Kca band. Slide assigns three
    piezometric lines per-material; xslope's single line follows the lower (WT5)
    line everywhere - bracketing both lines everywhere moves FS only 1-3%.

    Geometry, material zonation and unit weights (TS gamma 20; Pf4/Pgs/Pgc/Kca
    gamma 17) are taken from the RS2 vendor .fez (`slope stability #025.fez`):
    the 15-vertex external boundary, the four internal material interfaces, and
    the DIAGONAL Pgc/Kca wedge cut (233.679, 288.999)->(249.262, 295.287) - a
    small left-hand Pgc wedge with the large Kca zone to its right. The vendor
    file gives Clayey till (Pgc) phi = 7.5 (identical to Kca), not the earlier
    'assumed = Pgs' phi = 34; corrected here. The same vendor model specifies the
    elastic constants (nu = 0.4, E = 50 000 kPa on every zone), which now
    transcribe verbatim through vendor_tcut.VENDOR_E_NU rather than being filled
    in by soil type; see the note beside that entry for why the vendor-first pass
    originally missed this file. Targets (composite, Bishop): Slide
    1.305 / El-Ramly 1.31. PF deliberately not locked: published Monte Carlo
    1.5-1.6e-3 rests on the paper's variance bookkeeping (spatial averaging),
    which a slope-scale sigma reproduces only qualitatively."""
    sd = _vp033_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp033.xlsx'))
    return 'vp033.xlsx'


def rs2_25_noncirc():
    """RS2-25 (RS2 Part I #25, the vp033 model): a non-circular Spencer search.

    The strength reduction on vp033 fails on a slide no circle can follow: an
    active scarp through the tailings sand, a flat run along the bottom of the
    clay-shale band and a passive exit through the till past the toe. RS2-25 is
    scored against XSLOPE's own non-circular limit equilibrium on the same
    model, and this file carries that search's starting surface. It is a
    separate file so that vp033 keeps Slide's circle as its one surface: the
    VP33 limit-equilibrium row and its figure read that file.

    The starting surface is nine points: a scarp from the crest slope down to
    the band at (289.07, 289.24), the band's base to (395.44, 289.66), and an
    exit to the ground past the toe; the two ends move along the ground
    (Movement 'Horiz'), the interior points freely. No circle, and no
    probabilistic spreads (VP33's sigma_phi), which a deterministic search
    does not read."""
    sd = _vp033_slope_data()
    for m in sd['materials']:
        m['sigma_phi'] = 0.0
        # the vendor model's elastic constants, as vp033 carries them through
        # vendor_tcut.VENDOR_E_NU (keyed by file name, so stated here)
        m['E'], m['nu'] = 50000.0, 0.4
    seed = [(249.346, 336.263), (269.45, 312.465), (289.07, 289.24),
            (315.663, 289.345), (342.255, 289.45), (368.848, 289.555),
            (395.44, 289.66), (414.53, 299.16), (434.739, 309.217)]
    sd['circular'] = False
    sd['circles'] = []
    sd['non_circ'] = [{'X': x, 'Y': y,
                       'Movement': 'Horiz' if k in (0, len(seed) - 1) else 'Free'}
                      for k, (x, y) in enumerate(seed)]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'rs2_25_noncirc.xlsx'))
    return 'rs2_25_noncirc.xlsx'


def vp034():
    """Slide #34 / Wolff & Harr (1987): Clarence Cannon Dam (MO) on the
    W&H noncircular surface - 45 deg through the Phase II shell, horizontal
    along the Phase I fill base (el 516), exit at the waterline on the
    downstream face. Polygon-zone geometry (the vertical chimney drain is a
    rectangular inclusion the profile-line stack can't represent). Geometry
    from Figure 34.2's vertex dots (axis-calibrated); Slide's model reads a
    few feet off the W&H figure labels (crest ~659 vs 654, WT ~557 vs 550)
    and is the authority here since the FS targets are Slide's. gamma=150 is
    Slide's tuned value. Targets: Slide Spencer 2.383 / GLE 2.333; W&H 2.36
    (force equilibrium). Deterministic lock only: W&H's probability inputs
    put sigma_phi > phi for Phase I (COV 124%), outside TSPM's domain - see
    the docs section for the hand comparison."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)   # polygon-mode base
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, phi, gam, sc, sp in [
            ('Phase II fill', 2901.6, 14.8, 150.0, 1079.8, 9.44),
            ('Sand drain', 0.0, 30.0, 120.0, 0.0, 0.0),
            ('Phase I fill', 2230.0, 6.34, 150.0, 1150.0, 7.87),
            ('Foundation sand', 0.0, 30.0, 120.0, 0.0, 0.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gam, gamma_sat=gam,
                 option='mc', u='piezo', sigma_c=sc, sigma_phi=sp)
        sd['materials'].append(m)
    shell = [(-365.0, 610.6), (-160.3, 659.0), (-122.7, 659.0), (22.8, 611.0),
             (194.4, 578.0), (267.6, 578.0), (362.5, 552.8), (594.0, 552.8),
             (594.0, 548.2), (-133.0, 548.2), (-133.0, 646.5), (-140.2, 646.5),
             (-140.2, 548.2), (-365.0, 548.2)]
    drain = [(-140.2, 548.2), (-133.0, 548.2), (-133.0, 646.5), (-140.2, 646.5)]
    sand_top = [(-365.0, 515.0), (-315.0, 515.0), (-183.0, 460.0),
                (-104.8, 460.0), (-6.0, 515.0), (594.0, 515.0)]
    phase1 = [(-365.0, 548.2), (594.0, 548.2)] + list(reversed(sand_top))
    # sand floor at 455, not the rock contact 460: the cutoff trench bottoms
    # at 460, and a zero-thickness zone makes an invalid polygon
    sand = sand_top + [(594.0, 455.0), (-365.0, 455.0)]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': i}
                      for i, p in enumerate([shell, drain, phase1, sand])]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-365.0, 557.0), (594.0, 557.0)]
    sd['circular'] = False
    sd['circles'] = []
    sd['non_circ'] = [
        {'X': -160.3, 'Y': 659.0, 'Movement': 'Free'},
        {'X': -48.0, 'Y': 547.0, 'Movement': 'Free'},
        {'X': -6.0, 'Y': 515.9, 'Movement': 'Free'},
        {'X': 286.1, 'Y': 515.9, 'Movement': 'Free'},
        {'X': 343.3, 'Y': 557.9, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp034.xlsx'))
    return 'vp034.xlsx'


def vp035():
    """Slide #35 / Hassan & Wolff (1999): Cannon Dam, end-of-construction -
    the minimum-beta benchmark (the surface of minimum reliability index is
    NOT the minimum-FS surface). Geometry from Figure 35.1 (tick/scale-bar
    calibrated pixel trace; the photocopy is ~7% anisotropic, so the
    horizontal scale is anchored to the labeled 3H:1V faces; elevations are
    the printed round-foot labels in meters). Materials from Table 35.1; dry.
    H&W's Fig-7 surfaces are search products (unresolvable thumbnails), so
    the RECIPE is reproduced, not the trace: Bishop critical search at means
    (their surface A: xslope 2.529 vs Slide 2.551 / H&W 2.753) and a direct
    min-beta scan (their surface B; the scan's winner is circles[0], tangent
    el 158: beta_ln 3.353 uncorrelated, 3.50 with the c-phi correlations
    applied as post-hoc TSPM cross-terms, vs Slide 4.351 / H&W 3.987).
    Polygon-zone geometry (vertical filter strip + spoil wedge)."""
    from shapely.geometry import Polygon as _P
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    def mat(name, c, phi, gamma, sc=0.0, sphi=0.0):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='none', sigma_c=sc, sigma_phi=sphi,
                 sigma_gamma=0.0)
        return m
    sd['materials'] = [
        mat('Phase II clay fill', 143.64, 15.0, 22.0, sc=79.0, sphi=9.0),
        mat('Sand filter', 0.0, 35.0, 22.0),
        mat('Spoil fill', 5.0, 35.0, 25.0),
        mat('Phase I clay fill', 117.79, 8.5, 22.0, sc=58.89, sphi=8.5),
        mat('Foundation sand', 5.0, 18.0, 20.0),
        mat('Limestone', 1000.0, 45.0, 23.0),
    ]
    # Explicit material-zone polygons (the 'polygon' sheet path): the vertical
    # filter strip and the spoil wedge against the buried face don't fit the
    # layer-stack profile representation. Shared boundaries reuse identical
    # literal vertices.
    yg, yi, yl, yb = 156.97, 166.12, 140.21, 121.92
    XL, XR = 40.0, 477.5
    B = (82.0, yg); C = (109.45, yi); D = (146.02, 178.31); E = (208.0, 184.10)
    F = (261.4, 199.34); G = (269.4, 199.34); H = (308.7, 186.23)
    I = (364.3, 176.17); J = (402.4, 169.16); K = (410.0, yi); L = (432.88, yg)
    M = (XR, 167.40); N = (XR, yg)
    P1 = (263.9, yi); P2 = (264.4, 199.0); P3 = (268.6, 199.0); P4 = (269.1, yi)
    T1 = (220.5, yg); T2 = (254.0, yl); T3 = (282.0, yl); T4 = (307.7, yg)
    sd['profile_lines'] = []
    sd['polygons'] = [
        # Phase II clay: everything above el 166.12 (the interface line spans
        # face-to-face in Fig 35.1, so Phase I owns the toe wedges below it),
        # with the filter notch cut out of the bottom
        {'mat_id': 0, 'polygon': _P([C, D, E, F, G, H, I, J, K,
                                     P4, P3, P2, P1])},
        # Sand filter strip under the crest
        {'mat_id': 1, 'polygon': _P([P1, P4, P3, P2])},
        # Spoil fill wedge downstream of the buried face
        {'mat_id': 2, 'polygon': _P([J, M, N, L, K])},
        # Phase I clay: 156.97..166.12 band + excavated trench
        {'mat_id': 3, 'polygon': _P([C, K, L, T4, T3, T2, T1, B])},
        # Foundation sand, two wedges either side of the trench
        {'mat_id': 4, 'polygon': _P([(XL, yg), T1, T2, (XL, yl)])},
        {'mat_id': 4, 'polygon': _P([T3, (XR, yl), N, T4])},
        # Limestone (properties immaterial per the manual note)
        {'mat_id': 5, 'polygon': _P([(XL, yl), (XR, yl), (XR, yb), (XL, yb)])},
    ]
    sd['max_depth'] = None
    sd['gamma_water'] = 9.81
    sd['piezo_line'] = []
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    # circles[0] = the minimum-beta circle from the downstream scan (entry on
    # the crest at x=250, exit on the fill bench at x=395, tangent el 158.0):
    # xslope's analog of H&W's surface B, for the fixed-surface reliability tag
    sd['circles'] = [{'Xo': 340.248, 'Yo': 283.967, 'Depth': 158.0, 'R': 125.967}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp035.xlsx'))
    return 'vp035.xlsx'


def vp036():
    """Slide #36: Li & Lumb (1987) / Hassan & Wolff (1999) reliability
    benchmark: c'=18+-3.6, phi'=30+-3, gamma=18+-0.9, ru=0.2 (+-0.02, not
    perturbed by xslope's Taylor-series reliability - its contribution to
    sigma_F is small). Bishop deterministic FS 1.334 (H&W) / 1.340 (Slide);
    beta_lognormal on the deterministic surface 2.336 (H&W) / 2.482 (Slide)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Li & Lumb soil', c=18.0, phi=30.0, gamma=18.0, option='mc',
             u='ru', ru=0.2, sigma_c=3.6, sigma_phi=3.0, sigma_gamma=0.9)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 5.0), (5.0, 5.0), (15.0, 15.0), (20.0, 15.0)]},
    ]
    sd['max_depth'] = 0.0
    # A toe circle: it daylights at the toe (5, 5) exactly and enters the crest
    # at x = 19.1.  The textbook placement (Xo halfway between toe and crest,
    # Yo = toe + 2H, so Xo=10, Yo=25) cannot be used here -- this section is only
    # as wide as the slope itself, with no flat ground beyond the toe or the
    # crest, so a circle centered mid-slope runs out through the vertical edges
    # of the section instead of daylighting on the ground.  Xo is pulled back
    # over the toe until both ends exit on the ground surface.
    sd['circles'] = [{'Xo': 5.0, 'Yo': 20.0, 'Depth': 5.0, 'R': 15.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp036.xlsx'))
    return 'vp036.xlsx'


def vp037():
    """Slide #37 / XSTABL v5 reference manual (Sharma 1996) sec. 3.8
    "Reinforcement Example", Fig. 3.15 (printed p.57), after Koerner (1991):
    a 12 m high, 45 deg cohesionless slope under a 40 kPa crest surcharge.
    Material properties are printed verbatim on XSTABL's Fig. 3.15 (which the
    Slide2 manual does NOT reproduce): phi=36 deg, gamma=20 kN/m3, c=0. Geometry
    is read from Slide's coordinate-labeled Fig. 37.1: ground surface
    (0,5)-(5,5)-(17,17)-(40,17) with the domain base at y=0, so the slope is the
    12 m, 45 deg face from the toe (5,5) to the crest edge (17,17). The 40 kPa
    surcharge sits on the crest from the edge (17,17) to (30,17) (XSTABL's
    13 m-wide crest load; the exact right extent is immaterial - every candidate
    surface exits at x<=25, inside the loaded zone).

    This file is the base (UNREINFORCED) slope. Evaluated on Slide's printed
    critical circle (center -11.410, 35.264, R 34.426; Fig. 37.3), Bishop = 0.764
    reproduces Slide's printed 0.764 exactly (XSTABL Fcrit 0.734); a toe-focus,
    2 m-minimum-depth search lands on that same circle unaided. The required
    support-force back-analysis (part a) and the reinforced-zone length (part b)
    are documented, not baked, in the VP37 section - see there for why the
    concentrated-force required-load does not reproduce exactly."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Sand', c=0.0, phi=36.0, gamma=20.0, gamma_sat=20.0,
             option='mc', u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 5.0), (5.0, 5.0), (17.0, 17.0), (40.0, 17.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['piezo_line'] = []
    sd['dloads'] = [[{'X': 17.0, 'Y': 17.0, 'Normal': 40.0},
                     {'X': 30.0, 'Y': 17.0, 'Normal': 40.0}]]
    sd['circular'] = True
    sd['non_circ'] = []
    # Slide's printed critical circle (Fig. 37.3): toe exit (5,5), crest entry
    # (17.773, 17), Bishop FS 0.764.
    sd['circles'] = [{'Xo': -11.410, 'Yo': 35.264, 'Depth': 35.264 - 34.426,
                      'R': 34.426}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp037.xlsx'))
    return 'vp037.xlsx'


def _vp039_slope_data(fill, clay, tcrack_water, circle, t_geo):
    """Slide #39 / Tandjiria (2002) problem 1 shared geometry: half-embankment
    (centerline x=0) on soft clay, tension crack to el 7, geosynthetic at the
    base (el 3, x 0-20, active, parallel to reinforcement)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, (c, phi, g) in (('Fill', fill), ('Soft Clay', clay)):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=g, gamma_sat=g, option='mc',
                 u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 9.0), (10.0, 9.0), (20.0, 3.0), (30.0, 3.0)]},
        {'mat_id': 1, 'coords': [(0.0, 3.0), (30.0, 3.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['tcrack_depth'] = 2.0
    sd['tcrack_water'] = tcrack_water
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    sd['circles'] = [dict(circle)]
    if t_geo:
        lines = [{'x1': 0.0, 'y1': 3.0, 'x2': 20.0, 'y2': 3.0,
                  't_max': t_geo, 't_res': float('nan'), 'lp1': 0.0, 'lp2': 0.0,
                  'E': float('nan'), 'area': float('nan'),
                  'label': 'geosynthetic', 'type': 'geosynthetic',
                  'dir': 'axial', 'appl': 'active',
                  'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0}]
        sd['reinforcement_lines'] = lines
        sd['reinforce_lines'] = lines
    return sd

_VP39_CLAY_CIRCLE = {'Xo': 14.967, 'Yo': 12.276, 'Depth': 0.0, 'R': 12.276}
_VP39_SAND_CIRCLE = {'Xo': 15.080, 'Yo': 9.339, 'Depth': 0.0, 'R': 9.339}


def vp039a():
    """Slide #39 / Tandjiria (2002) clay-fill case, unreinforced: c=20 phi=0
    gamma=19.4 (fill and foundation), water-filled tension crack to el 7.
    xslope's critical circle stored; Spencer 0.968 vs Slide 0.975 /
    Tandjiria 0.981."""
    sd = _vp039_slope_data((20.0, 0.0, 19.4), (20.0, 0.0, 19.4), 2.0,
                           _VP39_CLAY_CIRCLE, 0.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp039a.xlsx'))
    return 'vp039a.xlsx'


def vp039b():
    """Slide #39 clay-fill case with Slide's published required force
    T=169 kN/m on the unreinforced critical circle: Spencer 1.332 vs the
    1.35 target (xslope's own required T is 175 vs Slide 169 /
    Tandjiria 170)."""
    sd = _vp039_slope_data((20.0, 0.0, 19.4), (20.0, 0.0, 19.4), 2.0,
                           _VP39_CLAY_CIRCLE, 169.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp039b.xlsx'))
    return 'vp039b.xlsx'


def vp039c():
    """Slide #39 sand-fill case, unreinforced: fill c=0 phi=37 gamma=17 on
    soft clay c=20 gamma=20, dry tension crack. Spencer 1.200 vs Slide
    1.209 / Tandjiria 1.219."""
    sd = _vp039_slope_data((0.0, 37.0, 17.0), (20.0, 0.0, 20.0), 0.0,
                           _VP39_SAND_CIRCLE, 0.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp039c.xlsx'))
    return 'vp039c.xlsx'


def vp039d():
    """Slide #39 sand-fill case with Slide's T=44 kN/m: Spencer 1.343 vs the
    1.35 target (xslope's required T is 46 vs Slide 44 / Tandjiria 45)."""
    sd = _vp039_slope_data((0.0, 37.0, 17.0), (20.0, 0.0, 20.0), 0.0,
                           _VP39_SAND_CIRCLE, 44.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp039d.xlsx'))
    return 'vp039d.xlsx'


def vp050():
    """Slide #50 (SNAILZ reference manual): nail-reinforced wall, 14
    horizontal rows with per-row length/capacity/bond strength, evaluated on
    the printed deep wedge (-15.813,0)-(0,-5)-(41.722,25). Slide Janbu
    corrected 1.417; SNAILZ 1.46. Plate strength equals tensile strength, so
    the wall end is fully anchored (lp1=0); the embedded end tapers at the
    bond strength (lp2 = T/bond). Active application, imperial units."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    m = dict(base); m.update(name='Layer 1', c=0.0, phi=32.0, gamma=125.0, option='mc', u='none')
    sd['materials'].append(m)
    m = dict(base); m.update(name='Layer 2', c=500.0, phi=35.0, gamma=128.0, option='mc', u='none')
    sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-25.0, 0.0), (0.0, 0.0), (14.0, 25.0), (100.0, 25.0)]},
        {'mat_id': 1, 'coords': [(-25.0, -5.0), (100.0, -5.0)]},
    ]
    sd['max_depth'] = -10.0
    sd['gamma_water'] = 62.4
    sd['circular'] = False
    sd['circles'] = []
    sd['non_circ'] = [
        {'X': -15.813, 'Y': 0.0, 'Movement': 'Free'},
        {'X': 0.0, 'Y': -5.0, 'Movement': 'Horiz'},
        {'X': 41.722, 'Y': 25.0, 'Movement': 'Free'},
    ]
    # rows 1..13 at 1.8 ft below the previous (row 1 = 1.8 below the crest),
    # row 14 a further 1.6 ft down (at the toe level).
    row_y = [25.0 - 1.8 * k for k in range(1, 14)] + [0.0]
    lengths = {1: 4, 3: 4, 5: 4, 7: 4, 9: 4, 11: 4, 12: 20, 13: 20, 14: 20,
               8: 19, 6: 21, 4: 23, 2: 25, 10: 19}
    tmax = {r: (2212.0 if r >= 12 else 1103.0) for r in range(1, 15)}
    bond = {1: 1206.37, 3: 1206.37, 5: 1206.37, 7: 1206.37, 9: 1206.37, 11: 1206.37,
            12: 1206.37, 13: 1206.37, 14: 1206.37, 8: 965.096, 6: 732.822,
            4: 482.548, 2: 241.274, 10: 1206.31}
    lines = []
    for r in range(1, 15):
        y = row_y[r - 1]
        x_face = 14.0 * y / 25.0
        lines.append({
            'x1': x_face, 'y1': y, 'x2': x_face + lengths[r], 'y2': y,
            't_max': tmax[r], 't_res': float('nan'),
            'lp1': 0.0,                              # plate = tensile -> anchored
            'lp2': tmax[r] / bond[r],
            'E': float('nan'), 'area': float('nan'), 'label': f'Row {r}',
            # Slide's soil-nail default orientation is tangent-to-surface and
            # SNAILZ factors the nail force by FS; tangent+passive reproduces
            # the published values (janbu 1.448 vs SNAILZ 1.46 / Slide 1.417).
            # axial+active gives 1.675 - orientation/application dominate here.
            'type': 'nail', 'dir': 'tangent', 'appl': 'passive',
            'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0,
        })
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp050.xlsx'))
    return 'vp050.xlsx'


def vp086():
    """Slide #86: Duncan & Wright (2005) Fig. 7.28 / STABGM reinforced fill
    on a strong rock foundation: 5 geogrids (800 lb/ft, 20 ft long, every
    4 ft). Slide2 circular: Bishop 1.629, Spencer 1.620, GLE 1.622;
    D&W reference 1.61."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='fill', c=0.0, phi=37.0, gamma=130.0, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (30.0, 24.0), (75.0, 24.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circles'] = [{'Xo': 20.0, 'Yo': 35.0, 'Depth': 2.0, 'R': 33.0}]
    lines = []
    for y in (4.0, 8.0, 12.0, 16.0, 20.0):
        xf = 1.25 * y
        lines.append({
            'x1': xf, 'y1': y, 'x2': xf + 20.0, 'y2': y,
            't_max': 800.0, 't_res': float('nan'), 'lp1': 0.0, 'lp2': 0.0,
            'E': float('nan'), 'area': float('nan'), 'label': f'geogrid y={y:g}',
            'type': 'geosynthetic', 'dir': 'axial', 'appl': 'active',
            'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0,
        })
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp086.xlsx'))
    return 'vp086.xlsx'


def _loukidis_slope_data(k, ru):
    """Loukidis et al. (2003) ex. 1 (Slide #62): 3:1 homogeneous clay slope,
    c'=25, phi'=30, gamma=20, analyzed at the critical seismic coefficient
    (FS should equal 1.0)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Clay', c=25.0, phi=30.0, gamma=20.0, option='mc',
             u=('ru' if ru else 'none'), ru=ru)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-50.0, 0.0), (0.0, 0.0), (75.0, 25.0), (150.0, 25.0)]},
    ]
    sd['max_depth'] = -25.0
    sd['k_seismic'] = k
    sd['circles'] = [{'Xo': 30.0, 'Yo': 45.0, 'Depth': 0.0, 'R': 45.0}]
    return sd


def vp062a():
    """Slide #62 dry case, kc=0.432. Slide circular: Spencer 1.001,
    Bishop 0.991; Loukidis log-spiral Spencer 1.000."""
    sd = _loukidis_slope_data(0.432, 0.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp062a.xlsx'))
    return 'vp062a.xlsx'


def vp062b():
    """Slide #62 ru=0.5 case, kc=0.132. Slide circular: Spencer 1.001,
    Bishop 0.987; Loukidis 1.000."""
    sd = _loukidis_slope_data(0.132, 0.5)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp062b.xlsx'))
    return 'vp062b.xlsx'


def vp096():
    """Slide #96 / USACE EM 1110-2-1902 (2003) Appendix G example: 3:1 then
    2.5:1 embankment face, max pool el. 103 drawn down to 24, specified
    circle (169.5, 210, R=210). Material: c'=0, phi'=30, gamma=135 pcf with
    the Kc=1 envelope d=1379 psf, psi=18.2 deg (Figure G-5). Duncan-Wright-
    Wong 3-stage: Slide 1.443, USACE reference 1.44. (Slide's #95 runs the
    same model with the older Corps 2-stage method: 1.347.)"""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='embankment', c=0.0, phi=30.0, gamma=135.0, option='mc',
             u='piezo', d=1379.0, psi=18.2)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (222.0, 74.0), (312.0, 110.0), (380.0, 110.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circles'] = [{'Xo': 169.5, 'Yo': 210.0, 'Depth': 0.0, 'R': 210.0}]
    sd['piezo_line'] = [(0.0, 103.0), (380.0, 103.0)]
    sd['piezo_line2'] = [(0.0, 24.0), (380.0, 24.0)]
    gw = 62.4
    # ponded water on the submerged face, stage 1 (pool 103) and stage 2 (24)
    sd['dloads'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 103.0},
        {'X': 222.0, 'Y': 74.0, 'Normal': gw * 29.0},
        {'X': 294.5, 'Y': 103.0, 'Normal': 0.0},
    ]]
    sd['dloads2'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 24.0},
        {'X': 72.0, 'Y': 24.0, 'Normal': 0.0},
    ]]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp096.xlsx'))
    return 'vp096.xlsx'


def vp051():
    """Slide #51 / GS 2.31: Zhu, Lee & Jiang (2003) four-layer slope, wet,
    k=0.1, 5 m dry tension crack, specified circle (18.058, 66.744, R=86)
    read from the printed info box (fig 51.2). Layer-4 properties from the
    GeoStudio manual (Table 85). The phreatic line is the one element read
    from the figure trace (anchored at (0,0)-(10,5) on the face, flat ~15.5
    at the right); a +/-1 m sensitivity bracket moved Bishop by <0.01, and
    Bishop/Spencer/Janbu all match the two published programs' agreeing
    values. Slide/Zhu: OMS 1.145/1.066, Bishop 1.278/1.278, Janbu simp
    1.112/1.112, Corps#2 1.422/1.377, Lowe 1.288/1.290, Spencer 1.293/1.293,
    GLE 1.304/1.303; SLOPE/W: 1.284/1.115/1.368/1.283/1.299/1.310."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Layer 1 (top)', 20.0, 32.0, 18.2), ('Layer 2', 25.0, 30.0, 18.0),
             ('Layer 3', 40.0, 18.0, 18.5), ('Layer 4 (bottom)', 40.0, 28.0, 18.8)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='piezo')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-40.0, 0.0), (0.0, 0.0), (10.0, 5.0), (40.0, 20.0), (60.0, 30.0), (100.0, 30.0)]},
        {'mat_id': 1, 'coords': [(-40.0, 0.0), (0.0, 0.0), (10.0, 5.0), (40.0, 20.0), (100.0, 20.0)]},
        {'mat_id': 2, 'coords': [(-40.0, 0.0), (0.0, 0.0), (10.0, 5.0), (100.0, 5.0)]},
        {'mat_id': 3, 'coords': [(-40.0, -15.0), (100.0, -6.0)]},
    ]
    sd['max_depth'] = -30.0
    sd['k_seismic'] = 0.1
    sd['tcrack_depth'] = 5.0
    # Calibrated against the two agreeing published values (Bishop 1.278 in
    # BOTH Slide and Zhu; Spencer 1.293): this trace reproduces both exactly.
    sd['piezo_line'] = [(-40.0, 0.0), (0.0, 0.0), (10.0, 5.0), (20.0, 7.5), (30.0, 9.8),
                        (40.0, 11.8), (55.0, 13.5), (70.0, 14.5), (100.0, 14.5)]
    sd['circles'] = [{'Xo': 18.058, 'Yo': 66.744, 'Depth': 66.744 - 86.0, 'R': 86.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp051.xlsx'))
    return 'vp051.xlsx'


def vp097():
    """Slide #97: Pilarcitos Dam (Duncan, Wright & Wong 1990). Homogeneous
    earthfill, gamma=135 pcf, c'=0, phi'=45; R-envelope cR=60 psf, phiR=23.
    Kc=1 envelope via D&W (2014) eqs 9.6-9.7: d = cR cos(phiR) cos(phi') /
    (1-sin(phiR)) = 64.1 psf, psi = 24.4 deg (the same equations reproduce
    the USACE App G values 1379/18.2 exactly). Drawdown 72 -> 37 ft.
    DWW 3-stage 1.05; Slide 3-stage 1.043 (Corps 2-stage 0.823/0.82)."""
    import math
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    cR, phiR, phi = 60.0, 23.0, 45.0
    d = cR * math.cos(math.radians(phiR)) * math.cos(math.radians(phi)) / (1 - math.sin(math.radians(phiR)))
    psi = math.degrees(math.atan(math.sin(math.radians(phiR)) * math.cos(math.radians(phi)) / (1 - math.sin(math.radians(phiR)))))
    m.update(name='Pilarcitos fill', c=0.0, phi=45.0, gamma=135.0, option='mc',
             u='piezo', d=round(d, 1), psi=round(psi, 1))
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (145.0, 58.0), (205.0, 78.0), (240.0, 78.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circles'] = [{'Xo': 90.0, 'Yo': 95.0, 'Depth': 20.0, 'R': 75.0}]
    sd['piezo_line'] = [(0.0, 72.0), (240.0, 72.0)]
    sd['piezo_line2'] = [(0.0, 37.0), (240.0, 37.0)]
    gw = 62.4
    sd['dloads'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 72.0},
        {'X': 145.0, 'Y': 58.0, 'Normal': gw * 14.0},
        {'X': 187.0, 'Y': 72.0, 'Normal': 0.0},
    ]]
    sd['dloads2'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 37.0},
        {'X': 92.5, 'Y': 37.0, 'Normal': 0.0},
    ]]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp097.xlsx'))
    return 'vp097.xlsx'


def _morgenstern_slope_data():
    """Morgenstern (1963) drawdown chart slope (Slide #100/#101): 3:1 face
    100 ft high, gamma=124.8 pcf, c'=312 psf, phi'=30. The B-bar=1 drawdown
    pore-pressure field maps exactly onto a piezometric line: after drawdown
    by L, u = gamma_w * (head below min(ground, initial pool - L))."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Morgenstern soil', c=312.0, phi=30.0, gamma=124.8,
             option='mc', u='piezo')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (300.0, 100.0), (373.0, 100.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circles'] = [{'Xo': 120.0, 'Yo': 130.0, 'Depth': 20.0, 'R': 110.0}]
    return sd


def vp100():
    """Slide #100: complete drawdown (100 -> 0), B-bar = 1: the residual pore
    pressure is hydrostatic below the slope surface, i.e. piezo = ground, no
    external pond. Slide B-bar method 1.212; Morgenstern chart 1.20."""
    sd = _morgenstern_slope_data()
    sd['piezo_line'] = [(0.0, 0.0), (300.0, 100.0), (373.0, 100.0)]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp100.xlsx'))
    return 'vp100.xlsx'


def vp101():
    """Slide #101: partial drawdown (100 -> 50), B-bar = 1: piezo follows the
    ground where the face is above the pool and stays at 50 below it, with
    the remaining pond loading the submerged face. Slide 1.417;
    Morgenstern chart 1.41."""
    sd = _morgenstern_slope_data()
    sd['piezo_line'] = [(0.0, 50.0), (150.0, 50.0), (300.0, 100.0), (373.0, 100.0)]
    gw = 62.4
    sd['dloads'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 50.0},
        {'X': 150.0, 'Y': 50.0, 'Normal': 0.0},
    ]]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp101.xlsx'))
    return 'vp101.xlsx'


def _arc_through(p1, p2, p3, n_seg):
    """Vertices of the circular arc from p1 through p2 to p3, in n_seg chords
    of equal angle (p1 and p3 exact, interior vertices rounded to 1e-4)."""
    (x1, y1), (x2, y2), (x3, y3) = p1, p2, p3
    d = 2.0 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    s1, s2, s3 = x1 * x1 + y1 * y1, x2 * x2 + y2 * y2, x3 * x3 + y3 * y3
    xc = (s1 * (y2 - y3) + s2 * (y3 - y1) + s3 * (y1 - y2)) / d
    yc = (s1 * (x3 - x2) + s2 * (x1 - x3) + s3 * (x2 - x1)) / d
    r = math.hypot(x1 - xc, y1 - yc)
    a1 = math.atan2(y1 - yc, x1 - xc)
    a3 = math.atan2(y3 - yc, x3 - xc)
    pts = [tuple(p1)]
    for i in range(1, n_seg):
        a = a1 + (a3 - a1) * i / n_seg
        pts.append((round(xc + r * math.cos(a), 4), round(yc + r * math.sin(a), 4)))
    pts.append(tuple(p3))
    return pts


def _zhu_lee_slope_data(wet):
    """Zhu & Lee (2002) heterogeneous slope (Slide #52, SLOPE/W §2.32):
    benched 4-layer profile, layers daylighting at (6,3) and (18,9).

    Both vendors cut a dry tension crack 1.015 m deep at the crest: Slide's
    Fig. 52.4 ends the surface-3 circle at (41.663, 13.985) under the 15.0
    crest, and SLOPE/W's .gsz draws the crack line at y = 13.985 with no water
    in it. Built as tcrack_depth = 1.015, tcrack_water = 0.

    Wet case: the manual's Table 52.2 water table, (-20,0), (0,0), (6,3), an
    arc through (10.568,5.284), (25.314,9.002) and (39.149,10.269), then
    (50,10.269). The arc is the circle through those three points (center
    (40.741, -83.285), R 93.567; SLOPE/W's .gsz draws it as 20 chords of the
    same circle), built here as 40 equal-angle chords, within 1 mm of the arc.
    (6,3) and (10.568,5.284) both lie on the 2H:1V face, so the line follows
    the ground down to the toe."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Layer 1 (top)', 20.0, 18.0, 18.8), ('Layer 2', 40.0, 22.0, 18.5),
             ('Layer 3', 25.0, 26.0, 18.4), ('Layer 4 (bottom)', 10.0, 12.0, 18.0)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc',
                 u=('piezo' if wet else 'none'))
        sd['materials'].append(m)
    ground = [(-20.0, 0.0), (0.0, 0.0), (6.0, 3.0), (18.0, 9.0), (30.0, 15.0), (50.0, 15.0)]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': ground},
        {'mat_id': 1, 'coords': [(-20.0, 0.0), (0.0, 0.0), (6.0, 3.0), (18.0, 9.0), (50.0, 9.0)]},
        {'mat_id': 2, 'coords': [(-20.0, 0.0), (0.0, 0.0), (6.0, 3.0), (50.0, 3.0)]},
        {'mat_id': 3, 'coords': [(-20.0, -6.0), (50.0, -6.0)]},
    ]
    sd['max_depth'] = -9.0
    sd['tcrack_depth'] = 1.015
    sd['tcrack_water'] = 0.0
    if wet:
        arc = _arc_through((10.568, 5.284), (25.314, 9.002), (39.149, 10.269), 40)
        sd['piezo_line'] = [(-20.0, 0.0), (0.0, 0.0), (6.0, 3.0)] + arc + [(50.0, 10.269)]
    sd['circles'] = [{'Xo': 20.0, 'Yo': 25.0, 'Depth': -5.0, 'R': 30.0}]
    return sd


def vp052a():
    """Slide #52, dry. Unconstrained circular search lands in the deep
    (surface 3) family: Slide grid search Spencer 1.804 / Zhu 1.836 on his
    specified deep circle (the manual's own Bishop shows a 1.804-vs-1.429
    Slide-Zhu spread here, so the family band is wide)."""
    sd = _zhu_lee_slope_data(False)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp052a.xlsx'))
    return 'vp052a.xlsx'


def vp052b():
    """Slide #52, wet (Table 52.2 water table). Deep family: Slide Spencer
    1.189 / Zhu 1.211."""
    sd = _zhu_lee_slope_data(True)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp052b.xlsx'))
    return 'vp052b.xlsx'


def _sheahan_nail(x_head, y_head, into_x_sign, length, decl_deg, t_max, tend_head,
                  bond, spacing, label, constant=False):
    """One Sheahan-style soil nail: head on the wall face, embedded end
    declined into the ground. constant=True models Sheahan's constant-tension
    assumption (thin Clouterre tubes); otherwise the FHWA-style envelope:
    head capacity = plate strength, tapering at the bond strength."""
    import math
    a = math.radians(decl_deg)
    x2 = x_head + into_x_sign * length * math.cos(a)
    y2 = y_head - length * math.sin(a)
    if constant:
        lp1 = lp2 = 0.0
        tend1 = tend2 = 0.0
    else:
        lp1 = lp2 = t_max / bond   # physical anchorage length (per-nail values)
        tend1, tend2 = tend_head, 0.0
    # in-memory reinforcement dicts are per-unit-width (loader divides the
    # sheet's per-element capacities by Spacing; the writer multiplies back)
    t_max, tend1, tend2 = t_max / spacing, tend1 / spacing, tend2 / spacing
    return {
        'x1': x_head, 'y1': y_head, 'x2': x2, 'y2': y2,
        't_max': t_max, 't_res': float('nan'), 'lp1': lp1, 'lp2': lp2,
        'E': float('nan'), 'area': float('nan'), 'label': label,
        'type': 'nail', 'dir': 'axial', 'appl': 'passive',
        'tend1': tend1, 'tend2': tend2, 'spacing': spacing,
    }


def vp047():
    """Slide #47 / Sheahan & Ho (2003): Amherst test wall - 6 m vertical cut
    in undrained clay (cu=25, gamma=18.9), two nail rows (L=4.9 m at 20 deg,
    tensile 118 kN, plate 86 kN, bond 15 kN/m, spacing 1.5 m), 14.6 kN/m
    shotcrete line load at the wall crest. Critical planar surface through
    the toe: Slide Janbu 0.890 (simplified = corrected); Sheahan 0.887.
    Nails modeled axial/passive (Slide's nail default): xslope janbu 0.899 at
    the 44.5-deg critical plane; Sheahan's unfactored-tension assumption
    corresponds to appl='active' and gives 0.893."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Amherst Clay', c=25.0, phi=0.0, gamma=18.9, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-6.0, 0.0), (0.0, 0.0), (0.001, 6.0), (11.0, 6.0)]},
    ]
    sd['max_depth'] = -2.0
    sd['circular'] = False
    sd['circles'] = []
    sd['line_loads'] = [{'x': 0.3, 'y': 6.0, 'P': 14.6, 'angle': -90.0,
                         'label': 'shotcrete'}]
    sd['reinforcement_lines'] = [
        _sheahan_nail(0.001, 5.0, +1, 4.9, 20.0, 118.0, 86.0, 15.0, 1.5, 'Nail row 1'),
        _sheahan_nail(0.001, 3.5, +1, 4.9, 20.0, 118.0, 86.0, 15.0, 1.5, 'Nail row 2'),
    ]
    sd['reinforce_lines'] = sd['reinforcement_lines']
    # critical plane found by the angle sweep in verification (see docs row);
    # stored so the tag evaluates a deterministic surface
    # critical plane from the builder-side angle sweep: theta = 44.5 deg
    # (44-45 deg is the theoretical critical inclination for phi = 0)
    import math
    run6 = 6.0 / math.tan(math.radians(44.5))
    sd['non_circ'] = [
        {'X': -0.3, 'Y': 0.21, 'Movement': 'Free'},
        {'X': 0.0, 'Y': 0.0, 'Movement': 'Free'},
        {'X': run6, 'Y': 6.0, 'Movement': 'Free'},
        {'X': run6 + 0.3, 'Y': 6.21, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp047.xlsx'))
    return 'vp047.xlsx'


def vp048():
    """Slide #48 / Sheahan & Ho (2003): Clouterre Test Wall No. 1 - 7 m cut
    in Fontainebleau sand (c=3, phi=38, gamma=20), seven nail rows at 10 deg
    (lengths 6/8/7.5/8/8/8/6 m from Fig. 4a; constant 15 kN tension per
    Sheahan), 13.2 kN/m shotcrete line load. FS vs failure-plane angle
    (45-70 deg through the toe): Slide 1.123/1.043/0.989/0.945/0.922/0.923;
    Sheahan 1.176/1.070/0.989/0.929/0.893/0.887."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Fontainebleau Sand', c=3.0, phi=38.0, gamma=20.0, option='mc', u='none')
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 8.0), (12.0, 8.0), (12.001, 1.0), (20.0, 1.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circular'] = False
    sd['circles'] = []
    sd['line_loads'] = [{'x': 11.7, 'y': 8.0, 'P': 13.2, 'angle': -90.0,
                         'label': 'shotcrete'}]
    lengths = [6.0, 8.0, 7.5, 8.0, 8.0, 8.0, 6.0]
    rows = []
    for i, L in enumerate(lengths):
        y = 7.5 - i
        rows.append(_sheahan_nail(11.999, y, -1, L, 10.0, 15.0, 0.0, 7.5, 1.15,
                                  f'Nail row {i+1}', constant=True))
    sd['reinforcement_lines'] = rows
    sd['reinforce_lines'] = rows

    # 55-degree plane stored (the angle at which Slide and Sheahan agree)
    import math
    run = 7.0 / math.tan(math.radians(55.0))
    sd['non_circ'] = [
        {'X': 12.0 - run - 0.3, 'Y': 8.21, 'Movement': 'Free'},
        {'X': 12.0 - run, 'Y': 8.0, 'Movement': 'Free'},
        {'X': 12.0, 'Y': 1.0, 'Movement': 'Free'},
        {'X': 12.3, 'Y': 1.21, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp048.xlsx'))
    return 'vp048.xlsx'


def _baker1_slope_data():
    """Baker (2003) example problem 1 geometry: straight 43-degree face,
    H = 6 m. Baker states gamma = 18 for all his example problems; the Slide
    manual's property table prints 19.5, but both programs' results reconcile
    only with 18 (Spencer 1.518 vs Slide 1.536 at 18; 1.459 at 19.5)."""
    sd = load_slope_data(ACADS_1A)
    sd['materials'] = [sd['materials'][0]]
    sd['profile_lines'] = [{'mat_id': 0,
                            'coords': [(-6.0, 0.0), (0.0, 0.0), (6.43, 6.0), (20.0, 6.0)]}]
    sd['max_depth'] = -4.0
    sd['circles'] = [{'Xo': 3.0, 'Yo': 10.0, 'Depth': -1.0, 'R': 11.0}]
    sd['circular'] = True
    return sd


def vp049():
    """Slide #49 (SNAILZ reference manual): soldier-pile tieback wall, 2
    materials, evaluated on the given wedge (0,0)-(37,33.6)-(59.959,65.619)
    (kink pixel-fit; endpoints printed in Slide's info box). Two grouted
    tieback rows (heads (0,20)/(0,8), 25 deg, 8-ft spacing, plate=tensile so
    lp1=0, lp2=tensile/bond) and the soldier pile as a micro-pile: 5900 lb
    shear at 1-ft spacing, applied directly (H), standing at the wall face -
    x=0.5 keeps its crossing inside the first slice rather than exactly on
    the surface's left endpoint, where no slice owns it. Targets: Slide Janbu
    simplified 1.446 / corrected 1.479; SNAILZ 1.52. xslope 1.434 / 1.469."""
    import math
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, phi, gam in [('Layer 1', 600.0, 24.0, 120.0),
                              ('Layer 2', 300.0, 34.0, 130.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gam, gamma_sat=gam,
                 option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(33.0, 53.0), (60.0, 66.0), (70.0, 71.0),
                                 (178.0, 80.0), (195.0, 80.0)]},
        {'mat_id': 1, 'coords': [(-20.0, 0.0), (0.0, 0.0), (0.0, 30.0),
                                 (29.0, 51.0), (33.0, 53.0), (195.0, 26.0)]},
    ]
    sd['max_depth'] = -20.0
    sd['gamma_water'] = 62.4
    sd['circular'] = False
    sd['circles'] = []
    # last point extended past ground; Slide prints the endpoint
    # inside-pulled at (59.959, 65.619)
    sd['non_circ'] = [
        {'X': 0.0, 'Y': 0.0, 'Movement': 'Free'},
        {'X': 37.0, 'Y': 33.6, 'Movement': 'Free'},
        {'X': 61.0, 'Y': 67.069, 'Movement': 'Free'},
    ]
    c25, s25 = math.cos(math.radians(25)), math.sin(math.radians(25))
    lines = []
    for hy, L, tens in [(20.0, 35.0, 120344.9), (8.0, 33.0, 164217.3)]:
        lines.append({'x1': 0.0, 'y1': hy, 'x2': L * c25, 'y2': hy - L * s25,
                      't_max': tens / 8.0, 't_res': float('nan'), 'lp1': 0.0,
                      'lp2': tens / 13571.68, 'E': float('nan'),
                      'area': float('nan'), 'label': f'tieback y={hy:g}',
                      'type': 'tieback', 'dir': 'axial', 'appl': 'active',
                      'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0})
    sd['reinforcement_lines'] = lines
    sd['reinforce_lines'] = lines
    sd['pile_lines'] = [{
        'x1': 0.5, 'y1': 30.0, 'x2': 0.5, 'y2': -7.0,
        'H': 5900.0, 'theta_p': 0.0, 'D_pile': 0.5, 'S': 1.0,
        'E': None, 'I': None, 'area': None,
        'V_cap': None, 'M_cap': None, 'head_fixity': 'free',
        'appl': 'active', 'label': 'soldier pile'}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp049.xlsx'))
    return 'vp049.xlsx'


def vp044a():
    """Slide #44, power-curve case: tau = 1.107*(sigma')^0.86 (Baker's
    compacted Israeli clays, A=0.58, n=0.86, T=0), 43-deg face, H=6.
    Slide2: Janbu simplified 0.921, Spencer 0.960; Baker's non-linear
    solution 0.97 (sigma_max = 8.7 kPa)."""
    sd = _baker1_slope_data()
    sd['materials'][0].update(name='clay (power)', c=0.0, phi=0.0, gamma=18.0,
                              option='pow', pow_a=1.107, pow_b=0.86,
                              pow_c=0.0, pow_d=0.0, u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp044a.xlsx'))
    return 'vp044a.xlsx'


def vp044b():
    """Slide #44, Mohr-Coulomb case: the experimentally fitted M-C envelope
    c'=11.64, phi'=24.7 (Baker Table I, iteration 0). Slide2: Janbu
    simplified 1.469, Spencer 1.536; Baker 1.50 (sigma_max = 40.2 kPa)."""
    sd = _baker1_slope_data()
    sd['materials'][0].update(name='clay (MC)', c=11.64, phi=24.7, gamma=18.0,
                              option='mc', u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp044b.xlsx'))
    return 'vp044b.xlsx'


def vp044c():
    """Slide #44, local-linear-approximation case: Baker's converged LLA
    parameters c'=0.39, phi'=38.6 (Table I, iteration 6). Slide2: Janbu
    simplified 0.957, Spencer 0.981; Baker's converged Fs 0.97."""
    sd = _baker1_slope_data()
    sd['materials'][0].update(name='clay (LLA)', c=0.39, phi=38.6, gamma=18.0,
                              option='mc', u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp044c.xlsx'))
    return 'vp044c.xlsx'


def _lh_wall_slope_data(n_tiers=3, tier_h=3.0, offset=1.2, fill=(0.0, 34.0),
                        fnd=(10.0, 34.0), L=6.3, ta_of=None, water=False,
                        surcharge=None, left_x=0.0, joint=False, ks_of=None):
    """Leshchinsky & Han (2004) multitiered MSE wall (Slide #87-#94 family).

    Baseline (Fig. 1 of the paper): three 3-m tiers offset 1.2 m, 0.3-m block
    facing columns (c=2.5, phi=34), reinforced/retained fill c=0 phi=34,
    foundation soil c=10 phi=34 (6 m deep), gamma=18 everywhere, domain 24 m
    wide with the toe at x=6 (foundation top y=6, crest y=15). Geosynthetic
    layers every 0.6 m (lowest 0.3 m above each tier base), length L from the
    wall face, tensile strength per ta_of(layer_index_from_bottom, total).
    Pullout resistance = 80% of fill strength on both sides (the paper's
    assumption): anchorage lengths lp are set from the local overburden at
    each end. Slide applies the geotextile force horizontally: dir='axial',
    appl='passive' reproduces Slide's printed VP87 circle within 1%
    (axial/active gives +1%; tangent orientation is 5-7% low).

    joint=True builds the wall the way the RS2 vendor models build it, for the
    strength-reduction files (the *_fem siblings). Two things change together,
    and they cannot be carried by the limit-equilibrium files:

      * The sheets run from the BACK face of the block column outward, x =
        face + 0.3 to face + 0.3 + L, which is where vendor `slope stability
        #048.fez` through `#055.fez` put them (bottom tier 6.3 -> 12.6, middle
        7.5 -> 13.8, top 8.7 -> 15.0). The limit-equilibrium files start each
        sheet at face + 0.05, 0.25 m inside the block, and moving them is what
        the eight locked Slide2 circles are locked against: the same move on
        vp087-vp094 drops seven of the eight by 2-4%.
      * Each sheet carries Joint = Yes with the vendor's interface: kn = ks =
        100 000 kPa/m (Kn, Ks), Adhesion 0 (Cjo) and Delta 28.35 deg (Ajo),
        reduced with the soil in the strength reduction (RS2 Apply_SSR /
        CoupledSSR). RS2 gives the sheet's front node to the block column, an
        unbreakable connection; here the front end is TIED at the sheet's own
        tensile capacity, so the sheet ruptures before the connection does.
        The back end is free, which is what lets it pull out through the
        interfaces.

    joint=True also builds the facing as a DRY STACK, which is what the paper
    describes: the blocks are `elastic` (the tag holds them out of the strength
    reduction with ssr_exclude=Blocks) and every contact around and inside each
    column is a joint line on the joints sheet — the column's back face, its
    base, and a course joint across the 0.3 m column at each sheet elevation, so
    the courses run face to face and end on the back-face joint. Those contacts
    carry Adhesion 0 and the block's own friction, delta = 34 deg; neither the
    paper nor the vendor file states a block-on-block strength. kn = ks = 100 000
    as on the sheets, and Jred blank, so the strength reduction reduces them with
    the soil. The 0.3 m columns take a per-polygon mesh Size of 0.15 m: at the
    model's own target size the stack does not mesh at all.

    ks_of(layer_index_from_bottom, total) overrides the shear stiffness per
    layer; #051 gives its lower seven sheets Ks = 10 000 against the upper
    eight's 100 000.
    """
    import math as _math
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    if ta_of is None:
        ta_of = lambda i, n: 10.0
    sd = load_slope_data(LEVEE_POLY)
    base = dict(sd['materials'][0])
    mats = []
    # Where the water is (water=True, the hw = 3 m case).
    #
    # The strength-reduction build (joint=True) puts it in EVERY material. That
    # is the water both of its references ran. Leshchinsky & Han: "the water
    # table is 3 m high above the toe in either side of the wall" and "the
    # horizontal phreatic surface on both sides of the wall" (p. 1232, and
    # conclusion 8, p. 1235);
    # their Table 2 defines hw as the "height of water table above the
    # foundation soil", a level, not a wet layer. RS2's own model of the case,
    # vendor `slope stability #053.fez`, assigns piezometric line 1 (y = 9) to
    # all its materials, and its nodal pore pressures are 9.81 (9 - y) at every
    # node below the line: 696 nodes of the reinforced fill between y = 6 and 9
    # and every node of the lowest facing column, as well as the foundation.
    #
    # The limit-equilibrium build (joint=False) keeps the fill and blocks dry
    # and wets the foundation only. It is scored against Slide2's printed VP92
    # circle, and only the dry fill reproduces it: on that circle at the
    # baseline's Ta = 10 (the value Slide2's results were computed with, see
    # the Slide2 page), Bishop reads 1.039 dry against Slide's 1.037, and 0.936
    # with the fill wet, 0.915 with fill and blocks wet. At the case's 9.25 the
    # dry file locks at 1.010 (0.907 / 0.885 wet).
    for name, (c, phi) in (('Reinforced and retained fill', fill),
                           ('Foundation soil', fnd), ('Blocks', (2.5, 34.0))):
        m = dict(base)
        uopt = ('piezo' if (water and (joint or name == 'Foundation soil'))
                else 'none')
        m.update(name=name, c=c, phi=phi, gamma=18.0, option='mc', u=uopt)
        # The dry-stack facing is concrete: it does not yield, and the strength
        # reduction leaves it alone (ssr_exclude on the tag). The paper's 2.5 kPa
        # was a numerical crutch for a column meshed as one body -- 'was used for
        # blocks to prevent possible local failure of the block facing' (p. 4) --
        # and a 0.3 x 3 m column at that cohesion cannot carry its own weight, so
        # the crutch is replaced by the physical statement it stood in for.
        if joint and name == 'Blocks':
            m.update(option='elastic')
        mats.append(m)
    sd['materials'] = mats
    toe, ftop = 6.0, 6.0
    H = n_tiers * tier_h
    faces = [toe + offset * t for t in range(n_tiers)]
    ys = [ftop + tier_h * t for t in range(n_tiers)]
    zones = []
    pts = [(faces[0] + 0.3, ftop), (24.0, ftop), (24.0, ftop + H),
           (faces[-1] + 0.3, ftop + H)]
    for t in range(n_tiers - 1, 0, -1):
        pts += [(faces[t] + 0.3, ys[t]), (faces[t - 1] + 0.3, ys[t])]
    zones.append((0, pts))
    zones.append((1, [(left_x, 0.0), (24.0, 0.0), (24.0, ftop), (left_x, ftop)]))
    for t in range(n_tiers):
        zones.append((2, [(faces[t], ys[t]), (faces[t] + 0.3, ys[t]),
                          (faces[t] + 0.3, ys[t] + tier_h), (faces[t], ys[t] + tier_h)]))
    # A local mesh size on the block columns, and only on the jointed build. The
    # dry stack crosses each 0.3 m column with a joint line every 0.6 m; at the
    # model's own target size gmsh does not return from edge recovery. 0.15 m
    # meshes it in seconds, and 0.10 m returns the same mesh, so the value is not
    # a knife edge.
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': mid,
                       'size': (0.15 if (joint and mid == 2) else None)}
                      for mid, p in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['profile_lines'] = []
    sd['max_depth'] = 0.0
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['piezo_line'] = []
    sd['dloads'] = []
    sd['line_loads'] = []
    sd['pile_lines'] = []

    def gelev(x):
        e = ftop
        for t in range(n_tiers):
            if x >= faces[t]:
                e = ys[t] + tier_h
        return e

    phi_f = _math.radians(fill[1])
    rows = []
    K = round(tier_h / 0.6)
    idx = 0
    total = n_tiers * K
    for t in range(n_tiers):
        for k in range(K):
            y = ys[t] + 0.3 + 0.6 * k
            ta = ta_of(idx, total)
            x1 = faces[t] + (0.30 if joint else 0.05)
            x2 = (x1 + L) if joint else (faces[t] + L)
            d1 = max(ys[t] + tier_h - y, 0.3)
            d2 = max(gelev(x2) - y, 0.3)
            po = 2 * 0.8 * _math.tan(phi_f) * 18.0
            rows.append({'x1': x1, 'y1': y, 'x2': x2, 'y2': y,
                         't_max': ta, 't_res': float('nan'),
                         'lp1': ta / (po * d1), 'lp2': ta / (po * d2),
                         # EA = 1000 kN/m (E 1.0e4 x area 0.1): Leshchinsky &
                         # Han's reinforcement stiffness J = 1000 kN/m, which is
                         # what their FLAC referee ran and what scores these
                         # rows. The vendor .fez states EA = 1000 x the sheet
                         # LENGTH per sheet (6300 on the 6.3 m sheets, 4200 on
                         # #050's 4.2 m sheets), a length-dependent axial
                         # stiffness with no physical reading; it is recorded on
                         # the page as a departure and not carried. The LEM
                         # files share this recipe and ignore E/area.
                         'E': 1.0e4, 'area': 0.1,
                         'label': f'T{t + 1}L{k + 1}', 'type': 'geosynthetic',
                         'dir': 'axial', 'appl': 'passive',
                         'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0})
            if joint:
                rows[-1].update(
                    joint='Yes', kn=1.0e5,
                    ks=(ks_of(idx, total) if ks_of else 1.0e5),
                    adhesion=0.0, delta=28.35, jred='',
                    # The front end is tied to the block column at the sheet's
                    # own capacity; the back end pulls out through the joints.
                    tend1=ta, tend2=0.0)
            idx += 1
    sd['reinforcement_lines'] = rows
    sd['reinforce_lines'] = rows

    # The facing's own contacts, on the joints sheet: a joint line with no
    # reinforcement in it. Around each column, its back face and its base; across
    # each column, one course joint at every sheet elevation, so the 0.6 m courses
    # run face to face and end on the back-face joint. Empty on the bonded
    # limit-equilibrium build, which meshes the facing as one body.
    jrows = []
    if joint:
        for t in range(n_tiers):
            xf, xb = faces[t], faces[t] + 0.3
            jrows.append({'label': f'T{t + 1} back face',
                          'x1': xb, 'y1': ys[t], 'x2': xb, 'y2': ys[t] + tier_h})
            jrows.append({'label': f'T{t + 1} base',
                          'x1': xf, 'y1': ys[t], 'x2': xb, 'y2': ys[t]})
            for k in range(K):
                y = ys[t] + 0.3 + 0.6 * k
                jrows.append({'label': f'T{t + 1}C{k + 1}',
                              'x1': xf, 'y1': y, 'x2': xb, 'y2': y})
        for j in jrows:
            # Adhesion 0 and the block's own friction. Neither Leshchinsky & Han
            # nor the vendor .fez states a block-on-block interface strength, so
            # the blocks' own phi is used and the page says so.
            j.update(c=0.0, phi=34.0, t_cut=0.0, kn=1.0e5, ks=1.0e5, jred='')
    sd['joint_lines'] = jrows
    if water:
        # water table 3 m above the foundation soil (hw = 3): flat piezometric
        # line at y = 9 plus the 3-m pond standing against the lower tier
        sd['gamma_water'] = 9.81
        sd['piezo_line'] = [(left_x, 9.0), (24.0, 9.0)]
        pond = 3.0 * 9.81
        sd['dloads'] = [[{'X': left_x, 'Y': ftop, 'Normal': pond},
                         {'X': faces[0], 'Y': ftop, 'Normal': pond},
                         {'X': faces[0], 'Y': 9.0, 'Normal': 0.0}]]
    if surcharge is not None:
        # uniform surcharge on the uppermost tier's crest
        sd['dloads'] = [[{'X': faces[-1] + 0.3, 'Y': ftop + H, 'Normal': surcharge},
                         {'X': 24.0, 'Y': ftop + H, 'Normal': surcharge}]]
    sd['circular'] = True
    if joint:
        # The dry-stack facing is elastic and cannot fail, so no surface may pass
        # through it — which is what the family's printed Slide2 circle does. The
        # seed here is a deep circle beneath the wall, through the foundation: the
        # bearing surface, the one mechanism a limit-equilibrium run of THIS model
        # can describe. It is inert for the strength reduction the file exists for,
        # and it lets the file open as a complete model.
        sd['circles'] = [{'Xo': 7.0, 'Yo': 24.0, 'Depth': 5.0, 'R': 19.0}]
    else:
        sd['circles'] = [{'Xo': -5.713, 'Yo': 20.432, 'Depth': 20.432 - 18.547,
                          'R': 18.547}]
    sd['non_circ'] = []
    return sd


def vp087():
    """Slide #87 / Leshchinsky & Han (2004) baseline three-tier wall:
    Ta=10 kN/m, L=6.3 m. Slide circular Bishop 1.040 (their grid); L&H
    reference 0.99 (FLAC) / 1.00 (Bishop). xslope free search finds 0.990."""
    sd = _lh_wall_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp087.xlsx'))
    return 'vp087.xlsx'


def vp088():
    """Slide #88, fill-quality case: fill phi=25 (c=0), Ta=22. Slide circular
    Bishop 1.045; L&H 0.99/1.00."""
    sd = _lh_wall_slope_data(fill=(0.0, 25.0), ta_of=lambda i, n: 22.0)
    # Slide's printed critical circle: (-11.368, 42.221) R=40.023, spencer 1.043
    sd['circles'] = [{'Xo': -11.368, 'Yo': 42.221, 'Depth': 42.221 - 40.023, 'R': 40.023}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp088.xlsx'))
    return 'vp088.xlsx'


def vp089():
    """Slide #89, reinforcement-length case: L=4.2 m, Ta=11.4. Slide circular
    Bishop 0.976; L&H 0.98/1.00."""
    sd = _lh_wall_slope_data(L=4.2, ta_of=lambda i, n: 11.4)
    # Slide's printed critical circle: (-17.531, 39.139) R=40.572, spencer 0.971
    sd['circles'] = [{'Xo': -17.531, 'Yo': 39.139, 'Depth': 39.139 - 40.572, 'R': 40.572}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp089.xlsx'))
    return 'vp089.xlsx'


def vp090():
    """Slide #90, reinforcement-type case: two geotextile types - lower seven
    layers Ta=11.0, upper eight Ta=7.5. Slide circular Bishop 1.004; L&H
    1.01/1.00."""
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 11.0 if i < 7 else 7.5)
    # Slide's printed critical circle: (-9.069, 23.079) R=22.754, spencer 1.002
    sd['circles'] = [{'Xo': -9.069, 'Yo': 23.079, 'Depth': 23.079 - 22.754, 'R': 22.754}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp090.xlsx'))
    return 'vp090.xlsx'


def vp091():
    """Slide #91, foundation-soil case: foundation c=0, phi=18. Slide circular
    Bishop 0.985; L&H 0.86 (FLAC, bearing failure) / 1.00.

    LEM ONLY. Slide's printed critical circle daylights at x = -1.58, left of the
    24-m section every other file in this family (and RS2's own #052) uses, so this
    file alone extends the foundation to x = -6 to seat it. That extension is an LEM
    fixture and must not be carried into the strength-reduction model, where 36 m2 of
    extra cohesionless foundation sits directly in front of the toe on the one variant
    that fails in bearing: the SSRM runs on vp091_fem, which is the vendor's own
    extent.
    """
    sd = _lh_wall_slope_data(fnd=(0.0, 18.0), left_x=-6.0)
    # Slide's printed critical circle (4.658, 15.000) R=10.934 (spencer 0.964)
    # exits exactly tangent at crest elevation (Yo = crest = 15), which xslope
    # rejects as a single intersection; nudged minimally to force a crossing
    sd['circles'] = [{'Xo': 4.658, 'Yo': 15.05, 'Depth': 15.05 - 10.99, 'R': 10.99}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp091.xlsx'))
    return 'vp091.xlsx'


# ---------------------------------------------------------------------------
# The wall family's strength-reduction sibling (RS2-52).
#
# `_lh_wall_slope_data(joint=True)` builds the whole family the way the RS2
# vendor models build it -- sheets at the block columns' back faces, each on a
# slip joint, front end tied -- and the family is NOT shipped on it. At that
# construction the strength reduction returns about a third of RS2's factor,
# because the 0.3 m block columns fail: their free-standing critical height is
# 1.05 m against a 3 m tier, and at the vendor's sheet position nothing holds
# them. The joints are not what fails. Giving every interface a cohesion of 500
# stops all 210 joint elements slipping and moves the displacement field by
# 0.0003%; switching the joints off entirely leaves the same mechanism in the
# same block column; and holding the blocks at full strength lifts the factor
# from 0.298 to 0.959. What the bonded corpus files have and the vendor build
# does not is 0.25 m of bar embedded in each block column, which is what carries
# the facing. See xslope_private/reports/campaign_joints_2026-09/r4_corpus.md.
# ---------------------------------------------------------------------------

def vp087_fem():
    """RS2-48 — the baseline wall as a jointed dry stack, for the SSRM row.

    The sheets run from the block columns' back faces on their vendor interfaces,
    the facing is a stack of elastic blocks on frictional joints, and the mesh is
    split along every one of them. See :func:`_lh_wall_slope_data`.
    """
    sd = _lh_wall_slope_data(joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp087_fem.xlsx'))
    return 'vp087_fem.xlsx'


def vp088_fem():
    """RS2-49 — fill quality (phi = 25, Ta = 22), jointed dry stack."""
    sd = _lh_wall_slope_data(fill=(0.0, 25.0), ta_of=lambda i, n: 22.0, joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp088_fem.xlsx'))
    return 'vp088_fem.xlsx'


def vp089_fem():
    """RS2-50 — reinforcement length (L = 4.2, Ta = 11.4), jointed dry stack."""
    sd = _lh_wall_slope_data(L=4.2, ta_of=lambda i, n: 11.4, joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp089_fem.xlsx'))
    return 'vp089_fem.xlsx'


def _wall_fine(sd, name):
    """Write a wall's refinement-step twin as ``name``.

    The same model with the 1D elements along the sheets and joints at 0.5 m
    (main D20) and every polygon's mesh Size cut by 0.7 (the facing columns'
    0.15 m to 0.105 m), meshed at 0.7 m where the plain file is meshed at 1.0 m.
    The plain file's row is the one scored; the twin's factor is printed beside
    it as the row's mesh sensitivity (Norm, 573a)."""
    sd['element_size_1d'] = 0.5
    for p in sd['polygons']:
        if p.get('size') is not None:
            p['size'] = round(p['size'] * 0.7, 6)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, name))
    return name


def vp090_fem(fine=False):
    """RS2-51 — two geotextile grades, jointed dry stack.

    Vendor `#051` gives the lower seven sheets Ks = 10 000 against the upper
    eight's 100 000, which is the one thing that distinguishes this variant's
    interfaces from the family's.
    """
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 11.0 if i < 7 else 7.5, joint=True,
                             ks_of=lambda i, n: 1.0e4 if i < 7 else 1.0e5)
    sd['circles'] = []
    sd['non_circ'] = []
    if fine:
        return _wall_fine(sd, 'vp090_fem_fine.xlsx')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp090_fem.xlsx'))
    return 'vp090_fem.xlsx'


def vp090_fem_fine():
    """RS2-51's refinement-step twin (see :func:`_wall_fine`)."""
    return vp090_fem(fine=True)


def vp091_fem():
    """RS2-52 — the weak-foundation wall as RS2 models it, for the SSRM row.

    Identical to vp091 except that the foundation runs x = 0 -> 24 (section 295.20 m2),
    which is the extent of vendor `slope stability #052.fez` and of all seven sibling
    corpus files; vp091's x = -6 extension exists only to seat Slide's printed LEM
    circle. On a bearing mechanism the run of foundation in front of the toe is the
    dimension the answer is most sensitive to, so the two models are kept apart rather
    than sharing one file.
    """
    sd = _lh_wall_slope_data(fnd=(0.0, 18.0), joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp091_fem.xlsx'))
    return 'vp091_fem.xlsx'


def vp092_fem():
    """RS2-53 — water (piezo at y = 9 with a 3 m pond, Ta = 9.25), jointed dry stack.

    Every material reads the piezometric line, the fill and the facing as well as
    the foundation, as in Leshchinsky & Han and RS2's #053; the limit-equilibrium
    sibling vp092 wets the foundation only. See :func:`_lh_wall_slope_data`.
    """
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 9.25, water=True, joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp092_fem.xlsx'))
    return 'vp092_fem.xlsx'


def vp093_fem(fine=False):
    """RS2-54 — 20 kPa crest surcharge (Ta = 11.6), jointed dry stack.

    The tensile strength is the paper's, not the vendor .fez's. Leshchinsky &
    Han state it in words -- "the addition of surcharge on the top of the wall
    increased the required strength of reinforcement from 10 kN/m to 11.6 kN/m"
    -- their Table 2 lists the surcharge case as Ta = 11.6 with a continuum
    factor of 1.02, and the RS2 manual's own Table 2 for problem 54 reprints
    11.6. The shipped `slope stability #054.fez` carries the baseline's Ft = 10,
    the one place any of the eight wall .fez files departs from the value its own
    manual page states: #048 through #055 otherwise carry 10, 22, 11.4, 11/7.5,
    10, 9.25 and 10.1, each the paper's own number. This file is scored against
    the FLAC referee, so it is built at the strength the referee ran.

    The limit-equilibrium sibling vp093 stays at Ta = 10, which is what Slide2's
    VP93 model carries and what its printed Bishop 0.958 is measured on.
    """
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 11.6, surcharge=20.0, joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    if fine:
        return _wall_fine(sd, 'vp093_fem_fine.xlsx')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp093_fem.xlsx'))
    return 'vp093_fem.xlsx'


def vp093_fem_fine():
    """RS2-54's refinement-step twin (see :func:`_wall_fine`)."""
    return vp093_fem(fine=True)


def vp094_fem():
    """RS2-55 — five 1.8 m tiers offset 0.6 m (Ta = 10.1), jointed dry stack."""
    sd = _lh_wall_slope_data(n_tiers=5, tier_h=1.8, offset=0.6,
                             ta_of=lambda i, n: 10.1, joint=True)
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp094_fem.xlsx'))
    return 'vp094_fem.xlsx'


def vp092():
    """Slide #92, water case: water table 3 m above the foundation soil
    (piezo at y=9 with a 3-m pond against the lower tier), Ta=9.25. Slide
    circular Bishop 1.037; L&H 1.01/1.00."""
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 9.25, water=True)
    # Slide's printed critical circle: (-4.903, 20.532) R=18.112, bishop 1.037
    sd['circles'] = [{'Xo': -4.903, 'Yo': 20.532, 'Depth': 20.532 - 18.112, 'R': 18.112}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp092.xlsx'))
    return 'vp092.xlsx'


def vp093():
    """Slide #93, surcharge case: q=20 kPa on the uppermost tier, Ta=10.0.

    Slide2's own VP93 model carries the baseline Ta=10, and so does the RS2
    vendor .fez #054, although both manuals' support tables print the paper's
    11.6 for this case; this file is locked against Slide's printed Bishop 0.958
    and so carries 10. The strength-reduction sibling vp093_fem is scored against
    Leshchinsky & Han's FLAC referee and carries the paper's 11.6 -- see
    :func:`vp093_fem`. Slide circular Bishop 0.958; L&H 1.02/1.00."""
    sd = _lh_wall_slope_data(ta_of=lambda i, n: 10.0, surcharge=20.0)
    # Slide's printed critical circle: (-8.825, 23.102) R=22.603, spencer 0.957
    sd['circles'] = [{'Xo': -8.825, 'Yo': 23.102, 'Depth': 23.102 - 22.603, 'R': 22.603}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp093.xlsx'))
    return 'vp093.xlsx'


def vp094():
    """Slide #94, number-of-tiers case: five 1.8-m tiers offset 0.6 m
    (3 layers per tier), Ta=10.1. Slide circular Bishop 1.040 (printed circle
    center -5.537, 20.452, R=18.450); L&H 1.00."""
    sd = _lh_wall_slope_data(n_tiers=5, tier_h=1.8, offset=0.6,
                             ta_of=lambda i, n: 10.1)
    sd['circles'] = [{'Xo': -5.537, 'Yo': 20.452, 'Depth': 20.452 - 18.450, 'R': 18.450}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp094.xlsx'))
    return 'vp094.xlsx'


def vp098():
    """Slide #98 / Duncan, Wright & Wong (1990): Walter Bouldin Dam rapid
    drawdown (pool 47 ft -> 15 ft). Geometry from Slide's coordinate-labeled
    Figure 98.1 ((0,0) face toe, (100,40) slope break, (140,60)-(180,60)
    crest, right-edge interfaces at 51/30/17) with interior boundary slopes
    traced from the figure's color zones; strata: clayey silty sand face
    band over micaceous sand over cretaceous clay over clayey sandy gravel,
    riprap band on the upper (1:2) face. Kc=1 envelopes (d, psi) from the
    paper's Table 2: CSS (750 psf, 15 deg), MS (480, 13), CC (280, 15.5);
    riprap and gravel drained. DWW 3-stage: Slide 1.039, paper 1.04
    (Corps 2-stage 0.93 and L&K 1.09 are not implemented in xslope)."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)
    base = dict(sd['materials'][0])
    props = [
        ('Clayey Silty Sand', 240.0, 32.7, 128.0, 750.0, 15.0),
        ('Micaceous Sand',    220.0, 22.5, 123.0, 480.0, 13.0),
        ('Cretaceous Clay',   180.0, 19.0, 124.0, 280.0, 15.5),
        ('Clayey Sandy Gravel',  0.0, 40.0, 125.0,   0.0,  0.0),
        ('Riprap',               0.0, 40.0, 125.0,   0.0,  0.0),
    ]
    sd['materials'] = []
    for name, c, phi, gamma, d, psi in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='piezo',
                 d=d, psi=psi)
        sd['materials'].append(m)
    zones = [
        # Zone 0's lower boundary follows the SAME kinked interface as the zones
        # beneath it — (158,51)->(95.6,30)->(5.3,0) — where Micaceous Sand (zone 1)
        # pinches out to the left and Cretaceous Clay (zone 2) takes over. Without
        # the (95.6,30) vertex a straight chord (158,51)->(5.3,0) rides ~0.16 above
        # that kink, leaving a thin unfilled lens along the whole interface.
        (0, [(0.0, 0.0), (100.0, 40.0), (104.0, 40.0), (144.0, 60.0),
             (180.0, 60.0), (180.0, 51.0), (158.0, 51.0), (95.6, 30.0), (5.3, 0.0)]),
        (1, [(95.6, 30.0), (158.0, 51.0), (180.0, 51.0), (180.0, 30.0)]),
        (2, [(5.3, 0.0), (95.6, 30.0), (180.0, 30.0), (180.0, 17.0),
             (58.0, 17.0), (11.0, 0.0)]),
        (3, [(11.0, 0.0), (58.0, 17.0), (180.0, 17.0), (180.0, 0.0)]),
        (4, [(100.0, 40.0), (140.0, 60.0), (144.0, 60.0), (104.0, 40.0)]),
    ]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': mid} for mid, p in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['profile_lines'] = []
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['line_loads'] = []
    sd['pile_lines'] = []
    sd['reinforcement_lines'] = []
    sd['reinforce_lines'] = []
    gw = 62.4
    sd['piezo_line'] = [(0.0, 47.0), (180.0, 47.0)]
    sd['piezo_line2'] = [(0.0, 15.0), (180.0, 15.0)]
    # ponded water on the submerged face: stage 1 (pool 47), stage 2 (pool 15)
    sd['dloads'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 47.0},
        {'X': 100.0, 'Y': 40.0, 'Normal': gw * 7.0},
        {'X': 114.0, 'Y': 47.0, 'Normal': 0.0},
    ]]
    sd['dloads2'] = [[
        {'X': 0.0, 'Y': 0.0, 'Normal': gw * 15.0},
        {'X': 37.5, 'Y': 15.0, 'Normal': 0.0},
    ]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 100.0, 'Yo': 100.0, 'Depth': 20.0, 'R': 80.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp098.xlsx'))
    return 'vp098.xlsx'


def vp099():
    """Slide #99 / Duncan, Wright & Wong (1990): hypothetical pumped-storage
    project dam, rapid drawdown 285 ft -> 120 ft (paper El 545 -> 380). Silty
    clay core + random zone (c'=0, phi'=36, gamma=140, Kc=1 envelope tau0=2250
    psf / 20 deg from the paper's Table 3), free-draining rockfill shells
    (phi'=37, gamma=142). The core and random zone are mechanically identical,
    so only the rockfill/clay boundary affects FS.

    Geometry re-pinned (2026-07) from the vendor GeoStudio model of the same
    DWW problem (SLOPE/W verification manual §2.42, "Staged rapid drawdown -
    Pumped Storage Project Dam.gsz"), read with xslope.geostudio.read_gsz. The
    original build was traced by eye from Slide's unlabeled Figure 99.1 and
    came out ~19 ft short in the crest-to-base height (dam 281 ft instead of
    300), leaving FS ~7% low (1.390 vs Slide 1.534). The .gsz point table
    fixes the geometry exactly. GeoStudio's frame is translated by y-260 so the
    pool levels stay 285/120 (GeoStudio 545/380): its base 250->-10, crest
    550->290, benches 320/380/450->60/120/190. Region->material from the .gsz:
    R1,R4 rockfill; R2 core; R3 random zone. DWW 3-stage: Slide 1.534, SLOPE/W
    1.550, paper 1.56; xslope now 1.527."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)
    base = dict(sd['materials'][0])
    props = [
        ('Compacted Rockfill',     0.0, 37.0, 142.0,    0.0,  0.0),
        ('Silty Clay Core',        0.0, 36.0, 140.0, 2250.0, 20.0),
        ('Silty Clay Random Zone', 0.0, 36.0, 140.0, 2250.0, 20.0),
    ]
    sd['materials'] = []
    for name, c, phi, gamma, d, psi in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='piezo',
                 d=d, psi=psi)
        sd['materials'].append(m)
    # GeoStudio regions (point IDs shared exactly, so the union has no slivers),
    # translated to the builder frame (y - 260):
    zones = [
        # R1 rockfill, upper upstream shell
        (0, [(1005.0, 290.0), (870.0, 120.0), (550.0, 120.0), (700.0, 190.0),
             (770.0, 190.0)]),
        # R4 rockfill, downstream shell
        (0, [(1030.0, 290.0), (1800.0, -10.0), (1300.0, -10.0)]),
        # R2 silty clay core, central / downstream-lower
        (1, [(1005.0, 290.0), (1030.0, 290.0), (1300.0, -10.0), (770.0, -10.0),
             (870.0, 120.0)]),
        # R3 silty clay random zone, upstream-lower
        (2, [(870.0, 120.0), (770.0, -10.0), (0.0, -10.0), (265.0, 60.0),
             (320.0, 60.0), (490.0, 120.0), (550.0, 120.0)]),
    ]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': mid} for mid, p in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['profile_lines'] = []
    sd['max_depth'] = -10.0
    sd['gamma_water'] = 62.4
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['line_loads'] = []; sd['pile_lines'] = []
    sd['reinforcement_lines'] = []; sd['reinforce_lines'] = []
    gw = 62.4
    # GeoStudio piezometric surfaces (y - 260): initial full pool at 285,
    # post-drawdown pool at 120, both descending to the downstream tail.
    sd['piezo_line'] = [(0.0, 285.0), (980.0, 285.0), (1035.0, 285.0),
                        (1300.0, 0.0), (1805.0, -10.0)]
    sd['piezo_line2'] = [(0.0, 120.0), (870.0, 120.0), (1300.0, 0.0),
                         (1805.0, -10.0)]
    # ponded water on the submerged upstream face: Normal = gw*(pool - y) at
    # each face vertex up to the point where the face meets the pool surface.
    sd['dloads'] = [[
        {'X': 0.0,    'Y': -10.0, 'Normal': gw * 295.0},
        {'X': 265.0,  'Y': 60.0,  'Normal': gw * 225.0},
        {'X': 320.0,  'Y': 60.0,  'Normal': gw * 225.0},
        {'X': 490.0,  'Y': 120.0, 'Normal': gw * 165.0},
        {'X': 550.0,  'Y': 120.0, 'Normal': gw * 165.0},
        {'X': 700.0,  'Y': 190.0, 'Normal': gw * 95.0},
        {'X': 770.0,  'Y': 190.0, 'Normal': gw * 95.0},
        {'X': 993.25, 'Y': 285.0, 'Normal': 0.0},
    ]]
    sd['dloads2'] = [[
        {'X': 0.0,   'Y': -10.0, 'Normal': gw * 130.0},
        {'X': 265.0, 'Y': 60.0,  'Normal': gw * 60.0},
        {'X': 320.0, 'Y': 60.0,  'Normal': gw * 60.0},
        {'X': 490.0, 'Y': 120.0, 'Normal': 0.0},
    ]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 450.0, 'Yo': 420.0, 'Depth': -10.0, 'R': 380.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp099.xlsx'))
    return 'vp099.xlsx'


def _vp106_slope_data(sd_ratio, appl='passive'):
    """Slide #106 / Cai & Ugai (2000): slope reinforced with a row of steel
    tube piles, Ito & Matsui lateral force. Geometry from the paper's Fig. 2
    (manual Fig. 106.1 is identical): 10 m toe flat, 1V:1.5H slope 10 m high,
    10 m crest flat, 10 m of soil over bedrock. Soil gamma=20, c=10, phi=20,
    dry. Pile row at x=17.5 (mid-slope, 7.5 m from the toe), D=0.8 m,
    embedded to bedrock; center-to-center spacing D1 = sd_ratio * D. With
    H=None the Ito & Matsui reaction is auto-computed from D and S (per-pile
    force divided by S inside the module). Slide applies the pile reaction in
    the PASSIVE sense (divided by FS): passive reproduces Slide within
    0.4-1.5% across all spacings; active overshoots and at close spacing the
    critical surface escapes the pile entirely (contrast VP54, where Slide's
    micro-pile shear matched the active sense)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Soil', c=10.0, phi=20.0, gamma=20.0, option='mc', u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (10.0, 0.0), (25.0, 10.0),
                                 (35.0, 10.0)]},
    ]
    sd['max_depth'] = -10.0
    sd['circles'] = [{'Xo': 17.0, 'Yo': 16.0, 'Depth': -2.0, 'R': 18.0}]
    sd['non_circ'] = []
    sd['circular'] = True
    sd['dloads'] = []
    if sd_ratio is not None:
        sd['pile_lines'] = [{
            'x1': 17.5, 'y1': 5.0, 'x2': 17.5, 'y2': -10.0,
            'H': None, 'theta_p': 0.0, 'D_pile': 0.8, 'S': sd_ratio * 0.8,
            'E': None, 'I': None, 'area': None,
            'V_cap': None, 'M_cap': None, 'head_fixity': 'free',
            'appl': appl, 'label': f'pile row D1={sd_ratio}D',
        }]
    return sd


def vp106a():
    """Slide #106, no-pile baseline. Bishop search: Slide 1.14, paper 1.13."""
    sd = _vp106_slope_data(None)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp106a.xlsx'))
    return 'vp106a.xlsx'


def vp106b():
    """Slide #106, D1/D=2. Bishop: Slide 1.54, paper 1.54 (surface avoids
    the pile at this spacing - all three programs agree exactly)."""
    sd = _vp106_slope_data(2)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp106b.xlsx'))
    return 'vp106b.xlsx'


def vp106c():
    """Slide #106, D1/D=3. Bishop: Slide 1.43, paper 1.37 (Slide itself
    departs the paper 4.4% here - search-method spread)."""
    sd = _vp106_slope_data(3)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp106c.xlsx'))
    return 'vp106c.xlsx'


def vp106d():
    """Slide #106, D1/D=4. Bishop: Slide 1.33, paper 1.31."""
    sd = _vp106_slope_data(4)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp106d.xlsx'))
    return 'vp106d.xlsx'


def vp106e():
    """Slide #106, D1/D=6. Bishop: Slide 1.25, paper 1.25."""
    sd = _vp106_slope_data(6)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp106e.xlsx'))
    return 'vp106e.xlsx'


def _vp107_slope_data(variant):
    """Slide #107 / Cao et al. (2016): Vancouver gabion wall. Battered wall
    (~9.5 deg), 6 courses of 1 m gabions, widths bottom->top [4,3,3,2,2,1],
    front face straight, steps on the back; frame reproduces every labeled
    vertex in Fig 107.3 exactly. WT flat at 95.33 then rising to (30,101);
    12 kN/m2 surcharge on (16.85..25.85). variant: 'equiv' (gabion c=100) or
    'mesh' (gabion c=0 + T=71 geosynthetic at each course interface)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])

    def mat(name, c, phi, gamma):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='piezo')
        return m

    def P(ku, kv):   # wall frame: base origin + ku up the batter + kv across
        x = 11.84 + ku * (0.99 / 6.0) + kv * (3.945 / 4.0)
        y = 94.342 + ku * (5.918 / 6.0) + kv * (-0.66 / 4.0)
        return (round(x, 4), round(y, 4))

    sd['materials'] = [mat('Soil #1', 0.0, 32.0, 21.0),
                       mat('Soil #2', 0.0, 30.0, 20.0),
                       mat('Gabion wall',
                           100.0 if variant == 'equiv' else 0.0, 45.0, 20.0)]
    from shapely.geometry import Polygon
    # front face carries an explicit vertex at P(1,0) = the labeled (12,95.33)
    # ground point (T-junction with the soil-2 boundary -> shared vertex)
    wall = [P(0, 0), P(1, 0), P(6, 0), P(6, 1), P(5, 1), P(5, 2), P(3, 2),
            P(3, 3), P(1, 3), P(1, 4), P(0, 4)]
    soil1 = [(13.816, 100.095), (16.85, 101.813), (30.0, 101.813),
             (30.0, 93.682), (15.785, 93.682), P(1, 4), P(1, 3), P(3, 3),
             P(3, 2), P(5, 2), P(5, 1), P(6, 1)]
    soil2 = [(0.0, 95.33), P(1, 0), (11.84, 94.342), (15.785, 93.682),
             (30.0, 93.682), (30.0, 89.0), (0.0, 89.0)]
    sd['profile_lines'] = []
    sd['polygons'] = [{'mat_id': 0, 'polygon': Polygon(soil1)},
                      {'mat_id': 1, 'polygon': Polygon(soil2)},
                      {'mat_id': 2, 'polygon': Polygon(wall)}]
    sd['max_depth'] = None
    sd['gamma_water'] = 9.81
    sd['piezo_line'] = [(0.0, 95.33), (15.68, 95.33), (30.0, 101.0)]
    sd['dloads'] = [[{'X': 16.85, 'Y': 101.813, 'Normal': 12.0},
                     {'X': 25.85, 'Y': 101.813, 'Normal': 12.0}]]
    sd['circular'] = True
    sd['non_circ'] = []
    # Slide's Fig 107.5 critical circle (pixel fit, rms 0.017 m)
    sd['circles'] = [{'Xo': 11.203, 'Yo': 102.816,
                      'Depth': 102.816 - 10.339, 'R': 10.339}]
    if variant == 'mesh':
        lines = []
        for k, w in [(1, 3), (2, 3), (3, 2), (4, 2), (5, 1)]:
            (x1, y1), (x2, y2) = P(k, 0), P(k, w)
            lines.append({'x1': x1, 'y1': y1, 'x2': x2, 'y2': y2,
                          't_max': 71.0, 't_res': float('nan'), 'lp1': 0.0, 'lp2': 0.0,
                          'E': float('nan'), 'area': float('nan'),
                          'label': f'Mesh {k}', 'type': 'geosynthetic',
                          'dir': 'tangent', 'appl': 'active',
                          'tend1': 0.0, 'tend2': 0.0, 'spacing': 1.0})
        sd['reinforcement_lines'] = lines
        sd['reinforce_lines'] = lines
    return sd


def vp107a():
    """Slide #107, equivalent-cohesion method, on Slide's Fig 107.5 critical
    circle: Bishop 1.382 / Spencer 1.398 vs Slide 1.373 / 1.386. xslope's own
    unconstrained grid search agrees at 1.366."""
    sd = _vp107_slope_data('equiv')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp107a.xlsx'))
    return 'vp107a.xlsx'


def vp107b():
    """Slide #107, mesh method (gabion c=0 + 71 kN/m geosynthetics at the
    course interfaces), same circle: Bishop 1.382 vs Slide 1.378. The deep
    surface never crosses the mesh, so the two variants coincide on it -
    which is the manual's own point."""
    sd = _vp107_slope_data('mesh')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp107b.xlsx'))
    return 'vp107b.xlsx'


def _vp108_slope_data(variant, weak_joints=False):
    """Slide #108 (and #109 with weak_joints=True): stepped gabion wall,
    steps facing outwards. Frame from Fig 108.1's labels: base B=(18.434,4.9)
    to toe (14.473,5.456), back face straight ((18.573,5.89)=B+u and
    (18,9)=B+4u-v are labeled); courses bottom->top [4,3,2,1] right-aligned.
    The soil1/soil2 interface meets the wall at the labeled (16.453,5.178) on
    the base and re-emerges at (18.573,5.89) one course up the back face -
    the bottom course's back is embedded in soil 2. Dry. variant: 'equiv'
    (gabion c=59.7) or 'mesh' (c=0 + T=100 geosynthetics). weak_joints adds
    VP109's 0.06 m weak bands (c=20.4, phi=37.8) at the course interfaces."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])

    def mat(name, c, phi, gamma):
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='none')
        return m

    def P(ku, kv):   # B + ku*u - kv*v (kv counted leftward from the back)
        x = 18.434 + ku * 0.139 - kv * 0.9905
        y = 4.9 + ku * 0.9905 + kv * 0.139
        return (round(x, 4), round(y, 4))

    c_gab = 59.7 if variant == 'equiv' else 0.0
    sd['materials'] = [mat('Soil #1', 5.0, 30.0, 21.0),
                       mat('Soil #2', 0.0, 25.0, 20.0),
                       mat('Gabion wall', c_gab, 42.0, 23.0)]
    from shapely.geometry import Polygon
    T = 0.06
    soil1_left = [(0.0, 5.456), P(0, 4), (16.453, 5.178), (0.0, 0.0)]
    if weak_joints:
        # weak-band corners land on the back face mid-edge: the soil
        # polygons carry explicit vertices at every corner they touch
        soil1_right = [P(4, 1), (30.0, 9.0), (30.0, 7.0), P(1, 0),
                       P(2 - T, 0), P(2, 0), P(3 - T, 0), P(3, 0), P(4, 0)]
        soil2 = [(0.0, 0.0), (16.453, 5.178), P(0, 0), P(1 - T, 0), P(1, 0),
                 (30.0, 7.0), (30.0, 0.0)]
    else:
        soil1_right = [P(4, 1), (30.0, 9.0), (30.0, 7.0), P(1, 0), P(4, 0)]
        soil2 = [(0.0, 0.0), (16.453, 5.178), P(0, 0), P(1, 0), (30.0, 7.0),
                 (30.0, 0.0)]
    wall = Polygon([P(0, 4), P(1, 4), P(1, 3), P(2, 3), P(2, 2), P(3, 2),
                    P(3, 1), P(4, 1), P(4, 0), P(1, 0), P(0, 0),
                    (16.453, 5.178)])
    polys = [{'mat_id': 0, 'polygon': Polygon(soil1_left)},
             {'mat_id': 0, 'polygon': Polygon(soil1_right)},
             {'mat_id': 1, 'polygon': Polygon(soil2)}]
    if weak_joints:
        sd['materials'].append(mat('Weak joint', 20.4, 37.8, 23.0))
        bands = [Polygon([P(k, w), P(k, 0), P(k - T, 0), P(k - T, w)])
                 for k, w in [(1, 3), (2, 2), (3, 1)]]
        for bnd in bands:
            wall = wall.difference(bnd)
        parts = (list(wall.geoms) if wall.geom_type == 'MultiPolygon'
                 else [wall])
        polys += [{'mat_id': 2, 'polygon': g} for g in parts]
        polys += [{'mat_id': 3, 'polygon': bnd} for bnd in bands]
    else:
        polys.append({'mat_id': 2, 'polygon': wall})
    sd['profile_lines'] = []
    sd['polygons'] = polys
    sd['max_depth'] = None
    sd['gamma_water'] = 9.81
    sd['piezo_line'] = []
    sd['dloads'] = []
    sd['circular'] = True
    sd['non_circ'] = []
    if variant == 'equiv':
        sd['circles'] = [{'Xo': 15.956, 'Yo': 10.016,
                          'Depth': 10.016 - 5.722, 'R': 5.722}]
    else:
        sd['circles'] = [{'Xo': 16.087, 'Yo': 10.358,
                          'Depth': 10.358 - 6.052, 'R': 6.052}]
        lines = []
        for k, w in [(1, 3), (2, 2), (3, 1)]:
            (x1, y1), (x2, y2) = P(k, w), P(k, 0)
            lines.append({'x1': x1, 'y1': y1, 'x2': x2, 'y2': y2,
                          't_max': 100.0, 't_res': float('nan'), 'lp1': 0.0,
                          'lp2': 0.0, 'E': float('nan'),
                          'area': float('nan'), 'label': f'Mesh {k}',
                          'type': 'geosynthetic', 'dir': 'tangent',
                          'appl': 'active', 'tend1': 0.0, 'tend2': 0.0,
                          'spacing': 1.0})
        sd['reinforcement_lines'] = lines
        sd['reinforce_lines'] = lines
    return sd


def vp108a():
    """Slide #108, equivalent cohesion, on Slide's Fig 108.3 circle: Bishop
    1.790 / Spencer 1.797 vs Slide 1.787 / 1.791."""
    sd = _vp108_slope_data('equiv')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp108a.xlsx'))
    return 'vp108a.xlsx'


def vp108b():
    """Slide #108, mesh method, on Slide's Fig 108.5 circle: Bishop 1.830 /
    Spencer 1.835 vs Slide 1.835 / 1.839."""
    sd = _vp108_slope_data('mesh')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp108b.xlsx'))
    return 'vp108b.xlsx'


def vp109():
    """Slide #109: the #108 wall with 0.06 m weak joint bands (c=20.4 kPa =
    1 m x the 20.4 kN/m joint tensile strength, phi=0.9x42=37.8) between the
    gabion courses, evaluated on the Fig 108.3 deep circle: Bishop 1.790 /
    Spencer 1.797 vs Slide's limit-filtered block search along the joints
    1.799 / 1.803 - the joints don't govern overall stability (the governing
    surface passes beneath wall and bands alike; xslope's unconstrained
    search agrees at 1.761). Slide's unfiltered block minimum 1.516 (a small
    wall-hugging surface) is excluded by its limits and is not locked."""
    sd = _vp108_slope_data('equiv', weak_joints=True)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp109.xlsx'))
    return 'vp109.xlsx'


def vp042():
    """Slide #42: Baker & Leshchinsky (2001) safety-map dam — clay core (c'=20,
    phi'=20, gamma=20) in granular fill (0/40/21.5) on a hard base (200/45/24),
    reservoir el. 30 on the RIGHT face, dry 5-m cracked layer at the crest
    (tcrack_depth=5). Geometry fully labeled in Slide's Figure 42.1, including
    all six vertices of the diamond core: base (110,0)-(130,0), waist (88,16)/
    (152,18), top (110,49)-(130,49).

    The section is tiled directly as material-zone polygons (the SLOPE/W .gsz
    region set, "Baker and Leshchinsky - Earth Dam"), NOT as profile lines. The
    profile-line stack drew the granular shell's lower-right boundary as a single
    chord from the toe (265,0) to the right waist (152,18), which cut off the
    downstream toe wedge (152,18)-(152,0)-(265,0): that triangle carried no
    material and was excised from the domain, starving every reservoir-side
    failure surface of resisting weight. The explicit five-zone tiling closes it:

      - hard base:  (0,0)-(265,0)-(265,-10)-(0,-10)
      - clay core:  the upper diamond, waist line (88,16)-(152,18) up to the top
                    (110,49)-(130,49)
      - granular below core: the lower diamond, waist line down to the base
                    (110,0)-(130,0) (the fill wraps under the core's lower flanks)
      - granular shell, LEFT face: outer face (0,0)-(110,54), left half of the
                    crest cap, down the diamond's left flank to the base
      - granular shell, RIGHT face: right half of the cap, outer face
                    (130,54)-(265,0) to the toe, and the reclaimed toe wedge, up
                    the diamond's right flank

    Phreatic line: the downstream limb is the vendor polyline, which both source
    models carry identically — SLOPE/W's "Baker and Leschinsky - Earth Dam.gsz"
    piezometric surface reads (0,0)-(15.82035,2.035683)-(86.71558,6.05312), and
    RS2's Slide2-import model #042 reproduces it as (0,0)-(16,2)-(87,6) with a
    nodal pore-pressure field that is zero at the toe. The phreatic therefore
    exits AT the toe, at elevation 0, not above it. From the core's left face the
    line jumps to the labeled (88,16) and runs through the core to the reservoir
    at (145,30) — the elevation the manual states and the ponded-water load
    carries.
    Slide: circular (80x80 grid) Spencer 1.925; noncircular (random +
    optimization) 1.877; Baker 1.91 on the labeled Figure 42.2 surface, which is
    stored here as non_circ. With the toe wedge restored, XSLOPE reproduces the
    published cluster on all three reference surfaces (see the corpus page)."""
    from shapely.geometry import Polygon
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    fill = dict(base); fill.update(name='Granular fill', c=0.0, phi=40.0, gamma=21.5,
                                   gamma_sat=21.5, option='mc', u='piezo')
    core = dict(base); core.update(name='Clay core', c=20.0, phi=20.0, gamma=20.0,
                                   gamma_sat=20.0, option='mc', u='piezo')
    fill2 = dict(fill); fill2.update(name='Granular fill (below core)')
    hard = dict(base); hard.update(name='Hard base', c=200.0, phi=45.0, gamma=24.0,
                                   gamma_sat=24.0, option='mc', u='piezo')
    sd['materials'] = [fill, core, fill2, hard]
    # Profile input is replaced by explicit material-zone polygons: the shell is
    # split into left/right faces (meeting on the crest centerline x=120 through
    # the cap), the diamond into upper clay core + lower granular fill.
    sd['profile_lines'] = []
    sd.pop('max_depth', None)
    sd['polygons'] = [
        {'polygon': Polygon([(0.0, 0.0), (265.0, 0.0), (265.0, -10.0), (0.0, -10.0)]),
         'mat_id': 3},                                             # hard base
        {'polygon': Polygon([(88.0, 16.0), (110.0, 49.0), (130.0, 49.0), (152.0, 18.0)]),
         'mat_id': 1},                                             # clay core (upper diamond)
        {'polygon': Polygon([(88.0, 16.0), (110.0, 0.0), (130.0, 0.0), (152.0, 18.0)]),
         'mat_id': 2},                                             # granular below core (lower diamond)
        {'polygon': Polygon([(0.0, 0.0), (110.0, 54.0), (120.0, 54.0), (120.0, 49.0),
                             (110.0, 49.0), (88.0, 16.0), (110.0, 0.0)]),
         'mat_id': 0},                                             # granular shell, left face
        {'polygon': Polygon([(120.0, 54.0), (130.0, 54.0), (265.0, 0.0), (130.0, 0.0),
                             (152.0, 18.0), (130.0, 49.0), (120.0, 49.0)]),
         'mat_id': 0},                                             # granular shell, right face (incl. toe wedge)
    ]
    sd['gamma_water'] = 9.81
    sd['tcrack_depth'] = 5.0
    sd['tcrack_water'] = 0.0
    sd['piezo_line'] = [(0.0, 0.0), (15.82035, 2.035683), (86.71558, 6.05312),
                        (88.0, 16.0), (110.0, 22.3), (130.0, 25.8), (145.0, 30.0),
                        (265.0, 30.0)]
    sd['piezo_phreatic'] = False
    # reservoir el. 30 on the right face: waterline meets the 135:54 face at x=190
    sd['dloads'] = [[{'X': 190.0, 'Y': 30.0, 'Normal': 0.0},
                     {'X': 265.0, 'Y': 0.0, 'Normal': 9.81 * 30.0}]]
    sd['circular'] = True
    # circles[0] = Slide's printed critical (safety-map global minimum, Figure
    # 42.3 info box). With the downstream toe wedge restored (see the tiling
    # above) XSLOPE reads Spencer 1.926 here, matching Slide's 1.925 and the
    # published cluster (Baker 1.91, SLOPE/W-own 1.934). On SLOPE/W's OWN critical
    # circle (234.89,207.07,R=204.36) XSLOPE reads Spencer 1.939 vs SLOPE/W 1.934
    # on the identical surface, with total sliding-mass weight ~56,020 vs SLOPE/W's
    # 56,127. B&L (2001, p.142) and the .gsz both use total unit weight + explicit
    # pore pressure from the phreatic surface (no buoyant weights).
    sd['circles'] = [{'Xo': 233.762, 'Yo': 188.495, 'Depth': 188.495 - 187.195, 'R': 187.195}]
    # Baker's noncircular surface, fully labeled in Figure 42.2
    # Slide prints its endpoints pulled slightly inside the ground, and the top
    # of the surface enters via the 5-m tension crack at (117,49): extend both
    # construction ends past the ground so the clip + tension-crack machinery
    # reproduces Baker's surface exactly ((110,54) is the drawn crack wall).
    sd['non_circ'] = [
        {'X': 112.33, 'Y': 54.6, 'Movement': 'Free'},
        {'X': 117.0, 'Y': 49.0, 'Movement': 'Horiz'},
        {'X': 122.0, 'Y': 43.0, 'Movement': 'Horiz'},
        {'X': 134.0, 'Y': 33.0, 'Movement': 'Horiz'},
        {'X': 145.0, 'Y': 24.0, 'Movement': 'Horiz'},
        {'X': 149.0, 'Y': 22.0, 'Movement': 'Horiz'},
        {'X': 162.0, 'Y': 17.0, 'Movement': 'Horiz'},
        {'X': 174.0, 'Y': 13.0, 'Movement': 'Horiz'},
        {'X': 185.0, 'Y': 11.0, 'Movement': 'Horiz'},
        {'X': 243.0, 'Y': 3.0, 'Movement': 'Horiz'},
        {'X': 264.0, 'Y': 0.79, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp042.xlsx'))
    return 'vp042.xlsx'


def vp043():
    """Slide #43 / Baker (2001): planar (Culmann) failure through the toe of
    a steep homogeneous slope (c'=30, phi'=30, gamma=20, dry), evaluated on the
    critical plane that daylights at X = x/H = 0.85 on the backslope.

    Geometry is pinned to the SLOPE/W model for the same problem (GeoStudio
    manual sec. 2.26, benchmarks/geostudio/build_gs2_26.py): H = 10 m, crest
    offset 2.5 m -> face angle atan(10/2.5) = 75.96 deg, backslope flat to
    x = 20. The critical slip plane runs from the toe (0,0) to the daylight
    point (8.5, 10) -- inclination atan(10/8.5) = 49.6 deg, matching Slide's
    reported critical-plane angle (~49.5 deg). Both endpoints lie exactly on
    the ground surface, so no construction apron is needed.

    The earlier build inferred a 3.0 m crest offset (face 73.3 deg) from the
    manual's unlabeled figure and read Spencer ~1.43 against the ~1.35
    references; reading the exact 2.5 m offset out of the SLOPE/W model resolves
    the discrepancy. Slide/RocPlane/Baker report ~1.35 (Slide circular 1.329)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Material 1', c=30.0, phi=30.0, gamma=20.0, option='mc', u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (2.5, 10.0), (20.0, 10.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['circular'] = False
    sd['circles'] = []
    # Critical planar surface: toe (0,0) to the daylight point at x/H=0.85
    # (8.5, 10) on the flat backslope -- the SLOPE/W critical plane.
    sd['non_circ'] = [
        {'X': 0.0, 'Y': 0.0, 'Movement': 'Free'},
        {'X': 8.5, 'Y': 10.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp043.xlsx'))
    return 'vp043.xlsx'


def _vp077_slope_data():
    """Slide #77 / D&W (2005) Fig. 7.24 (2014 ed. Fig. 7.37): symmetric earth dam
    with a thick clay core on an impervious foundation, pond el. 315. Exact
    geometry from D&W's coordinate-labeled figure (mirrored left-to-right into
    Slide's frame, x_s = x_dw + 1240.5): shell faces 2.75:1 from the toes to the
    80-ft crest at el. 338; core is a trapezoid, base (293.75,127)-(946.75,127),
    1.5:1 faces, 50-ft top at el. 328 (the Slide figure omits the core-top
    labels; the core does NOT reach the crest). Core c'=0, phi'=20, gamma=120,
    k=1.67e-7 ft/s; shell c'=0, phi'=38, gamma=140, k=1.67e-5 (D&W: 1e-5 and
    1e-3 ft/min). Both zones c'=0, so the global critical is a shallow toe skin;
    the benchmark targets the DEEP surface tangent to the base at el. 127."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    # h0=-5, i.e. the unsat front spans roughly one element of the 8-ft seepage
    # mesh — the sharpest front the mesh can resolve, which is the closest
    # converged approximation to the classical free-surface idealization the
    # published values assume. (At the VP76-style h0=-1 the front is sub-grid on
    # this 211-ft dam and the Picard iteration never converges; softer fronts
    # converge but bias u low: Spencer reads 1.753/1.737/1.724/1.715 at
    # h0=-20/-10/-5/-2 against Slide's 1.724.) The sidecar is generated on a
    # tri3 mesh: tri6 midside kr sampling whips the front and never converges.
    shell = dict(base); shell.update(name='Shell', c=0.0, phi=38.0, gamma=140.0,
                                     gamma_sat=140.0, option='mc', u='piezo',
                                     k1=1.67e-5, k2=1.67e-5, alpha=0.0, kr0=0.001, h0=-5.0)
    core = dict(base); core.update(name='Core', c=0.0, phi=20.0, gamma=120.0,
                                   gamma_sat=120.0, option='mc', u='piezo',
                                   k1=1.67e-7, k2=1.67e-7, alpha=0.0, kr0=0.001, h0=-5.0)
    sd['materials'] = [shell, core]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 127.0), (580.25, 338.0), (660.25, 338.0), (1240.5, 127.0)]},
        {'mat_id': 1, 'coords': [(0.0, 127.0), (293.75, 127.0), (595.25, 328.0),
                                 (645.25, 328.0), (946.75, 127.0), (1240.5, 127.0)]},
    ]
    sd['max_depth'] = 127.0
    sd['gamma_water'] = 62.4
    # pond on the upstream face: hydrostatic, zero at the waterline (517, 315)
    sd['dloads'] = [[{'X': 0.0, 'Y': 127.0, 'Normal': 62.4 * (315.0 - 127.0)},
                     {'X': 517.0, 'Y': 315.0, 'Normal': 0.0}]]
    sd['circular'] = True
    sd['non_circ'] = []
    return sd


def vp077a():
    """Slide #77 case 1: pore pressures from an FE seepage analysis (u='seep').
    Specified head 315 on the submerged upstream face; downstream face is an
    exit face; impervious foundation (no-flow). Deep base-tangent circle =
    Slide's printed critical (center (1014.413, 677.859), R=550.859, bottom at
    exactly el. 127). Slide circular Bishop 1.658 / Spencer 1.724; D&W reference
    1.62 / 1.69; D&W Table 7.9 Spencer spread (FE u): UTEXAS 1.69 / SLIDE 1.70 /
    SLOPE-W 1.67 / PHASE2 SRF 1.57."""
    sd = _vp077_slope_data()
    for m in sd['materials']:
        m['u'] = 'seep'
    sd['piezo_line'] = []
    sd['seepage_bc'] = {
        'specified_heads': [{'head': 315.0, 'coords': [(0.0, 127.0), (517.0, 315.0)]}],
        'exit_face': [(660.25, 338.0), (1240.5, 127.0)],
    }
    sd['circles'] = [{'Xo': 1014.413, 'Yo': 677.859, 'Depth': 127.0, 'R': 550.859}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp077a.xlsx'))
    return 'vp077a.xlsx'


def vp077b():
    """Slide #77 case 2: the piezometric-line approximation. The polyline is
    Slide's own drawn line, extracted from Figure 77.2 by axis-tick-calibrated
    vertex-circle detection (the labeled pond point measures (517.2, 315.1),
    validating the affine): flat at the pond to the upstream face, into the
    core exactly on its 1.5:1 face at (572, 312.4), straight descent through
    the core, out near the face at (886, 162.5)/(898, 159.6), a gentle run
    across the downstream shell, daylighting exactly on the 2.75:1 face at
    (1182, 148), then down the face to the toe. Deep circle = Slide's printed
    case-2 critical (center (1037.847, 710.959), R=583.959, bottom el. 127.0).
    Slide circular Bishop 1.584 / Spencer 1.648; D&W reference 1.67."""
    sd = _vp077_slope_data()
    sd['piezo_line'] = [(0.0, 315.0), (517.0, 315.0), (572.0, 312.4), (835.0, 184.0),
                        (886.0, 162.5), (898.0, 159.6), (1182.3, 148.0), (1240.5, 127.0)]
    sd['piezo_phreatic'] = False
    sd['circles'] = [{'Xo': 1037.847, 'Yo': 710.959, 'Depth': 127.0, 'R': 583.959}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp077b.xlsx'))
    return 'vp077b.xlsx'


def vp078():
    """Slide #78 / Duncan & Wright (2005) Fig. 14.3: pure-cohesive slope
    (c=1000 psf, phi=0, gamma=100 pcf), 50-ft slope at 1:0.8 over a 30-ft
    foundation (labeled figure: (0,30)-(90,30)-(130,80)-(240,80), base y=0).
    Slide, 30-ft foundation: toe circle Bishop 1.126 (D&W reference 1.124);
    base-tangent circle Bishop 1.141 / Spencer 1.139. The free circular
    search finds the base-tangent family."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Material 1', c=1000.0, phi=0.0, gamma=100.0, option='mc', u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 30.0), (90.0, 30.0), (130.0, 80.0), (240.0, 80.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 105.0, 'Yo': 110.0, 'Depth': 0.0, 'R': 110.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp078.xlsx'))
    return 'vp078.xlsx'


def _vp078_variant(ground, left_x, crest_x_r, out):
    """Duncan & Wright Fig 14.3 pure-cohesive slope with a DEEPER foundation.
    Same 50-ft 1:0.8 slope and material (c=1000 psf, phi=0, gamma=100 pcf); the
    firm base stays at y=0 and the foundation surface is RAISED so the base sits
    a greater depth below the toe. Geometry is RS2's own external boundary read
    verbatim from the vendor .fez (#047_02 H=46.5 ft, #047_03 H=60 ft): base
    y=0, toe-flat at the foundation-top elevation, 1:0.8 face over 40 ft, crest
    flat to the right edge."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Material 1', c=1000.0, phi=0.0, gamma=100.0, option='mc', u='none')
    sd['materials'] = [m]
    sd['profile_lines'] = [{'mat_id': 0, 'coords': ground}]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, out))
    return out


def vp078b():
    """D&W Fig 14.3, 46.5-ft foundation (RS2 #047_02). Base y=0, toe-flat y=46.5,
    face (90,46.5)->(130,96.5), crest to x=240. RS2 SSR 1.02."""
    return _vp078_variant([(0.0, 46.5), (90.0, 46.5), (130.0, 96.5), (240.0, 96.5)],
                          0.0, 240.0, 'vp078b.xlsx')


def vp078c():
    """D&W Fig 14.3, 60-ft foundation (RS2 #047_03). Base y=0, toe-flat y=60,
    face (90,60)->(130,110), crest to x=270; domain extended left to x=-10 (RS2's
    own external boundary). RS2 SSR 1.02."""
    return _vp078_variant([(-10.0, 60.0), (90.0, 60.0), (130.0, 110.0), (270.0, 110.0)],
                          -10.0, 270.0, 'vp078c.xlsx')


def vp079():
    """Slide #79 / Duncan & Wright (2005) Fig. 14.4: cohesionless embankment
    (c=0, phi=30, gamma=120) on a phi=0 foundation (c=450 psf, 20 ft thick).
    Labeled figure: (0,20)-(40,20)-(78,35)-(130,35), base y=0. Deep circle
    tangent to the base: Slide Bishop 1.412 / Spencer 1.400; D&W 1.40. The
    shallow infinite-slope mechanism is tan(30)/tan(21.5) = 1.46."""
    sd = load_slope_data(ACADS_1A)
    m0 = dict(sd['materials'][0]); m1 = dict(sd['materials'][0])
    m0.update(name='Embankment', c=0.0, phi=30.0, gamma=120.0, option='mc', u='none')
    m1.update(name='Foundation', c=450.0, phi=0.0, gamma=120.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 20.0), (40.0, 20.0), (78.0, 35.0), (130.0, 35.0)]},
        {'mat_id': 1, 'coords': [(0.0, 20.0), (130.0, 20.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 60.0, 'Yo': 60.0, 'Depth': 0.0, 'R': 60.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp079.xlsx'))
    return 'vp079.xlsx'


# RS2 Part IV VP81 case 1 (deep)'s SSR Exclusion Area, read verbatim from the vendor
# model's SSR_polygonal_zones block (rs2_ssr_zones.py): a small block, 2.7% of the
# domain, under the embankment face. The ring repeats its first vertex.
_VP081_SSR_EXCLUSION = [
    (35.0, 15.0), (39.1558, 15.0), (71.1539, 29.9985), (73.0, 34.0), (70.5576, 35.7621),
    (37.864, 20.0612), (35.0, 15.0)]


def vp081():
    """Slide #81 / Duncan & Wright (2005) Fig. 14.7: embankment (c=0,
    phi=30, gamma=124) on a phi=0 foundation (c=500 psf, gamma=98, 15 ft).
    Labeled figure: (0,15)-(35,15)-(73,34)-(128,34), base y=0. Deep circle
    tangent to the base: Slide Bishop 1.230 / Spencer 1.209; D&W 1.21.

    Carries the SSR Exclusion Area of RS2's own deep-case model
    ('slope stability #081_-_duncan_page220_figure_14-7_deep.fez', verbatim) as an
    'ssr elastic' zone, RS2's own treatment of an exclusion area
    (rs2_ssr_zones.ssr_overlays). The overlay is finite element only: it is never
    meshed and never sliced."""
    from rs2_ssr_zones import ssr_overlays
    sd = load_slope_data(ACADS_1A)
    m0 = dict(sd['materials'][0]); m1 = dict(sd['materials'][0])
    m0.update(name='Embankment', c=0.0, phi=30.0, gamma=124.0, option='mc', u='none')
    m1.update(name='Foundation', c=500.0, phi=0.0, gamma=98.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 15.0), (35.0, 15.0), (73.0, 34.0), (128.0, 34.0)]},
        {'mat_id': 1, 'coords': [(0.0, 15.0), (128.0, 15.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 55.0, 'Yo': 55.0, 'Depth': 0.0, 'R': 55.0}]
    sd['non_circ'] = []
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP081_SSR_EXCLUSION, True)])
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp081.xlsx'))
    return 'vp081.xlsx'


def vp061a():
    """Slide #61, power-curve case / Baker (2003) ex. 3: London clay
    tau = 3.39344*(sigma'+0.152)^0.6 (Baker A=0.535, n=0.6, T=0.0015) on
    the same 43-deg, H=6 slope as #44. Slide: Janbu simplified 1.348,
    Spencer 1.468; Baker's non-linear solution 1.48 (sigma_max 21.4)."""
    sd = _baker1_slope_data()
    sd['materials'][0].update(name='London clay (power)', c=0.0, phi=0.0,
                              gamma=18.0, option='pow', pow_a=3.39344,
                              pow_b=0.6, pow_c=0.0, pow_d=0.152, u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp061a.xlsx'))
    return 'vp061a.xlsx'


def vp061b():
    """Slide #61, Mohr-Coulomb case: the fitted M-C envelope c'=6.0,
    phi'=32 (Baker's London-clay fit). Slide: Janbu simplified 1.291,
    Spencer 1.366; Baker 1.35 (sigma_max 27.5)."""
    sd = _baker1_slope_data()
    sd['materials'][0].update(name='London clay (MC)', c=6.0, phi=32.0,
                              gamma=18.0, option='mc', u='none')
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp061b.xlsx'))
    return 'vp061b.xlsx'


def vp025():
    """Slide #25 / Chen & Shao (1988): Prandtl's weightless bearing-capacity
    mechanism on a 60-deg, 10-m slope (c=49 kPa, phi=0, gamma=1e-6), strip
    load q=149.31 kPa over 10 m on the crest. Surface = active 45-deg wedge
    from the load's right edge, circular fan centered on the load's left
    edge (R=7.071, tangent to both straight segments), exit through the
    face at Slide's printed (0.773, 1.340). Theoretical FS=1.0; Slide
    Spencer 1.051 (Chen & Shao 1.05); their M-P 1.009 uses a custom f(x)."""
    import numpy as np
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='weightless clay', c=49.0, phi=0.0, gamma=1e-6, option='mc', u='none')
    sd['materials'] = [m]
    xc = 10.0 / np.tan(np.radians(60.0))   # crest edge x = 5.7735
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-3.0, 0.0), (0.0, 0.0), (xc, 10.0), (20.0, 10.0)]},
    ]
    sd['max_depth'] = -2.0
    sd['gamma_water'] = 9.81
    sd['dloads'] = [[
        {'X': xc, 'Y': 10.0, 'Normal': 149.31},
        {'X': xc + 10.0, 'Y': 10.0, 'Normal': 149.31},
    ]]
    sd['circular'] = False
    sd['circles'] = []
    # Prandtl surface: exit point (printed), tangent line to the fan arc,
    # arc to the apex (10.774, 5), 45-deg line to the load's right edge
    C = np.array([xc, 10.0]); R = 10.0 / np.sqrt(2.0)
    P = np.array([0.773, 1.340])
    d = C - P; L2 = d @ d; t2 = L2 - R * R
    # lower tangent point from external point P
    a = t2 / L2; b = R * np.sqrt(t2) / L2
    T1 = P + a * d + b * np.array([d[1], -d[0]])
    ang1 = np.arctan2(*(T1 - C)[::-1])
    ang2 = np.arctan2(-5.0, 5.0)   # apex (xc+5, 5)
    pts = [(-0.05, 2.05), tuple(P)]
    for t in np.linspace(ang1, ang2, 13):
        pts.append((C[0] + R * np.cos(t), C[1] + R * np.sin(t)))
    pts += [(xc + 10.0, 10.0), (xc + 10.3, 10.3)]
    sd['non_circ'] = [{'X': round(x, 4), 'Y': round(y, 4), 'Movement': 'Free'} for x, y in pts]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp025.xlsx'))
    return 'vp025.xlsx'


def vp026():
    """Slide #26 / Prandtl bearing-capacity test prism (Chen & Shao lineage,
    the flat-ground twin of #25): weightless c=20 phi=0 soil, UDL 102.83
    kN/m2 over x in (-5, 5) on flat ground at el 10, evaluated on the exact
    Prandtl mechanism: 45-degree wedges joined by a 90-degree fan centered on
    the edge of the load at (5, 10), radius sqrt(50), which bottoms at y = 2.929.
    Geometry from the RS2 manual's problem #21 (same problem, fully
    specified). Targets: theory FS = 1.0, Slide2 Spencer 0.941 on this
    surface, SLOPE/W Morgenstern-Price 0.960, RS2 SSR 1.01. Elastic constants carried for the RS2-21 SSR tag
    that shares this file (SSRM 1.011 at 0.8 m, converging on theory)."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='soil', c=20.0, phi=0.0, gamma=1e-6, gamma_sat=1e-6,
             option='mc', u='none', E=1e5, nu=0.3, psi=0.0)
    sd['materials'] = [m]
    sd['profile_lines'] = [{'mat_id': 0, 'coords': [(-20.0, 10.0), (20.0, 10.0)]}]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['dloads'] = [[{'X': -5.0, 'Y': 10.0, 'Normal': 102.83},
                     {'X': 5.0, 'Y': 10.0, 'Normal': 102.83}]]
    sd['piezo_line'] = []
    sd['circular'] = False
    sd['circles'] = []
    # end segments extended past the flat ground: endpoints exactly ON the
    # ground line are tangents, not crossings (the vp060 lesson)
    # the fan is drawn with a point every 7.5 degrees; one every 1.5 degrees
    # moves Spencer 0.1%
    fan = [(5.0 + math.sqrt(50.0) * math.cos(math.radians(t)),
            10.0 + math.sqrt(50.0) * math.sin(math.radians(t)))
           for t in (-135.0 + 7.5 * i for i in range(13))]
    pts = [(-5.05, 10.05)] + fan + [(15.05, 10.05)]
    sd['non_circ'] = [{'X': round(float(x), 4), 'Y': round(float(y), 4),
                       'Movement': 'Free'} for x, y in pts]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp026.xlsx'))
    return 'vp026.xlsx'


def _vp027_slope_data(zero_strength_cap=True):
    """Slide #27 / XSTABL v5 manual (Sharma 1996) via Malkawi et al. (2001):
    two-material slope over undulating bedrock (polygon-mode bottom), zero-
    strength cap layer, water table, soil 1 with distinct moist/saturated
    unit weights (116.4/124.2 pcf). Specified circle (59.52, 219.21,
    R=157.68): Slide Bishop 1.396 / Spencer 1.402; XSTABL 1.397 / 1.403.
    Slide and XSTABL apply the phreatic-inclination (Hu) correction (u reduced
    by cos^2 of the local phreatic slope), so the piezo line is declared
    Type='phreatic' — xslope applies it in the LEM and the FEM alike. The water
    table was pixel-traced from the labeled figure (ground-coincident to
    x=63, then departing below the ground line).

    zero_strength_cap=False gives the crest cap Soil 1's strength, for the SSRM
    variant: a c=0, phi=0 Mohr-Coulomb region has a NULL yield surface, so
    dividing its strength by any reduction factor leaves it at zero and it can
    never carry deviatoric stress. That is a limit-equilibrium idealization
    (the cap is dead weight riding above the failure surface) with no continuum
    equivalent — as built, the SSRM correctly reports no equilibrium at any F.
    """
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)
    base = dict(sd['materials'][0])
    m1 = dict(base); m2 = dict(base)
    m1.update(name='Soil 1', c=500.0, phi=14.0, gamma=116.4, gamma_sat=124.2,
              option='mc', u='piezo', E=2.0e6, nu=0.3, psi=0.0)
    if zero_strength_cap:
        m2.update(name='Soil 2 (zero strength)', c=0.0, phi=0.0)
    else:
        m2.update(name='Soil 2 (cap, Soil 1 strength)', c=500.0, phi=14.0)
    m2.update(gamma=116.4, gamma_sat=116.4, option='mc', u='piezo',
              E=2.0e6, nu=0.3, psi=0.0)
    sd['materials'] = [m1, m2]
    bedrock = [(0.0, 15.0), (29.0, 24.0), (51.0, 26.0), (78.0, 56.0),
               (94.0, 65.0), (113.0, 64.0), (133.0, 56.0), (161.0, 58.0),
               (200.0, 76.0)]
    ground_lo = [(0.0, 68.0), (22.0, 67.0), (38.0, 63.0), (63.0, 73.0), (101.0, 88.0)]
    zones = [
        (0, bedrock + [(200.0, 99.0)] + ground_lo[::-1]),
        (1, [(101.0, 88.0), (200.0, 99.0), (200.0, 110.0), (138.0, 103.0)]),
    ]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': mid} for mid, p in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['profile_lines'] = []
    sd['max_depth'] = 15.0
    sd['gamma_water'] = 62.4
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['dloads'] = []; sd['line_loads'] = []; sd['pile_lines'] = []
    sd['reinforcement_lines'] = []; sd['reinforce_lines'] = []
    sd['piezo_phreatic'] = True   # XSTABL/Slide phreatic (Hu) correction
    sd['piezo_line'] = [(0.0, 68.0), (22.0, 67.0), (38.0, 63.0), (63.0, 73.0),
                        (80.0, 78.6), (95.0, 81.8), (110.0, 84.5), (125.0, 86.9),
                        (155.0, 90.2), (185.0, 93.1), (200.0, 94.5)]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 59.52, 'Yo': 219.21, 'Depth': 219.21 - 157.68, 'R': 157.68}]
    sd['non_circ'] = []
    return sd


def vp027():
    """Slide #27 as published — zero-strength cap. LEM only (see
    _vp027_slope_data)."""
    sd = _vp027_slope_data(zero_strength_cap=True)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp027.xlsx'))
    return 'vp027.xlsx'


def vp027_fem():
    """SSRM variant of Slide #27 (= RS2 #22, published SSR 1.52), rebuilt to the
    RS2 vendor .fez (`slope stability #022.fez`). The vendor does NOT mesh the
    crest cap as a material; it applies the cap's dead weight as two boundary
    distributed loads on a single-material continuum:

      - a triangular taper 0 -> 1280 psf over the crest from x=101 to x=137.997
        (the cap thinning to zero at the crest edge), and
      - a uniform 1280 psf from x=137.997 to x=200 (11 ft of fill at 116.4 pcf).

    The continuum carries a single constant total unit weight gamma = 124.2 pcf
    (the vendor's value everywhere, no moist/saturated split), with the pore
    pressure supplied explicitly by the phreatic (Hu-corrected) water table read
    from the vendor .fez's 9-vertex piezo line."""
    from xslope.fileio import build_ground_surface_from_polygons
    sd = _vp027_slope_data(zero_strength_cap=False)
    # single continuum at the vendor's constant total unit weight
    m = dict(sd['materials'][0])
    m.update(name='soil', gamma=124.2, gamma_sat=124.2)
    sd['materials'] = [m]
    # drop the meshed cap polygon; keep only the Soil-1 continuum (tops at (200,99))
    sd['polygons'] = [{'polygon': p['polygon'], 'mat_id': 0}
                      for p in sd['polygons'] if p['mat_id'] == 0]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    # the cap weight as the vendor's two crest surcharge loads (continuous:
    # 0 at the crest edge x=101, 1280 psf from x=137.997 to the right edge).
    # Both are declared `type: "vertical"` in the vendor .fez — dead weight, no
    # horizontal component — and are carried as such (v21 Direction). The loaded
    # crest runs (101, 88) -> (200, 99), an inclination of 6.34 deg, so applying the
    # same resultant perpendicular to the surface instead would add a horizontal
    # thrust of tan 6.34 deg = 11.1% of the surcharge, directed into the hill and
    # against the sliding direction.
    sd['dloads'] = [
        [{'X': 101.0, 'Y': 88.0, 'Normal': 0.0},
         {'X': 137.997, 'Y': 92.111, 'Normal': 1280.0}],
        [{'X': 137.997, 'Y': 92.111, 'Normal': 1280.0},
         {'X': 200.0, 'Y': 99.0, 'Normal': 1280.0}],
    ]
    sd['dload_dirs'] = ['vertical', 'vertical']
    # vendor .fez piezo line (9 vertices) - ~1-1.7 ft below the earlier trace
    sd['piezo_line'] = [(0.0, 68.0), (22.0, 67.0), (38.0, 63.0),
                        (63.027, 72.931), (83.0, 78.0), (104.0, 82.0),
                        (122.0, 85.0), (140.0, 87.0), (200.0, 93.0)]
    sd['circles'] = []
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp027_fem.xlsx'))
    return 'vp027_fem.xlsx'


def _dw145_slope_data():
    """Duncan & Wright (2005) Fig. 14.5 (Slide #80): embankment (c=1,
    phi=35, gamma=120) over five flat foundation layers alternating
    phi=0 clays and c~0 sands (950/0/110, 1/32/122, 500/0/98, 1/37/131,
    600/0/103), all labeled in Slide's figure. Imperial units."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Embankment', 1.0, 35.0, 120.0), ('Foundation I', 950.0, 0.0, 110.0),
             ('Foundation II', 1.0, 32.0, 122.0), ('Foundation III', 500.0, 0.0, 98.0),
             ('Foundation IV', 1.0, 37.0, 131.0), ('Foundation V', 600.0, 0.0, 103.0)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='none')
        sd['materials'].append(m)
    tops = [
        [(0.0, 60.0), (80.0, 60.0), (205.0, 110.0), (330.0, 110.0)],
        [(0.0, 60.0), (330.0, 60.0)],
        [(0.0, 45.0), (330.0, 45.0)],
        [(0.0, 35.0), (330.0, 35.0)],
        [(0.0, 25.0), (330.0, 25.0)],
        [(0.0, 20.0), (330.0, 20.0)],
    ]
    sd['profile_lines'] = [{'mat_id': i, 'coords': c} for i, c in enumerate(tops)]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['non_circ'] = []
    return sd


def vp080a():
    """Slide #80 case 1: circle from (142,147) tangent to the foundation
    top (R=87). Slide Bishop 2.549 / Spencer 2.545; D&W 2.56."""
    sd = _dw145_slope_data()
    sd['circles'] = [{'Xo': 142.0, 'Yo': 147.0, 'Depth': 60.0, 'R': 87.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp080a.xlsx'))
    return 'vp080a.xlsx'


def vp080b():
    """Slide #80 case 2: circle tangent to the 15-ft-depth line (R=102).
    Slide Bishop 1.398 / Spencer 1.359; D&W 1.35."""
    sd = _dw145_slope_data()
    sd['circles'] = [{'Xo': 142.0, 'Yo': 147.0, 'Depth': 45.0, 'R': 102.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp080b.xlsx'))
    return 'vp080b.xlsx'


def vp074():
    """Slide #74 / Duncan & Wright (2005) Fig. 7.12: 100-ft sand embankment
    (c=0, phi=40, gamma=140) on a 50-ft saturated clay foundation (c=2500,
    phi=0, gamma=140). Labeled figure: (100,50)-(300,150) crest to (400,150),
    down to (600,50); base y=0. Circular search: D&W Bishop 1.22 / Spencer
    1.19; Slide 1.228 / 1.201 (Janbu simplified 1.079, D&W 1.07)."""
    sd = load_slope_data(ACADS_1A)
    m0 = dict(sd['materials'][0]); m1 = dict(sd['materials'][0])
    m0.update(name='Sand', c=0.0, phi=40.0, gamma=140.0, option='mc', u='none')
    m1.update(name='Saturated clay', c=2500.0, phi=0.0, gamma=140.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 50.0), (100.0, 50.0), (300.0, 150.0),
                                 (400.0, 150.0), (600.0, 50.0), (700.0, 50.0)]},
        {'mat_id': 1, 'coords': [(0.0, 50.0), (700.0, 50.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 250.0, 'Yo': 260.0, 'Depth': 10.0, 'R': 250.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp074.xlsx'))
    return 'vp074.xlsx'


def vp063():
    """Slide #63 / Loukidis, Bandini & Salgado (2003) example 2: 3-layer dry
    slope at the paper's critical seismic coefficient kc = 0.155 (kc is
    defined by FS = 1). Geometry from Fig 63.1's vertex dots
    (tick-calibrated per axis; the 2:1 and 2.5:1 faces and both 22:1 layer
    interfaces reproduce to <1%). Slide's bench is 12 m wide (x 60-72, crest
    at 109.5 = 72 + 2.5*15); the paper figure annotates 8 m, and Slide's
    model is the FS target here. The noncircular seed passes through the
    layer-2/3 daylight point (35.8, 27.9), which the manual identifies as a
    point on the critical surface and pins with search limits. Targets:
    Loukidis (log-spiral) 1.000, Slide (path search + MC optimization)
    0.991; xslope Spencer 1.001 / Janbu 0.999."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, phi, g in [('top', 4.0, 30.0, 17.0),
                            ('middle', 25.0, 15.0, 19.0),
                            ('bottom', 15.0, 45.0, 19.0)]:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=g, gamma_sat=g,
                 option='mc', u='none')
        sd['materials'].append(m)
    d23 = (35.8, 27.9)     # layer-2/3 daylight on the 2:1 face
    d12 = (74.7, 41.08)    # layer-1/2 daylight on the 2.5:1 face
    ground = [(-30.0, 20.0), (20.0, 20.0), d23, (60.0, 40.0), (72.0, 40.0),
              d12, (109.5, 55.0), (150.0, 55.0)]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': list(ground)},
        {'mat_id': 1, 'coords': [(-30.0, 20.0), (20.0, 20.0), d23,
                                 (60.0, 40.0), (72.0, 40.0), d12,
                                 (150.0, 44.50)]},
        {'mat_id': 2, 'coords': [(-30.0, 20.0), (20.0, 20.0), d23,
                                 (150.0, 33.09)]},
    ]
    sd['max_depth'] = -25.0
    sd['gamma_water'] = 9.81
    sd['k_seismic'] = 0.155
    sd['dloads'] = []
    sd['circular'] = False
    sd['circles'] = []
    sd['non_circ'] = [
        {'X': 35.8, 'Y': 27.9, 'Movement': 'Free'},
        {'X': 55.0, 'Y': 30.0, 'Movement': 'Horiz'},
        {'X': 75.0, 'Y': 34.0, 'Movement': 'Horiz'},
        {'X': 95.0, 'Y': 42.0, 'Movement': 'Horiz'},
        {'X': 118.0, 'Y': 55.0, 'Movement': 'Free'},
    ]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp063.xlsx'))
    return 'vp063.xlsx'


def vp064():
    """Slide #64 / USACE EM 1110-2-1902 Figure 4-1: end-of-construction
    Spencer hand-check dam. Symmetric 50-ft embankment at 4H:1V (crest
    x=-5..5, toes at +-205), 10-ft sand blanket over foundation clay
    (-10..-37) and rock (-37..-40), embankment core trench through the sand
    at x=-17..17, groundwater at the sand top (el 0, dipping through the
    trench), 7-ft crest tension crack. Undrained strengths: embankment
    1000/5 (115/120 pcf), sand 0/35 (125/130), clay 3000/0 (110/115), rock
    0/45 (160/165). Specified circle: center (102, 163), tangent to el 0
    (R=163). USACE Spencer 2.44; Slide Bishop 2.447 / Spencer 2.445 /
    Janbu corrected 2.430. xslope Spencer 2.488 (+1.8%; Slide's figure is
    vertex-unlabeled, so the crest/toe placement carries a small
    uncertainty)."""
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)   # polygon mode: the sand blanket must tile
    base = dict(sd['materials'][0])
    # USACE Fig 4-1 unit weights: moist above the water table / saturated below,
    # both total (S.G. Wright: explicit water, never buoyant). This is the source
    # problem's formulation; the RS2 Slide2-Import .fez collapses it to a single
    # bulk value, but that conversion is not the native Part IV model that
    # published SSR 2.37 (which the tiling-fix diagnostic reproduces at moist/sat).
    props = [('Embankment', 1000.0, 5.0, 115.0, 120.0),
             ('Sand', 0.0, 35.0, 125.0, 130.0),
             ('Foundation Clay', 3000.0, 0.0, 110.0, 115.0),
             ('Rock', 0.0, 45.0, 160.0, 165.0)]
    sd['materials'] = []
    for name, c, phi, gm, gs in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gm, gamma_sat=gs,
                 option='mc', u='piezo')
        sd['materials'].append(m)
    # 4H:1V embankment (50 ft high, crest half-width 17, toes at +-217; the run
    # 217-17 = 200 = 4x50 is exactly 4:1, matching USACE Fig 4-1 and the slice
    # table), core trench through the sand narrowing to +-8 at the clay (el -10),
    # clay/rock contact at -37. POLYGON mode so the sand blanket tiles on BOTH
    # sides of the trench -- the profile-line stack pinched it to zero thickness
    # at the trench and get_material_polygons dropped the downstream wedge,
    # leaving a void that blocked the FEM SSRM.
    # NOTE ON THE VENDOR TENSION ZONE: '#064.fez' fills the crest block (x +-16,
    # el 43-50 against its own crest) with a T = 0 twin of the embankment -- how RS2
    # imports Slide's 7-ft crest crack. Carried as its own material here, the SSRM
    # reads 2.331 against the 2.369 locked below, moving the row off RS2's own SSR
    # 2.37 rather than onto it, so the crack stays stated the LEM way through
    # tcrack_depth and the zone is recorded in rs2.md instead.
    embankment = [(-17.0, 50.0), (17.0, 50.0), (217.0, 0.0), (17.0, 0.0),
                  (8.0, -10.0), (-8.0, -10.0), (-17.0, 0.0), (-217.0, 0.0)]
    sand_up = [(-225.0, 0.0), (-17.0, 0.0), (-8.0, -10.0), (-225.0, -10.0)]
    sand_dn = [(17.0, 0.0), (225.0, 0.0), (225.0, -10.0), (8.0, -10.0)]
    clay = [(-225.0, -10.0), (225.0, -10.0), (225.0, -37.0), (-225.0, -37.0)]
    rock = [(-225.0, -37.0), (225.0, -37.0), (225.0, -40.0), (-225.0, -40.0)]
    zones = [(0, embankment), (1, sand_up), (1, sand_dn), (2, clay), (3, rock)]
    sd['polygons'] = [{'polygon': Polygon(p), 'mat_id': mid} for mid, p in zones]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['profile_lines'] = []
    sd['max_depth'] = -40.0
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['gamma_water'] = 62.4
    sd['tcrack_depth'] = 7.0
    sd['piezo_line'] = [(-225.0, 0.0), (-17.0, 0.0), (-8.0, -10.0),
                        (8.0, -10.0), (17.0, 0.0), (225.0, 0.0)]
    sd['dloads'] = []
    sd['circular'] = True
    sd['circles'] = [{'Xo': 102.0, 'Yo': 163.0, 'Depth': 0.0, 'R': 163.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp064.xlsx'))
    return 'vp064.xlsx'


def _vp067_slope_data():
    """vp067's model (see vp067) without its specified circle: the embankment on
    one undrained foundation, base el 0."""
    sd = load_slope_data(ACADS_1A)
    m0 = dict(sd['materials'][0]); m1 = dict(sd['materials'][0])
    m0.update(name='Embankment', c=1780.0, phi=5.0, gamma=135.0, option='mc', u='none')
    m1.update(name='Foundation', c=1600.0, phi=2.0, gamma=127.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-100.0, 100.0), (0.0, 100.0), (174.0, 158.0),
                                 (257.0, 191.0), (301.0, 191.0), (400.0, 150.0)]},
        {'mat_id': 1, 'coords': [(-100.0, 100.0), (400.0, 100.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = []
    sd['non_circ'] = []
    return sd


def vp067():
    """Slide #67 / USACE EM 1110-2-1902 example F-5: end-of-construction
    embankment on an undrained fine-grained foundation. Labeled figure:
    ground (-100,100)-(0,100)-(174,158)-(257,191)-(301,191)-(400,150),
    foundation top el 100, base el 0. Embankment c=1780 psf, phi=5,
    gamma=135; foundation c=1600, phi=2, gamma=127. Circle centered 259 ft
    above / 101 ft right of the toe (0,100), through the toe (R=278.0).
    USACE 1.33; Slide Bishop 1.332 / Spencer 1.328 / Janbu corr 1.345."""
    import math
    sd = _vp067_slope_data()
    R = math.hypot(101.0, 259.0)
    sd['circles'] = [{'Xo': 101.0, 'Yo': 359.0, 'Depth': 359.0 - R, 'R': R}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp067.xlsx'))
    return 'vp067.xlsx'


# RS2 Part IV VP67's own SSR Exclusion Area, read verbatim from the SSR_polygonal_zones
# block of 'slope stability #067.fez' (rs2_ssr_zones.py): the foundation below
# El. 79.6259, just under the lowest point of the USACE specified circle (about El. 81).
# The ring repeats no closing vertex; shapely closes it.
_VP067_SSR_EXCLUSION = [(-100.0, 79.6259), (-100.0, 0.0), (400.0, 0.0), (400.0, 79.6259),
                        (106.889, 79.6259)]


def vp067c():
    """VP67 under RS2's SSR Exclusion Area, for the constrained-SSRM head-to-head
    against RS2's published SSR 1.33.

    vp067's model (the same geometry, strengths and single foundation material)
    carrying the exclusion ring of 'slope stability #067.fez' as an 'ssr elastic'
    zone, RS2's own treatment of an exclusion area (rs2_ssr_zones.ssr_overlays):
    the deep foundation neither weakens nor yields, so the mechanism is forced up
    onto the toe circle (Part 4 p.124, figs 67.2/67.3). The file carries no failure
    surface (SSRM only). Do NOT edit vp067.xlsx."""
    from rs2_ssr_zones import ssr_overlays
    sd = _vp067_slope_data()
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP067_SSR_EXCLUSION, True)])
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp067c.xlsx'))
    return 'vp067c.xlsx'


def vp065():
    """Slide #65 / USACE EM 1110-2-1902 Figure 4-2: the #64 dam under
    upstream low-pool steady conditions (pool el 20, no tension crack),
    drained strengths: embankment c=100 psf phi=25 (115/120 pcf), sand
    0/35 (125/130), clay 0/28 (110/115), rock 0/45 (160/165). Printed
    circle center (-102, 163), R=173 (tangent to the clay top at el -10).
    USACE Bishop 2.71; Slide Bishop 2.716 / Spencer 2.736 / GLE 2.744.

    The piezometric line is flat at the pool elevation and TERMINATES at
    x = 117.778: there is no downstream pond in this problem (Figure 65.1 shows
    ponded-water hatching on the upstream side only), and the source model stops
    the line where the pool elevation meets the downstream face rather than
    carrying it to the far boundary. RS2's Slide2-import model #065 states the
    same two facts explicitly — its piezometric block is
    (-225,0)-(-225,20)-(117.777778,20), and its solved nodal pore pressure is
    hydrostatic to el 20 for x <= 117.8 and exactly zero beyond, at every
    elevation. Its water tractions likewise cover the upstream face only. Beyond
    the line's x-extent XSLOPE assigns no pore pressure, in the FEM as in the
    LEM, so the file reproduces that field directly."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Embankment', 100.0, 25.0, 115.0, 120.0),
             ('Sand', 0.0, 35.0, 125.0, 130.0),
             ('Foundation Clay', 0.0, 28.0, 110.0, 115.0),
             ('Rock', 0.0, 45.0, 160.0, 165.0)]
    sd['materials'] = []
    for name, c, phi, gm, gs in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gm, gamma_sat=gs,
                 option='mc', u='piezo')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-225.0, 0.0), (-217.0, 0.0), (-17.0, 50.0),
                                 (17.0, 50.0), (217.0, 0.0), (225.0, 0.0)]},
        {'mat_id': 1, 'coords': [(-225.0, 0.0), (-17.0, 0.0), (-8.0, -10.0),
                                 (8.0, -10.0), (17.0, 0.0), (225.0, 0.0)]},
        {'mat_id': 2, 'coords': [(-225.0, -10.0), (225.0, -10.0)]},
        {'mat_id': 3, 'coords': [(-225.0, -37.0), (225.0, -37.0)]},
    ]
    sd['max_depth'] = -40.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(-225.0, 20.0), (117.778, 20.0)]
    gw = 62.4
    # ponded water on the submerged upstream face (pool el 20)
    sd['dloads'] = [[
        {'X': -225.0, 'Y': 0.0, 'Normal': gw * 20.0},
        {'X': -217.0, 'Y': 0.0, 'Normal': gw * 20.0},
        {'X': -137.0, 'Y': 20.0, 'Normal': 0.0},
    ]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': -102.0, 'Yo': 163.0, 'Depth': -10.0, 'R': 173.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp065.xlsx'))
    return 'vp065.xlsx'


def _dw627_slope_data(pool):
    """Duncan & Wright (2005) Fig. 6.27 (Slide #70): fully submerged
    homogeneous slope (c=100 psf, phi=20, gamma=128), ground
    (0,15)-(30,15)-(105,45)-(140,45), base el 0, pool at `pool` (30 or 60 ft
    above the crest). Pond load on the whole submerged surface; FS should be
    independent of the submergence depth (D&W 1.60)."""
    sd = load_slope_data(ACADS_1A)
    m = sd['materials'][0]
    m.update(name='Material 1', c=100.0, phi=20.0, gamma=128.0, option='mc', u='piezo')
    sd['materials'] = [m]
    ground = [(0.0, 15.0), (30.0, 15.0), (105.0, 45.0), (140.0, 45.0)]
    sd['profile_lines'] = [{'mat_id': 0, 'coords': ground}]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(0.0, pool), (140.0, pool)]
    gw = 62.4
    sd['dloads'] = [[{'X': x, 'Y': y, 'Normal': gw * (pool - y)} for x, y in ground]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 60.0, 'Yo': 80.0, 'Depth': 5.0, 'R': 70.0}]
    sd['non_circ'] = []
    return sd


def vp070a():
    """Slide #70 case 1 (pool 30 ft above the crest, el 75). Slide circular
    Bishop 1.603 / Spencer 1.599; D&W 1.60."""
    sd = _dw627_slope_data(75.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp070a.xlsx'))
    return 'vp070a.xlsx'


def vp070b():
    """Slide #70 case 2 (pool 60 ft above the crest, el 105): identical FS
    to case 1 — the submergence-independence demonstration. Slide Bishop
    1.603 / Spencer 1.599; D&W 1.60."""
    sd = _dw627_slope_data(105.0)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp070b.xlsx'))
    return 'vp070b.xlsx'


def vp066():
    """Slide #66 / USACE EM 1110-2-1902 Figure 4-3: the #64/#65 dam with the
    chart-check property set (single unit weights): embankment c=200 psf
    phi=25 gamma=115; sand 0/35/130; clay 0/27/115; rock 0/45/160. Pool at
    el 20, printed circle center (-135, 169), R=169 (tangent to el 0).
    USACE 2.30; Slide Bishop 2.307 / Spencer 2.307 / Janbu corr 2.290.

    Unlike #65 this problem is ponded on BOTH sides: Figure 66.1 draws the
    inverted-triangle water symbol and the ponded-water hatch on the upstream and
    the downstream slope alike, and the piezometric line runs the full width of
    the section at el 20. RS2's Slide2-import model #066 carries the same pair —
    its piezometric block spans (-222,20)..(222,20), and its water tractions form
    two groups, x -220.7..-140.5 and x 139.2..220.7, the second at the same
    1213-1248 psf maximum as the first. x = 139.2 is where el 20 meets this
    model's downstream face, 15 + 30*(222-15)/50. The downstream pond load below
    is that group, mirroring the upstream one."""
    sd = vp065.__wrapped__() if hasattr(vp065, '__wrapped__') else None
    sd = load_slope_data(os.path.join(OUT, 'vp065.xlsx'))
    props = [(200.0, 25.0, 115.0), (0.0, 35.0, 130.0), (0.0, 27.0, 115.0), (0.0, 45.0, 160.0)]
    for m, (c, phi, gamma) in zip(sd['materials'], props):
        m.update(c=c, phi=phi, gamma=gamma, gamma_sat=gamma)
    # Slide's own VP66 geometry (its printed slip endpoints prove a
    # -222 toe / -15 crest-edge face, slope 1:4.14 - different from the
    # #64/#65 models); R nudged +0.1 past the exact crest-corner tangency
    sd['profile_lines'][0]['coords'] = [(-225.0, 0.0), (-222.0, 0.0), (-15.0, 50.0),
                                        (15.0, 50.0), (222.0, 0.0), (225.0, 0.0)]
    sd['piezo_line'] = [(-225.0, 20.0), (225.0, 20.0)]
    sd['dloads'] = [[{'X': -225.0, 'Y': 0.0, 'Normal': 62.4 * 20.0},
                     {'X': -222.0, 'Y': 0.0, 'Normal': 62.4 * 20.0},
                     {'X': -139.2, 'Y': 20.0, 'Normal': 0.0}],
                    [{'X': 139.2, 'Y': 20.0, 'Normal': 0.0},
                     {'X': 222.0, 'Y': 0.0, 'Normal': 62.4 * 20.0},
                     {'X': 225.0, 'Y': 0.0, 'Normal': 62.4 * 20.0}]]
    sd['circles'] = [{'Xo': -135.0, 'Yo': 169.0, 'Depth': 169.0 - 169.1, 'R': 169.1}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp066.xlsx'))
    return 'vp066.xlsx'


def _vp068_slope_data():
    """vp068's model (see vp068)."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Soil 1', 600.0, 120.0), ('Soil 2', 400.0, 100.0), ('Soil 3', 500.0, 105.0)]
    sd['materials'] = []
    for name, c, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=0.0, gamma=gamma, option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-10.0, -20.0), (0.0, -8.0), (40.0, -8.0),
                                 (50.0, 4.0), (60.0, 16.0), (100.0, 16.0)]},
        {'mat_id': 1, 'coords': [(-10.0, -20.0), (0.0, -8.0), (40.0, -8.0),
                                 (50.0, 4.0), (100.0, 4.0)]},
        {'mat_id': 2, 'coords': [(-10.0, -20.0), (0.0, -8.0), (100.0, -8.0)]},
    ]
    sd['max_depth'] = -20.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = []          # total-stress problem: the pool is a load only
    gw = 62.4
    sd['dloads'] = [[
        {'X': -10.0, 'Y': -20.0, 'Normal': gw * 20.0},
        {'X': 0.0, 'Y': -8.0, 'Normal': gw * 8.0},
        {'X': 40.0, 'Y': -8.0, 'Normal': gw * 8.0},
        {'X': 46.667, 'Y': 0.0, 'Normal': 0.0},
    ]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 48.4, 'Yo': 28.0, 'Depth': -20.0, 'R': 48.0}]
    sd['non_circ'] = []
    # A RECORDED EXCEPTION to automatic water loads. Everything above is why: the
    # vendor model carries no water definition at all -- no piezometric line, u = 0
    # at every node -- because the problem is total-stress and the pool is only a
    # load. There is therefore nothing for the derivation to take over, and a file
    # declaring 'auto' would be claiming the engine supplies water it cannot see.
    sd['water_loads'] = 'manual'
    return sd


def vp068():
    """Slide #68 / USACE EM 1110-2-1902 example E-10: undrained (phi=0)
    three-layer slope with 8 ft of ponded water (pool el 0). Labeled figure:
    ground (-10,-20)-(0,-8)-(40,-8)-(50,4)-(60,16)-(100,16); soil 1
    (c=600, gamma=120) above el 4, soil 2 (400/100) to el -8, soil 3
    (500/105) to the base at el -20. Circle center 8.4 right / 36 above the
    toe (40,-8) -> (48.4, 28), tangent to the base (R=48).
    Slide Bishop/Spencer 1.241; USACE E-10 chart solution 1.33.

    TOTAL-STRESS problem: every layer is undrained (phi = 0), so the pool acts
    on this slope as a LOAD and nothing else, and the reference solution carries
    no internal pore pressure at all. The vendor RS2 model agrees literally --
    'slope stability #068.fez' assigns no piezometric line to any soil and its
    solved nodal pore-pressure block is u = 0 at every node. So the materials
    are u = 'none' and the file carries no piezometric line; the 8 ft of ponded
    water is the hydrostatic distributed load below. An earlier build drew a flat
    piezometric line at el 0 straight across the model, which put water pressure
    inside the slope and crest that the reference problem does not have. Because
    phi = 0 leaves the shear strength independent of u, that made no difference
    to any factor of safety (measured: bit-identical LEM and SSRM either way) --
    it simply described a model nobody solved."""
    sd = _vp068_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp068.xlsx'))
    return 'vp068.xlsx'


# RS2 Part IV VP68's own SSR Search Area, read verbatim from the SSR_polygonal_zones
# block of 'slope stability #068.fez' (rs2_ssr_zones.py): 30 vertices enclosing
# the material below the specified toe circle, 30% of the domain.
_VP068_SSR_SEARCH = [
    (92.8636, 16.0), (92.1089, 13.5678), (89.5431, 7.89038), (87.3049, 3.11374),
    (85.0122, -0.270854), (82.4464, -3.19143), (79.635, -6.76709), (76.8782, -9.03258),
    (71.9651, -12.2534), (67.6798, -14.6281), (60.8833, -16.839), (56.5707, -17.6578),
    (52.0124, -18.504), (48.7097, -18.8588), (45.9256, -18.8588), (41.804, -18.4221),
    (37.9281, -17.6851), (34.8438, -16.839), (30.4766, -15.3377), (26.7917, -13.5909),
    (22.3426, -10.9978), (19.7496, -9.27823), (18.1938, -8.0), (18.1938, -7.12192),
    (16.365, -7.12192), (16.365, -20.0), (95.5679, -20.0), (96.3634, 16.0),
    (96.4959, 18.5104), (93.1817, 18.1127)]


def vp068_zone():
    """RS2 Part IV VP68 under the vendor's SSR Search Area: vp068's model with
    the ring of '#068.fez' as an 'ssr reduce' zone and 'ssr elastic' zones over the rest
    of the model, RS2's own treatment (the importer's mapping,
    rs2_ssr_zones.ssr_overlays). A sibling of vp068.xlsx rather than a change to
    it, because vp068.xlsx also carries the unconstrained RS2-P4-VP68 rows and the
    VP68 limit-equilibrium row.

    The 'ssr reduce' zone carries a Size of 0.6 ft, a local element size inside the
    search area (the global target stays the tag's 2.0 ft). Below the specified
    circle the area is only 1.14 ft thick over the fixed base, thinner than a 2.0 ft
    element: at 2.0 ft, 19 reduce elements have every corner on the elastic block,
    the elastic ground or the base, and two elastic-block elements touch the base, so
    the block cannot slide. At 0.6 ft every reduce element has a free corner and the
    block touches the base nowhere (0.8 ft still leaves 3). RS2's own #068 mesh is
    0.77 ft."""
    from rs2_ssr_zones import ssr_overlays
    sd = _vp068_slope_data()
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP068_SSR_SEARCH, False)])
    for z in sd['ssr_zones']:
        if z['kind'] == 'reduce':
            z['size'] = 0.6
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp068_zone.xlsx'))
    return 'vp068_zone.xlsx'


# RS2 Part IV VP69's own SSR Search Area, read verbatim from the SSR_polygonal_zones
# block of 'slope stability #069.fez' (rs2_ssr_zones.py).
_VP069_SSR_SEARCH = [
    (33.5966, 107.325), (24.9588, 104.224), (24.9588, 99.5), (29.8314, 86.0628),
    (54.4157, 49.7401), (70.8053, 30.2498), (117.538, -4.52257), (144.115, -21.1336),
    (189.962, -35.5298), (242.817, -43.2606), (274.99, -43.2606), (309.124, -35.806),
    (331.749, -30.9671), (357.775, -22.8586), (378.551, -15.2744), (395.712, -7.55187),
    (408.011, 0.180012), (408.011, 3.03087), (397.188, 4.41505), (394.659, 1.91492),
    (378.932, -6.12177), (363.678, -11.3655), (342.512, -18.2299), (324.016, -22.9969),
    (289.408, -27.3826), (261.664, -28.622), (242.89, -27.3811), (222.062, -24.1519),
    (195.0, -16.4019), (165.067, -7.52163), (139.718, 6.52531), (121.957, 15.2441),
    (104.035, 28.3223), (89.6656, 40.5932), (71.9051, 57.3849), (56.8894, 71.9162),
    (44.2956, 89.6767), (36.6461, 102.583)]


def _vp069_slope_data():
    """Slide #69 / USACE EM 1110-2-1902 example F-6: steady-seepage embankment
    on a granular foundation. Geometry read off Slide's Figure 69.1 (the
    figure has axis ticks and vertex markers, so the vertices are exact):
    ground (0,100)-(38.4,100)-(60.8,112)-(81,112)-(194.9,73.7)-(400,0)-(450,0),
    foundation el 0 down to the model base el -75. Embankment c'=0, phi'=34,
    gamma=130; foundation c'=0, phi'=35, gamma=125 (total unit weights). The
    piezometric line runs from the pool surface (el 100) down to the chimney
    drain and out to the tailwater at el 22.5; USACE takes u = gamma_w times
    the vertical distance to that line, so the line is a plain piezo line (no
    cos^2 correction). Tailwater ponds the toe from x=337.4 to the right edge.
    Circle: center (269, 248), R = 280 (131 ft left of / 248 ft above the toe;
    it bottoms out exactly on USACE's el -32 stratum line).
    USACE 2.01; Slide Bishop 2.011 / Spencer 2.026 / GLE 2.027 / Janbu corr 1.830.

    The small zones in the real section (rip-rap, chimney drain, drainage
    blanket) are all given the embankment properties, as USACE does -- the
    circle misses them anyway. Slide's own section flattens the upstream face
    to a bench at the pool elevation; the circle enters on that bench, so
    everything further upstream is outside the sliding mass.

    Carries RS2 Part IV VP69's own SSR Search Area ('slope stability #069.fez',
    verbatim), a 38-vertex corridor along the deep surface, as an 'ssr reduce'
    zone with 'ssr elastic' zones over the rest of the model, RS2's own treatment
    (rs2_ssr_zones.ssr_overlays). The overlays are finite element only: they are
    never meshed and never sliced. Shared by vp069() and vp069_fine()."""
    from rs2_ssr_zones import ssr_overlays
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    sd['materials'] = []
    for name, phi, gamma in [('Embankment', 34.0, 130.0), ('Foundation', 35.0, 125.0)]:
        m = dict(base)
        m.update(name=name, c=0.0, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='piezo')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 100.0), (38.4, 100.0), (60.8, 112.0),
                                 (81.0, 112.0), (194.9, 73.7), (400.0, 0.0),
                                 (450.0, 0.0)]},
        {'mat_id': 1, 'coords': [(0.0, 0.0), (450.0, 0.0)]},
    ]
    sd['max_depth'] = -75.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(0.0, 100.0), (38.4, 100.0), (121.1, 69.0),
                        (179.4, 22.5), (450.0, 22.5)]
    sd['piezo_phreatic'] = False
    gw = 62.4
    sd['dloads'] = [[{'X': 337.4, 'Y': 22.5, 'Normal': 0.0},
                     {'X': 400.0, 'Y': 0.0, 'Normal': gw * 22.5},
                     {'X': 450.0, 'Y': 0.0, 'Normal': gw * 22.5}]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 269.0, 'Yo': 248.0, 'Depth': -32.0, 'R': 280.0}]
    sd['non_circ'] = []
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP069_SSR_SEARCH, False)])
    return sd


def vp069():
    """RS2 Part IV VP69 / Slide #69 (USACE F-6) under RS2's own SSR Search Area: see
    _vp069_slope_data. Carries the VP69 limit-equilibrium row and the RS2-P4-VP69
    mesh study (8 / 6.5 / 5 / 4 ft global meshes, no local Size)."""
    sd = _vp069_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp069.xlsx'))
    return 'vp069.xlsx'


def vp069_fine():
    """RS2 Part IV VP69, the reported SSRM row: vp069's model with a local Size of
    2.0 ft on the 'ssr reduce' zone (the global target stays the tag's 4.0 ft). A
    sibling of vp069.xlsx rather than a change to it, because vp069.xlsx carries the
    global-mesh study rows and the VP69 limit-equilibrium row (Norm 928a).

    Both fills are c = 0, so the factor keeps falling as the global mesh is refined
    (3.011 / 2.181 / 1.981 / 1.944 at 8 / 6.5 / 5 / 4 ft). Refining the corridor
    alone settles it: 1.894 at 4 ft with a 2 ft corridor and at 5 ft with a 1.5 ft
    corridor (1.906 at 5 ft with 2.5 ft). RS2's own #069 mesh is 3.76 ft."""
    sd = _vp069_slope_data()
    reduce = [z for z in sd['ssr_zones'] if z['kind'] == 'reduce']
    assert len(reduce) == 1, len(reduce)
    reduce[0]['size'] = 2.0
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp069_fine.xlsx'))
    return 'vp069_fine.xlsx'


def _vp071_slope_data():
    """Common geometry for Slide #71 / D&W Figs. 6.37-6.38: a homogeneous
    2H:1V slope, ground (0,40)-(120,40)-(200,80)-(440,80) over a base at el 0,
    c'=200 psf, phi'=20 deg, gamma=125 pcf. Water stands at el 40 on the left
    (toe) boundary and el 75 on the right."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Material 1', c=200.0, phi=20.0, gamma=125.0, gamma_sat=125.0,
             option='mc', u='piezo', k1=1.0, k2=1.0, alpha=0.0, kr0=0.001, h0=-1.0)
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 40.0), (120.0, 40.0), (200.0, 80.0),
                                 (440.0, 80.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 190.0, 'Yo': 140.0, 'Depth': 20.0, 'R': 120.0}]
    sd['non_circ'] = []
    return sd


def vp071a():
    """Slide #71 case 1 / D&W Fig. 6.37: pore pressures from a finite-element
    seepage analysis (u='seep'). Heads: 40 ft on the left boundary (x=0, the
    toe-side water level), 75 ft on the right boundary (x=440); the ground
    surface from the left edge up over the slope face is an exit face.
    Slide Bishop/Spencer/GLE 1.141 (circular); D&W 1.138."""
    sd = _vp071_slope_data()
    sd['materials'][0]['u'] = 'seep'
    sd['piezo_line'] = []
    sd['seepage_bc'] = {
        'specified_heads': [
            {'head': 40.0, 'coords': [(0.0, 0.0), (0.0, 40.0)]},
            {'head': 75.0, 'coords': [(440.0, 0.0), (440.0, 75.0)]},
        ],
        'exit_face': [(0.0, 40.0), (120.0, 40.0), (200.0, 80.0), (440.0, 80.0)],
    }
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp071a.xlsx'))
    return 'vp071a.xlsx'


def vp071b():
    """Slide #71 case 2 / D&W Fig. 6.38: the same slope with the piezometric
    line approximation. The line was read off Slide's Figure 71.2 vertex
    markers: (0,40)-(120,40)-(127.4,43.2)-(147.4,46.2)-(181.7,50.7)-
    (232.3,56.7)-(326.8,65.7)-(440,75).
    Slide Bishop/Spencer 1.142, GLE 1.141 (circular); D&W 1.141."""
    sd = _vp071_slope_data()
    sd['piezo_line'] = [(0.0, 40.0), (120.0, 40.0), (127.4, 43.2), (147.4, 46.2),
                        (181.7, 50.7), (232.3, 56.7), (326.8, 65.7), (440.0, 75.0)]
    sd['piezo_phreatic'] = False
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp071b.xlsx'))
    return 'vp071b.xlsx'


# VP102's ground profile and the water faces on it (see _vp102_slope_data for the
# provenance of the elevations). The upstream reservoir face runs from the left
# edge across the pond floor and up the submerged slope to the waterline break;
# the tailwater face is the downstream ground; the exit face is the downstream
# slope from the crest break to the toe.
_VP102_GROUND = [(0.0, 7.3), (33.5, 7.3), (86.657, 24.391), (99.75, 28.6),
                 (107.05, 28.6), (157.9, 7.3), (191.4, 7.3)]
_VP102_RES_LEVEL = 24.39        # full pool, at the upstream slope break
_VP102_TAIL_LEVEL = 7.3         # tailwater = downstream ground
_VP102_RES_FACE = [(0.0, 7.3), (33.5, 7.3), (86.657, 24.391)]
_VP102_TAIL_FACE = [(157.9, 7.3), (191.4, 7.3)]
_VP102_EXIT_FACE = [(107.05, 28.6), (157.9, 7.3)]

# The dam's hydraulic properties, from the vendor #102 groundwater material. They
# live HERE, on the shared builder, so every member of the family -- the dry case,
# the initial steady state and each drawdown snapshot -- describes the same soil and
# the same flow model, and each u='seep' file reproduces its own committed field.
# Splitting them (one unsaturated curve on the steady file, another on the
# transient) moves the t=0 factor of safety and puts a step in the FS-vs-time
# curve at its own start point. k is carried in m/hr because the vendor schedule is
# in hours (6e-5 m/s * 3600); mv = 0.002 -> Ss = gamma_w*mv; saturated water content
# 0.4 over residual 0 -> Sy = 0.4. The van Genuchten a = 1 /m, n = 2 is the RS2
# importer's stand-in for RS2's built-in "Simple" curve with soil type "Silt"
# (xslope.rs2._SIMPLE_VG), which stores no parameters -- see the SWCC note in
# build_rs2's VP102 section.
_VP102_HYDRAULICS = dict(k1=6e-5 * 3600.0, k2=6e-5 * 3600.0, alpha=0.0,
                         unsat='vg', vg_a=1.0, vg_n=2.0,
                         Ss=9.81 * 0.002, Sy=0.4)


def _vp102_slope_data():
    """Slide #102 / Huang & Jia (2008): a homogeneous earth dam, c'=13.8 kPa,
    phi'=37, gamma=18.2 kN/m3. Ground (0,7.3)-(33.5,7.3)-(86.657,24.391)-
    (99.75,28.6)-(107.05,28.6)-(157.9,7.3)-(191.4,7.3) over a base at el 0;
    reservoir at el 24.39 (the upstream slope breaks at the waterline).

    GEOMETRY PROVENANCE. Slide's Figure 102.1 labels the profile with rounded
    annotations -- (0,7), (100,29), (158,7) and so on -- but those labels are not
    the section the published answers were computed on, and the manual contradicts
    them in its OWN result figures: every printed critical surface in Figures
    102.2 / 102.3 / 102.6 / 102.7 / 102.8 enters the crest at el 28.600 and exits
    the toe at el 7.300, and each printed endpoint pair lies on that figure's
    printed center and radius to under a millimetre. The crest is therefore at
    28.6 (not 29) and the ground at 7.3 (not 7) -- a 21.3 m dam, not a 22.0 m one,
    with a 2.39H:1V downstream face rather than 2.32H:1V. The x-stations follow
    from the same figures' endpoints and from the crest break at x = 99.75 that
    the SSR search-area rectangle below has always carried. The distinction is
    not cosmetic: the rounded labels build a section 0.7 m taller with a steeper
    critical face, worth about 3% of FS on the dry end member (2.379 on the
    labels, 2.451 here, against Slide2's 2.455)."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Material 1', c=13.8, phi=37.0, gamma=18.2, gamma_sat=18.2,
             option='mc', u='none', **_VP102_HYDRAULICS)
    sd['materials'] = [m]
    sd['time_unit'] = 'hr'          # the vendor drawdown schedule is in hours
    sd['unit_system'] = 'si'
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': list(_VP102_GROUND)},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['circular'] = True
    sd['circles'] = [{'Xo': 120.0, 'Yo': 50.0, 'Depth': 5.0, 'R': 45.0},
                     {'Xo': 130.0, 'Yo': 70.0, 'Depth': 0.0, 'R': 70.0}]
    sd['non_circ'] = []
    return sd


# RS2 Part IV VP102's own SSR Search Area, read verbatim from the vendor
# "Slide2 Import" models' SSR_polygonal_zones block (kind 0 = search area:
# strength reduction applies ONLY inside). It is an axis-aligned rectangle over
# the DOWNSTREAM half of the dam, x >= 99.75 (the crest's downstream break) out
# to x = 186.13, spanning the full section height and beyond it top and bottom.
# The three vendor families write it with slightly different out-of-domain top
# and bottom edges (dry #102_1: 31.7784 / -2.89045; Case 2 #102_2_*: 31.7083 /
# -3.87346; Case 3 #102_3_*: 32.3271 / -4.95639) and the same x extent, so all
# three clip the 0-28.6 m dam identically; each family carries its own verbatim.
# Every published VP102 SSR number was produced with it, so the corpus files
# carry it rather than leaving the constraint on the vendor's side of the
# comparison: as an 'ssr reduce' zone with 'ssr elastic' zones over the rest of the
# model, RS2's own treatment (rs2_ssr_zones.ssr_overlays).
_VP102_SSR_SEARCH_DRY = [(99.75, 31.7784), (99.75, -2.89045),
                         (186.127, -2.89045), (186.127, 31.7784)]
_VP102_SSR_SEARCH_TRANSIENT = [(99.75, 31.7083), (99.75, -3.87346),
                               (186.217, -3.87346), (186.217, 31.7083)]


def vp102a():
    """Slide #102, dry conditions: no reservoir, no pore pressures.
    Slide Spencer 2.455; Huang & Jia (2008) 2.43. Carries RS2 Part IV VP102's
    own SSR Search Area (#102_1, verbatim) as an 'ssr reduce' zone with 'ssr
    elastic' zones over the rest of the model (rs2_ssr_zones.ssr_overlays)."""
    from rs2_ssr_zones import ssr_overlays
    sd = _vp102_slope_data()
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP102_SSR_SEARCH_DRY, False)])
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp102a.xlsx'))
    return 'vp102a.xlsx'


def vp102b():
    """Slide #102, initial steady-state seepage before the drawdown: reservoir
    at el 24.39 against the upstream face, tailwater at the downstream ground
    (el 7.3), pore pressures from an FE seepage analysis (u='seep'). The pond
    itself is a distributed load on the submerged face and floor (17.09 m of
    water at the floor, tapering to zero at the waterline).
    Slide Spencer 1.745; Huang & Jia (2008) 1.70.

    The rest of #102 is the transient unsaturated drawdown series that starts
    from this state; it is built by build_rs2.vp102_transient (vp102t_*)."""
    sd = _vp102_slope_data()
    sd['materials'][0]['u'] = 'seep'
    gw = 9.81
    depth = _VP102_RES_LEVEL - _VP102_TAIL_LEVEL       # 17.09 m of pond
    sd['dloads'] = [[{'X': 0.0, 'Y': 7.3, 'Normal': gw * depth},
                     {'X': 33.5, 'Y': 7.3, 'Normal': gw * depth},
                     {'X': 86.657, 'Y': 24.391, 'Normal': 0.0}]]
    sd['seepage_bc'] = {
        'specified_heads': [
            {'head': _VP102_RES_LEVEL, 'coords': list(_VP102_RES_FACE)},
            {'head': _VP102_TAIL_LEVEL, 'coords': list(_VP102_TAIL_FACE)},
        ],
        'exit_face': list(_VP102_EXIT_FACE),
    }
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp102b.xlsx'))
    return 'vp102b.xlsx'


def vp082():
    """Slide #82 / D&W (2005) Fig. 14.20-a: an earth embankment with a water
    table. Labeled figure: ground (0,60)-(60,60)-(140,20)-(200,20), foundation
    el 20 down to a base at el 0. Embankment c'=600 psf, phi'=25, gamma=125;
    foundation c'=0, phi'=30, gamma=132. Piezometric line (0,40)-(100,30)-
    (140,20)-(200,20), read off Slide's Figure 82.1. Circular search.
    Slide Bishop 1.533 / Spencer 1.540 / GLE 1.540; D&W average 1.535."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Embankment', c=600.0, phi=25.0, gamma=125.0,
                               gamma_sat=125.0, option='mc', u='piezo')
    m1 = dict(base); m1.update(name='Foundation', c=0.0, phi=30.0, gamma=132.0,
                               gamma_sat=132.0, option='mc', u='piezo')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 60.0), (60.0, 60.0), (140.0, 20.0), (200.0, 20.0)]},
        {'mat_id': 1, 'coords': [(0.0, 20.0), (200.0, 20.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['piezo_line'] = [(0.0, 40.0), (100.0, 30.0), (140.0, 20.0), (200.0, 20.0)]
    sd['piezo_phreatic'] = False
    sd['circular'] = True
    sd['circles'] = [{'Xo': 90.0, 'Yo': 100.0, 'Depth': 20.0, 'R': 80.0},
                     {'Xo': 90.0, 'Yo': 120.0, 'Depth': 0.0, 'R': 120.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp082.xlsx'))
    return 'vp082.xlsx'


def _vp083_slope_data(fnd):
    """Slide #83 / D&W (2005) Fig. 14.20-b: an embankment wall, ground
    (0,40)-(55,40)-(75,30)-(140,30), foundation el 30 down to a base at el 0.
    Embankment c'=0, phi'=36, gamma=123 pcf. ``fnd`` supplies the foundation's
    undrained strength profile."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Embankment', c=0.0, phi=36.0, gamma=123.0,
                               gamma_sat=123.0, option='mc', u='none')
    m1 = dict(base); m1.update(name='Foundation', phi=0.0, gamma=97.0,
                               gamma_sat=97.0, u='none', **fnd)
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 40.0), (55.0, 40.0), (75.0, 30.0), (140.0, 30.0)]},
        {'mat_id': 1, 'coords': [(0.0, 30.0), (140.0, 30.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 65.0, 'Yo': 80.0, 'Depth': 5.0, 'R': 75.0}]
    sd['non_circ'] = []
    return sd


def vp083a():
    """Slide #83 case 1: foundation strength profile I, cu = 200 + 15*depth psf
    below the foundation surface (el 30) -- XSLOPE's 'cp' option with c=200,
    cp=15, r_elev=30. Circular search.
    Slide Bishop 1.313 / Spencer 1.285 / GLE 1.294; D&W average 1.300."""
    sd = _vp083_slope_data(dict(option='cp', c=200.0, cp=15.0, r_elev=30.0))
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp083a.xlsx'))
    return 'vp083a.xlsx'


def vp083b():
    """Slide #83 case 2: foundation strength profile II, cu = 300 psf constant.
    The critical circle runs down to the base of the foundation.
    Slide Bishop 1.335 / Spencer 1.330 / GLE 1.331; D&W average 1.312."""
    sd = _vp083_slope_data(dict(option='mc', c=300.0))
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp083b.xlsx'))
    return 'vp083b.xlsx'


def _vp084(cz, tag):
    """Slide #84 / D&W (2005) Fig. 15.9: an earth embankment, ground
    (0,20)-(40,20)-(90,40)-(140,40), foundation el 20 down to a base at el 0.
    Embankment c'=0, phi'=35, gamma=125 pcf; foundation phi=0, gamma=100 pcf,
    cu = 300 + cz*z with z the depth below the foundation surface -- XSLOPE's
    'cp' option with c=300, cp=cz, r_elev=20. Four strength profiles,
    cz = 0/5/10/15 psf/ft. Circular search."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Embankment', c=0.0, phi=35.0, gamma=125.0,
                               gamma_sat=125.0, option='mc', u='none')
    m1 = dict(base); m1.update(name='Foundation', c=300.0, cp=cz, r_elev=20.0,
                               phi=0.0, gamma=100.0, gamma_sat=100.0,
                               option='cp', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 20.0), (40.0, 20.0), (90.0, 40.0), (140.0, 40.0)]},
        {'mat_id': 1, 'coords': [(0.0, 20.0), (140.0, 20.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 65.0, 'Yo': 70.0, 'Depth': 5.0, 'R': 65.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, f'vp084{tag}.xlsx'))
    return f'vp084{tag}.xlsx'


def vp084a():
    """Profile I (cz=0): Slide Bishop 0.761 / Spencer 0.756 / GLE 0.762; D&W 0.75."""
    return _vp084(0.0, 'a')


def vp084b():
    """Profile II (cz=5): Slide Bishop 0.909 / Spencer 0.898 / GLE 0.908; D&W 0.90."""
    return _vp084(5.0, 'b')


def vp084c():
    """Profile III (cz=10): Slide Bishop 1.045 / Spencer 1.032 / GLE 1.034; D&W 1.03."""
    return _vp084(10.0, 'c')


def vp084d():
    """Profile IV (cz=15): Slide Bishop 1.154 / Spencer 1.134 / GLE 1.138; D&W 1.13."""
    return _vp084(15.0, 'd')


def _vp072_slope_data():
    """Slide #72 / D&W (2005) Fig. 6.39-6.40 (2014 ed. Fig. 6.41): symmetric
    embankment dam on a LAYERED foundation, pond el. 302, tailwater el. 227 at
    the downstream ground. Elevations, slopes and properties from D&W's figure;
    x-coordinates from axis-tick-calibrated vertex extraction of Slide's Figure
    72.1, self-consistent with D&W to 0.5 ft (3:1 shells from toes (160,227)/
    (745,227) to the 45-ft crest at el. 317 checks 270 = 3 x 90 exactly; core
    0.5H:1V faces from base (397.5-507.5, 227) to a 25-ft top at el. 312; all
    symmetric about x = 452.5). Foundation: clay 197-227 over sand 182-197
    (model base 182). The physics: significant underseepage through the sand
    produces UPWARD flow under the downstream shell — captured by FE pore
    pressures, badly missed by a single piezometric line (D&W: 14-19%
    unconservative, their central teaching point for this example).
    Materials (k in ft/s = D&W ft/min / 60): outer shell 1.67e-4, c'=0 phi=34
    gamma=125; clay core 1.67e-8, c'=100 phi=26 gamma=122; foundation clay
    1.67e-7, c'=0 phi=24 gamma=123; foundation sand 1.67e-5, c'=0 phi=32
    gamma=127."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    shell = dict(base); shell.update(name='Outer shell', c=0.0, phi=34.0, gamma=125.0,
                                     gamma_sat=125.0, option='mc', u='piezo',
                                     k1=1.67e-4, k2=1.67e-4, alpha=0.0, kr0=0.001, h0=-5.0)
    core = dict(base); core.update(name='Clay core', c=100.0, phi=26.0, gamma=122.0,
                                   gamma_sat=122.0, option='mc', u='piezo',
                                   k1=1.67e-8, k2=1.67e-8, alpha=0.0, kr0=0.001, h0=-5.0)
    fclay = dict(base); fclay.update(name='Foundation clay', c=0.0, phi=24.0, gamma=123.0,
                                     gamma_sat=123.0, option='mc', u='piezo',
                                     k1=1.67e-7, k2=1.67e-7, alpha=0.0, kr0=0.001, h0=-5.0)
    fsand = dict(base); fsand.update(name='Foundation sand', c=0.0, phi=32.0, gamma=127.0,
                                     gamma_sat=127.0, option='mc', u='piezo',
                                     k1=1.67e-5, k2=1.67e-5, alpha=0.0, kr0=0.001, h0=-5.0)
    sd['materials'] = [shell, core, fclay, fsand]
    # Partial-span profile lines (the house style — see LEM sample problem 8,
    # the same dam from the book): the core line spans only its own footprint,
    # so no zero-thickness pinch-outs reach the mesher.
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 227.0), (160.0, 227.0), (430.0, 317.0),
                                 (475.0, 317.0), (745.0, 227.0), (905.0, 227.0)]},
        {'mat_id': 1, 'coords': [(397.5, 227.0), (440.0, 312.0),
                                 (465.0, 312.0), (507.5, 227.0)]},
        {'mat_id': 2, 'coords': [(0.0, 227.0), (905.0, 227.0)]},
        {'mat_id': 3, 'coords': [(0.0, 197.0), (905.0, 197.0)]},
    ]
    sd['max_depth'] = 182.0
    sd['gamma_water'] = 62.4
    # pond: reservoir floor (0..160 at 227, 75 ft deep) + submerged face to (385, 302)
    sd['dloads'] = [[{'X': 0.0, 'Y': 227.0, 'Normal': 62.4 * 75.0},
                     {'X': 160.0, 'Y': 227.0, 'Normal': 62.4 * 75.0},
                     {'X': 385.0, 'Y': 302.0, 'Normal': 0.0}]]
    sd['circular'] = True
    sd['non_circ'] = []
    # circles[0] = xslope's tangent-to-el-197 critical (constrained center sweep,
    # 20-ft grid refined to 5 ft) — the well-posed benchmark case. The GLOBAL
    # critical (Slide case 1) is a toe slough driven by the artesian exit
    # gradient; its FS depends on the minimum admissible surface size (a heave
    # singularity: xslope reads 1.28 on a 40-ft-radius slough and 0.87 on a
    # 4-ft sliver at the singular toe point) and Slide does not print its
    # surface, so case 1 is documented, not regression-tagged.
    sd['circles'] = [{'Xo': 715.0, 'Yo': 335.0, 'Depth': 197.0, 'R': 138.0}]
    return sd


def _vp072a_slope_data():
    """vp072a's model: _vp072_slope_data with FE seepage pore pressures and the
    seepage boundary conditions below (see vp072a)."""
    sd = _vp072_slope_data()
    for m in sd['materials']:
        m['u'] = 'seep'
    sd['piezo_line'] = []
    # Heads on the GROUND SURFACE only — Slide's BC markers (Figure 72.3, zoomed)
    # show plain no-flow circles on both vertical edges and the base. All
    # underseepage is forced down through the clay, along the sand, and back UP
    # through the clay downstream: giving the sand a fixed-head exit at either
    # vertical edge guts the artesian pressures and reads ~13% high at the toe.
    sd['seepage_bc'] = {
        'specified_heads': [
            {'head': 302.0, 'coords': [(0.0, 227.0), (160.0, 227.0), (385.0, 302.0)]},
            {'head': 227.0, 'coords': [(745.0, 227.0), (905.0, 227.0)]},
        ],
        'exit_face': [(475.0, 317.0), (745.0, 227.0)],
    }
    return sd


def vp072a():
    """Slide #72 case 1(a)+2(a): FE seepage pore pressures (u='seep'). Head 302
    on the left edge, reservoir floor and submerged face; head 227 on the right
    edge and downstream ground (tailwater at ground level); exit face on the
    downstream shell. Slide global critical (free search): Bishop 1.149 /
    Spencer 1.158 / GLE 1.161 vs D&W 1.11. Tangent to el. 197 (case 2a): Slide
    Bishop 1.312 / Spencer 1.312 / GLE 1.319 vs D&W 1.37."""
    sd = _vp072a_slope_data()
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp072a.xlsx'))
    return 'vp072a.xlsx'


# RS2 Part IV #072 case 2a's own SSR Exclusion Area, read verbatim from the
# SSR_polygonal_zones block of 'slope stability #072_-_duncan_page101_fig_6-39_tan-to-e197.fez'
# (rs2_ssr_zones.py): a 19.0 ft by 36.6 ft box over the downstream toe, 7.4 ft above
# the base of the foundation clay.
_VP072_SSR_EXCLUSION = [
    (727.508, 204.388), (746.47, 204.388), (746.47, 240.988), (727.508, 240.988)]
# Where case 2a's slip runs: the base of the foundation clay under the downstream
# shell (el. 193 to 211, x = 590 to 830) and the full clay depth beyond the toe
# (x = 740 to 830), where it exits.
_VP072_SLIP_REGION = [
    (590.0, 193.0), (830.0, 193.0), (830.0, 227.0), (740.0, 227.0), (740.0, 211.0),
    (590.0, 211.0)]


def vp072a_zone():
    """RS2-37 under RS2 Part IV #072 case 2a's SSR Exclusion Area: vp072a's model with
    the box of '#072_..._tan-to-e197.fez' over the downstream toe carried as an
    'ssr elastic' zone, RS2's own treatment of an exclusion area (the importer's
    mapping, rs2_ssr_zones.ssr_overlays). Held elastic, the toe cannot fail, and the
    slope slides along the base of the foundation clay to an exit beyond the toe. A
    sibling of vp072a.xlsx rather than a change to it, because vp072a.xlsx also
    carries the unconstrained RS2-37 rows and the VP72 limit-equilibrium row.

    The file also carries a mesh refinement overlay with a Size of 2.0 ft over the
    slip region (the global target stays the tag's 4.0 ft). The factor falls as the
    elements along the slip shrink: 1.291 at a uniform 4.0 ft, 1.272 with 2.0 ft
    inside the overlay; with 1.0 ft inside it the model still stands at 1.2625, the
    2.0 ft row's standing edge. RS2's own #072 mesh is about 4 ft (9,580 tri6)."""
    from rs2_ssr_zones import ssr_overlays
    sd = _vp072a_slope_data()
    sd['ssr_zones'] = ssr_overlays(sd, [(_VP072_SSR_EXCLUSION, True)])
    sd['refine_zones'] = [{'polygon': list(_VP072_SLIP_REGION), 'size': 2.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp072a_zone.xlsx'))
    return 'vp072a_zone.xlsx'


def vp072b():
    """Slide #72 case 1(b)+2(b): the piezometric-line approximation. The line runs
    flat at the pond into the dam to the core, drops through the core to
    (502.831, 236.338) at its downstream face, runs gently across the downstream
    shell to (725.668, 231.148), meets the toe at (745, 227) and follows the
    tailwater at 227 beyond it. Slide global critical: Bishop 1.306 / Spencer 1.301
    vs D&W 1.30. Tangent 197: Bishop 1.563 / Spencer 1.557 vs D&W 1.57.

    The ten vertices are Slide2's OWN, read from `slope stability
    #072_-_duncan_page101_fig_6-39_tan-to-e197_wt.fez` (xslope.rs2.read_fez,
    `piezos[1]`); the `#072_..._overall_wt.fez` sibling stores the same line. They
    replace a line digitized off the manual's raster Figure 72.2. That line ran up
    to 6.2 ft below Slide2's inside the core near its downstream face (x = 497),
    where it cut the corner of the drop, and 1-3 ft below it across the downstream
    shell (3.0 ft at x = 726).
    """
    sd = _vp072_slope_data()
    sd['piezo_line'] = [(0.0, 302.0), (385.0, 302.0), (434.878068769, 301.756137539),
                        (470.248575883, 273.687016709), (492.127306749, 245.587079099),
                        (502.830949117, 236.338101766), (635.85496508, 234.010962396),
                        (725.668, 231.148), (745.0, 227.0), (905.0, 227.0)]
    sd['piezo_phreatic'] = False
    # circles[0] = xslope's Spencer-critical circle tangent to el. 197 under this
    # line (constrained center sweep, 20-ft grid refined to 5 ft, 60 slices). The
    # Bishop-critical circle on the same grid, (700, 370, R 173), reads Bishop 1.544 /
    # Spencer 1.537 against this one's 1.545 / 1.536.
    sd['circles'] = [{'Xo': 695.0, 'Yo': 380.0, 'Depth': 197.0, 'R': 183.0}]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp072b.xlsx'))
    return 'vp072b.xlsx'


def vp073():
    """Slide #73 / Duncan & Wright (2005) and Skempton & LaRochelle (1965): the
    Bradwell reactor-1 excavated slope. The lower excavation is cut at 1/2:1 in
    London Clay; the overlying Marsh Clay and the clay fill (spoil from the
    excavation, placed on the Marsh Clay) are both at 1:1. Geometry read off
    Slide's Figure 73.2 vertex markers, with the face-crossing elevations
    reconstructed from the 1/2:1 batter.

    London Clay is stratified into six sublayers, each with an undrained
    strength that grows linearly with depth: Su = cz + (yz - y)*dcz. That is
    exactly XSLOPE's 'cp' option (c at r_elev, growing at rate cp below it), so
    the six rows of Slide's Table 73.2 map straight onto six materials. The
    clay fill is cracked to its full depth (11.4 ft).
    Slide Bishop 1.762 / Janbu simplified 1.628 / Janbu corrected 1.736 /
    Spencer 1.758; D&W 1.76 / 1.63 / 1.74 / 1.76."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    # name, c, phi, gamma, option, cp, r_elev
    props = [
        ('Clay fill',    1.0, 35.0, 110.0, 'mc', 0.0, 0.0),
        ('Marsh clay', 300.0,  0.0, 105.0, 'mc', 0.0, 0.0),
        ('Brown LC 1',  750.0, 0.0, 120.0, 'cp', 90.0,  -3.0),
        ('Brown LC 2', 1335.0, 0.0, 120.0, 'cp', 82.0,  -9.5),
        ('Brown LC 3', 1704.0, 0.0, 120.0, 'cp', 53.0, -14.0),
        ('Brown LC 4', 2234.0, 0.0, 120.0, 'cp', 47.0, -24.0),
        ('Blue LC 1',  2375.0, 0.0, 120.0, 'cp', 47.0, -27.0),
        ('Blue LC 2',  2469.0, 0.0, 120.0, 'cp', 39.0, -29.0),
    ]
    sd['materials'] = []
    for name, c, phi, gamma, opt, cp, relev in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option=opt, cp=cp, r_elev=relev, u='none')
        sd['materials'].append(m)
    # excavation face: 1/2:1 from the crest (83.4, -3) down to the floor
    # (97.5, -31.2); x on the face at elevation y is 83.4 + 0.5*(-3 - y)
    def face_x(y):
        return round(83.4 + 0.5 * (-3.0 - y), 2)
    FLOOR = [(97.5, -31.2), (145.0, -31.2)]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 17.4), (45.0, 17.4), (56.4, 6.0), (68.4, 6.0),
                                 (77.4, -3.0), (83.4, -3.0)] + FLOOR},
        {'mat_id': 1, 'coords': [(0.0, 6.0), (68.4, 6.0), (77.4, -3.0), (83.4, -3.0)] + FLOOR},
        {'mat_id': 2, 'coords': [(0.0, -3.0), (83.4, -3.0)] + FLOOR},
        {'mat_id': 3, 'coords': [(0.0, -9.5), (face_x(-9.5), -9.5)] + FLOOR},
        {'mat_id': 4, 'coords': [(0.0, -14.0), (face_x(-14.0), -14.0)] + FLOOR},
        {'mat_id': 5, 'coords': [(0.0, -24.0), (face_x(-24.0), -24.0)] + FLOOR},
        {'mat_id': 6, 'coords': [(0.0, -27.0), (face_x(-27.0), -27.0)] + FLOOR},
        {'mat_id': 7, 'coords': [(0.0, -29.0), (face_x(-29.0), -29.0)] + FLOOR},
    ]
    sd['max_depth'] = -50.0
    sd['gamma_water'] = 62.4
    sd['tcrack_depth'] = 11.4
    sd['circular'] = True
    sd['circles'] = [{'Xo': 65.0, 'Yo': 30.0, 'Depth': -20.0, 'R': 50.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp073.xlsx'))
    return 'vp073.xlsx'


def vp075():
    """Slide #75 / Duncan & Wright (2005) Fig. 7.16: the James Bay dike -- a
    granular fill embankment with a berm, on a three-layer soft clay foundation.
    Fully labeled figure (metric): ground (-17,31)-(40,31)-(58,25)-(114,25)-
    (132,19)-(168,19); clay crust el 19-15, marine clay 15-7, lacustrine clay
    7-0. Fill c'=0/phi'=30/gamma=20; crust 41/0/20; marine 34.5/0/18.8;
    lacustrine 31.2/0/20.3 (kN units). Circular search.
    Slide Bishop 1.468 / GLE 1.466 / Spencer 1.464; D&W 1.45."""
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    props = [('Fill', 0.0, 30.0, 20.0), ('Clay crust', 41.0, 0.0, 20.0),
             ('Marine clay', 34.5, 0.0, 18.8), ('Lacustrine clay', 31.2, 0.0, 20.3)]
    sd['materials'] = []
    for name, c, phi, gamma in props:
        m = dict(base)
        m.update(name=name, c=c, phi=phi, gamma=gamma, gamma_sat=gamma,
                 option='mc', u='none')
        sd['materials'].append(m)
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(-17.0, 31.0), (40.0, 31.0), (58.0, 25.0),
                                 (114.0, 25.0), (132.0, 19.0), (168.0, 19.0)]},
        {'mat_id': 1, 'coords': [(-17.0, 19.0), (168.0, 19.0)]},
        {'mat_id': 2, 'coords': [(-17.0, 15.0), (168.0, 15.0)]},
        {'mat_id': 3, 'coords': [(-17.0, 7.0), (168.0, 7.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['circular'] = True
    # Three seeds spanning shallow -> deep. The critical surface here is a deep
    # base-tangent circle through all three foundation clays; a single shallow
    # seed leaves the 9-point search in a local minimum up in the fill (FS 1.74).
    sd['circles'] = [{'Xo': 60.0, 'Yo': 60.0, 'Depth': 5.0, 'R': 55.0},
                     {'Xo': 75.0, 'Yo': 90.0, 'Depth': 0.0, 'R': 90.0},
                     {'Xo': 90.0, 'Yo': 130.0, 'Depth': 0.0, 'R': 130.0}]
    sd['non_circ'] = []
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp075.xlsx'))
    return 'vp075.xlsx'


def _vp076_slope_data():
    """Slide #76 / D&W (2005) Fig. 7.19: a homogeneous earth embankment on an
    impermeable foundation, ground (0,0)-(100,40)-(120,48)-(135,48)-(255,0),
    pool at el 40 against the whole upstream face. c'=100 psf, phi'=30,
    gamma=100 pcf; ksat 1.67e-7 ft/s, kunsat 1.67e-10 (kr0 = 1e-3)."""
    sd = load_slope_data(ACADS_1A)
    m = dict(sd['materials'][0])
    m.update(name='Material 1', c=100.0, phi=30.0, gamma=100.0, gamma_sat=100.0,
             option='mc', u='piezo', k1=1.0, k2=1.0, alpha=0.0, kr0=0.001, h0=-1.0)
    sd['materials'] = [m]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': [(0.0, 0.0), (100.0, 40.0), (120.0, 48.0),
                                 (135.0, 48.0), (255.0, 0.0)]},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 62.4
    # pool on the upstream face: hydrostatic, zero at the waterline (100,40)
    sd['dloads'] = [[{'X': 0.0, 'Y': 0.0, 'Normal': 62.4 * 40.0},
                     {'X': 100.0, 'Y': 40.0, 'Normal': 0.0}]]
    sd['circular'] = True
    sd['circles'] = [{'Xo': 160.0, 'Yo': 80.0, 'Depth': 10.0, 'R': 70.0}]
    sd['non_circ'] = []
    return sd


def vp076a():
    """Slide #76 case 1: pore pressures from an FE seepage analysis (u='seep').
    Specified head 40 on the submerged upstream face; the downstream face is an
    exit face; the foundation is impermeable (no-flow, so no BC).
    Slide Bishop 1.068 / Spencer 1.075 / GLE 1.074; D&W 1.19 & 1.08 (chart)."""
    sd = _vp076_slope_data()
    sd['materials'][0]['u'] = 'seep'
    sd['piezo_line'] = []
    sd['seepage_bc'] = {
        'specified_heads': [{'head': 40.0, 'coords': [(0.0, 0.0), (100.0, 40.0)]}],
        'exit_face': [(135.0, 48.0), (255.0, 0.0)],
    }
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp076a.xlsx'))
    return 'vp076a.xlsx'


def vp076b():
    """Slide #76 case 2: the piezometric-line approximation. The line leaves the pool
    at (100,40), crosses the dam, and daylights on the downstream face at
    (213.556, 16.356) -- where the 2.5:1 face reaches that elevation -- then follows
    the face to the toe. Slide Bishop 1.090 / Spencer 1.100 / GLE 1.094; D&W 1.16.

    The nine vertices are Slide2's OWN, read from `slope stability
    #076_-_duncan_page128_figure_7-19_wt.fez` (xslope.rs2.read_fez, `piezos[1]`).
    They replace a line digitized off the manual's raster Figure 76.2, which was
    missing the (102.21, 38.927) break below the waterline and consequently sat about
    a quarter of a foot high across the critical toe band -- worth several percent of
    FS on a problem whose own published sensitivity is 6% per half foot of line
    elevation.
    """
    sd = _vp076_slope_data()
    sd['piezo_line'] = [(0.0, 40.0), (100.0, 40.0), (102.21, 38.927),
                        (120.687, 35.616), (135.0, 33.1), (177.482, 24.809),
                        (205.209, 18.519), (213.556, 16.356), (255.0, 0.0)]
    sd['piezo_phreatic'] = False
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp076b.xlsx'))
    return 'vp076b.xlsx'


# ---------------------------------------------------------------------------
# VP104 (Slide2 #104) — Newmark / seismic / multi-modal optimization.
#
# The manual builds this on Slide2's own "Tutorial 28 Seismic Analysis with the
# Newmark Method" model, so the geometry is not printed in the verification
# manual; it was recovered by reading the tutorial model through xslope's .slmd
# importer and is transcribed as literals here (the builder needs no vendor file).
# Three layers over a horizontal base, metric, dry (no water table, no loads).
#
# Table 104.1 publishes BOTH the multi-modal (MMO) and the ordinary uni-modal
# search columns, and they agree to ~0.1%. XSLOPE has no multi-modal search, but
# it does not need one to verify this problem: the uni-modal column is exactly
# what an ordinary circular search targets. The fourth scenario, the Newmark
# displacement, needs no model: it integrates the tutorial's acceleration record,
# read from the vendor's tutorial model in the local vendor archive, at a yield
# acceleration (benchmarks/rocscience/newmark_vp104.py).
# ---------------------------------------------------------------------------

_VP104_ZONES = [                      # (mat_id, polygon vertices)
    (0, [(50, 35), (70, 35), (70, 31), (54, 31), (50, 29), (40, 27), (30, 25)]),
    (1, [(50, 29), (54, 31), (70, 31), (70, 24), (52, 24), (40, 27)]),
    (2, [(70, 24), (70, 20), (20, 20), (20, 25), (30, 25), (40, 27), (52, 24)]),
]
_VP104_PROPS = [                      # (name, c [kPa], phi [deg], gamma [kN/m3])
    ('soil1', 0.0, 38.0, 19.5),
    ('soil2', 5.3, 23.0, 19.5),
    ('soil3', 7.2, 20.0, 19.5),
]


def _vp104_slope_data(k_seismic=0.0):
    from shapely.geometry import Polygon
    from xslope.fileio import build_ground_surface_from_polygons
    sd = load_slope_data(LEVEE_POLY)                  # polygon-mode base
    base_mat = dict(sd['materials'][0])
    sd['materials'] = []
    for name, c, phi, gamma in _VP104_PROPS:
        m = dict(base_mat)
        m.update(name=name, c=c, phi=phi, gamma=gamma, option='mc', u='none')
        sd['materials'].append(m)
    sd['polygons'] = [{'polygon': Polygon(pts), 'mat_id': mid}
                      for mid, pts in _VP104_ZONES]
    gs, dom = build_ground_surface_from_polygons(sd['polygons'])
    sd['ground_surface'], sd['domain_polygon'] = gs, dom
    sd['seepage_bc'] = {'specified_heads': [], 'exit_face': []}
    sd['circular'] = True
    sd['k_seismic'] = k_seismic
    # Starting circles: mid-slope center at toe + 2H (H = 10 m, toe el 25), and a
    # shallower toe-side circle; Depth = 20 is the horizontal base elevation.
    sd['circles'] = [{'Xo': 40.0, 'Yo': 45.0, 'Depth': 20.0, 'R': 22.0},
                     {'Xo': 45.0, 'Yo': 42.0, 'Depth': 20.0, 'R': 18.0}]
    return sd


def vp104a():
    """Slide2 #104 scenario 1 (no seismic). Table 104.1: MMO FS = 1.359,
    uni-modal FS = 1.360. Also the base file for the critical-acceleration
    scenario, whose runner sets k itself (Table 104.1: Ky 0.139 / 0.140).

    Slide2's multi-modal search reshapes its surfaces away from a circle, so the
    file carries a non-circular starting surface for XSLOPE's own K_y: the
    critical circle with no seismic force sampled at eight points, toe to crest,
    which the search then reshapes. XSLOPE's K_y is the lower of the circular and
    non-circular searches, as on RS2-68."""
    sd = _vp104_slope_data(k_seismic=0.0)
    sd['non_circ'] = [{'X': x, 'Y': y, 'Movement': 'Free'} for x, y in
                      ((29.802, 25.0), (32.811, 24.468), (35.819, 24.445),
                       (38.827, 24.935), (41.836, 25.98), (44.844, 27.7),
                       (47.853, 30.38), (50.861, 35.0))]
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp104a.xlsx'))
    return 'vp104a.xlsx'


def vp104b():
    """Slide2 #104 scenario 2: pseudo-static with k = 0.15. Table 104.1:
    MMO FS = 0.978, uni-modal FS = 0.980."""
    sd = _vp104_slope_data(k_seismic=0.15)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp104b.xlsx'))
    return 'vp104b.xlsx'


# ---------------------------------------------------------------------------
# VP103 (Slide2 #103) — two-layer undrained slope, deep vs shallow mechanism.
#
# Source geometry: Guo & Griffiths (2020), Fig. 1(a) — an embankment of height H
# and undrained strength cu1 on a foundation of undrained strength cu2, over a
# firm base at depth DH BELOW THE CREST (Taylor's depth factor). The crest runs
# 2H back from the slope break and the toe bench runs H beyond the toe; the face
# is 1V : cot(beta)H. The manual's §103 builds the paper's headline case,
# cot(beta) = 2.0 and D = 2.0, at the paper's H = 18 m, cu1 = 60 kPa and
# gamma = 20 kN/m3 for both layers (Figure 103.2 prints the material table:
# cu2 = 84 / 90 / 96 kPa, i.e. strength ratios P = cu2/cu1 = 1.4 / 1.5 / 1.6).
#
# So, with H = 18: crest top el 36, interface el 18, firm base el 0; ground
# (0,36)-(36,36)-(72,18)-(90,18).
#
# The problem is a MECHANISM problem, not a single-FS problem: each strength
# ratio admits two competing minima — a DEEP mechanism through both layers, whose
# FS rises with cu2, and a SHALLOW mechanism confined to the embankment, whose FS
# does not depend on cu2 at all. Slide2 separates them with a multi-modal search;
# XSLOPE separates them with a tangent_depth window (the RS2-61 precedent), which
# is what the test tags in docs/verification/rocscience.md do. Each file therefore
# carries BOTH starting circles (one per zone) and, as its non-circular seed, the
# mechanism that needs shape optimization to match the vendor.
# ---------------------------------------------------------------------------

_VP103_H = 18.0
_VP103_GROUND = [(0.0, 36.0), (36.0, 36.0), (72.0, 18.0), (90.0, 18.0)]
_VP103_INTERFACE = [(0.0, 18.0), (90.0, 18.0)]

# Non-circular seeds, sampled off the two mode-isolated critical circles in ten
# points each. Endpoints sit exactly on the ground surface with an explicit Y
# (Free ends move along it); interior points move vertically (Horiz).
#   deep    — circle (52.3, 48.5) tangent to the firm base, exit clamped just
#             inside the right boundary at x = 89
#   shallow — circle (55.4, 57.0) tangent to the interface at el 18, exiting on
#             the face at (68, 20)
_VP103_SEED_DEEP = [
    (5.44, 36.00), (14.72, 17.84), (24.01, 9.11), (33.29, 3.88), (42.58, 0.98),
    (51.86, 0.00), (61.15, 0.81), (70.43, 3.52), (79.72, 8.49), (89.00, 18.00),
]
_VP103_SEED_SHALLOW = [
    (22.54, 36.00), (27.59, 29.66), (32.64, 25.33), (37.69, 22.25), (42.74, 20.11),
    (47.79, 18.75), (52.85, 18.08), (57.90, 18.08), (62.95, 18.74), (68.00, 20.00),
]


def _vp103_seed(pts):
    return [{'X': x, 'Y': y,
             'Movement': 'Free' if i in (0, len(pts) - 1) else 'Horiz'}
            for i, (x, y) in enumerate(pts)]


def _vp103_slope_data(cu2, seed):
    sd = load_slope_data(ACADS_1A)
    base = dict(sd['materials'][0])
    m0 = dict(base); m0.update(name='Embankment', c=60.0, phi=0.0, gamma=20.0,
                               gamma_sat=20.0, option='mc', u='none')
    m1 = dict(base); m1.update(name='Foundation', c=cu2, phi=0.0, gamma=20.0,
                               gamma_sat=20.0, option='mc', u='none')
    sd['materials'] = [m0, m1]
    sd['profile_lines'] = [
        {'mat_id': 0, 'coords': list(_VP103_GROUND)},
        {'mat_id': 1, 'coords': list(_VP103_INTERFACE)},
    ]
    sd['max_depth'] = 0.0
    sd['gamma_water'] = 9.81
    sd['circular'] = True
    # Starting circles, house convention: center near mid-slope at the toe
    # elevation + 2H (y = 54), one per mechanism zone. Depth = 3 puts the first
    # circle in the foundation (deep mode) and Depth = 18 on the layer interface
    # (shallow mode). The deep circle is nudged to Xo = 52 / Depth = 3 rather than
    # 54 / 0 so that both ends still land on the ground surface: a circle tangent
    # to the firm base from x = 54 runs out past the right boundary at x = 90.
    sd['circles'] = [{'Xo': 52.0, 'Yo': 54.0, 'Depth': 3.0, 'R': 51.0},
                     {'Xo': 54.0, 'Yo': 54.0, 'Depth': 18.0, 'R': 36.0}]
    sd['non_circ'] = _vp103_seed(seed)
    return sd


def vp103a():
    """Slide2 #103 / Guo & Griffiths (2020) Fig. 5(a): strength ratio
    P = cu2/cu1 = 1.4 (cu2 = 84 kPa). Deep mechanism is critical.
    Slide2 Spencer (PS + Surface Altering): 1.215 multi-modal / 1.216
    uni-modal."""
    sd = _vp103_slope_data(84.0, _VP103_SEED_DEEP)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp103a.xlsx'))
    return 'vp103a.xlsx'


def vp103b():
    """Slide2 #103 / Guo & Griffiths (2020) Fig. 5(b): strength ratio P = 1.5
    (cu2 = 90 kPa) — the paper's FEM transition point Pcrit. Slide2 Spencer
    multi-modal: 1.290 deep (critical) and 1.324 shallow."""
    sd = _vp103_slope_data(90.0, _VP103_SEED_DEEP)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp103b.xlsx'))
    return 'vp103b.xlsx'


def vp103c():
    """Slide2 #103 / Guo & Griffiths (2020) Fig. 5(c): strength ratio P = 1.6
    (cu2 = 96 kPa). Slide2 Spencer multi-modal: 1.366 deep and 1.315 shallow
    (critical) — the mode has swapped."""
    sd = _vp103_slope_data(96.0, _VP103_SEED_DEEP)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp103c.xlsx'))
    return 'vp103c.xlsx'


def vp103d():
    """Slide2 #103 at P = 1.6, seeded on the SHALLOW mechanism instead of the
    deep one, so the shape-optimized shallow minimum can be searched directly
    (Slide2 multi-modal: 1.315). The shallow mechanism never enters the
    foundation, so its factor of safety is the same at every strength ratio —
    one file covers all three."""
    sd = _vp103_slope_data(96.0, _VP103_SEED_SHALLOW)
    save_slope_data_to_xlsx(sd, os.path.join(OUT, 'vp103d.xlsx'))
    return 'vp103d.xlsx'


# Every builder in this module, in problem-number order.  ``verify_rebuild.py``'s
# ``problems`` group is this list, so a builder that is missing here is a builder
# whose corpus file nothing guards: it stops being regenerated and drifts away from
# the builder that is supposed to be authoritative for it.  Keep it sorted, and see
# the completeness check below.
BUILDERS = [
    vp002, vp003, vp004, vp005, vp005_zone, vp006, vp008, vp009, vp010, vp015, vp016, vp017, vp018,
    vp019, vp020, vp021a, vp021b, vp021c, vp022a, vp022b, vp023, vp024, vp025, vp026, vp027,
    vp027_fem, vp028a, vp028b, vp028c, vp029, vp029_split, vp030a, vp030b, vp032a,
    vp032a_fem, vp032b, vp032c, vp032c_fem, vp033, rs2_25_noncirc, vp034, vp035, vp036, vp037, vp039a,
    vp039b, vp039c, vp039d, vp040, vp041, vp042, vp043, vp044a, vp044b, vp044c, vp045a,
    vp045b, vp046, vp047, vp048, vp049, vp050, vp051, vp052a, vp052b, vp053, vp054a, vp054b,
    vp055, vp056, vp057, vp058, vp059, vp060, vp060_four_nails, vp061a, vp061b, vp062a, vp062b, vp063, vp064,
    vp065, vp066, vp067, vp067c, vp068, vp068_zone, vp069, vp069_fine, vp070a, vp070b,
    vp071a, vp071b, vp072a, vp072a_zone,
    vp072b, vp073, vp074, vp075, vp076a, vp076b, vp077a, vp077b, vp078, vp078b, vp078c,
    vp079, vp080a, vp080b, vp081, vp082, vp083a, vp083b, vp084a, vp084b, vp084c, vp084d,
    vp085a, vp085b, vp086, vp087, vp087_fem, vp088, vp088_fem, vp089, vp089_fem,
    vp090, vp090_fem, vp090_fem_fine, vp091, vp091_fem, vp092, vp092_fem, vp093,
    vp093_fem, vp093_fem_fine,
    vp094, vp094_fem, vp096, vp097, vp098, vp099, vp100, vp101, vp102a, vp102b, vp103a, vp103b, vp103c,
    vp103d, vp104a, vp104b, vp106a, vp106b, vp106c, vp106d, vp106e, vp107a, vp107b, vp108a,
    vp108b, vp109,
]


def _unregistered_builders():
    """Names of ``vpNNN`` builders defined here but absent from ``BUILDERS``.

    Registration used to be a hand-edited one-line list, and 23 builders were
    written into this module without ever reaching it.  Nothing noticed, because
    the only thing that reads the list is the rebuild guard, and a file the guard
    never rebuilds is a file the guard cannot report on.  Deriving the answer from
    the module namespace closes that loop: the next builder to be forgotten fails
    at import instead of quietly dropping out of the corpus contract.
    """
    import re as _re
    registered = {b.__name__ for b in BUILDERS}
    defined = {n for n, f in globals().items()
               if _re.fullmatch(r'vp\d+[a-z0-9_]*', n) and callable(f)
               and getattr(f, '__module__', None) == __name__}
    return sorted(defined - registered)


if _unregistered_builders():                                 # pragma: no cover
    raise AssertionError(
        'builders defined but not in BUILDERS (their corpus files would go '
        'unguarded): ' + ', '.join(_unregistered_builders()))

if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    for b in BUILDERS:
        print('built', b())
