"""Manifest of the input-template docs images: which workbook / sheet / window
each ``docs/usage/images/sheet_*.png`` is rendered from.

Consumed by ``tools/render_sheet.py`` (``python tools/render_sheet.py`` rebuilds
every entry). Sources are either committed sample files (``docs/lem/files`` etc.,
whose sheet layouts are identical in template v12 and v15) or the current-version
files (re)built by ``tools/build_docs_sheet_samples.py`` under
``docs/usage/sample_sheets/`` (mat / rapid / seep-bc, the sheets that changed
shape or need data no committed file carries).

The renderer auto-frames each image to its formatted-content bounding box plus one
spare row/column of margin, and auto-extends the right edge so Excel-style overflow
(the option/help legends) renders complete. So ``rows`` is only needed where the row
window must be pinned (the three ``mat`` views, kept row-aligned), and ``cols`` only
where a horizontal *selection* is required — the multi-table sheets (show N tables,
not all 15/6 slots), the ``seep bc`` tables (the used ones and one empty), and the sheets
whose real content stops before a block of hidden dropdown-list data (reinforce, piles).

Each entry:
  out            output PNG name in docs/usage/images/
  src            source workbook, repo-relative
  sheet          worksheet name
  rows           (first, last) 1-based inclusive row window, pinned verbatim (optional)
  cols           column selection as letters, e.g. "A:U" or "A:L,T:Z"      (optional)
  identity_cols  columns re-shown at the left of a split view              (optional)
  renderer       "grid" (default), "libreoffice", or "manual" (keep-manual)
  note           free text (used with renderer="manual")
"""

# The editable master the docs page links for download (docs/inputs/input_template.xlsx),
# NOT the bundled package copy (xslope/resources/): the two can lag between a master edit
# and the next resource sync, and the main-sheet image must match the template a reader
# actually downloads and the version the docs prose describes. Same sourcing rationale as
# build_mat() in tools/build_docs_sheet_samples.py.
TEMPLATE = "docs/inputs/input_template.xlsx"
MAT = "docs/usage/sample_sheets/sheets_mat.xlsx"
RAPID = "docs/usage/sample_sheets/sheets_rapid.xlsx"
SEEPBC = "docs/usage/sample_sheets/sheets_seepbc.xlsx"
TSEEP = "docs/usage/sample_sheets/sheets_tseep.xlsx"
POLY = "docs/usage/sample_sheets/sheets_polygon.xlsx"
JOINTS = "docs/usage/sample_sheets/sheets_joints.xlsx"

SHEETS = [
    # main comes from the blank template (what that section describes); auto-framed.
    # rows capped above the hidden dropdown lists (49+): the page documents
    # the inputs, not the lookup blocks behind the dropdowns.
    {"out": "sheet_main.png", "src": TEMPLATE, "sheet": "main", "rows": (1, 27)},
    # (Template v22 retired the 'plot' sheet — its live Excel chart was the only
    # entry that needed the "libreoffice"/"manual" renderers. Visual verification of
    # a model now lives in XSLOPE Studio and plot_inputs().)

    # mat (v26, 43 cols A:AQ) — one wide sheet shown as three views, each matching
    # one of the sheet's own row-9 band headers exactly, so the split needs no
    # hand-picked column break: "Shear Strength/Stiffness" (C:Z, which carries the
    # v17 matric-suction pair phi_b/s_cap alongside t_cut/E/nu, and so all four
    # option legends: strength options, the color legend, pore-pressure options, and
    # the elastic row), "Standard Deviations" (AA:AF), and "Seepage" (AG:AQ, which
    # carries the unsat-model legend, the v26 Mualem exponent l at AO, and the v18
    # transient-storage pair Ss/Sy at AP/AQ). Each view re-shows the mat/name identity columns on the left; rows
    # auto-frame to that view's own content (the row-number gutter keeps the material
    # rows aligned across views by absolute row number, not by shared framing top).
    #
    # These windows MUST track the row-9 merges: v19's ssr_zone insert at column O
    # pushed the last two bands one column right, and v20's DELETION of that column
    # pulled them back, so both moves had to be tracked here — a stale window makes
    # the renderer look up a merge anchor outside its own frame (KeyError) rather
    # than quietly cropping.
    {"out": "sheet_mat1.png", "src": MAT, "sheet": "mat",
     "cols": "C:Z", "identity_cols": "A:B"},
    {"out": "sheet_mat2.png", "src": MAT, "sheet": "mat",
     "cols": "AA:AF", "identity_cols": "A:B"},
    {"out": "sheet_mat3.png", "src": MAT, "sheet": "mat",
     "cols": "AG:AQ", "identity_cols": "A:B"},

    # profile / polygon / dloads carry many blank table slots; select the filled
    # tables and let the renderer keep their full (bordered) height.
    {"out": "sheet_profile.png", "src": RAPID, "sheet": "profile", "cols": "A:N",
     "rows": (1, 14)},
    # polygon: the levee's four material zones followed by one block of every other
    # v21 Type — the three SSR overlays and a mesh refine region — so the image shows
    # the whole Type vocabulary, the optional Size row filled on some blocks and
    # blank on others, and the conditional greying of the Mat ID / name-echo rows
    # that a non-material Type triggers. Eight blocks at three columns each = A:X;
    # this window MUST cover every block the sample builds, or the last one is
    # silently cropped out of the image.
    {"out": "sheet_polygon.png", "src": POLY, "sheet": "polygon", "cols": "A:X"},
    {"out": "sheet_piezo.png", "src": RAPID, "sheet": "piezo", "rows": (1, 17)},
    {"out": "sheet_circles.png", "src": RAPID, "sheet": "circles"},
    {"out": "sheet_noncirc.png", "src": "docs/lem/files/xslope_noncircular.xlsx",
     "sheet": "non-circ", "rows": (1, 8)},
    {"out": "sheet_dloads.png", "src": RAPID, "sheet": "dloads", "cols": "A:P",
     "rows": (1, 9)},
    {"out": "sheet_dloads2.png", "src": RAPID, "sheet": "dloads (2)", "cols": "A:P",
     "rows": (1, 9)},
    # reinforce/piles: stop at the real table edge — the columns beyond hold hidden
    # dropdown-list source data (AB:AD). piles keeps its LEM/FEM colour key (to T).
    # A:T is the v24 reinforce sheet's own table edge: Adhesion and Delta sit
    # between Lp2 and Tend1, so the table that used to end at Area in column R
    # ends at Area in column T.
    {"out": "sheet_reinforce.png", "src": "docs/lem/files/xslope_reinforce.xlsx",
     "sheet": "reinforce", "cols": "A:T", "rows": (1, 10)},
    # joints (v27): the whole table, A:O -- the residual pair and the dilation
    # angle sit between phi and t_cut, so the table that ended at Jred in column L
    # ends at Jred in column O. There is no hidden lookup block behind it, and the
    # Yes/No list on Jred is a validation list rather than in-sheet data.
    # Rows on this and the other table sheets stop a few past the sample data;
    # otherwise every pre-bordered empty row of the template is drawn.
    {"out": "sheet_joints.png", "src": JOINTS, "sheet": "joints", "cols": "A:O",
     "rows": (1, 10)},
    {"out": "sheet_piles.png", "src": "docs/lem/files/xslope_piles.xlsx",
     "sheet": "piles", "cols": "A:T"},
    {"out": "sheet_lloads.png", "src": "docs/inputs/slope/xslope_nail_axial.xlsx",
     "sheet": "lloads", "rows": (1, 6)},
    # Template v29: ten typed boundary tables. Set 1 shows its four (two heads, a
    # flux, an exit face) and the next, empty one; set 2 its three and the next. The
    # rest of the ten are the same empty table repeated, so they are left off.
    {"out": "sheet_seepbc.png", "src": SEEPBC, "sheet": "seep bc",
     "cols": "A:O", "rows": (1, 9)},
    {"out": "sheet_seepbc2.png", "src": SEEPBC, "sheet": "seep bc (2)",
     "cols": "A:L", "rows": (1, 9)},
    # tseep (v18) — the transient-seepage time-series table (time axis in column B,
    # named series across C..) plus the run-controls block in columns I/J. Rendered
    # from a filled sample so the layout and an example drawdown series both read. The
    # template pre-borders an empty fill-in grid down to row 100, so the rows are pinned
    # to the populated region (like the mat views) instead of auto-framing to that grid.
    # (v22 drops the save_times header one row, to J11, so the populated region now
    # reaches row 13 — the window keeps one spare row below it.)
    {"out": "sheet_tseep.png", "src": TSEEP, "sheet": "tseep",
     "rows": (1, 14), "cols": "A:K"},
]
