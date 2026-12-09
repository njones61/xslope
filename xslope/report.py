# Copyright 2025 Norman L. Jones
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""The Analysis Report: one document model, rendered per format.

An analysis that ends in a screenshot ends in an argument. This module turns a
model and its solutions into a formal document — the thing that gets submitted,
reviewed and filed.

**The content tree comes first.** :func:`build_report` produces a
:class:`Report`: an ordered list of :class:`Section` objects, each holding
:class:`Prose`, :class:`Figure`, :class:`Table`, :class:`KeyValues` and
:class:`Bullets` blocks. It knows nothing about Word, PDF or LaTeX — a figure is
a PNG on disk with a caption and a number, a table is headers and rows of
strings. Every question about *what the report says* is answered here, and is
testable without a renderer.

**Renderers consume the tree.** :mod:`xslope.report_docx` is the first
(``python-docx`` over the styles template in ``xslope/resources``). PDF and
LaTeX renderers read the same tree.

:func:`generate_report` is the public entry point and works headless::

    ok, out = generate_report(slope_data, {"lem": bundle},
                              {"title": "North Levee"}, "report.docx")

``solutions`` maps an engine name to its solved bundle, or to a list of bundles
when several methods were run::

    {"lem": {"slice_df": df, "failure_surface": fs, "results": res,
             "search": search_or_None, "method": "spencer"}}

A seepage or finite element run that is already saved beside the model is read
back into that mapping by :func:`solutions_from_sidecars` rather than solved
again.

Figures are rendered by the same plotting functions Studio draws with, at 300 dpi,
so what is in the report is what was on screen. They are embedded in the document
and their files are thrown away with the temporary directory they were drawn in,
unless the caller names a ``figure_dir`` to keep them in. The exception is the
slice force diagrams (:data:`FORCE_DIAGRAMS`), which are drawn by hand rather
than plotted: they ship inside the package and are embedded from there.

Every figure and every table is cited by number in the prose, as a technical
report is read: :func:`cite` writes the phrase and the cross-reference together,
always from the number the counter assigned, and the sentence that carries it is
built where the block is built so that a block the options leave out takes its
citation with it.
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import math
import os
import re
import shutil
import tempfile
from dataclasses import dataclass, field
from datetime import datetime

#: Figure size, in inches, for the report's full-width plots. Chosen to sit
#: inside a 1 in margin on US Letter portrait without being scaled down.
FIGURE_SIZE = (9.0, 5.5)

#: Rendering resolution for every figure the report embeds.
FIGURE_DPI = 300

#: The slice key is drawn smaller than the report's other plots.
#:
#: It has one job — to say where slice 9 is — and at full text width it took half
#: a page and then a whole sheet, because the landscape table it keys cannot share
#: a page with it. Type in a matplotlib figure is set in POINTS and does not scale
#: with the figure, so a plot drawn small carries larger numbers for its size than
#: the same plot drawn large and reduced. This is the smallest size at which the
#: crowded forty-slice key still lays its numbers out without collisions.
SLICE_KEY_SIZE = (7.5, 4.6)

#: How large a slice number is meant to come out on the page, in points.
#:
#: The key is printed at whatever width puts its SMALLEST number at this size, so
#: a key of fifteen slices takes a fraction of the page and a key of forty takes
#: as much of it as it needs. A width picked once for both printed the crowded key
#: too small to read or the sparse one four times larger than it had any use for.
SLICE_KEY_LABEL_PT = 7.0

#: The narrowest the key is printed, whatever its numbers would allow.
SLICE_KEY_MIN_IN = 3.5


def slice_key_width(smallest_pt, full_width=6.5):
    """How wide to print a slice key whose smallest number is set at
    ``smallest_pt`` in the figure — never wider than the page allows and never
    narrower than :data:`SLICE_KEY_MIN_IN`."""
    if not smallest_pt or smallest_pt <= 0:
        return full_width
    want = SLICE_KEY_SIZE[0] * SLICE_KEY_LABEL_PT / float(smallest_pt)
    return round(min(full_width, max(SLICE_KEY_MIN_IN, want)), 2)

#: The method a report falls back to when nobody names one.
DEFAULT_METHOD = "spencer"

#: Display names for the limit-equilibrium methods, in the order the factor of
#: safety summary lists them. Which methods EXIST is read from the solver (see
#: :func:`supported_methods`); this dict only says how they are spelled and in
#: what order, and a method missing from it is still reported, under its key.
METHOD_NAMES = {
    "oms": "Ordinary Method of Slices",
    "bishop": "Bishop's Simplified Method",
    "janbu": "Janbu's Simplified Method",
    "corps": "Corps of Engineers Method",
    "lowe": "Lowe and Karafiath Method",
    "spencer": "Spencer's Method",
    "mprice": "Morgenstern-Price Method",
}

#: What each method assumes and which equilibrium conditions it satisfies, in
#: one paragraph. It opens the method's own Results section so that section
#: stands on its own: a reader who arrives at a slice table or a factor of
#: safety learns what produced it without paging back to the Calculations
#: section, which may be switched off. Each is written from the method's own
#: documentation page (:data:`METHOD_DOC_PAGES`) and says the same thing in the
#: same terms; the Calculations section carries the link, so these do not.
METHOD_SUMMARIES = {
    "oms": (
        "The Ordinary Method of Slices satisfies moment equilibrium of the "
        "sliding mass about the center of the circle, and no other condition. "
        "Interslice forces are neglected entirely and the base normal force is "
        "obtained by resolving the slice forces perpendicular to its own base, "
        "so the factor of safety follows in one pass with no iteration. The "
        "method takes moments and therefore needs a center of rotation: it "
        "applies to circular and composite surfaces only."),
    "bishop": (
        "Bishop's Simplified Method satisfies vertical force equilibrium of "
        "each slice and moment equilibrium of the sliding mass about the center "
        "of the circle. The interslice forces are assumed horizontal, which "
        "neglects the interslice shear. The base normal force that follows from "
        "vertical equilibrium depends on the factor of safety itself, so the "
        "two are solved together by iteration. The method applies to circular "
        "and composite surfaces."),
    "janbu": (
        "Janbu's Simplified Method satisfies vertical force equilibrium of each "
        "slice and horizontal force equilibrium of the sliding mass as a whole; "
        "it does not satisfy moment equilibrium. The interslice shear is "
        "neglected, and the base normal force is the same iterative relation "
        "Bishop's method uses. The factor of safety from that balance is then "
        "multiplied by Janbu's empirical correction factor f_o, which "
        "compensates for the neglected interslice shear. The method applies to "
        "circular and non-circular surfaces."),
    "corps": (
        "The Corps of Engineers Method satisfies force equilibrium — both "
        "horizontal and vertical — of every slice, and does not satisfy moment "
        "equilibrium. The interslice forces are assumed parallel at an "
        "inclination the method's own convention fixes from the geometry, which "
        "here is the ground surface at each slice boundary. The method applies "
        "to circular and non-circular surfaces; because the factor of safety "
        "depends on that assumed inclination, it is best read as a comparison "
        "against a complete-equilibrium method."),
    "lowe": (
        "The Lowe and Karafiath Method satisfies force equilibrium — both "
        "horizontal and vertical — of every slice, and does not satisfy moment "
        "equilibrium. The interslice force at each boundary is inclined at the "
        "average of the ground-surface slope and the slip-surface slope there. "
        "The method applies to circular and non-circular surfaces; tying the "
        "inclination to the base slope makes the result sensitive to the shape "
        "of a non-circular surface, so it too is best read as a comparison "
        "against a complete-equilibrium method."),
    "spencer": (
        "Spencer's Method is a complete-equilibrium procedure: it satisfies "
        "force equilibrium — both horizontal and vertical — and moment "
        "equilibrium of the sliding mass. Its single assumption is that the "
        "interslice forces are parallel, at one constant inclination θ, and the "
        "factor of safety and θ are solved together from those two conditions. "
        "The method applies to circular and non-circular surfaces and is the "
        "recommended basis for design."),
    "mprice": (
        "The Morgenstern-Price Method is a complete-equilibrium procedure: it "
        "satisfies force equilibrium — both horizontal and vertical — and "
        "moment equilibrium of the sliding mass. The interslice inclination is "
        "allowed to vary along the surface as tan θ = λ·f(x) for a chosen "
        "function f, with λ and the factor of safety solved together; Spencer's "
        "method is the special case f(x) = 1. The method applies to circular "
        "and non-circular surfaces."),
}

#: Where the published documentation lives. The same base URL ``mkdocs.yml``
#: declares as ``site_url`` and ``tools/make_corpus_index.py`` writes into the
#: corpus index; that tool is not shipped in the wheel, so the constant is here
#: too, and the two are checked against ``mkdocs.yml`` by the report checks.
DOCS_BASE_URL = "https://xslope.org/en/latest/"

#: The documentation page each limit-equilibrium method is derived on, as a path
#: under ``docs/``. The force-equilibrium methods share one page.
METHOD_DOC_PAGES = {
    "oms": "lem/oms.md",
    "bishop": "lem/bishop.md",
    "janbu": "lem/janbu.md",
    "corps": "lem/force_eq.md",
    "lowe": "lem/force_eq.md",
    "spencer": "lem/spencer.md",
    "mprice": "lem/mprice.md",
}


#: The slice free-body diagram each method's derivation displays as its COMPLETE
#: force set — the figure under "Complete Formulation" on the page
#: :data:`METHOD_DOC_PAGES` names, drawn by hand and kept in ``docs/lem/images``.
#: Methods that share a derivation share a diagram: Janbu's takes the Ordinary
#: Method's, the two force-equilibrium methods take the one their common page
#: draws, and Morgenstern-Price takes Spencer's, which its own page displays and
#: refers every symbol to.
#:
#: The diagram carries every force a slice can take. A method's equation prints
#: the subset the model populates, which is the same relation the derivation
#: pages hold between their figure and their equations.
FORCE_DIAGRAMS = {
    "oms": "oms_complete.png",
    "janbu": "oms_complete.png",
    "bishop": "bishop_complete.png",
    "corps": "slice_fe_complete.png",
    "lowe": "slice_fe_complete.png",
    "spencer": "spencer3_forces.png",
    "mprice": "spencer3_forces.png",
}

#: The smallest glyph on a force diagram, printed, in inches. No diagram is
#: printed narrower than the width at which its own smallest glyph reaches this
#: height.
#:
#: BASIS: the true smallest glyph on each drawing, human-pinned — see
#: :data:`FORCE_DIAGRAM_GLYPH_PX`. Spencer's subscript v sets the binding case at
#: 0.0268 in. The previous 0.030 floor was calibrated on a tenth-percentile proxy
#: and is NOT comparable to this one: a percentile sits above a minimum by
#: construction, so holding a true minimum to a number derived from a percentile
#: would tighten the rule without anyone choosing to. 0.025 in is the round number
#: below the binding case; the drawings clear it by between 7% and 105%.
FORCE_DIAGRAM_LABEL_IN = 0.025

#: The smallest real glyph on each drawing, in pixels of that drawing, and in the
#: comment beside it, which glyph that is. PINNED, and READ BY A HUMAN from the
#: image at each redraw.
#:
#: It is pinned rather than measured because no rule separates lettering from the
#: drawings' own marks. The curved dimension arrows taper, and at the threshold
#: the measurement uses their tails break into 4 px fragments that sit below every
#: real letter; so do slivers of the long diagonals and the dashed construction
#: lines. Two discriminators were tried on the whole set and both fail: fill ratio
#: puts fragments (0.40-0.50) exactly among the glyphs, and growth into a
#: connected structure at a laxer threshold flags Bishop's genuine subscripts as
#: loudly as it flags the fragments. So the fragments are excluded by eye, once,
#: and written down.
#:
#: A check anchors each pin to the artwork: the pinned height must still be found
#: among the blob heights the image measures, within a pixel. A pin left behind by
#: a redraw — a number read off lettering that is no longer on the drawing —
#: therefore fails instead of passing quietly. The redraw itself is caught in any
#: case by :data:`FORCE_DIAGRAM_BLOCK_PX`, which is re-measured every run; what
#: the anchor adds is that the GLYPH number cannot survive one unexamined.
FORCE_DIAGRAM_GLYPH_PX = {
    "oms_complete.png": 12,       # the subscript p of theta-p
    "bishop_complete.png": 6,     # the + of the subscript i+1 in E_(i+1)
    "slice_fe_complete.png": 7,   # the prime of N'
    "spencer3_forces.png": 5,     # the subscript v of x_v
}

#: The printed width of the SOIL BLOCK — the tan slice body — in inches. Every
#: force diagram prints at whatever width puts its block at this size, so the
#: free body is the same object from section to section.
#:
#: The four drawings frame that block differently: it is half the width of the
#: Ordinary Method's page and a quarter of Spencer's, which surrounds it with
#: coordinate dimensions. Printed at one width each, or at widths derived from
#: their lettering, the slice itself came out a third larger in one section than
#: in another, and a reader turning from one method's free body to the next was
#: shown the same slice at four sizes.
#:
#: At 0.90 in every drawing's smallest glyph clears
#: :data:`FORCE_DIAGRAM_LABEL_IN`: the Ordinary Method's prints 0.0512 in,
#: Bishop's 0.0285 in, the force-equilibrium drawing's 0.0300 in, and Spencer's
#: 0.0268 in, which is the binding case. Spencer's is the widest drawing at
#: 3.36 in and sits inside the text column.
FORCE_DIAGRAM_BLOCK_IN = 0.90

#: The tan block, in pixels, on each drawing: its width and the width of the
#: image it is drawn on. Measured once, from the PNGs, and written here — the
#: report reads no pixels at build time. A check re-measures every image and
#: fails a drawing whose block has moved.
FORCE_DIAGRAM_BLOCK_PX = {
    "oms_complete.png": (210, 417),
    "bishop_complete.png": (189, 389),
    "slice_fe_complete.png": (210, 467),
    "spencer3_forces.png": (168, 627),
}

#: Printed width of each force diagram, in inches — one width per drawing, and
#: each is the width at which that drawing's block reaches
#: :data:`FORCE_DIAGRAM_BLOCK_IN`, to the hundredth of an inch. They are PINNED,
#: not re-derived at build time: these four drawings are fixed artwork, the sizes
#: they print at were chosen against the rendered page, and a width that moved
#: because a measurement drifted would move the free body under a reader who has
#: already learned to read it at one size.
#:
#: A check re-measures the block on every PNG and holds these four to the one
#: rule: the same block, within a hundredth of an inch, in every section, and no
#: drawing's smallest label under the height it is read at.
FORCE_DIAGRAM_WIDTHS = {
    "oms_complete.png": 1.78,
    "bishop_complete.png": 1.85,
    "slice_fe_complete.png": 2.00,
    "spencer3_forces.png": 3.36,
}

#: Where a drawing has no width of its own. Nothing in the shipped set uses it.
FORCE_DIAGRAM_WIDTH_IN = 2.8


def force_diagram_width(method):
    """Printed width, in inches, of the free body ``method`` is drawn on."""
    name = FORCE_DIAGRAMS.get(str(method or "").lower())
    return FORCE_DIAGRAM_WIDTHS.get(name, FORCE_DIAGRAM_WIDTH_IN)


def force_diagram(method):
    """Filesystem path to the slice force diagram for ``method``, or ``""``.

    The PNG ships inside the package (``xslope/resources``), as the input
    template and the report template do: ``docs/`` is not in the wheel, so the
    copy the report embeds cannot be the docs master. The two are kept
    byte-identical by a check in ``run_tests.py``.
    """
    name = FORCE_DIAGRAMS.get(str(method or "").lower())
    if not name:
        return ""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "resources", name)
    return path if os.path.exists(path) else ""


def docs_url(page):
    """``"lem/oms.md"`` -> the published page's URL.

    mkdocs serves a page at its path with the suffix dropped and a trailing
    slash, and an ``index`` page at its directory. One helper, so a report
    section that cites a documentation page — this one now, seepage and finite
    element later — does not each invent the mapping.
    """
    parts = str(page or "").strip("/").split("/")
    if not parts or not parts[0]:
        return DOCS_BASE_URL
    parts[-1] = parts[-1].rsplit(".", 1)[0] if "." in parts[-1] else parts[-1]
    if parts[-1] == "index":
        parts = parts[:-1]
    tail = "/".join(parts)
    return DOCS_BASE_URL + (f"{tail}/" if tail else "")


def method_doc_url(method):
    """The published derivation page for a solver method, or ``""``."""
    page = METHOD_DOC_PAGES.get(str(method).lower())
    return docs_url(page) if page else ""


#: Roughly how many characters of 8.5 pt bold header text fit across the 6.5 in of
#: table a portrait page allows. Divided by the column count it gives the longest
#: word a header may carry: a longer one does not wrap between columns, because
#: Word breaks a word that will not fit rather than widening past the page —
#: "Application" in a ten-column table prints as "Applicatio n".
HEADER_CHARS_PER_ROW = 95


def max_header_word(n_cols):
    """The longest word a header may carry in an ``n_cols`` portrait table."""
    return max(4, int(HEADER_CHARS_PER_ROW / max(1, n_cols)))


# ---------------------------------------------------------------------------
# The content tree
# ---------------------------------------------------------------------------

@dataclass
class Block:
    """Base for everything a section can contain. ``kind`` is what a renderer
    dispatches on, so a renderer never needs ``isinstance``."""

    kind: str = field(init=False, default="block")


@dataclass
class Prose(Block):
    """A paragraph of running text.

    ``links`` is ``[(display text, target), ...]``. A target beginning with ``#``
    is a bookmark elsewhere in the document — the cross-reference from the
    calculations to the slice table — and anything else is a URL. The renderer
    finds each display text in ``text`` and turns that phrase into a link, so the
    sentence is written once, as a sentence.

    ``bold`` is a list of phrases in ``text`` to set in bold, by the same
    find-the-phrase rule: an answer a reader is looking for — the factor of
    safety in the sentence that states it — should be findable without reading
    the sentence.
    """

    text: str
    links: list = field(default_factory=list)
    bold: list = field(default_factory=list)

    def __post_init__(self):
        self.kind = "prose"


@dataclass
class Bullets(Block):
    """An unordered list of short statements."""

    items: list

    def __post_init__(self):
        self.kind = "bullets"


@dataclass
class KeyValues(Block):
    """A label/value block — the shape of every "what was this run" statement.

    Rendered as a two-column borderless table, which reads as a definition list
    in Word and stays a table everywhere else.
    """

    items: list                       # [(label, value), ...], both strings
    title: str = ""

    def __post_init__(self):
        self.kind = "keyvalues"


@dataclass
class Figure(Block):
    """A rendered PNG, its caption, and where it came from.

    ``source`` records which analysis produced it (``"bishop critical surface"``)
    so two reports that differ only in the method they document differ visibly in
    their tree, not only in their pixels.

    ``landscape`` asks the renderer for a rotated page, as a table does — the
    slice-key figure takes one so that it stands beside the slice table it keys
    rather than a page away from it. ``width_in`` of zero means "as wide as the
    page allows", which is how a figure asks to be large without naming a number
    that only holds for one paper size.
    """

    path: str
    caption: str
    number: int = 0
    source: str = ""
    width_in: float = 6.5
    landscape: bool = False

    def __post_init__(self):
        self.kind = "figure"


@dataclass
class Table(Block):
    """Headers, rows of strings, and a caption.

    ``landscape`` asks the renderer for a rotated page — the slice table's whole
    reason for existing. ``legend`` is ``[(term, definition), ...]``, printed
    beneath the table. ``bookmark`` names a Word bookmark placed on the table, so
    a paragraph elsewhere can link to it. ``bold_rows`` holds the indices of the
    rows a reader is meant to find first — the methods a report documents in
    detail, among all the ones it lists.

    ``align`` is per-column justification — ``"l"``, ``"c"`` or ``"r"``, one per
    column, or a single letter for the whole table. It is normally left alone: a
    table that names none takes the report's one policy, read off its own cells
    by :func:`xslope.columns.infer_alignment` — a column of numbers centered, a
    column of anything else ranged left, and every header justified with the
    column it heads. A builder passes it only where the cells cannot say what the
    column is, and says in a comment why.

    ``totals`` is a final row, set in bold and ruled off from the body: the sums
    of the columns that HAVE a sum. A reader who is asked to believe a quotient
    of two sums should be able to find those sums at the foot of the table the
    terms came from.

    ``fit`` is ``"content"`` — size each column to what it holds and let the
    table end where its content ends — or ``"page"``, which stretches the set to
    the full text width. Content is the default: a three-column table ruled
    across a seven-inch page is a table pretending to be a page.
    """

    headers: list
    rows: list
    caption: str = ""
    number: int = 0
    landscape: bool = False
    legend: list = field(default_factory=list)
    bookmark: str = ""
    bold_rows: list = field(default_factory=list)
    align: object = None
    totals: list = field(default_factory=list)
    fit: str = "content"

    def __post_init__(self):
        self.kind = "table"
        if self.align is None:
            from .columns import infer_alignment
            self.align = infer_alignment(self.headers, self.rows)


@dataclass
class Math(Block):
    """A displayed equation, in the notation :mod:`xslope.report_docx` compiles
    to Word's own math (see :func:`xslope.report_docx.omath`).

    Nothing is printed beside the equation. A report numbers its own equations
    consecutively; these are transcribed from several derivations, which number
    theirs independently, and printing those numbers here would run (1), (2),
    (7), (1) down the page with two different equations under the same number.
    So the number lives in the sentence above the equation — "equation (7) of the
    derivation" — where it reads as the reference it is, and the link in the
    section's opening statement is what makes it resolvable.
    """

    notation: str

    def __post_init__(self):
        self.kind = "math"


#: How deep the headings are numbered and styled. A section deeper than this is
#: written in the deepest heading style there is, and numbered with it — the one
#: rule :func:`Report.section_numbers` and :mod:`xslope.report_docx` both follow.
HEADING_LEVELS = 3


@dataclass
class Section:
    """One numbered part of the document: a heading, its blocks, its children.

    ``anchor`` is the bookmark a sentence elsewhere cross-references the section
    by — see :func:`cite_section`. A section that nothing cites leaves it blank
    and is given one when the report is finished, so every heading is reachable.
    """

    title: str
    blocks: list = field(default_factory=list)
    children: list = field(default_factory=list)
    anchor: str = ""

    def walk(self, level=1):
        """This section and every descendant, as ``(level, section)`` pairs."""
        yield level, self
        for child in self.children:
            yield from child.walk(level + 1)


@dataclass
class Report:
    """The whole document: its title-page metadata and its sections."""

    meta: dict = field(default_factory=dict)
    sections: list = field(default_factory=list)

    def section_titles(self):
        """Every heading, in document order, as ``(level, title)`` — what a test
        asserts section order against."""
        out = []
        for s in self.sections:
            out.extend((lvl, sec.title) for lvl, sec in s.walk())
        return out

    def section_numbers(self):
        """Every heading, in document order, as ``(number, level, section)``.

        The number is the one Word will print in front of it — "2", "2.1",
        "2.1.3" — from the multilevel list :mod:`xslope.report_docx` binds to the
        heading styles. Word owns the numbering; this walk exists only so that
        what is written into the document before Word ever opens it — the
        contents page, and the cached result of every cross-reference to a
        section — already says what Word will say. One walk, so the two cannot
        disagree.

        A section deeper than :data:`HEADING_LEVELS` is written in the deepest
        heading style, and is counted at that depth, which is what Word does with
        it.
        """
        out = []
        counts = []
        for root in self.sections:
            for level, sec in root.walk():
                depth = min(level, HEADING_LEVELS)
                del counts[depth:]
                while len(counts) < depth:
                    counts.append(0)
                counts[depth - 1] += 1
                out.append((".".join(str(c) for c in counts), level, sec))
        return out

    def blocks(self, kind=None):
        """Every block in the report, optionally of one ``kind``."""
        out = []
        for s in self.sections:
            for _lvl, sec in s.walk():
                out.extend(b for b in sec.blocks if kind is None or b.kind == kind)
        return out

    def figures(self):
        return self.blocks("figure")

    def tables(self):
        return self.blocks("table")


class _Counter:
    """Sequential figure and table numbers, assigned as blocks are built."""

    def __init__(self):
        self.figure = 0
        self.table = 0

    def next_figure(self):
        self.figure += 1
        return self.figure

    def next_table(self):
        self.table += 1
        return self.table


# ---------------------------------------------------------------------------
# Citations
#
# Every figure and every table is cited by number, in prose that prints whenever
# the block does — the convention a technical report is read under. The number
# always comes from the counter that assigned it, never from a literal, and the
# citation is a live cross-reference: :mod:`xslope.report_docx` bookmarks every
# numbered caption under the name :func:`cite_anchor` builds, so "Figure 4" in a
# sentence jumps to Figure 4.
#
# A block whose number is zero was never assigned one — the options switched it
# off — and cites as nothing, so the sentence that would have named it is written
# without the reference rather than naming Figure 0.
# ---------------------------------------------------------------------------

def cite_anchor(kind, number):
    """The bookmark name a numbered caption carries. ``kind`` is ``"Figure"`` or
    ``"Table"``."""
    return f"xslope_{str(kind).lower()}_{int(number)}"


def cite(kind, number):
    """``(phrase, links)`` for a citation of one numbered block.

    ``phrase`` is ``"Figure 4"`` — what a sentence says — and ``links`` is the
    list a :class:`Prose` carries, so the phrase renders as a cross-reference.
    Both are empty for a number of zero.
    """
    if not number:
        return "", []
    phrase = f"{kind} {int(number)}"
    return phrase, [(phrase, f"#{cite_anchor(kind, number)}")]


#: What separates the two ends of a cited range. An en dash, which is what a
#: range of numbers takes.
CITE_RANGE_DASH = "–"


def cite_range(kind, numbers):
    """``(phrase, links)`` for a set of numbered blocks cited in one breath.

    Three or more CONSECUTIVE numbers read as a range — "Figures 8–13" — and the
    reader is spared six identical words. Both ends carry their own
    cross-reference, and the numbers between them are cited by inclusion, which
    is what a range means.

    Anything else is read out in full: a range across a gap would send the reader
    to a figure the sentence does not mean, and a pair is no shorter as a range
    than as a pair.
    """
    numbers = [int(n) for n in numbers if n]
    if not numbers:
        return "", []
    consecutive = (len(numbers) >= 3
                   and numbers == list(range(numbers[0], numbers[-1] + 1)))
    if not consecutive:
        phrases, links = [], []
        for number in numbers:
            phrase, link = cite(kind, number)
            phrases.append(phrase)
            links += link
        return _join(phrases), links
    low, high = numbers[0], numbers[-1]
    head = f"{kind}s {low}"
    tail = f"{CITE_RANGE_DASH}{high}"
    return head + tail, [(head, f"#{cite_anchor(kind, low)}"),
                         (tail, f"#{cite_anchor(kind, high)}")]


# ---------------------------------------------------------------------------
# Citing a section
#
# A sentence that refers to another part of the report names it by number —
# "Section 2.1" — and the number is Word's, from the multilevel list bound to the
# heading styles. So the citation is a REF field on the heading's bookmark with
# the number switch, wrapped in a link to it, exactly as a figure citation is a
# link: the reader jumps to the section, and the number follows the heading if
# the document is edited.
#
# The number cannot be known while the tree is being built — it is a count of
# every heading above the section, and the section doing the citing may not be
# written yet — so a citation writes a mark in place of it and
# :func:`_resolve_section_citations` fills every mark in once the tree is
# finished, from the one walk that says what Word will number each heading.
# ---------------------------------------------------------------------------

#: Prefix of every section bookmark, and how a renderer tells a citation of a
#: section from a citation of a figure.
SECTION_ANCHOR_PREFIX = "xslope_section_"

#: Private-use characters bracketing a section number that is not known yet.
#: Nothing a report writes can contain them, so a mark that survives is a bug and
#: not a coincidence.
_MARK = "\ue000%s\ue001"
_MARK_RE = re.compile("\ue000([^\ue001]*)\ue001")


def section_anchor(key):
    """The bookmark name a heading carries so a sentence can cross-reference it."""
    return f"{SECTION_ANCHOR_PREFIX}{key}"


def cite_section(key):
    """``(phrase, links)`` for a citation of the section bookmarked ``key``.

    The phrase is ``"Section "`` and a mark standing in for the number, which
    :func:`_resolve_section_citations` replaces. The section being cited must
    carry ``section_anchor(key)`` as its ``anchor``; a builder sets that on the
    section as it makes it, so a citation and its target are made together.
    """
    phrase = "Section " + _MARK % key
    return phrase, [(phrase, f"#{section_anchor(key)}")]


def _resolve_section_citations(report):
    """Number every section citation, and give every heading a bookmark.

    Run once, on the finished tree. Every section is bookmarked whether or not
    anything cites it — a bookmark costs a heading nothing and a later citation
    then has something to land on — and every mark left in the prose is replaced
    by the number of the section whose anchor it names.

    A mark naming a section this report does not carry is left standing. It is a
    builder that cited what it did not write, and a mark that reaches the page is
    findable; a citation quietly resolved to nothing is a sentence that reads as
    if it were written that way.
    """
    numbers = report.section_numbers()
    for number, _lvl, sec in numbers:
        if not sec.anchor:
            sec.anchor = section_anchor(number.replace(".", "_"))
    by_anchor = {sec.anchor: number for number, _lvl, sec in numbers}

    def fill(text):
        return _MARK_RE.sub(
            lambda m: by_anchor.get(section_anchor(m.group(1)), m.group(0)), text)

    for block in report.blocks("prose"):
        block.text = fill(block.text)
        block.links = [(fill(text), target) for text, target in (block.links or [])]


# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------

#: Every option :func:`build_report` reads, with its default. A caller passes a
#: partial dict; anything absent takes the value here. The content toggles are
#: the dialog's checkbox tree, one key per box.
DEFAULT_OPTIONS = {
    # --- title page metadata ---
    "title": "Slope Stability Analysis",
    "project_number": "",
    "organization": "",
    "author": "",
    "date": "",                       # blank = today, formatted long
    "signature_lines": False,         # prepared-by / checked-by (Norm: off by default)

    # --- content ---
    "traceability": True,
    "project_definition": True,
    "pd_figure": True,
    "pd_coords": True,                # label the model figure's geometry points
                                      # with their (x, y); read only when
                                      # pd_figure draws the figure
    "pd_units": True,
    "lem": True,
    "lem_inputs_figure": True,        # the model as the method of slices reads
                                      # it, with the surface family it is run
                                      # over
    "lem_materials": True,            # strengths and pore pressures: what the
                                      # method of slices reads off each material
    "lem_loads": True,                # the loads the stability analysis applies
    "lem_members": True,              # the reinforcement and pile properties the
                                      # method of slices reads — one gate per
                                      # engine, because each states its own
                                      # (see _member_sections)
    "lem_search": True,
    "lem_search_figure": True,
    "lem_solution_figure": True,
    "lem_crossings": True,            # the force at each crossing of a
                                      # reinforcement line by the surface;
                                      # only where the model has reinforcement
    "lem_slice_table": True,
    "lem_slice_key": True,
    "lem_calculations": True,
    "lem_rapid": True,
    "lem_seismic2": True,
    "lem_ky": True,
    "lem_newmark": True,              # the last Newmark run, when there is one
    "seep": True,
    "seep_inputs_figure": True,       # the model as the flow solver reads it
    "seep_materials": True,
    "seep_kr_figure": True,           # every material's unsaturated curve, on
                                      # one axes, against matric suction and
                                      # again against pressure head; drawn only
                                      # where a material carries an unsaturated
                                      # model
    "seep_mesh_figure": True,         # the mesh with every boundary condition
    "seep_flownet": True,             # the head field, as a flow net
    "seep_variable_figures": True,    # the other three fields the solve carries —
                                      # pore pressure, velocity magnitude and
                                      # hydraulic gradient magnitude (SEEP_PANELS)
    "seep_transient_figures": True,   # the section at selected states of a
                                      # transient march, each drawn for the same
                                      # fields a steady solution is (SEEP_PANELS)
    "seep_transient_frames": 4,       # how many of a transient march's saved
                                      # states are drawn: the first, the last and
                                      # the rest spaced evenly through the ones
                                      # between
    "seep_transient_history": True,   # the march over time: the water levels it
                                      # was driven by and reached, and the
                                      # boundary flow
    "fem": True,
    "fem_inputs_figure": True,        # the model as the FEM solver reads it
    "fem_materials": True,
    "fem_loads": True,                # the loads the deformation analysis carries
    "fem_members": True,              # the reinforcement and pile properties the
                                      # finite element analysis reads — the
                                      # stiffnesses, which no LEM method reads
    "fem_mesh_figure": True,          # the mesh the section was solved on
    "fem_figure": True,
    "fem_convergence_figure": True,   # displacement vs F: every trial's
                                      # maximum displacement against its factor,
                                      # with the factor of safety and the final
                                      # bracket — drawn only where the run's
                                      # trial record carries displacements
    "fem_pore_pressure_figure": True, # the pore pressure each element is given,
                                      # once per run — only where some element
                                      # carries any
    "fem_state_failure": True,        # which field state the result panels draw:
    "fem_state_converged": False,     # the mechanism at failure, the last
                                      # converged trial, or both, on one scale
                                      # (FEM_FIELD_STATES)
    "fem_reinforcement": True,        # what the solution put in the bars, and
    "fem_reinforcement_figure": True, # the profiles along the governing ones
    "fem_piles": True,                # the same for the piles; each prints only
    "fem_piles_figure": True,         # where the model carries that member

    # --- what the report documents ---
    "method": None,                   # which method(s) the detail follows; a name
                                      # or a list of them
    "template": None,                 # the Word template the document is built
                                      # on; None is the one shipped with xslope
                                      # (xslope.report_docx.DEFAULT_TEMPLATE)
    "input_path": None,               # the .xlsx, for the traceability stamp
    "solved_at": None,                # datetime of the solve; None = read it off
                                      # the run's own record, and omit the row
                                      # where nothing recorded it
    "style": None,                    # Studio's live display style
    "progress": None,                 # called (done, total, label) per figure
    "cancel_check": None,             # polled inside a solve the report has to
                                      # make; True stops it at the next iteration
                                      # boundary (xslope.search.AnalysisCancelled)
    "dpi": FIGURE_DPI,
    "figsize": FIGURE_SIZE,
}


def resolve_options(options=None):
    """A full options dict: the caller's values over :data:`DEFAULT_OPTIONS`."""
    out = dict(DEFAULT_OPTIONS)
    out.update(options or {})
    return out


# ---------------------------------------------------------------------------
# Reading the model
# ---------------------------------------------------------------------------

def engine_bundles(solutions, engine):
    """The bundles a ``solutions`` mapping carries for one engine, as a list.

    Accepts one bundle or a list of them, so a single run and a sweep are the
    same argument. Every engine is read the same way: the seepage runner emits
    one bundle per boundary condition set and the LEM runner one per method, and
    both arrive here as a list.
    """
    got = (solutions or {}).get(engine)
    if got is None:
        return []
    if isinstance(got, dict):
        return [got]
    return list(got)


def lem_bundles(solutions):
    """The LEM bundles in a ``solutions`` mapping, as a list."""
    return engine_bundles(solutions, "lem")


def seep_bundles(solutions):
    """The seepage bundles, as a list. A bundle is ``{"seep_data", "solution",
    "options"}`` — what Studio's seepage runner emits, once per boundary
    condition set."""
    return engine_bundles(solutions, "seep")


def tseep_bundles(solutions):
    """The transient seepage bundles, as a list. A bundle is ``{"seep_data",
    "transient", "frames", "options"}`` — what Studio's seepage runner emits for a
    transient march, where ``frames`` are the per-frame solution dicts the plotter
    takes and ``transient`` is the march itself, ledger and all."""
    return engine_bundles(solutions, "tseep")


def seepage_documented(solutions):
    """Whether there is a flow solution to document at all — a solved boundary
    condition set, a transient march, or both.

    ONE answer, for the section that documents them and for every sentence
    elsewhere in the report that is written only where that section exists. A
    transient model carries no steady set, and gating on the steady bundles alone
    left it with the flow it was solved for documented nowhere.
    """
    return bool(seep_bundles(solutions) or tseep_bundles(solutions))


def fem_bundles(solutions):
    """The finite element bundles, as a list. A bundle is ``{"fem_data",
    "solution", "FS", "analysis", "failure_solution"}`` — what Studio's FEM
    runner emits."""
    return engine_bundles(solutions, "fem")


def solutions_from_sidecars(path, slope_data=None, notes=None):
    """The engine solutions a model's companion files already hold, ready to
    report — assembled without solving anything.

    A model that has been solved once keeps its results beside it: the seepage
    runner writes ``{stem}_seep.csv`` for the first boundary condition set and
    ``{stem}_seep2.csv`` for the second, and the finite element runner writes the
    ``{stem}_fem_*`` CSV and JSON set. Reading those back gives the same bundles
    a fresh run emits, so documenting an already-solved model costs no seepage
    iteration and no strength reduction bisection.

    Parameters
    ----------
    path : str
        The model's ``.xlsx``. Its companions are found beside it by name, the
        convention :func:`xslope.fileio.load_slope_data` reads them under.
    slope_data : dict, optional
        The loaded model, when the caller already has it — a report needs it
        anyway, and passing it here saves parsing the workbook twice. Loaded
        from ``path`` otherwise.
    notes : list, optional
        A list to receive one line per companion that was found and could not be
        used, each naming the file and the reason: a solution saved against a
        different mesh, a model that carries no mesh to place one on, a boundary
        condition set the file no longer defines. A companion that is simply
        absent is not noted — a model that was never solved is not a fault.

    Returns
    -------
    dict
        ``{"seep": [one bundle per boundary condition set], "fem": bundle}``, an
        engine omitted entirely when nothing beside the model can be read for it.
        Limit equilibrium results are never among them: no solver writes them to
        a companion file, so a stability report still runs its methods.
    """
    if slope_data is None:
        from .fileio import load_slope_data
        slope_data = load_slope_data(path)
    if notes is None:
        notes = []
    stem = os.path.splitext(str(path))[0]

    solutions = {}
    seep = _seep_sidecar_bundles(stem, slope_data, notes)
    if seep:
        solutions["seep"] = seep
    tseep = _tseep_sidecar_bundle(stem, slope_data, notes)
    if tseep:
        solutions["tseep"] = [tseep]
    fem = _fem_sidecar_bundle(stem, slope_data, notes)
    if fem:
        solutions["fem"] = fem
    return solutions


def _no_mesh_note(companion, stem):
    """Why a saved solution is unusable when the mesh it was solved on is gone."""
    return (f"{os.path.basename(companion)} holds a solution, but the model "
            f"carries no mesh ({os.path.basename(stem)}_mesh.json) to place it "
            f"on.")


def _seep_sidecar_bundles(stem, slope_data, notes):
    """The seepage bundles saved beside a model, one per boundary condition set.

    Both sets are read where both were solved — the two states of a rapid
    drawdown analysis are ``_seep.csv`` and ``_seep2.csv``, and the section that
    documents them documents them in that order.
    """
    mesh = slope_data.get("mesh")
    bundles = []
    for bc, suffix in ((1, "_seep.csv"), (2, "_seep2.csv")):
        path = f"{stem}{suffix}"
        if not os.path.exists(path):
            continue
        if mesh is None:
            notes.append(_no_mesh_note(path, stem))
            continue
        try:
            from .seep import build_seep_data, import_seep_solution
            seep_data = build_seep_data(mesh, slope_data, seep_bc=bc)
            solution = import_seep_solution(seep_data, path)
        except Exception as exc:
            # A stale solution — one saved against a mesh that has since been
            # rebuilt — is the common case, and the node counts it disagrees on
            # are in the message. Reported, never raised: a companion that has
            # gone out of date costs its own section, not the report.
            notes.append(f"{os.path.basename(path)} could not be read: {exc}")
            continue
        bundles.append({"seep_data": seep_data, "solution": solution,
                        "options": {"bc": bc}})
    return bundles


def _tseep_sidecar_bundle(stem, slope_data, notes):
    """The transient march saved beside a model, or ``None``.

    A transient run writes ``{stem}_tseep.csv`` — one block of nodal head and pore
    pressure per saved state — and a ``{stem}_tseep_meta.json`` ledger beside it.
    Read back they give the bundle a fresh march emits, each frame a full solution
    the plotter takes: the velocities are derived from the head and the mesh on
    load, and no stream function is stored because a state releasing water from
    storage has no flow net.

    A march is read against the mesh it was run on, so a file whose node count no
    longer matches is noted and skipped, the same as a stale steady solution.
    """
    path = f"{stem}_tseep.csv"
    if not os.path.exists(path):
        return None
    mesh = slope_data.get("mesh")
    if mesh is None:
        notes.append(_no_mesh_note(path, stem))
        return None
    try:
        from .seep import build_seep_data, import_transient_solution
        seep_data = build_seep_data(mesh, slope_data, seep_bc=1)
        solution = import_transient_solution(seep_data, stem)
    except Exception as exc:
        notes.append(f"{os.path.basename(path)} could not be read: {exc}")
        return None
    if not solution.get("frames"):
        notes.append(f"{os.path.basename(path)} records no saved states.")
        return None
    return {"seep_data": seep_data, "transient": solution,
            "frames": solution["frames"], "options": {"bc": 1}}


def _fem_sidecar_bundle(stem, slope_data, notes):
    """The finite element bundle saved beside a model, or ``None``.

    The nodal and element fields are read against the model's own mesh, so a field
    that is not this model's cannot be read at all. The reinforcement and pile
    result files carry no such check of their own shape, so the reader states which
    of them it refused (``sidecar_notes``); those refusals join the notes here,
    where a field that could not be read is reported.
    """
    nodes = f"{stem}_fem_nodes.csv"
    if not os.path.exists(nodes):
        return None
    mesh = slope_data.get("mesh")
    if mesh is None:
        notes.append(_no_mesh_note(nodes, stem))
        return None
    try:
        from .fem import build_fem_data, import_fem_meta, import_fem_solution
        fem_data = build_fem_data(slope_data, mesh)
        solution = import_fem_solution(fem_data, stem)
    except Exception as exc:
        notes.append(f"{os.path.basename(stem)}_fem_*.csv could not be read: "
                     f"{exc}")
        return None

    # A member sidecar the reader refused as not this model's, on the converged
    # field or on the at-failure twin.
    for field in (solution, solution.get("failure_solution") or {}):
        notes.extend(field.pop("sidecar_notes", []))

    meta = import_fem_meta(stem) or {}
    # The strength reduction factor the saved field was solved at, where the run
    # recorded one. The factor of safety is NOT that number and cannot stand in
    # for it: on rs2_28a they are 1.606 and 1.847, and the substitution printed
    # 1.61 as a trial that was never run. A run that recorded no trial factor
    # leaves the key absent, and nothing downstream claims one.
    trial = meta.get("F")
    if trial is not None:
        solution["F"] = trial
    # The at-failure snapshot arrives nested inside the solution and belongs on
    # the bundle, which is where the renderers read it from.
    failure = solution.pop("failure_solution", None)
    # What was run is "analysis" in the companion Studio writes and
    # "analysis_type" in the ones the benchmark figures were built with. Both are
    # read, because a strength reduction run that arrives as a loaded one is one
    # whose factor of safety the report will not state.
    analysis = meta.get("analysis") or meta.get("analysis_type") or "loaded"
    # The whole record the run kept of itself travels with the bundle: what the
    # section says about how the run was solved is read off it rather than
    # assumed, and a fact it does not carry is not stated.
    return {"fem_data": fem_data, "solution": solution, "FS": meta.get("FS"),
            "fs_is_lower_bound": bool(meta.get("fs_is_lower_bound")),
            "analysis": analysis, "failure_solution": failure, "meta": meta}


def bundle_method(bundle):
    """The method name a bundle documents. The bundle's own ``method`` wins; the
    solver's ``results['method']`` is the fallback, because not every method
    records its name in its result dict."""
    name = bundle.get("method") or (bundle.get("results") or {}).get("method")
    return str(name).lower() if name else ""


def solved_methods(solutions):
    """Every LEM method present in ``solutions``, in the order they were run."""
    out = []
    for b in lem_bundles(solutions):
        name = bundle_method(b)
        if name and name not in out:
            out.append(name)
    return out


def method_label(name):
    """``"Spencer's Method"`` — the display name, or the bare key if unknown."""
    return METHOD_NAMES.get(str(name).lower(), str(name).title())


def method_summary(name):
    """One paragraph on what a method assumes and what it satisfies, or ``""``.

    See :data:`METHOD_SUMMARIES`. A method the dict does not name gets nothing
    rather than a guess — an unnamed method is still reported, just without a
    sentence claiming things about it.
    """
    return METHOD_SUMMARIES.get(str(name).lower(), "")


def supported_methods():
    """Every limit-equilibrium method the solver offers, in reporting order.

    Read from the template's own method list and confirmed against
    :mod:`xslope.solve`: a name is offered only if the module really defines a
    solver for it, so this list cannot promise a method the engine does not have.
    A method the solver gains appears in the report's summary table without a line
    here changing. :data:`METHOD_NAMES` fixes the order; anything it does not name
    is listed last, under its own key.
    """
    from . import solve
    from .fileio import LEM_METHODS

    names = [n for n in LEM_METHODS
             if n != "all" and callable(getattr(solve, n, None))]
    order = list(METHOD_NAMES)
    names.sort(key=lambda n: order.index(n) if n in order else len(order))
    return names


def method_list(method):
    """The methods a ``method`` option names, as a list of lower-case names.

    A report used to document one method and the option was its name; it now
    documents as many as the dialog's list is ticked for. A bare string is still
    one method — every caller written against the old option keeps working, and
    the list is what everything downstream reads.
    """
    if method is None:
        return []
    if isinstance(method, str):
        return [method.strip().lower()] if method.strip() else []
    out = []
    for name in method:
        name = str(name).strip().lower()
        if name and name not in out:
            out.append(name)
    return out


def featured_methods(solutions, opts=None):
    """The methods the report documents in DETAIL, in the order it documents them.

    The caller's ``method`` option decides, in the order it names them. Every
    method it names is documented from a solution of its OWN: one the analysis
    ran, or one the report ran for it (:func:`run_requested_methods`, called
    before anything here is asked). A method is never documented from another
    method's critical surface — each method searches for its own — so the only
    name dropped here is one whose own run could not be made at all, and the
    reason for that was printed where the run was attempted.

    With nothing asked for, the first method that was actually run is featured;
    with nothing run either, the default method is, so a report always has one
    detail block rather than none.
    """
    run = solved_methods(solutions)
    wanted = [m for m in method_list((opts or {}).get("method")) if m in run]
    if wanted:
        return wanted
    return [run[0]] if run else [DEFAULT_METHOD]


def methods_to_run(slope_data, solutions, opts=None):
    """The methods this report was asked for that the analysis did not run.

    Every method the report is asked to document is RUN for it (the owner's
    ruling): the report documents an analysis, and a method that has one is
    documented from it whether the run was made at the Run dialog or here. Only
    a method the caller NAMED is run — a report that asks for nothing in
    particular documents what the analysis carries and solves nothing.

    Two names are not runs and are left where they were. One the solver does not
    offer at all, which is a typo rather than a request; and one this surface
    family cannot take, which the report has always declined to document and the
    dialog dims for the same reason, out of the same rule
    (:func:`xslope.preflight.method_surface_reason`).
    """
    if opts is not None and not opts.get("lem", True):
        return []
    from .preflight import method_surface_reason

    run = solved_methods(solutions)
    offered = supported_methods()
    family = surface_family(slope_data, solutions)
    return [m for m in method_list((opts or {}).get("method"))
            if m not in run and m in offered
            and not method_surface_reason(m, family)]


def analysis_options(slope_data, solutions):
    """How this model's limit equilibrium analysis was run.

    A method the report has to run for itself is run the same way as the ones
    that came with the solutions: the same analysis class, the same surface
    family, the same slice count, the same drawdown staging.

    The run's OWN record is the answer wherever there is one, and there is one
    for every run made through :func:`xslope.search.run_lem_analysis`, which
    stamps what it was called with onto the bundle it returns. Nothing is
    inferred from a recorded run — the slice count above all, which cannot be
    recovered from the slice table: a run of 20 slices comes back as 21 rows
    where the slicer split at a boundary, and re-running a neighbour at 21 puts
    the two methods on one surface at two discretizations and takes the shared
    slice count out of the section's inputs.

    A bundle from somewhere else — one a script assembled by hand — is read as
    best it can be: a bundle carrying a search was searched for, one carrying
    stage factors of safety was a rapid drawdown, and the slice count is the
    count it was cut into, which is the nearest thing to the truth available
    when nobody recorded the truth.

    A model with no limit equilibrium run at all is read as what its input
    says: the surface it specifies, solved once. A search is something an
    engineer asks for, and no report starts one on a model whose analysis never
    did.
    """
    bundles = lem_bundles(solutions)
    ref = bundles[0] if bundles else {}
    recorded = ref.get("options") or {}
    results = ref.get("results") or {}
    surface = surface_family(slope_data, solutions)
    slice_df = ref.get("slice_df")
    slices = (len(slice_df) if slice_df is not None and len(slice_df)
              else _num(slope_data.get("num_slices")) or 40)
    out = {"analysis": "auto_search" if ref.get("search") else "single_surface",
           "surface": surface,
           "num_slices": int(slices),
           "rapid": "stage1_FS" in results,
           "seismic2": (results.get("seismic_strength", False)
                        if results.get("seismic_factor", 1.0) == 1.0 else
                        {"strength": results.get("seismic_strength", "interpolated"),
                         "factor": results["seismic_factor"]}),
           "ky": bool(ref.get("yield")),
           "composite": False,
           "grid_seed": False}
    for key in out:
        if recorded.get(key) is not None:
            out[key] = recorded[key]
    # The tolerances and limits a run was given, where it recorded them; the
    # model's own search window fills in the rest inside the search itself.
    for key in ("fs_tol", "tol", "max_iter", "min_slip_depth", "diagnostic"):
        if recorded.get(key) is not None:
            out[key] = recorded[key]
    return out


def run_requested_methods(slope_data, solutions, opts, progress=None):
    """``solutions`` with every method the report was asked for solved.

    A method the analysis did not run is run HERE, exactly as it would have been
    had it been ticked in the Run dialog: its own search for its own critical
    surface where the analysis searched (:func:`analysis_options`), the
    specified surface where it did not, and the drawdown staging either way. The
    bundle that comes back is a run bundle like any other — its factor of safety
    is its own, its detail block is full, and its search is drawn in its own
    section — because it was produced by the one function every path that runs a
    method runs it through (:func:`xslope.search.run_lem_analysis`).

    What it is NOT is the old courtesy solve, which took the featured method's
    critical surface and evaluated another method on it: that is a number the
    analysis never produced, and no method here is given a surface it did not
    find.

    A method that is not run says so, whichever reason it is: one this surface
    family cannot take names the rule that excludes it, one the solver does not
    offer says so, and one whose run could not be made — no surface of the
    model's family, a search that finds nothing valid — prints what stopped it.
    A method that vanishes without a word is the failure this whole arrangement
    is here to end, and it must not come back as a silent decline.

    ``opts["cancel_check"]`` is polled inside the solve, so a report cancelled
    while it is searching stops at the next iteration boundary rather than at the
    end of the search: :class:`~xslope.search.AnalysisCancelled` is raised there
    and passed straight out of here, unwinding the build.

    The caller's ``solutions`` is never modified: the extra runs belong to this
    report, not to the session that asked for it.
    """
    from .search import AnalysisCancelled, AnalysisError, run_lem_analysis

    pending = methods_to_run(slope_data, solutions, opts)
    _say_why_not_run(slope_data, solutions, opts, pending)
    if not pending:
        return solutions
    how = analysis_options(slope_data, solutions)
    out = dict(solutions or {})
    bundles = list(lem_bundles(solutions))
    for name in pending:
        if progress:
            progress(f"the {method_label(name)} analysis")
        try:
            bundles.append(run_lem_analysis(
                slope_data, name, cancel_check=(opts or {}).get("cancel_check"),
                **how))
        except AnalysisCancelled:
            # The user asked for the run to stop, and this IS the run. Nothing
            # below may treat it as a method that failed: it is the build being
            # unwound, and the caller is waiting for it to stop.
            raise
        except AnalysisError as exc:
            print(f"{method_label(name)} could not be run on this model: {exc}")
        except Exception:                                   # noqa: BLE001
            import traceback
            traceback.print_exc()
    out["lem"] = bundles
    return out


def _say_why_not_run(slope_data, solutions, opts, pending):
    """Name every method the report was asked for and will not run, with the
    reason it is not being run.

    :func:`methods_to_run` declines two kinds of name, and a decline that says
    nothing is indistinguishable from the silent drop this round removed. The
    reason is the rule's own words, so it is the same sentence the Run dialog
    dims that method with.
    """
    from .preflight import method_surface_reason

    run = solved_methods(solutions)
    offered = supported_methods()
    family = surface_family(slope_data, solutions)
    for name in method_list((opts or {}).get("method")):
        if name in run or name in pending:
            continue
        if name not in offered:
            print(f"{method_label(name)} is not a method this solver offers, "
                  f"so the report does not run it.")
            continue
        reason = method_surface_reason(name, family)
        if reason:
            print(f"{method_label(name)} was not run for this report: {reason}")


def select_bundle(solutions, method=None):
    """The bundle whose critical surface the report is built around.

    The named method wins — the first of them, where several are named, since
    they all describe the same surface — and otherwise the first bundle. Returns
    None when there is nothing to select from.
    """
    bundles = lem_bundles(solutions)
    if not bundles:
        return None
    for want in method_list(method):
        for b in bundles:
            if bundle_method(b) == want:
                return b
    return bundles[0]


def method_searched(solutions, method):
    """Whether ``method`` searched for its own critical surface.

    Its OWN run, never a neighbour's: :func:`select_bundle` falls back to the
    first bundle for a method that was not run, and reading a search off that
    fallback credited a method that never searched with the search another method
    ran — and drew that method's trial grid in its section.
    """
    want = str(method or "").lower()
    return any(bundle_method(b) == want and b.get("search")
               for b in lem_bundles(solutions))


def _searched_surfaces_coincide(solutions, methods):
    """Whether every method in ``methods`` settled on one and the same failure
    surface: ``True``, ``False``, or ``None`` when a method's own bundle carries
    no surface to compare.

    Each method's OWN bundle, as in :func:`method_searched`. Two surfaces are the
    same when no point of one lies farther from the other than round-off of the
    surface's own size; two searches that converge on one circle produce exactly
    that circle.
    """
    surfaces = []
    for m in methods:
        want = str(m or "").lower()
        own = [b for b in lem_bundles(solutions) if bundle_method(b) == want]
        surface = own[0].get("failure_surface") if own else None
        if surface is None or not hasattr(surface, "hausdorff_distance"):
            return None
        surfaces.append(surface)
    if len(surfaces) < 2:
        return None
    ref = surfaces[0]
    tol = 1e-9 * max(ref.length, 1.0)
    return all(ref.hausdorff_distance(s) <= tol for s in surfaces[1:])


def surface_family(slope_data, solutions=None):
    """``"circular"`` or ``"noncircular"`` for the surface a report documents.

    The dialog offers a method only where the method can run on this surface, and
    the report says so where it cannot; both ask here, so the two answers cannot
    differ.
    """
    bundle = select_bundle(solutions) or {}
    return _surface_family(bundle.get("slice_df"), slope_data)


def file_digest(path):
    """SHA-256 of a file, or ``""`` when it cannot be read."""
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 16), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return ""


def referenced_materials(slope_data):
    """``[(index, material), ...]`` for the materials the geometry actually uses.

    A materials sheet routinely carries rows left over from an earlier version of
    the model. Geometry is what makes a material real: profile lines and material
    polygons are both numbered in materials order, so a row beyond the last zone
    describes nothing and is left out of the report.
    """
    materials = slope_data.get("materials") or []
    zones = max(len(slope_data.get("profile_lines") or []),
                len(slope_data.get("polygons") or []))
    used = zones if zones else len(materials)
    return [(i + 1, m) for i, m in enumerate(materials[:used])]


def _unit_labels(slope_data):
    from .plot import declared_unit_labels
    return declared_unit_labels(slope_data)


#: Element names by node count, as the mesher and the solvers name them.
ELEMENT_NAMES = {3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8", 9: "quad9"}


def mesh_summary(container):
    """``"1,510 nodes, 706 elements (tri6)"`` for anything carrying a mesh — a
    ``slope_data['mesh']``, a ``seep_data`` or a ``fem_data``, which all hold the
    same three arrays. Empty when it holds no readable mesh."""
    try:
        n_nodes = len(container["nodes"])
        n_elems = len(container["elements"])
        types = sorted({int(t) for t in container["element_types"]})
    except Exception:
        return ""
    kinds = ", ".join(ELEMENT_NAMES.get(t, str(t)) for t in types)
    return f"{n_nodes:,} nodes, {n_elems:,} elements ({kinds})"


#: What an element type is called in full, where a sentence counts them out
#: rather than a key-value line naming the kind in shorthand. The short name
#: follows in parentheses, so the reader meets both once.
ELEMENT_LONG_NAMES = {
    3: "three-node linear triangular elements (tri3)",
    6: "six-node quadratic triangular elements (tri6)",
    4: "four-node linear quadrilateral elements (quad4)",
    8: "eight-node quadratic quadrilateral elements (quad8)",
    9: "nine-node quadratic quadrilateral elements (quad9)",
}


def mesh_counts(container):
    """``["3,180 nodes", "1,521 six-node quadratic triangular elements (tri6)"]``
    — the two-dimensional mesh counted out in words, for the sentence that
    introduces the mesh figure. Empty for anything carrying no readable mesh.

    The same three arrays :func:`mesh_summary` reads; this is the long form, the
    one the owner asked the mesh sentence to carry rather than a key-value line
    of shorthand beside it. A list, so the 1D element counts join the same
    series rather than hanging off the end of a finished sentence.
    """
    try:
        n_nodes = len(container["nodes"])
        n_elems = len(container["elements"])
        types = sorted({int(t) for t in container["element_types"]})
    except Exception:
        return []
    kinds = _join([ELEMENT_LONG_NAMES.get(t, f"{ELEMENT_NAMES.get(t, t)} elements")
                   for t in types])
    if n_elems == 1:
        # A one-element mesh is degenerate, but "1 elements" is a sentence the
        # report would print rather than refuse.
        kinds = kinds.replace(" elements ", " element ")
    return [f"{n_nodes:,} node" if n_nodes == 1 else f"{n_nodes:,} nodes",
            f"{n_elems:,} {kinds}"]


def one_d_counts(fem_data):
    """``["18 two-node beam elements for the piles"]`` — the one-dimensional
    elements a finite element mesh carries, counted per member kind, in the order
    the member subsections are written. Empty for a mesh carrying none.

    The two kinds are told apart by ``pile_elem_mask``, which is what every other
    reader of ``elements_1d`` splits on; the node count per element comes from
    ``element_types_1d``, which records 2 or 3 nodes per 1D element.
    """
    try:
        elements = fem_data.get("elements_1d")
        n_1d = 0 if elements is None else len(elements)
    except Exception:
        return []
    if not n_1d:
        return []
    import numpy as _np
    mask = _np.asarray(fem_data.get("pile_elem_mask",
                                    _np.zeros(n_1d, dtype=bool)), dtype=bool)
    if mask.shape != (n_1d,):
        mask = _np.zeros(n_1d, dtype=bool)
    types = _np.asarray(fem_data.get("element_types_1d", _np.full(n_1d, 2)))
    out = []
    for keep, element, many in ((~mask, "truss", "the reinforcement lines"),
                                (mask, "beam", "the piles")):
        n = int(keep.sum())
        if not n:
            continue
        nodes = _one_d_node_phrase(types, keep, n_1d)
        out.append(f"{n:,} {nodes} {element} "
                   f"{'element' if n == 1 else 'elements'} for {many}")
    return out


def _one_d_node_phrase(types, keep, n_1d):
    """``"three-node"`` -- how many nodes one kind's 1D elements stand on, said
    the way a reader would say it, and joined where a mesh carries both.

    ``element_types_1d`` records 2 or 3 nodes per 1D element: 2 on a linear mesh,
    3 on a quadratic one, where the element also stands on the midside node of
    the soil edge it lies on.
    """
    import numpy as _np
    types = _np.asarray(types)
    kinds = sorted({int(t) for t in types[keep]}) if len(types) == n_1d else [2]
    return _join(["two-node" if k == 2 else "three-node" if k == 3
                  else f"{k}-node" for k in kinds]) or "two-node"


def one_d_node_phrase(fem_data, pile):
    """``"three-node"`` for the piles (``pile=True``) or the reinforcement
    (``pile=False``) of one finite element mesh."""
    import numpy as _np
    elements = fem_data.get("elements_1d")
    n_1d = 0 if elements is None else len(elements)
    if not n_1d:
        return "two-node"
    mask = _np.asarray(fem_data.get("pile_elem_mask",
                                    _np.zeros(n_1d, dtype=bool)), dtype=bool)
    if mask.shape != (n_1d,):
        mask = _np.zeros(n_1d, dtype=bool)
    types = fem_data.get("element_types_1d", _np.full(n_1d, 2))
    keep = mask if pile else ~mask
    if not keep.any():
        return "two-node"
    return _one_d_node_phrase(types, keep, n_1d)


#: Why the one- and two-dimensional elements sharing nodes matters, said once,
#: after the counts. Verified against the mesh the solver is handed: the 1D
#: element node indices index the same ``nodes`` array the 2D elements do, and
#: every node a 1D element is built on is also a node of a 2D element.
SHARED_NODES = ("The 2D and 1D elements share the same nodes, so each "
                "{member} and the soil around it displace together at every "
                "node the {member} is built on.")


def _num(value):
    """A float, or None for anything that is not one."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def _populated(rows, key):
    """True when any row carries a meaningful value under ``key``."""
    for r in rows:
        v = r.get(key)
        if isinstance(v, str):
            if v.strip():
                return True
            continue
        n = _num(v)
        if n is not None and abs(n) > 1e-12:
            return True
    return False


def _declared(rows, key):
    """True when any row STATES a value under ``key``, a zero included.

    The weaker test of the two, for a property whose zero is a statement rather
    than an absence. ``_populated`` reads a zero as "nothing here", which is right
    for a c/p ratio or an r_u that was simply never entered, and wrong for a
    tensile cutoff: ``σ_t = 0`` is a soil that carries no tension, a decision the
    analysis was run under and the reader has to be able to see. Under
    ``_populated`` that decision printed as no column at all, indistinguishable
    from a model that left the cutoff blank.
    """
    for r in rows:
        v = r.get(key)
        if isinstance(v, str):
            if v.strip():
                return True
            continue
        if _num(v) is not None:
            return True
    return False


#: The fourth element of a field tuple, for a column shown wherever any row
#: DECLARES a value — see :func:`_declared`. ``True`` shows the column always,
#: ``False`` shows it where some row populates it with a nonzero value, and this
#: shows it where some row states a value at all.
DECLARED = "declared"


def _keep_columns(rows, fields):
    """The fields that earn a column against ``rows``, in order."""
    keep = []
    for f in fields:
        when = f[3]
        if when is True:
            keep.append(f)
        elif when == DECLARED:
            if _declared(rows, f[0]):
                keep.append(f)
        elif _populated(rows, f[0]):
            keep.append(f)
    return keep


def _join(items):
    """``"a, b and c"`` — a list of things, read out.

    A pair whose first member already carries an "and" takes the comma: "the
    geometry and materials and the water surface" is one conjunction too many to
    read, and a comma is what separates the two halves of the pair. Three or more
    are separated by their own commas already.
    """
    items = [i for i in items if i]
    if len(items) <= 1:
        return items[0] if items else ""
    if len(items) == 2 and any(" and " in i for i in items):
        return f"{items[0]}, and {items[1]}"
    return f"{', '.join(items[:-1])} and {items[-1]}"


def _join_clauses(items):
    """``"a; b; and c"`` — a list whose members carry punctuation of their own.

    Three figure clauses joined on commas ran together into one unreadable line
    when each clause already held a comma or a dash. Two or fewer read cleanly on
    :func:`_join`, and take it.
    """
    items = [i for i in items if i]
    if len(items) <= 2:
        return _join(items)
    return f"{'; '.join(items[:-1])}; and {items[-1]}"


def water_features(slope_data):
    """What the model actually says about water.

    A report must never describe a feature the model does not have: telling the
    reviewer of a bone-dry section how its water loads are derived is not a
    harmless extra sentence, it is a statement about the analysis that is not
    true. Every water sentence and every water row in the report is written from
    this dict, so there is one answer to "is there water in this model?".

    Keys — ``piezo`` (the piezometric lines with a real polyline), ``heads`` (the
    stages carrying specified-head seepage boundaries), ``surfaces`` (the stages a
    water surface can be located for), ``pore`` (the pore-pressure methods the
    referenced materials name, ``"none"`` excluded), and ``any``, true when the
    model carries any of them.
    """
    from .water import water_line_for_stage

    sd = slope_data or {}
    piezo = [name for key, name in (("piezo_line", "Piezometric Line 1"),
                                    ("piezo_line2", "Piezometric Line 2"))
             if len(sd.get(key) or []) >= 2]
    heads = [stage for stage, key in ((1, "seepage_bc"), (2, "seepage_bc2"))
             if ((sd.get(key) or {}).get("specified_heads") or [])]
    surfaces = []
    for stage in (1, 2):
        try:
            line = water_line_for_stage(sd, stage=stage)
        except Exception:
            line = {}
        if line.get("points"):
            surfaces.append(stage)
    pore = sorted({str(m.get("u") or "none").strip().lower()
                   for _i, m in referenced_materials(sd)} - {"none", ""})
    out = {"piezo": piezo, "heads": heads, "surfaces": surfaces, "pore": pore}
    out["any"] = bool(piezo or heads or surfaces or pore)
    return out


def report_analyses(solutions, opts):
    """The analysis types this report documents, in :mod:`xslope.preflight`'s own
    vocabulary."""
    out = []
    if opts.get("lem"):
        bundle = select_bundle(solutions, opts.get("method"))
        if bundle is not None:
            results = bundle.get("results") or {}
            out.append("rapid" if "stage1_FS" in results else
                       "seismic2" if "seismic_stage1_FS" in results else "lem")
    if opts.get("seep") and seepage_documented(solutions):
        out.append("seep")
    for bundle in (fem_bundles(solutions) if opts.get("fem") else []):
        name = "ssrm" if str(bundle.get("analysis")) == "ssrm" else "fem"
        if name not in out:
            out.append(name)
    return out


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def _new_figure(figsize):
    """A standalone Agg figure — no pyplot, so the builder is safe off the main
    thread and leaks no global figure manager state."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure as MplFigure
    fig = MplFigure(figsize=figsize)
    FigureCanvasAgg(fig)
    return fig


def _uncropped(fig):
    """The artists a figure is cropped to, so that none of them is cropped
    THROUGH — the crop's own defaults, plus every axis label.

    ``bbox_inches="tight"`` measures a y-axis label with its height collapsed to a
    point: matplotlib does that on purpose, so a long label cannot drive a layout
    it has no business driving. The measurement is also what the crop is taken
    from, so a label taller than the axes it belongs to falls outside the crop that
    exists to keep it — a colorbar on a wide, shallow section is short, and
    "Velocity Magnitude (ft/day)" printed as "Velocity Magnitude (ft/c". Naming the
    labels here measures them whole. The defaults are named with them because
    passing extras REPLACES the default set, and the legend is in it.
    """
    artists = list(fig.get_default_bbox_extra_artists())
    artists += [axis.label for ax in fig.axes
                for axis in (ax.xaxis, ax.yaxis) if axis.label.get_text()]
    return artists


def _render(draw, path, opts, figsize=None):
    """Draw into a fresh figure and write it to ``path``. Returns the path, or
    None when the plot could not be produced (a missing optional input must not
    take the whole report down).

    ``figsize`` overrides the report's own for a plot that is printed at a
    different size. Type in a matplotlib figure is set in points, so a plot drawn
    small and printed small keeps its labels at the size they were meant to read
    at, where the same plot drawn large and scaled down loses them
    (:data:`SLICE_KEY_SIZE`).

    The directory is made here rather than up front: a report with every figure
    switched off should leave no folder behind to explain.
    """
    fig = _new_figure(figsize or opts["figsize"])
    try:
        directory = os.path.dirname(path)
        if directory:
            os.makedirs(directory, exist_ok=True)
        draw(fig)
        fig.savefig(path, dpi=opts["dpi"], bbox_inches="tight",
                    bbox_extra_artists=_uncropped(fig))
    except Exception:
        import traceback
        traceback.print_exc()
        return None
    return path


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------

def _engine_states_the_mesh(slope_data, solutions, opts):
    """Whether an analysis section of this report counts the mesh out among its own
    inputs — which is where a mesh belongs, being a property of the analysis that
    was run on it rather than of the model.

    The two engines that carry a mesh state it the same way, in the ``Mesh`` row of
    their Analysis Inputs, so the reproducibility stamp adds a third copy only for a
    report that has neither section.
    """
    if opts.get("seep"):
        for bundle in seep_bundles(solutions) + tseep_bundles(solutions):
            if mesh_summary(bundle.get("seep_data") or {}):
                return True
    if opts.get("fem"):
        for bundle in fem_bundles(solutions):
            if mesh_summary(bundle.get("fem_data") or {}):
                return True
    return False


#: Where a run's own record keeps the moment it was solved. One key, read from
#: every engine's meta, so a writer that records it is believed and one that does
#: not is not guessed at.
SOLVED_AT_KEY = "solved_at"


def _recorded_solve_time(solutions):
    """The solve time a run's own record carries, as a ``datetime``, or None.

    A restored run knows only what its companions wrote down. Where a writer
    recorded the moment of the solve under :data:`SOLVED_AT_KEY` — a datetime or
    an ISO-8601 string — that is the time the analysis was run; where none did,
    there is no answer, and the caller's own ``solved_at`` option is the only
    other source. The first engine that recorded one answers for the report:
    the engines of one report are one sitting.
    """
    for engine in ("fem", "seep", "tseep", "lem"):
        for bundle in engine_bundles(solutions, engine):
            stamp = (bundle.get("meta") or {}).get(SOLVED_AT_KEY)
            if isinstance(stamp, datetime):
                return stamp
            if isinstance(stamp, str) and stamp.strip():
                try:
                    return datetime.fromisoformat(stamp.strip())
                except ValueError:
                    continue
    return None


def _traceability_section(slope_data, solutions, opts):
    """The "could someone reproduce this?" stamp."""
    from ._version import __version__

    items = [("xslope version", __version__)]
    path = opts.get("input_path")
    if path:
        items.append(("Input file", os.path.basename(path)))
        digest = file_digest(path)
        if digest:
            items.append(("Input file SHA-256", digest))
    else:
        items.append(("Input file", "not saved to a file"))

    # When the analysis was run, where that is on record. It defaulted to NOW,
    # which for a report of a solution read back off its companions is the
    # moment the document was made and not the moment anything was solved — two
    # rows of the same stamp, minutes apart, describing the same instant. A run
    # whose record does not carry the time gets no row: the stamp is what makes
    # the answers traceable, and a traceable stamp does not invent a date.
    solved = opts.get("solved_at") or _recorded_solve_time(solutions)
    if solved is not None:
        items.append(("Analysis run", solved.strftime("%Y-%m-%d %H:%M")))

    # The mesh, where no analysis section counts it out. An engine's inputs are
    # where the mesh it was solved on belongs, and a report that carries one said
    # the same sentence there, here, and again under the figure. A report of a
    # meshed model with no engine section — a stability analysis on a model that
    # carries a mesh — has nowhere else to say it, and says it here.
    mesh = slope_data.get("mesh")
    if mesh is not None and not _engine_states_the_mesh(slope_data, solutions, opts):
        items.append(("Mesh", mesh_summary(mesh) or "present"))

    items.append(("Report generated", datetime.now().strftime("%Y-%m-%d %H:%M")))

    sec = Section("Traceability")
    sec.blocks.append(Prose(
        "The results in this report were computed by xslope from the input file "
        "below. Its SHA-256 digest identifies that file exactly."))
    sec.blocks.append(KeyValues(items))
    return sec


def _property_table(slope_data, fields, caption, counter, view=None):
    """One row per referenced material, one column per property that is real.

    ``fields`` is ``(key, header, formatter, when-shown)``. A column marked
    ``True`` is printed whether or not the materials carry a value for it — it is
    part of what the analysis is — one marked :data:`DECLARED` is printed wherever
    some material states a value, a zero included, and every other column is
    printed only where some material populates it with a nonzero one, so a table
    never rules off a column of blanks. Each engine's table is this function with
    its own field list.

    ``view`` maps each material to the values the table reads, both to format
    them and to decide which columns are real (:func:`_strength_as_read`).
    """
    rows_src = referenced_materials(slope_data)
    if not rows_src:
        return None
    if view is not None:
        rows_src = [(i, view(m)) for i, m in rows_src]
    mats = [m for _i, m in rows_src]
    keep = _keep_columns(mats, fields)
    headers = [f[1] for f in keep]
    rows = []
    for idx, m in rows_src:
        rows.append([str(idx) if key == "__index" else fmt(m)
                     for key, _h, fmt, _always in keep])
    return Table(headers, rows, caption, counter.next_table())


def _unit_suffix(slope_data):
    """``unit("stress")`` -> ``" (kPa)"``, and ``""`` for a model that declares no
    unit system — the suffix every property header is built with."""
    lbl = _unit_labels(slope_data)

    def unit(key):
        return f" ({lbl[key]})" if lbl and lbl.get(key) else ""

    return unit


def _fmt(value, spec="{:.2f}"):
    n = _num(value)
    return "" if n is None else spec.format(n)


#: Significant digits an entered property is read to, the same six Studio's
#: editors show it at: enough for anything typed, and short of the noise in a
#: value Studio computed.
_ENTERED_DIGITS = 6


def _fmt_entered(value, decimals, thousands=False):
    """An entered property, with at least ``decimals`` decimal places and as many
    more as the value carries.

    A column's fixed decimals line its numbers up, and a value entered with more
    digits than the column shows keeps them: a strength ratio of 0.1875 prints as
    0.1875 in a c/p column of three decimals, not as 0.188, and a cohesion of
    11.64 as 11.64, not 11.6. A value with no more digits than the column shows
    prints as it always has (20.0, 0.250).
    """
    n = _num(value)
    if n is None:
        return ""
    need = 0
    if n != 0:
        mag = math.floor(math.log10(abs(n)))
        text = f"{n:.{max(0, _ENTERED_DIGITS - 1 - mag)}f}"
        if "." in text:
            need = len(text.rstrip("0").split(".")[1])
    places = max(decimals, need)
    return f"{n:,.{places}f}" if thousands else f"{n:.{places}f}"


#: The strength properties each option reads, of those the materials tables
#: print. A row's cell for any other one is left blank, and a column no row's
#: option reads is not printed: a c/p or r elev. left behind by an earlier option
#: is in the file, but it is not a property of the analysis. d and ψ are the
#: Kc = 1 envelope, which only an mc material carries into rapid drawdown or a
#: two-stage seismic analysis. An elastic material reads none of them.
_STRENGTH_READS = {
    "mc": frozenset({"c", "phi", "d", "psi", "t_cut"}),
    "cp": frozenset({"c", "phi", "cp", "r_elev", "t_cut"}),
    "ratio": frozenset({"c", "phi", "cp", "t_cut"}),
    "pow": frozenset({"t_cut"}),
    "hb": frozenset({"t_cut"}),
}
_STRENGTH_KEYS = ("c", "phi", "cp", "r_elev", "d", "psi", "t_cut")


def _strength_as_read(m):
    """``m`` with each strength property as the analysis reads it: blank where the
    material's option does not read it, φ = 0 on an undrained (cp or ratio)
    material, which is the friction angle those options analyze with whatever the
    φ cell holds, and r_u blank unless the pore pressure is taken from it."""
    opt = str(m.get("option") or "").strip().lower()
    reads = _STRENGTH_READS.get(opt, frozenset())
    out = dict(m)
    for key in _STRENGTH_KEYS:
        if key not in reads:
            out[key] = None
    if opt in ("cp", "ratio"):
        out["phi"] = 0.0
    if str(m.get("u") or "").strip().lower() != "ru":
        out["ru"] = None
    return out


def _strength_option_notes(slope_data):
    """What c and c/p mean on an undrained material, for each such option the
    referenced materials use, or ``""``. The table prints the option's code and the
    two numbers under the same headers as a Mohr-Coulomb material's, and c/p in
    particular means a different thing under each option."""
    opts = {str(m.get("option") or "").strip().lower()
            for _i, m in referenced_materials(slope_data)}
    notes = []
    if "cp" in opts:
        notes.append("Under the CP option, c is the undrained strength at the "
                     "reference elevation r elev., and c/p is the rate the "
                     "strength increases per unit of depth below that elevation.")
    if "ratio" in opts:
        notes.append("Under the RATIO option, c/p is the strength ratio "
                     "S_u/σ_v′, and c is a minimum strength: the undrained "
                     "strength is the larger of c and c/p times the vertical "
                     "effective stress σ_v′.")
    return " ".join(notes)


def _materials_table(slope_data, counter):
    """The materials table: referenced rows, populated columns."""
    unit = _unit_suffix(slope_data)

    # (key, header, formatter, always-shown). Each cell is the value the analysis
    # reads (_strength_as_read), printed without losing an entered digit.
    fields = [
        ("__index", "#", lambda m: "", True),
        ("name", "Material", lambda m: str(m.get("name") or ""), True),
        ("gamma", f"γ{unit('unit_weight')}", lambda m: _fmt_entered(m.get("gamma"), 1), True),
        ("gamma_sat", f"γ_sat{unit('unit_weight')}", lambda m: _fmt_entered(m.get("gamma_sat"), 1), False),
        ("option", "Strength", lambda m: str(m.get("option") or "").upper(), True),
        ("c", f"c{unit('stress')}", lambda m: _fmt_entered(m.get("c"), 1), True),
        ("phi", "φ (deg)", lambda m: _fmt_entered(m.get("phi"), 1), True),
        ("cp", "c/p", lambda m: _fmt_entered(m.get("cp"), 3), False),
        ("r_elev", f"r elev.{unit('length')}", lambda m: _fmt_entered(m.get("r_elev"), 1), False),
        ("d", f"d{unit('stress')}", lambda m: _fmt_entered(m.get("d"), 1), False),
        ("psi", "ψ (deg)", lambda m: _fmt_entered(m.get("psi"), 1), False),
        # A DECLARED cutoff prints even where every material's is 0: that is a
        # no-tension soil, and the analysis was run under it.
        ("t_cut", f"σ_t{unit('stress')}", lambda m: _fmt_entered(m.get("t_cut"), 1), DECLARED),
        ("ru", "r_u", lambda m: _fmt_entered(m.get("ru"), 3), False),
        ("u", "Pore pressure", lambda m: str(m.get("u") or "none"), True),
    ]
    return _property_table(slope_data, fields, "Material properties", counter,
                           view=_strength_as_read)


def _seep_materials_table(slope_data, counter, unsaturated=True):
    """The conductivities and unsaturated parameters the flow domain is solved
    with. A material's strength has no bearing on its flow, so this is a table of
    its own rather than more columns on the strength one.

    ``unsaturated=False`` prints the saturated conductivities alone: a confined
    analysis never evaluates an unsaturated conductivity, and the parameters of a
    model it does not solve are not properties of the analysis being reported.
    """
    unit = _unit_suffix(slope_data)
    models = {"lf": "linear front", "vg": "van Genuchten", "gard": "Gardner"}
    fields = [
        ("__index", "#", lambda m: "", True),
        ("name", "Material", lambda m: str(m.get("name") or ""), True),
        ("k1", f"k₁{unit('k')}", lambda m: _fmt(m.get("k1"), "{:.3g}"), True),
        ("k2", f"k₂{unit('k')}", lambda m: _fmt(m.get("k2"), "{:.3g}"), True),
        ("alpha", "α (deg)", lambda m: _fmt(m.get("alpha"), "{:.1f}"), True),
    ]
    if unsaturated:
        fields += [
            ("unsat", "Unsaturated model",
             lambda m: models.get(str(m.get("unsat") or "").strip().lower(), ""),
             False),
            ("kr0", "k_r0", lambda m: _fmt(m.get("kr0"), "{:.4g}"), False),
            ("h0", f"h₀{unit('length')}", lambda m: _fmt(m.get("h0"), "{:.2f}"),
             False),
            ("vg_a", "a", lambda m: _fmt(m.get("vg_a"), "{:.4g}"), False),
            ("vg_n", "n", lambda m: _fmt(m.get("vg_n"), "{:.3f}"), False),
            ("vg_l", "l", lambda m: _fmt(m.get("vg_l"), "{:.4g}"), False),
        ]
    return _property_table(slope_data, fields, "Seepage material properties",
                           counter)


def _kr_materials(slope_data, bundles=None):
    """The materials the unsaturated conductivity figure is drawn from — empty
    for a model analyzed saturated throughout, which has no curve to draw, and
    empty for a confined analysis, which never evaluates one.

    Read by the section that draws the figure and by the count that promises it,
    so the two cannot disagree about whether there is one. ``bundles`` is what was
    solved; without it the question of what the solve read cannot be asked, and
    only the model's own parameters answer.
    """
    from .plot import material_kr_curves
    if bundles is not None and _seep_is_confined(bundles):
        return []
    mats = [m for _i, m in referenced_materials(slope_data)]
    return mats if material_kr_curves(mats) else []


def _fem_materials_table(slope_data, counter):
    """The strength and stiffness the finite element analysis is solved with. The
    stiffness columns are what separate it from the limit equilibrium table: a
    limit equilibrium analysis never reads E or ν, and this one does."""
    unit = _unit_suffix(slope_data)
    # The strength option and the c/p and r elev. it may read, as on the limit
    # equilibrium table: a ratio or cp material's strength is not its c alone.
    fields = [
        ("__index", "#", lambda m: "", True),
        ("name", "Material", lambda m: str(m.get("name") or ""), True),
        ("gamma", f"γ{unit('unit_weight')}", lambda m: _fmt_entered(m.get("gamma"), 1), True),
        ("option", "Strength", lambda m: str(m.get("option") or "").upper(), True),
        ("c", f"c{unit('stress')}", lambda m: _fmt_entered(m.get("c"), 1), True),
        ("phi", "φ (deg)", lambda m: _fmt_entered(m.get("phi"), 1), True),
        ("cp", "c/p", lambda m: _fmt_entered(m.get("cp"), 3), False),
        ("r_elev", f"r elev.{unit('length')}", lambda m: _fmt_entered(m.get("r_elev"), 1), False),
        ("E", f"E{unit('stress')}", lambda m: _fmt_entered(m.get("E"), 0, thousands=True), True),
        ("nu", "ν", lambda m: _fmt_entered(m.get("nu"), 2), True),
        # As on the strength table: a stated 0 is a no-tension material and prints.
        ("t_cut", f"σ_t{unit('stress')}", lambda m: _fmt_entered(m.get("t_cut"), 1), DECLARED),
    ]
    return _property_table(slope_data, fields, "Finite element material properties",
                           counter, view=_strength_as_read)


#: What each pore-pressure option on the materials sheet MEANS, in the words the
#: prose uses. The sheet's own codes are printed in the table, against the
#: material each belongs to; a sentence that repeated the code would be telling
#: the reader what they can already see instead of what it is.
PORE_SOURCES = {
    "piezo": "the piezometric line",
    "seep": "the computed seepage field",
    "ru": "a pore pressure ratio r_u applied to the overburden",
    "cons": "the consolidation ratio entered for the material",
}


def _water_stages(slope_data, feats):
    """True where the model carries a SECOND water stage, and stage vocabulary
    therefore means something.

    "Stage 1" is rapid-drawdown language: it distinguishes the full-pool state
    from the drawn-down one. A model solved at a single water state has no
    stage 2 to be told apart from, and numbering its one water surface says the
    analysis is staged when it is not.

    A second state is declared three ways, and any of them makes the vocabulary
    mean something: a stage-2 head boundary, a second piezometric line, or a
    transient run whose ``tseep`` sheet names two different moments to analyze —
    one pool falling over time, read at the two times the staged procedure uses.
    """
    ts = slope_data.get("tseep") or {}
    return bool(2 in feats["surfaces"] or 2 in feats["heads"]
                or len(slope_data.get("piezo_line2") or []) >= 2
                or (ts.get("stage_2") is not None
                    and ts.get("stage_2") != ts.get("stage_1")))


def _water_items(slope_data, feats, seepage_section=False):
    """Where the pore pressures a stability analysis reads come from, as rows.

    The seepage boundary conditions are NOT here: they are an input to the flow
    problem and are stated in the section that solves it. What a limit
    equilibrium analysis needs to know is which water surface it stands under,
    how water above the ground surface is loaded onto it, and how each material's
    pore pressure is taken. Empty for a model that carries none of that, and the
    caller says so in a sentence instead.

    ``seepage_section`` says the report carries a Seepage section, which states
    the head boundaries in full. The water-surface row then names the analysis
    the surface comes from and no more; the caller cites that section, so the
    boundary elevations are set down once and in the section that solves them.
    """
    from .water import water_line_for_stage, water_loads_mode

    items = []
    if feats["surfaces"]:
        mode = water_loads_mode(slope_data)
        items.append(("Water loads", (
            "derived by the engine from the model's own water surface (automatic)"
            if mode == "auto" else
            "taken from the distributed loads as entered (manual)")))

    # The piezometric lines are NOT summarized here: their geometry is printed
    # in full, as a table of coordinates or as the one elevation a level line
    # stands at (:func:`_piezo_sections`), and a row counting their points
    # beside it says the same thing less exactly.
    staged = _water_stages(slope_data, feats)
    for stage in (1, 2):
        if stage in feats["surfaces"]:
            label = f"Water surface (stage {stage})" if staged else "Water surface"
            source = water_line_for_stage(slope_data, stage=stage)["source"]
            if seepage_section and stage in feats["heads"]:
                # The section that solves the flow problem states which boundary
                # puts water where. Repeating it here is a second copy of a
                # number that can only ever disagree with the first.
                items.append((label, "computed by the seepage analysis"))
            else:
                items.append((label, f"from {source}"))
    return items


def _piezo_lines(slope_data):
    """``[(label, points), ...]`` — the piezometric lines the model defines.

    Two points make a line; anything shorter is an empty row on the sheet. The
    label carries a number only where the model defines both, because "Line 1"
    on the only line there is numbers nothing.
    """
    defined = [(name, list(slope_data.get(key) or []))
               for key, name in (("piezo_line", "Piezometric Line 1"),
                                 ("piezo_line2", "Piezometric Line 2"))]
    defined = [(name, pts) for name, pts in defined if len(pts) >= 2]
    if len(defined) == 1:
        return [("The piezometric line", defined[0][1])]
    return [(f"The {name.lower()}", pts) for name, pts in defined]


def _level_elevation(points):
    """The one elevation a level piezometric line stands at, or ``None`` where it
    is not level.

    Level is exact equality of the y a user typed, not a tolerance: a line
    entered at one elevation is level, and one entered at two elevations a
    hair apart is a line with a slope in it, however small. A tolerance here
    would print an elevation the model does not have.
    """
    ys = {float(p[1]) for p in points}
    return next(iter(ys)) if len(ys) == 1 else None


def _piezo_sections(slope_data, counter, already=None):
    """The piezometric lines' own geometry, as sections of an engine's inputs.

    A piezometric line is a stability input — it sets the pore pressure on a
    slice base and at a node — and the report named it without ever saying where
    it runs. A line with a shape gets its coordinates in a table; a level line
    gets the one number that IS its geometry, because a table of the same
    elevation repeated down a column is a longer way to write it.

    ``already`` is ``{label: table number}`` for the lines a previous engine has
    already tabled: the coordinates are the same coordinates, so the second
    engine cites the first table rather than printing it twice.
    """
    lines = _piezo_lines(slope_data)
    if not lines:
        return [], {}
    lbl = _unit_labels(slope_data) or {}
    unit = f" ({lbl['length']})" if lbl.get("length") else ""
    numbered = {}
    blocks = []
    for label, pts in lines:
        level = _level_elevation(pts)
        if level is not None:
            blocks.append(Prose(
                f"{label} is level at elevation {level:g}"
                f"{(' ' + lbl['length']) if lbl.get('length') else ''}."))
            continue
        printed = (already or {}).get(label)
        if printed:
            where, links = cite("Table", printed)
            blocks.append(Prose(
                f"{label} is the one listed in {where}.", links=links))
            continue
        table = Table(["Point", f"x{unit}", f"y{unit}"],
                      [[str(i + 1), _fmt(p[0], "{:g}"), _fmt(p[1], "{:g}")]
                       for i, p in enumerate(pts)],
                      f"{label[4:].capitalize()} coordinates"
                      if label.startswith("The ") else f"{label} coordinates",
                      counter.next_table())
        numbered[label] = table.number
        where, links = cite("Table", table.number)
        blocks.append(Prose(
            f"{label} defined for this problem is listed in {where}, including "
            f"the coordinates of each of its points. The line runs between the "
            f"points as entered, and the pore pressure below it is measured "
            f"from it.", links=links))
        blocks.append(table)
    title = ("Piezometric Line" if len(lines) == 1 else "Piezometric Lines")
    return [Section(title, blocks)], numbered


def _uniform_loads(blocks):
    """Is every load block two points at one pressure?

    That is the load a table can give a Start, an End and a Pressure to, which is
    the shape the reinforcement table is read in and the shape almost every model
    applies. Anything else — a third point, or a pressure that changes along the
    polyline — has more to say than three columns hold.
    """
    for blk in blocks:
        if len(blk) != 2:
            return False
        pressures = {round(float(pt.get("Normal") or 0.0), 9) for pt in blk}
        if len(pressures) != 1:
            return False
    return True


def _load_polyline(blk):
    """One load block as one cell: every point with the pressure at it.

    ``(-10, -20) @ 1248 → (0, -8) @ 499.2 → (40, -8) @ 499.2``. The polyline is
    what the user entered and what the engine integrates, and all three of x, y
    and pressure vary along it — a load on a sloping face changes elevation point
    by point and a trapezoidal load changes pressure — so all three are printed,
    in the order the points are joined.
    """
    return " → ".join(
        f"({_fmt(pt.get('X'), '{:g}')}, {_fmt(pt.get('Y'), '{:g}')})"
        f" @ {_fmt(pt.get('Normal'), '{:g}')}" for pt in blk)


def _derived_loads(slope_data, feats=None):
    """``[(stage, block, direction), ...]`` — the ponded-water loads the engine
    derived for this model, in the order they are applied.

    A derived load is applied to the section exactly as a typed one is, so it
    belongs in the same table: a report that drew the water load on its figure
    and left it out of its loads table described a different analysis from the
    one that ran. The blocks come from :func:`xslope.water.with_water_loads` —
    the one derivation the solvers, the plots and the preflight remedy all read
    — so the printed load and the applied load cannot be two loads.
    """
    from .water import derived_blocks, with_water_loads
    try:
        derived = with_water_loads(slope_data)
    except Exception:
        return []
    out = []
    for stage in (1, 2):
        for block in derived_blocks(derived, stage):
            out.append((stage, block, "normal"))
    return out


def _load_sources(slope_data):
    """Where each stage's derived water surface came from, in the derivation's
    own words — ``{stage: source}``, empty where nothing was derived.

    Read off :data:`xslope.water.DERIVED_META_KEY`, which the derivation writes
    as it runs, rather than described here: the sentence that names the source
    then says what the engine actually read.
    """
    from .water import DERIVED_META_KEY, with_water_loads
    try:
        meta = (with_water_loads(slope_data) or {}).get(DERIVED_META_KEY) or {}
    except Exception:
        return {}
    out = {}
    for stage in (1, 2):
        source = str((meta.get(stage) or {}).get("source") or "").strip()
        if source and (meta.get(stage) or {}).get("blocks", True):
            out[stage] = source
    return out


def _loads_table(slope_data, counter, feats=None):
    """The distributed loads the analysis applies, ONE ROW PER LOAD.

    A load is one thing — a stretch of ground under a pressure — and a table that
    spent a row on each of its defining points made the reader assemble it from
    two rows before they could read it. So each block is a row: a uniform load
    between two points is a Start, an End and a Pressure, as the reinforcement
    table gives a line; anything the sheet can hold that those three columns
    cannot — a third point, a pressure that varies along the polyline — is
    printed as the polyline itself, in one cell (:func:`_load_polyline`).

    The loads the engine DERIVED from the model's own water surface stand in the
    same table (:func:`_derived_loads`), under a Source column that tells them
    from the ones the user typed. That column is printed only where the model
    carries both kinds or a derived one, because on a model whose loads were all
    typed it is one word repeated down the page.
    """
    typed = list(slope_data.get("dloads") or [])
    derived = _derived_loads(slope_data, feats)
    if not typed and not derived:
        return None
    lbl = _unit_labels(slope_data)
    su = f" ({lbl['stress']})" if lbl and lbl.get("stress") else ""
    dirs = slope_data.get("dload_dirs") or []
    staged = _water_stages(slope_data, feats or water_features(slope_data))

    # (block, direction, source-or-None), in the order the table prints them.
    entries = [(blk, str(dirs[i] if i < len(dirs) else "normal"),
                "Entered" if derived else None)
               for i, blk in enumerate(typed)]
    for stage, block, direction in derived:
        entries.append((block, direction,
                        f"Derived from the water surface (stage {stage})"
                        if staged else "Derived from the water surface"))

    blocks = [e[0] for e in entries]
    source_column = any(e[2] for e in entries)
    if _uniform_loads(blocks):
        headers = ["Load", "Start (x, y)", "End (x, y)", f"Pressure{su}",
                   "Direction"]
        rows = [[str(i + 1), _point(blk[0], "X", "Y"), _point(blk[1], "X", "Y"),
                 _fmt(blk[0].get("Normal"), "{:g}"), direction]
                for i, (blk, direction, _src) in enumerate(entries)]
    else:
        headers = ["Load", f"Points (x, y) @ pressure{su}", "Direction"]
        rows = [[str(i + 1), _load_polyline(blk), direction]
                for i, (blk, direction, _src) in enumerate(entries)]
    if source_column:
        headers.append("Source")
        for row, entry in zip(rows, entries):
            row.append(entry[2] or "")
    return Table(headers, rows, "Distributed loads", counter.next_table())


def _water_load_mechanism(slope_data, name_source=True):
    """How the standing water became a load, for a model where it did — or None.

    Present only where the derivation actually produced blocks: the engine
    derives the load in automatic mode, and only over the stretches where the
    water surface it was given stands above the ground surface. A model in
    manual mode, or one whose water surface never rises above the ground, has no
    such load, and a sentence describing one would describe an analysis that did
    not happen. That is asked of :func:`xslope.water.with_water_loads` — the same
    call the engines and the plots make — rather than inferred from the presence
    of a water surface.

    The rows of the loads table these blocks stand in were computed rather than
    typed, so the paragraph says which water surface they were computed from, in
    the derivation's own words (:func:`_load_sources`). ``name_source`` is False
    where the water surface has already been named in this engine's own inputs —
    a report that states it under Materials and again under Loads states one
    fact twice, one subsection apart.

    The unit weight of water is named, not restated: the units paragraph
    declares its value, and a second copy of a number is a number that can
    disagree with itself.
    """
    from .water import with_water_loads, has_derived_loads
    if not has_derived_loads(with_water_loads(slope_data)):
        return None
    text = (
        "Where the water surface stands above the ground surface, that water is "
        "applied to the ground as a distributed load, computed by the engine "
        "rather than entered: the pressure at a point is the depth of water "
        "above that point times the unit weight of water, and it acts normal to "
        "the ground surface. The pressure falls to zero at the shoreline where "
        "the two surfaces cross, and each separate stretch of ground standing "
        "under water carries its own load block.")
    sources = _load_sources(slope_data) if name_source else {}
    if sources:
        staged = _water_stages(slope_data, water_features(slope_data))
        said = _join([f"the stage {stage} surface from {source}" if staged
                      else f"{source}" for stage, source in sorted(sources.items())])
        text += (f" The water surface is taken from {said}."
                 if not staged else
                 f" The water surfaces are taken from {said}.")
    return Prose(text)


#: The bookmark on the Loads section that prints the loads table — what the
#: second engine's Loads section cross-references.
LOADS_ANCHOR = "loads"

#: The bookmark on the Seepage Analysis section — what a stability analysis
#: standing on the computed field cross-references for where its water surface
#: and its pore pressures come from, instead of restating the head boundaries.
SEEPAGE_ANCHOR = "seepage"

#: The bookmarks on the two stability engines' top-level sections — what the
#: Project Definition cross-references for the inputs each engine reads off the
#: shared model and states under its own heading.
LEM_ANCHOR = "lem"
FEM_ANCHOR = "fem"


def _loads_section(slope_data, feats, counter, seismic=True, already=0,
                   water_stated=False, source_stated=False, ky=False):
    """The loads an engine applies, as a section of that engine's own inputs.

    A distributed load is not a property of the section: it is something an
    analysis puts on it, and the two engines put it on differently — a limit
    equilibrium analysis integrates it along the ground surface of each slice, a
    finite element analysis carries it as a traction on the boundary. So each
    engine presents the loads it applies, from this one builder, rather than a
    general table that belongs to neither.

    ``seismic`` prints the pseudo-static coefficient, which only the limit
    equilibrium analysis applies; ``ky`` says the analysis found the coefficient
    (the yield coefficient) rather than reading it from the model. ``already`` is the number of a loads table an
    earlier section has printed: the blocks are identical — same points, same
    pressures — so the second engine points at the first table rather than
    setting the same numbers twice, where two copies could disagree. That
    pointer names the section as well as the table — a reader sent back to a
    table two engines apart should be told where to go, not only what to look
    for — so the section that prints the table carries the bookmark
    :func:`cite_section` reaches it by.

    ``water_stated`` says an earlier engine's Loads section has already set down
    how the standing water becomes a load. Both engines apply that same derived
    load, and how it is derived is one fact about the model, said once.
    ``source_stated`` says the same of the water surface the load was derived
    from, which this engine's own Materials section may already have named.
    """
    sub = Section("Loads")
    if already:
        where, links = cite("Table", already)
        there, section_links = cite_section(LOADS_ANCHOR)
        sub.blocks.append(Prose(
            f"The distributed loads this analysis applies are the ones of "
            f"{there}, listed in {where}, carried here as tractions on the "
            f"boundary of the mesh.",
            links=section_links + links))
        return sub

    # The load the engine derives from the water is stated wherever there is
    # one, beside the loads the user entered rather than instead of them: a
    # model can carry both, and they are applied together.
    mechanism = (None if water_stated else
                 _water_load_mechanism(slope_data, name_source=not source_stated))
    table = _loads_table(slope_data, counter, feats)
    if table is not None:
        # This is the section a later engine cites, so it is the one that
        # carries the bookmark — a section that printed no table is not where a
        # reader is sent to find one.
        sub.anchor = section_anchor(LOADS_ANCHOR)
        where, links = cite("Table", table.number)
        # What the table's columns are, which is what the block shapes decided.
        # The columns are read off the table that was built, so a derived load
        # that put every block into the polyline form is described as printed.
        polyline = any(h.startswith("Points") for h in table.headers)
        if not polyline:
            what = ("the end points of each load, the pressure it applies and "
                    "the direction that pressure acts in")
        else:
            what = ("the polyline each load is defined by, every point with the "
                    "pressure at it, and the direction that pressure acts in")
        text = (f"The distributed loads defined for this problem are listed in "
                f"{where}, including {what}.")
        if polyline:
            text += " The pressure varies linearly from point to point."
        if "Source" in table.headers:
            text += (" The Source column tells the loads entered for this model "
                     "from the ones the engine derived from its water surface.")
        text += (" Each load is integrated along the ground surface between its "
                 "end points.")
        sub.blocks.append(Prose(text, links=links))
        if mechanism is not None:
            sub.blocks.append(mechanism)
        sub.blocks.append(table)
    elif mechanism is not None:
        sub.blocks.append(Prose(
            "The model carries no distributed loads entered by hand."))
        sub.blocks.append(mechanism)
    elif feats["surfaces"]:
        sub.blocks.append(Prose(
            "The model carries no distributed loads entered by hand. Water "
            "standing on the section is measured from the water surface and "
            "applied to the ground as a distributed load."))
    else:
        sub.blocks.append(Prose("The model carries no distributed loads."))
    k = _num(slope_data.get("k_seismic"))
    kv = _num(slope_data.get("k_vertical")) or 0.0
    kv_dir = "downward" if kv > 0 else "upward"
    if seismic and ky:
        text = ("A pseudo-static seismic force k_hW acts horizontally toward the toe on "
                "every slice, at the seismic coefficient the analysis finds: the yield "
                "coefficient k_y, at which the factor of safety is 1.")
        if kv and k:
            text += (f" A vertical seismic force k_v·W acts {kv_dir} with it, held at "
                     f"the model's ratio k_v/k = {abs(kv) / abs(k):.3g}, so "
                     f"k_v = {abs(kv) / abs(k):.3g}·k_y.")
        elif k:
            text += f" The model's own coefficient, k = {k:g}, is not used."
        sub.blocks.append(Prose(text))
    elif seismic and (k or kv):
        parts = []
        if k:
            parts.append(f"A pseudo-static seismic coefficient of k = {k:g} is "
                         f"applied, acting horizontally toward the toe on every slice.")
        if kv:
            parts.append(f"A vertical seismic coefficient of k_v = {abs(kv):g} is "
                         f"applied, acting {kv_dir} on every slice.")
        sub.blocks.append(Prose(" ".join(parts)))
    return sub


def _member_table(rows_src, fields, caption, counter):
    """One row per member, one column per property that is real.

    The sibling of :func:`_property_table` for the reinforcement lines and the
    piles: ``fields`` is ``(key, header, formatter, always-shown)``, and a column
    that is not always-shown prints only where some member populates it. A
    capacity no line in this model states is a column of blanks, and a submittal
    that rules one off invites the question of what should have been in it.
    """
    if not rows_src:
        return None
    keep = _keep_columns(rows_src, fields)
    rows = [[fmt(m) for _key, _h, fmt, _when in keep] for m in rows_src]
    return Table([f[1] for f in keep], rows, caption, counter.next_table())


def _point(m, x, y):
    return f"({_fmt(m.get(x), '{:g}')}, {_fmt(m.get(y), '{:g}')})"


#: Which reinforcement-line properties each engine reads.
#:
#: Attribution is by consumption and not by the sheet's layout: a property stands
#: in an engine's table when that engine's own code reads it. The limit
#: equilibrium analysis resolves a line's available tension onto the slice base
#: (``slice.py``) and needs the pullout envelope, the direction the force acts
#: in, and whether it is active or passive. The finite element analysis carries
#: the line as an axial element in the mesh (``fem.py``) and needs the stiffness
#: EA that element is assembled from, and the residual capacity it softens to
#: once it yields — neither of which any limit equilibrium method reads. The
#: geometry and the label identify the line and stand in both.
#:
#: The out-of-plane spacing stands in both because it is what the capacities in
#: the table are stated per: every force is divided by it as the file is read, so
#: the numbers beside it are per unit thickness of section. The Type column is in
#: neither: it picks the defaults for Dir and Appl as the file is read and no
#: solver reads it afterwards.
REINFORCEMENT_PROPERTIES = {
    "lem": ("label", "start", "end", "t_max", "tend1", "tend2", "lp1", "lp2",
            "adhesion", "delta", "spacing", "dir", "appl"),
    "fem": ("label", "start", "end", "t_max", "t_res", "tend1", "tend2",
            "lp1", "lp2", "adhesion", "delta", "spacing", "E", "area"),
}

#: The same, for the piles. The limit equilibrium analysis takes the lateral
#: force a pile delivers to the sliding mass — stated, or computed for it by the
#: Ito and Matsui method from the diameter and spacing — at the inclination given
#: for it, capped by the shear and moment capacities, and active or passive
#: (``slice.py``). The finite element analysis assembles the pile as a beam in
#: the mesh and needs its section stiffness and the rotation restraint at each end
#: (``fem.py``); it takes no stated force, because the force is an outcome of the
#: solution rather than an input to it.
PILE_PROPERTIES = {
    "lem": ("label", "top", "bottom", "H", "theta_p", "D_pile", "S",
            "V_cap", "M_cap", "appl"),
    "fem": ("label", "top", "bottom", "D_pile", "S", "V_cap", "M_cap",
            "E", "I", "area", "head_fixity", "tip_fixity"),
}


def _reinforcement_fields(slope_data):
    """Every reinforcement property the report can print, by key."""
    unit = _unit_suffix(slope_data)
    lu, fu, su = unit("length"), unit("force_per_len"), unit("stress")
    # Area is divided by Spacing as the file is read, like the forces: a cross
    # section per unit width of slope (length²/length), not a bar's own section.
    _l = _unit_labels(slope_data)['length']
    au = f" ({_l}²/{_l})" if unit("length") else ""
    return {
        "label": ("label", "Label", lambda m: str(m.get("label") or ""), True),
        "start": ("x1", "Start (x, y)", lambda m: _point(m, "x1", "y1"), True),
        "end": ("x2", "End (x, y)", lambda m: _point(m, "x2", "y2"), True),
        "t_max": ("t_max", f"T_max{fu}",
                  lambda m: _fmt(m.get("t_max"), "{:g}"), True),
        "t_res": ("t_res", f"T_res{fu}",
                  lambda m: _fmt(m.get("t_res"), "{:g}"), False),
        "tend1": ("tend1", f"T_end1{fu}",
                  lambda m: _fmt(m.get("tend1"), "{:g}"), False),
        "tend2": ("tend2", f"T_end2{fu}",
                  lambda m: _fmt(m.get("tend2"), "{:g}"), False),
        "lp1": ("lp1", f"L_p1{lu}", lambda m: _fmt(m.get("lp1"), "{:g}"), True),
        "lp2": ("lp2", f"L_p2{lu}", lambda m: _fmt(m.get("lp2"), "{:g}"), True),
        # The overburden pullout law. Printed only on the lines that carry it —
        # a blank pair means the development lengths above are the law, and a
        # column of blanks would say nothing.
        "adhesion": ("adhesion", f"Adhesion{su}",
                     lambda m: _fmt(m.get("adhesion"), "{:g}"), False),
        "delta": ("delta", "Delta (deg)",
                  lambda m: _fmt(m.get("delta"), "{:g}"), False),
        "spacing": ("spacing", f"Spacing{lu}",
                    lambda m: _fmt(m.get("spacing"), "{:g}"), True),
        "dir": ("dir", "Direction",
                lambda m: str(m.get("dir") or "tangent"), True),
        "appl": ("appl", "Applied",
                 lambda m: str(m.get("appl") or "active"), True),
        "E": ("E", f"E{su}", lambda m: _fmt(m.get("E"), "{:,.0f}"), False),
        "area": ("area", f"Area{au}", lambda m: _fmt(m.get("area"), "{:g}"), False),
    }


def _pile_end(m, head):
    """A pile's head (the higher end) or tip, whichever order it was entered in."""
    first_is_head = (_num(m.get("y1")) or 0.0) >= (_num(m.get("y2")) or 0.0)
    if first_is_head == head:
        return _point(m, "x1", "y1")
    return _point(m, "x2", "y2")


def _pile_theta(m):
    """The force angle: as stated or derived for a vertical pile; for a battered
    pile the angle is the batter from vertical, ``±`` because its sign follows
    the facing of each failure surface (``slice.pile_force_angle``)."""
    if m.get("theta_p") is not None:
        return _fmt(m.get("theta_p"), "{:g}")
    x1, y1, x2, y2 = (_num(m.get(k)) for k in ("x1", "y1", "x2", "y2"))
    if None in (x1, y1, x2, y2) or y1 == y2:
        return ""
    from math import atan2, degrees
    return "±" + _fmt(abs(degrees(atan2(x2 - x1, abs(y1 - y2)))), "{:.1f}")


def _pile_fields(slope_data):
    """Every pile property the report can print, by key."""
    unit = _unit_suffix(slope_data)
    lu, fu, su = unit("length"), unit("force_per_len"), unit("stress")
    label = _unit_labels(slope_data)
    au = f" ({label['length']}²)" if lu else ""
    iu = f" ({label['length']}⁴)" if lu else ""
    # The capacity columns follow the editor's own spacing rule: a pile row with
    # a Spacing set is a discrete shaft, and its V_cap/M_cap are per element (lb,
    # lb·ft); at Spacing 1 (or none) the row is a smeared per-unit-width pile and
    # the capacities read per foot of slope, the way every other force column
    # does. The Ito & Matsui capacity check compares per shaft, which is why the
    # per-element spelling is the honest one whenever a spacing is in play.
    force = (label['force_per_len'] or "").split("/")[0]
    per_element = any(float(p.get("S") or 1) != 1.0
                      for p in (slope_data.get("pile_lines") or []))
    if per_element and fu and lu:
        vu = f" (per element, {force})"
        mu = f" (per element, {force}·{label['length']})"
    else:
        vu = fu
        mu = f" ({force}·{label['length']} per {label['length']})" if fu and lu else ""
    return {
        "label": ("label", "Label", lambda m: str(m.get("label") or ""), True),
        "top": ("x1", "Top (x, y)", lambda m: _pile_end(m, head=True), True),
        "bottom": ("x2", "Bottom (x, y)", lambda m: _pile_end(m, head=False), True),
        "H": ("H", f"H{fu}",
              lambda m: _fmt(m.get("H"), "{:g}") or "computed", True),
        "theta_p": ("theta_p", "θ (deg)",
                    _pile_theta, True),
        "D_pile": ("D_pile", f"D{lu}",
                   lambda m: _fmt(m.get("D_pile"), "{:g}"), True),
        "S": ("S", f"Spacing{lu}", lambda m: _fmt(m.get("S"), "{:g}"), True),
        "V_cap": ("V_cap", f"V_cap{vu}",
                  lambda m: _fmt(m.get("V_cap"), "{:g}"), False),
        "M_cap": ("M_cap", f"M_cap{mu}",
                  lambda m: _fmt(m.get("M_cap"), "{:g}"), False),
        "appl": ("appl", "Applied",
                 lambda m: str(m.get("appl") or "active"), True),
        "E": ("E", f"E{su}", lambda m: _fmt(m.get("E"), "{:,.0f}"), False),
        "I": ("I", f"I{iu}", lambda m: _fmt(m.get("I"), "{:g}"), False),
        "area": ("area", f"Area{au}", lambda m: _fmt(m.get("area"), "{:g}"), False),
        "head_fixity": ("head_fixity", "Head fixity",
                        lambda m: str(m.get("head_fixity")
                                      or m.get("fixity") or ""), False),
        "tip_fixity": ("tip_fixity", "Tip fixity",
                       lambda m: str(m.get("tip_fixity") or ""), False),
    }


#: What each engine's member tables are captioned. A report of both engines
#: prints two reinforcement tables — different columns, off the same lines — and
#: one caption on both would be two tables a reader cannot tell apart in the list
#: of tables. The finite element one is named for its engine, as its materials
#: table is.
MEMBER_CAPTIONS = {
    ("reinforcement", "lem"): "Reinforcement lines",
    ("reinforcement", "fem"): "Finite element reinforcement lines",
    ("piles", "lem"): "Piles",
    ("piles", "fem"): "Finite element piles",
}


def _named(members, fallback):
    """``members`` with each one's Label column set to its display name.

    The name a properties table prints is the name everything else prints —
    :func:`~xslope.fem_details.display_labels` is the one rule, and a table that
    called both piles "pile" while the forces table and the figures beside it
    called them "pile 1" and "pile 2" was three names for two members.
    """
    from .fem_details import display_labels
    names = display_labels([m.get("label") for m in members], fallback)
    return [dict(m, label=name) for m, name in zip(members, names)]


def _reinforcement_table(slope_data, counter, engine):
    lines = _named(slope_data.get("reinforcement_lines") or [], "Line")
    fields = _reinforcement_fields(slope_data)
    return _member_table(lines,
                         [fields[k] for k in REINFORCEMENT_PROPERTIES[engine]],
                         MEMBER_CAPTIONS[("reinforcement", engine)], counter)


def _piles_table(slope_data, counter, engine):
    piles = _named(slope_data.get("pile_lines") or [], "Pile")
    fields = _pile_fields(slope_data)
    return _member_table(piles, [fields[k] for k in PILE_PROPERTIES[engine]],
                         MEMBER_CAPTIONS[("piles", engine)], counter)


#: What each engine's reinforcement subsection says the properties beside it are
#: for. The sentence is the engine's own: a reader meets the columns knowing what
#: the analysis in front of them does with each.
_REINFORCEMENT_PROSE = {
    # The two directions are named as the Direction column prints them and as
    # the reinforcement page defines them — tangent to the slice base, or along
    # the line's own axis. "Along the bar" named a shape of reinforcement the
    # column does not mean: a geosynthetic is not a bar, and the tangent case is
    # the one it is normally analysed under.
    "lem": "the tensile capacity it can develop, the pullout lengths at either "
           "end, its out-of-plane spacing, whether the force acts tangent to the "
           "slice base or along the axis of the reinforcement line, and whether "
           "it is applied as an active force or mobilized with the soil",
    "fem": "the tensile capacity it can develop, the residual capacity it "
           "softens to once it yields, the pullout lengths at either end, its "
           "out-of-plane spacing, and the modulus and area that set the axial "
           "stiffness of the element that represents it",
}

#: The same for the piles.
_PILE_PROSE = {
    "lem": "the lateral force it delivers to the sliding mass, its inclination, "
           "its diameter and out-of-plane spacing, the shear and moment "
           "capacities that cap that force, and whether it is applied as an "
           "active force or mobilized with the soil. A pile that states no "
           "force has one computed for it by the Ito and Matsui method",
    "fem": "its diameter and out-of-plane spacing, the shear and moment "
           "capacities that cap what it carries, the modulus, area and second "
           "moment of area that set the stiffness of the beam that represents "
           "it, and the rotation restraint at its head and at its tip. The "
           "force a pile carries is an outcome of the solution here rather "
           "than an input to it",
}


def _pile_assumption(slope_data, engine):
    """What a row of piles IS in a plane-strain finite element section, or ``""``.

    A beam element in two dimensions is continuous out of plane: its stiffness is
    a stiffness per unit thickness of section, and a pile is carried by dividing
    its own section stiffness by the spacing declared for it. That is exact for a
    wall and an idealization of a row of separate piles — the row's average
    stiffness is reproduced; the soil arching between piles at wide spacing, and
    the slip on each pile's surface, are not (``docs/piles/fem.md``,
    Applicability). Every number in the table beside this sentence is stated
    under that assumption, so it is stated before them.

    Only the finite element analysis assembles the pile: the limit equilibrium
    analysis takes a lateral force from it and never a stiffness, so its own
    section carries no such sentence.
    """
    if engine != "fem":
        return ""
    piles = slope_data.get("pile_lines") or []
    if not piles:
        return ""
    spacings = sorted({_num(p.get("S")) for p in piles} - {None})
    lbl = _unit_labels(slope_data) or {}
    unit = f" {lbl['length']}" if lbl.get("length") else ""
    if len(spacings) == 1 and spacings[0]:
        at = (f"The row is spaced at {spacings[0]:g}{unit} out of plane"
              if spacings[0] != 1 else
              "The spacing is 1, which is the continuous wall itself")
    elif spacings:
        at = (f"The rows are spaced at "
              f"{_join([f'{s:g}{unit}' for s in spacings])} out of plane")
    else:
        at = "No out-of-plane spacing is declared, so one is assumed"
    return (
        f"Each pile is carried as a beam that is continuous out of plane. "
        f"{at}, and its axial and bending stiffnesses are divided by that "
        f"spacing, so what the analysis solves is a wall of the row's average "
        f"stiffness per unit thickness of section. The idealization is exact for "
        f"a continuous wall — a sheet pile, diaphragm or secant pile wall — and "
        f"is an approximation for a row of separate piles, where the soil arches "
        f"onto the piles and, at wide spacing, moves between them: that "
        f"three-dimensional mechanism is not represented, and neither is slip "
        f"between a pile and the soil around it.")


def _member_sections(slope_data, opts, counter, engine):
    """The reinforcement and pile properties one engine reads, as sections.

    Reinforcement and piles are structure an analysis acts on, not a description
    of the section, and the two engines read different properties off the same
    line: the limit equilibrium analysis reads a capacity and a direction, the
    finite element analysis a stiffness. So each engine states the ones it reads,
    where that engine is documented, and a report of both prints two tables that
    share a geometry and nothing else — which is what they are.

    They are separate sections: a model with reinforcement and no piles gets one
    heading, not a heading for both with half of it empty.

    The switch is one per engine — ``lem_members``, ``fem_members`` — and not one
    for both. A single switch would sit under one engine in the dialog's tree and
    be forced off with that engine, taking the OTHER engine's tables with it: a
    report built without the limit equilibrium analysis would lose the properties
    the finite element analysis was run on, for a reason that has nothing to do
    with it.
    """
    key = f"{engine}_members"
    if not opts.get(key, DEFAULT_OPTIONS[key]):
        return []
    out = []
    # The numbers these tables take, for the results subsections that name their
    # members by the labels in them.
    numbered = opts.setdefault(f"_{engine}_member_tables", {})
    reinf = _reinforcement_table(slope_data, counter, engine)
    if reinf is not None:
        numbered["reinforcement"] = reinf.number
        where, links = cite("Table", reinf.number)
        out.append(Section("Reinforcement", [
            Prose(f"The geometry and properties for each of the reinforcement "
                  f"lines defined for this problem are listed in {where}, "
                  f"including its endpoints, {_REINFORCEMENT_PROSE[engine]}.",
                  links=links),
            reinf]))
    piles = _piles_table(slope_data, counter, engine)
    if piles is not None:
        numbered["pile"] = piles.number
        where, links = cite("Table", piles.number)
        blocks = [Prose(f"The geometry and properties for each of the piles "
                        f"defined for this problem are listed in {where}, "
                        f"including its head and tip, {_PILE_PROSE[engine]}.",
                        links=links),
                  piles]
        # How a row of piles is carried in a plane-strain section, which is the
        # assumption every number in the table is stated under.
        assumption = _pile_assumption(slope_data, engine)
        if assumption:
            blocks.insert(0, Prose(assumption))
        out.append(Section("Piles", blocks))
    return out


def _units_prose(slope_data):
    """What the report's numbers are in — including the unit weight of water,
    which is a constant of the units and not a description of any water the model
    carries: a dry section is still analyzed in a system that has one."""
    from .units import normalize_unit_system
    system = normalize_unit_system(slope_data.get("unit_system"))
    lbl = _unit_labels(slope_data) or {}
    gw = _num(slope_data.get("gamma_water"))
    water = ""
    if gw is not None:
        suffix = f" {lbl['unit_weight']}" if lbl.get("unit_weight") else ""
        # A constant of the unit system, not a description of any water the
        # model carries: a dry section is still analyzed in a system that has
        # one, and a sentence here about water loads would be a statement about
        # an analysis that has none.
        water = f" The unit weight of water is {gw:g}{suffix}."
    if system is None:
        return Prose(
            "The model declares no unit system. Every quantity is in the units "
            "the inputs were entered in, and results are consistent with those "
            "units throughout." + water)
    name = "SI" if system == "si" else "US customary"
    return Prose(
        f"All quantities are in {name} units: lengths in {lbl.get('length', '')}, "
        f"stresses and pressures in {lbl.get('stress', '')}, unit weights in "
        f"{lbl.get('unit_weight', '')}, and forces per unit thickness of section "
        f"in {lbl.get('force_per_len', '')}. Angles are in degrees. The analysis "
        f"is two-dimensional: every force is per unit thickness normal to the "
        f"section." + water)


#: The engine sections a report can carry, in the order :func:`build_report`
#: writes them: the option that switches each one on, the bundles it needs to
#: exist at all, the bookmark it carries, and what a sentence calls the analysis
#: it documents.
_ENGINE_SECTIONS = (
    ("seep", "seep", SEEPAGE_ANCHOR, "the seepage analysis"),
    ("lem", "lem", LEM_ANCHOR, "the limit equilibrium analysis"),
    ("fem", "fem", FEM_ANCHOR, "the finite element analysis"),
)


def _engine_sections(solutions, opts):
    """``[(key, anchor, name), ...]`` — the engine sections this report will
    carry, in the order it writes them.

    Read off the same two things each engine section is built from: the option
    that switches it on, and the bundles without which the builder returns
    nothing. The Project Definition stands above all of them and is written
    first, so a sentence there that names a section has no other way to know the
    section exists — and a citation of a section the report did not write is a
    reference the reader cannot follow.
    """
    have = {"seep": seepage_documented, "lem": lem_bundles, "fem": fem_bundles}
    return [(key, anchor, name)
            for key, engine, anchor, name in _ENGINE_SECTIONS
            if opts.get(key) and have[engine](solutions)]


def _engine_inputs_prose(slope_data, feats, solutions, opts):
    """Where the inputs one analysis reads off the shared model are stated, or
    None where nothing is stated anywhere else.

    The Project Definition carries the whole model in one figure, and a reader
    who has met it there looks for the strengths, the loads and the members in
    the same place. They are not there: the engines do not read the same things
    off the section, so each states what it reads under its own heading. This is
    the sentence that says so, naming the sections this report actually carries.

    It is written for the stability engines, which are the ones that read loads
    and members; a report of the flow solution alone states its conductivities
    and its boundary conditions in the only analysis section it has, and the
    sentence would be pointing a reader at the section already in front of them.

    One analysis is named directly. The enumerating form — "in that analysis's
    own section: Section 3 for the limit equilibrium analysis" — is a list of
    one, and reads as a list of one: there is no second entry for the reader to
    tell it apart from.
    """
    engines = _engine_sections(solutions, opts)
    if not any(key in ("lem", "fem") for key, _anchor, _name in engines):
        return None
    what = ["materials"]
    if feats["piezo"]:
        what.append("piezometric line" if len(feats["piezo"]) == 1
                    else "piezometric lines")
    if _drawn_loads(slope_data):
        what.append("loads")
    if slope_data.get("reinforcement_lines"):
        what.append("reinforcement")
    if slope_data.get("pile_lines"):
        what.append("piles")
    if len(engines) == 1:
        phrase, links = cite_section(engines[0][1])
        return Prose(f"The {_join(what)} the analysis reads off this model are "
                     f"stated in {phrase}.", links=links)
    wheres, links = [], []
    for _key, anchor, name in engines:
        phrase, section_links = cite_section(anchor)
        wheres.append(f"{phrase} for {name}")
        links += section_links
    return Prose(f"Each analysis states the {_join(what)} it reads off this "
                 f"model in its own section: {_join(wheres)}.", links=links)


def _drawn_water_surfaces(slope_data, feats):
    """The stages whose pool a stability model figure actually draws.

    :func:`~xslope.plot.plot_derived_water_lines` draws the water surface a
    stage's SEEPAGE HEAD BOUNDARIES state, and only where that surface stands
    above the ground somewhere. A stage whose water comes from a piezometric
    line is drawn as that line and named as one.
    """
    return [s for s in feats["surfaces"] if s in feats["heads"]]


def _drawn_loads(slope_data):
    """Whether a stability model figure draws any distributed load.

    Read off the same derivation the figure draws and the engines apply
    (:func:`xslope.water.with_water_loads`) rather than off the presence of a
    water surface: a surface that never stands above the ground produces no
    load, and a sentence naming loads over a figure with none is a claim about
    an analysis that has none.
    """
    from .water import has_derived_loads, with_water_loads
    if slope_data.get("dloads"):
        return True
    try:
        return has_derived_loads(with_water_loads(slope_data))
    except Exception:
        return False


def _model_figure_shows(slope_data, feats):
    """What a stability engine's model figure draws, as noun phrases, in the
    order the sentence naming them reads.

    One list for both engines: the limit equilibrium and finite element views
    are the same plot of the same section with the same water, loads and
    members on it (:func:`~xslope.plot.plot_inputs`), and the two sentences
    that name them differed only because each was written by hand. Every entry
    is conditional on the model carrying the feature, so a figure is never
    credited with a line it does not draw.

    The engine-specific overlays — the trial surfaces on one, the strength
    reduction zones on the other — are appended by the caller.
    """
    shows = []
    if feats["piezo"]:
        shows.append("the piezometric line" if len(feats["piezo"]) == 1
                     else "the piezometric lines")
    pools = _drawn_water_surfaces(slope_data, feats)
    if pools:
        shows.append("the water surface" if len(pools) == 1
                     else "the water surfaces")
    if _drawn_loads(slope_data):
        shows.append("the distributed loads")
    if slope_data.get("line_loads"):
        shows.append("the line loads")
    if slope_data.get("reinforcement_lines"):
        shows.append("the reinforcement lines")
    if slope_data.get("pile_lines"):
        shows.append("the piles")
    return shows


def _project_definition_section(slope_data, solutions, opts, counter, figure_dir,
                                progress=None):
    """The model itself: the section it is cut on, and the units it is stated in.

    Only what is true of the model whatever is run on it belongs here — the
    geometry and the units. Everything an engine READS is stated where that
    engine is documented, because the engines do not read the same things off it:
    a material's shear strength is a limit equilibrium and finite element input
    and its conductivity is a seepage input, so each engine gives its own
    materials table; the loads are applied by an analysis rather than owned by
    the section; the pore pressures a stability analysis reads are stated where
    that analysis is; and the reinforcement and the piles are read for a capacity
    and a direction by one engine and for a stiffness by the other, so each
    states the properties it reads (:func:`_member_sections`).

    The members and the loads are left out of the FIGURE for the same reason
    they are left out of the tables: each engine's own model figure draws the
    ones it applies. On a model whose only feature is its members or its loads,
    this figure and the engine's were the same picture a page apart. What is left
    is the section itself — its geometry, its material zones and the water
    standing on it.
    """
    sec = Section("Project Definition")
    feats = water_features(slope_data)

    # The figure is drawn first so the prose that introduces it can be written
    # from what was actually produced — a report never announces a figure that
    # the option switched off or the plot failed to render.
    figure = None
    # Point coordinates are a property of the figure, so the option is read only
    # where the figure is drawn: switching the labels off never switches the
    # figure off, and switching the figure off never consults the labels.
    coords = bool(opts.get("pd_coords", DEFAULT_OPTIONS["pd_coords"]))
    if opts["pd_figure"]:
        path = os.path.join(figure_dir, "model.png")

        def draw(fig):
            from .plot import plot_inputs
            plot_inputs(slope_data, fig=fig, mode="shared", show_title=False,
                        frame="content", style=opts.get("style"),
                        label_coordinates=coords)

        if progress:
            progress("the analysis model")
        if _render(draw, path, opts):
            # The coordinate labels are a property of the FIGURE, so the caption
            # is where they are named. In the sentence below they stood in a list
            # of the things the model carries — geometry, loads, members — and a
            # labeling is not one of them.
            figure = Figure(
                path,
                "Analysis model, with each geometry point labeled with its "
                "coordinates" if coords else "Analysis model",
                counter.next_figure(), source="shared model")

    geometry = ("material zone polygons"
                if slope_data.get("polygons") and not slope_data.get("profile_lines")
                else "profile lines")
    mats = referenced_materials(slope_data)
    text = (f"The problem cross section is defined by {len(mats)} material "
            f"{'zone' if len(mats) == 1 else 'zones'} described with {geometry}.")
    # Named, in the order the model lists them, so the reader meets the words the
    # legend and every properties table use before either appears.
    names = [str(m.get("name") or "").strip() for _i, m in mats]
    names = [n for n in names if n]
    if names:
        text += (f" The {'zone is' if len(names) == 1 else 'zones are'} named "
                 f"{_join(names)}.")
    # Set in bold where they are introduced: these are the words the legend of
    # every figure and the first column of the materials table use, and a reader
    # who meets them here should be able to find them again by their shape.
    bold = list(names)
    links = []
    if figure is not None:
        # The section and nothing else. The water lines, the loads, the
        # reinforcement and the piles are all read by a particular analysis —
        # a piezometric line sets pore pressure, a pool becomes a load, a bar
        # carries tension — so the figure leaves every one of them to the
        # engine that reads it (``mode="shared"`` in
        # :func:`~xslope.plot.plot_inputs`), and this sentence names only what
        # is drawn.
        where, links = cite("Figure", figure.number)
        # A report of several analyses says once that they all run on this one
        # section; a report of one has nothing to distinguish, and counting to
        # one is a fact the reader can already see.
        if len(_engine_sections(solutions, opts)) > 1:
            text += " Every analysis in this report is run on this cross section."
        # The maximum depth line is geometry, not an analysis input: the profile
        # lines are closed at it to make the material zones, so it is part of what
        # defines the section and belongs in this list where the model has one
        # (the owner's ruling). Named on exactly the models the figure draws
        # it on — a section given by polygons has no such line and no such
        # elevation (:func:`~xslope.plot.plot_base_geometry`).
        drawn = "the geometry and material zones"
        if slope_data.get("profile_lines") and \
                slope_data.get("max_depth") is not None:
            drawn = ("the geometry, the material zones and the maximum depth "
                     "line the zones are closed at")
        text += (f" The problem definition is displayed in {where}, including "
                 f"{drawn}.")
    sec.blocks.append(Prose(text, links=links, bold=bold))

    # The units statement leads: a reader meets the numbers knowing what they are
    # in, rather than finding out at the end of the section.
    if opts["pd_units"]:
        sec.blocks.append(_units_prose(slope_data))

    elsewhere = _engine_inputs_prose(slope_data, feats, solutions, opts)
    if elsewhere is not None:
        sec.blocks.append(elsewhere)

    if figure is not None:
        sec.blocks.append(figure)

    return sec


def _search_section(slope_data, bundle, opts, counter, figure_dir, method,
                    progress=None):
    """What the search did, and the surfaces it tried."""
    search = bundle.get("search")
    if not search:
        return None
    sub = Section("Search for the Critical Surface")
    fs_cache = search.get("fs_cache") or []
    path_pts = search.get("search_path") or []
    kind = search.get("kind", "circular")

    items = [("Surface family", "circular" if kind == "circular" else "non-circular"),
             ("Method", method_label(method))]
    # A circular search's factor-of-safety cache holds one entry per grid CENTER,
    # and each center is solved at many depths: the cache length is not the number
    # of trial surfaces and reporting it as such understated an 838-surface
    # search as 96. The true count is the one the search itself discloses — the unique
    # surfaces handed to the solver (:class:`~xslope.search.UnsolvedTrials`). The
    # non-circular search caches one entry per surface, so there the cache length
    # IS the count and there is no second number to give.
    trials = _num((search.get("unsolved") or {}).get("attempted"))
    if trials:
        items.append(("Trial surfaces evaluated", f"{int(trials):,}"))
        items.append(("Grid centers refined", f"{len(fs_cache):,}"))
    else:
        items.append(("Trial surfaces evaluated", f"{len(fs_cache):,}"))
    if path_pts:
        items.append(("Refinement stages", str(len(path_pts))))
    # A search made while finding the yield coefficient ran at a coefficient of
    # its own (xslope.seismic.yield_coefficient), and its factors of safety are
    # at that coefficient.
    k_search = _num(search.get("k_seismic"))
    if k_search is not None:
        items.append(("Seismic coefficient of this search", f"{k_search:.4f}"))
        from .seismic import model_at
        slope_data = model_at(slope_data, k_search)
    valid = [c for c in fs_cache if _num(c.get("FS")) is not None
             and _num(c.get("FS")) < 9000]
    if valid:
        items.append(("Factor of safety range",
                      f"{min(_num(c['FS']) for c in valid):.3f} to "
                      f"{max(_num(c['FS']) for c in valid):.3f}"))

    window = (slope_data.get("search_window") or {})
    stated = {k: v for k, v in window.items() if v is not None}
    if stated:
        items.append(("Search window",
                      ", ".join(f"{k} = {v:g}" if isinstance(v, (int, float))
                                else f"{k} = {v}" for k, v in sorted(stated.items()))))
    else:
        items.append(("Search window", "none declared; the search was unconstrained"))

    # The figure is drawn before the paragraph that introduces it, so the
    # sentence naming the surface can name the figure it is highlighted on.
    figure = None
    if opts["lem_search_figure"]:
        # Named for the method that searched, the way the solution and slice-key
        # figures are. Every searched method drew into one "search.png": the last
        # to render owned the file and both sections embedded it, so a report of
        # two searched methods showed one method's trial grid under both.
        fpath = os.path.join(figure_dir, f"search_{method or 'lem'}.png")

        def draw(fig):
            from .plot import (plot_circular_search_results,
                               plot_noncircular_search_results)
            if kind == "circular":
                plot_circular_search_results(
                    slope_data, fs_cache, search_path=path_pts,
                    circle_cache=search.get("circle_cache"), fig=fig,
                    show_title=False, style=opts.get("style"))
            else:
                plot_noncircular_search_results(
                    slope_data, fs_cache, search_path=path_pts, fig=fig,
                    show_title=False, style=opts.get("style"))

        if progress:
            progress("the trial surfaces the search evaluated")
        if _render(draw, fpath, opts):
            figure = Figure(
                fpath, "Trial surfaces evaluated by the search, with the critical "
                       "surface highlighted", counter.next_figure(),
                source=f"{method} search")

    where, links = cite("Figure", figure.number if figure is not None else 0)
    highlighted = f", highlighted in {where}," if where else ""
    text = (f"The critical surface was located by automated search, which "
            f"refines a grid of trial surfaces until the factor of safety stops "
            f"improving. The reported surface{highlighted} is the lowest the "
            f"search reached.")
    # What the figure draws, element by element. A plot of several thousand
    # overlaid trials is unreadable to anyone who has not been told which mark is
    # which, and the marks are not self-explanatory: a gray arc, a black dot and
    # a green arrow are three different things about the search.
    if figure is not None:
        if kind == "circular":
            # The tested arcs come from the search's circle cache, which a run
            # need not have kept; the centers come from the factor-of-safety
            # cache, which it always has.
            text += (" Every trial circle evaluated is drawn in gray, and its "
                     "center marked by a black dot"
                     if search.get("circle_cache") else
                     " The center of every trial circle evaluated is marked by "
                     "a black dot")
            text += (", so the dots map out the grid of centers the search "
                     "covered; the critical circle and its center are drawn in "
                     "red. The green arrows run from each refinement stage's "
                     "best center to the next, and shorten as the grid is "
                     "refined about the minimum.")
        else:
            text += (" Every trial surface evaluated is drawn in gray and the "
                     "critical one in red. The green arrows run from each "
                     "defining point's position at one refinement stage to its "
                     "position at the next, one arrow per point that moved, and "
                     "shorten as the surface settles.")
    sub.blocks.append(Prose(text, links=links))
    sub.blocks.append(KeyValues(items))
    if figure is not None:
        sub.blocks.append(figure)
    return sub


#: The documentation page the rapid drawdown section points a reader to, and the
#: part of it that states the negative-stress rule.
RAPID_DOC_PAGE = "lem/rapid.md"
RAPID_NEGATIVE_STRESS_ANCHOR = "#negative-stresses"


def _rapid_flags(results, slice_df, key):
    """One of the solver's per-slice stage records, as a list of bools, or None.

    :func:`xslope.advanced.rapid_drawdown` records, in slice order, which slices
    are low-permeability (``rapid_low_k``), which fell back to the lower envelope
    in stage 2 (``stage2_fallback``), and which took the drained strength in
    stage 3 (``stage3_drained``). A result from before those were recorded has
    none of them; the low-permeability set can still be read off the slice
    table's own d and ψ, and the other two are unknown.
    """
    flags = (results or {}).get(key)
    if flags is not None:
        return [bool(f) for f in flags]
    if (key == "rapid_low_k" and slice_df is not None
            and {"d", "psi"} <= set(slice_df.columns)):
        return [bool(d > 0 or p > 0)
                for d, p in zip(slice_df["d"], slice_df["psi"])]
    return None


def _slice_materials(slope_data, slice_df, keep=None):
    """``[(index, material), ...]`` for the base materials of the slices, once
    each and in materials order; ``keep`` is a per-slice mask that limits them.

    The surface is what decides which materials a stage reads: a material the
    surface never cuts takes no part in it. A bundle with no slice table falls
    back to every material the geometry uses.
    """
    materials = (slope_data or {}).get("materials") or []
    if slice_df is None or "mat" not in slice_df.columns:
        return referenced_materials(slope_data or {})
    wanted = set()
    for i, mat in enumerate(slice_df["mat"]):
        if keep is not None and not (i < len(keep) and keep[i]):
            continue
        n = _num(mat)
        if n is not None and 1 <= int(n) <= len(materials):
            wanted.add(int(n))
    return [(i, materials[i - 1]) for i in sorted(wanted)]


def _rapid_water(slope_data, slice_df, stage):
    """What one rapid drawdown stage's pore pressures were read from.

    Named the way the workbook and Studio name the source: a piezometric line by
    its sheet heading, a steady seepage solution by its boundary set, a transient
    one by the moment the field was read at. Stage 1 is the water before
    drawdown; stages 2 and 3 both read the water after it. Each material says
    where its own pore pressure comes from, so a model that mixes sources names
    each with the materials that use it.
    """
    from .water import STAGE2_TIME_KEY

    sd = slope_data or {}

    def source(u):
        if u == "piezo":
            if stage == 1:
                return "Piezometric Line 1"
            if len(sd.get("piezo_line2") or []) >= 2:
                return "Piezometric Line 2"
            return "none (the model has no Piezometric Line 2)"
        if u == "seep":
            key = "seep_u_time" if stage == 1 else STAGE2_TIME_KEY
            t = _num(sd.get(key))
            if t is not None:
                return (f"Transient seepage at "
                        f"{_time_phrase(sd, t, plural=True)}")
            if stage == 1:
                return "Seepage, boundary set 1"
            if sd.get("seep_u2") is not None:
                return "Seepage, boundary set 2"
            return "none (boundary set 2 has no seepage solution)"
        if u == "ru":
            return "pore pressure ratio r_u"
        return "none"

    groups = {}
    for _i, m in _slice_materials(sd, slice_df):
        u = str(m.get("u") or "none").strip().lower()
        groups.setdefault(source(u), []).append(str(m.get("name") or ""))
    if not groups:
        return ""
    if len(groups) == 1:
        text = next(iter(groups))
    else:
        text = "; ".join(f"{src} in {_join(names)}"
                         for src, names in groups.items())
    return text[:1].upper() + text[1:]


def _slice_share(n, total):
    """``"3 of the 14 low-permeability slices"``, read out for any count."""
    if total == 1:
        return ("the one low-permeability slice" if n
                else "no low-permeability slice")
    if n == total:
        return f"all {total} low-permeability slices"
    if n == 0:
        return f"none of the {total} low-permeability slices"
    return f"{n} of the {total} low-permeability slices"


def _rapid_section(results, counter, slope_data=None, slice_df=None,
                   surface="surface"):
    """The three-stage rapid drawdown detail, when the run was one.

    One row per stage — the water it stands under, the strengths it uses and
    its factor of safety — then the governing factor and the stage it comes
    from. Stage 3 runs only where some low-permeability slice is weaker drained
    than undrained, and its row says "not required" where it did not run: the
    solver repeats stage 2's factor under stage 3's name in that case, and
    printed as stage 3's it read as a stage that ran and happened to agree.

    ``surface`` names the surface analyzed — "critical circle", "specified
    surface" — for the sentence that says when it crosses no material with d
    and ψ, where every stage was a drained analysis.
    """
    if not results or "stage1_FS" not in results:
        return None
    sub = Section("Rapid Drawdown")
    s1, s2, s3 = (results[f"stage{n}_FS"] for n in (1, 2, 3))
    ran3 = bool(results.get("stage3_run", True))
    low_k = _rapid_flags(results, slice_df, "rapid_low_k")
    fallback = _rapid_flags(results, slice_df, "stage2_fallback")
    drained = _rapid_flags(results, slice_df, "stage3_drained")
    n_low = sum(low_k) if low_k is not None else None

    table_number = counter.next_table()
    where, links = cite("Table", table_number)
    url = docs_url(RAPID_DOC_PAGE)
    procedure = "three-stage procedure of Duncan, Wright, and Wong (1990)"
    links = [(procedure, url)] + links
    sub.blocks.append(Prose(
        f"The surface was analyzed for rapid drawdown by the {procedure}. "
        f"Stage 1 solves the section under the water before drawdown, with the "
        f"drained strength (c′, φ′) in every material, and gives the effective "
        f"normal and shear stress on each slice base at the end of "
        f"consolidation. Stage 2 solves it under the water after drawdown, with "
        f"an undrained strength τ_ff on each slice whose base is in a "
        f"low-permeability material (one with a nonzero d or ψ). That strength "
        f"is interpolated from the slice's stage 1 stresses between the "
        f"K_c = 1 envelope (d, ψ) and the K_c = K_f envelope (c′, φ′); "
        f"free-draining materials keep c′, φ′. Stage 3 is solved only when the "
        f"drained strength of some low-permeability slice, at its stage 2 "
        f"stresses, is lower than its undrained strength: those slices take the "
        f"drained strength and the factor of safety F is computed again. The "
        f"factor of safety reported is the lower of stages 2 and 3. {where} "
        f"gives the water, the strengths, and F for each stage.",
        links=links))

    # The strengths each stage uses, by material and by slice.
    if (slope_data and low_k is not None and slice_df is not None
            and "mat" in slice_df.columns):
        mats = _slice_materials(slope_data, slice_df, keep=low_k)
    else:
        # No slice table to read the surface's own materials off: every
        # low-permeability material the geometry uses.
        mats = [(i, m) for i, m in referenced_materials(slope_data or {})
                if (_num(m.get("d")) or 0) > 0 or (_num(m.get("psi")) or 0) > 0]
    names = [str(m.get("name") or "") for _i, m in mats]
    if n_low == 0:
        strengths2 = "c′, φ′ in all materials"
    else:
        undrained = "undrained (τ_ff from d, ψ and c′, φ′)"
        strengths2 = (f"{undrained} in {_join(names)}" if names else
                      f"{undrained} in the low-permeability materials")
        if low_k is None or n_low < len(low_k):
            strengths2 += "; c′, φ′ elsewhere"
    if n_low == 0:
        strengths3 = "no slice is in a material with d and ψ"
    elif drained is not None and n_low is not None:
        n_drained = sum(d for d, k in zip(drained, low_k) if k)
        strengths3 = f"the drained strength on {_slice_share(n_drained, n_low)}"
        if 0 < n_drained < len(low_k):
            strengths3 += "; stage 2 strengths elsewhere"
    else:
        strengths3 = ("the drained strength where it is lower than the "
                      "undrained strength; stage 2 strengths elsewhere")

    # Which of the two drawn-down stages the reported factor came from. Three
    # stage factors above one unattributed number left the reader to work out
    # which stage it was — and that is the engineering answer, since stage 2
    # governing means the undrained strengths control and stage 3 means the
    # drained ones do. Named only where the reported factor IS that stage's, to
    # the precision both are printed at; a number that matches neither is left
    # unattributed rather than assigned to the nearer stage.
    lower = 2 if (not ran3 or s2 <= s3) else 3
    attributed = f"{results['FS']:.3f}" == f"{results[f'stage{lower}_FS']:.3f}"

    # Three decimals, as every factor of safety in the report is printed —
    # unless stage 3 ran and the two drawn-down stages agree to three, where the
    # row that governs would print the same number as the one that does not.
    digits = 4 if ran3 and f"{s2:.3f}" == f"{s3:.3f}" else 3
    rows = [["1", _rapid_water(slope_data, slice_df, 1),
             "c′, φ′ in all materials", f"{s1:.{digits}f}"],
            ["2", _rapid_water(slope_data, slice_df, 2), strengths2,
             f"{s2:.{digits}f}"],
            ["3", _rapid_water(slope_data, slice_df, 3), strengths3,
             f"{s3:.{digits}f}" if ran3 else "not required"]]
    # The F column is numbers with one phrase among them, which the inferred
    # alignment would range left; it is a column of factors of safety, centered
    # as every such column in the report is.
    sub.blocks.append(Table(
        ["Stage", "Water", "Strengths", "F"], rows,
        "Factor of safety at each stage of the rapid drawdown analysis",
        table_number, bold_rows=[lower - 1] if attributed else [],
        align=["c", "l", "l", "c"]))

    governing = "Governing factor of safety"
    if attributed:
        governing += f" — stage {lower}"
    sub.blocks.append(KeyValues([(governing, f"{results['FS']:.3f}")]))

    # A surface through free-draining materials only: every stage was drained.
    if n_low == 0:
        from .advanced import NO_LOW_K_SENTENCE
        sub.blocks.append(Prose(NO_LOW_K_SENTENCE.format(surface=surface)))

    # The negative-stress rule, wherever it decided a stage 2 strength.
    if fallback is not None and low_k is not None:
        n_fallback = sum(f for f, k in zip(fallback, low_k) if k)
        if n_fallback:
            rule = "the lower of the two envelopes"
            sub.blocks.append(Prose(
                f"On {_slice_share(n_fallback, n_low)}, the minor principal "
                f"effective stress at the end of consolidation computes as zero "
                f"or negative on one of the two envelopes, which leaves the "
                f"interpolation for τ_ff undefined; stage 2 used {rule}, "
                f"K_c = 1 (d, ψ) or "
                f"K_c = K_f (c′, φ′), on "
                f"{'that slice' if n_fallback == 1 else 'those slices'}.",
                links=[(rule, url + RAPID_NEGATIVE_STRESS_ANCHOR)]))
    return sub


#: The documentation page the two-stage seismic section points a reader to.
SEISMIC2_DOC_PAGE = "seismic/two_stage.md"

#: The documentation page the yield coefficient section points a reader to.
KY_DOC_PAGE = "seismic/yield_coefficient.md"


#: The documentation page the Newmark section points a reader to.
NEWMARK_DOC_PAGE = "seismic/newmark.md"


def newmark_bundles(solutions):
    """The Newmark runs, as a list. A bundle is what
    :func:`xslope.seismic.newmark_displacement` returns, with ``ky_source``
    added: where the yield coefficient came from."""
    return engine_bundles(solutions, "newmark")


def _newmark_section(solutions, opts, counter, figure_dir, progress=None):
    """The permanent displacement of the last Newmark run: the record, its
    scaling, the yield coefficient, the displacement each way, and the three
    histories."""
    runs = newmark_bundles(solutions)
    if not runs:
        return None
    from .seismic import direction_phrase
    r = runs[-1]
    rec = r.get("record") or {}
    unit = r["D_unit"]
    gov = r["governing"]
    sec = Section("Newmark Displacement")
    term = "sliding-block method"
    url = docs_url(NEWMARK_DOC_PAGE)
    g_text = (f"g = {r['g']:g} m/s²" if r["units"] == "si"
              else f"g = {r['g']:g} ft/s²")
    sec.blocks.append(Prose(
        f"The permanent displacement of the sliding mass during the earthquake "
        f"was estimated by Newmark's (1965) {term}. The mass above the failure "
        f"surface is treated as a rigid block that slides downslope whenever the "
        f"ground acceleration exceeds the yield acceleration k_y·g and keeps "
        f"sliding until its velocity relative to the ground returns to zero "
        f"(Duncan, Wright, and Brandon 2014). The yield coefficient k_y is held "
        f"constant, so the method does not apply to a slope that loses "
        f"significant strength during shaking. The sign of a recorded "
        f"acceleration follows the recording instrument's axis and not the "
        f"slope, so the record was run twice, once with its positive and once "
        f"with its negative accelerations pushing the block downslope, and the "
        f"larger displacement governs. The record is taken as linear between "
        f"samples, with {g_text}.", links=[(term, url)]))
    step = (f"{rec['dt']:g} s" if rec.get("dt") else "uneven")
    scale = r.get("scale", 1.0)
    items = [("Record file", rec.get("name") or ""),
             ("Record", rec.get("description") or ""),
             ("Samples and time step", f"{rec.get('npts', 0):,}, {step}"),
             ("Duration", f"{rec.get('duration', 0.0):.2f} s"),
             ("Peak acceleration as recorded", f"{rec.get('pga', 0.0):.3f} g")]
    if abs(scale - 1.0) > 1e-12:
        items += [("Scale factor", f"{scale:.4g}"),
                  ("Peak acceleration as analyzed", f"{r['pga']:.3f} g")]
    items.append(("Yield coefficient k_y", f"{r['ky']:.4f}"
                  + (f" ({r['ky_source']})" if r.get("ky_source") else "")))
    for sign in (gov, -gov):
        info = r["directions"][sign]
        word = "positive" if sign > 0 else "negative"
        items.append((f"Displacement, {word} accelerations pushing downslope",
                      f"{info['D']:.2f} {unit} ({info['episodes']} slip episodes)"))
    sec.blocks.append(KeyValues(items))
    sec.blocks.append(Prose(
        f"The permanent displacement is D = {r['D']:.2f} {unit}, with "
        f"{direction_phrase(gov)}.", bold=[f"D = {r['D']:.2f} {unit}"]))
    path = os.path.join(figure_dir, "newmark.png")

    def draw(fig):
        from .plot import plot_newmark
        plot_newmark(r, fig=fig, show_title=False)

    if progress:
        progress("the Newmark histories")
    if _render(draw, path, opts, figsize=(7.5, 7.0)):
        number = counter.next_figure()
        where, links = cite("Figure", number)
        sec.blocks.append(Prose(
            f"{where} shows the ground acceleration with ±k_y, and the "
            f"block's velocity relative to the ground and its displacement "
            f"for each direction.", links=links))
        sec.blocks.append(Figure(path, "Newmark sliding-block histories",
                                 number, source="newmark"))
    return sec


def _ky_section(info, results, counter, noun="surface"):
    """How the yield coefficient was found, when the run found one.

    On a search, one row per search: the coefficient it was made at, the
    critical factor of safety it found there, and k_y on that surface. The first
    is the search with no seismic force, whose critical surface is the first of
    the candidate surfaces Duncan, Wright, and Brandon (2014) name; the lowest
    k_y is the second. On a specified surface, the coefficients the root search
    tried and the factor of safety at each.
    """
    if not info:
        return None
    from .seismic import CONFIRM_TOL, zero_k_phrase
    sub = Section("Yield Coefficient")
    k_y = info["k_y"]
    zero = zero_k_phrase(info)
    table_number = counter.next_table()
    where, links = cite("Table", table_number)
    url = docs_url(KY_DOC_PAGE)
    term = "seismic yield coefficient"
    links = [(term, url)] + links
    if info.get("search"):
        static = info.get("static") or {}
        sub.blocks.append(Prose(
            f"The {term} k_y is the seismic coefficient at which the factor of "
            f"safety is 1 (Duncan, Wright, and Brandon 2014). The critical {noun} "
            f"{zero} was found first and k_y was found on it. The "
            f"search was then repeated at that coefficient: a {noun} with a factor "
            f"of safety below 1 there has a lower k_y, which was found in turn, and "
            f"the searches stopped when none fell more than "
            f"{info.get('confirm_tol', CONFIRM_TOL):g} below 1. {where} lists each "
            f"search.", links=links))
        rows = [["1", "0 (no seismic force)", f"{static.get('FS', float('nan')):.3f}",
                 f"{static.get('k_y', float('nan')):.4f}"]]
        best = 0
        for i, r in enumerate(info.get("rounds") or []):
            rows.append([str(i + 2), f"{r['k']:.4f}", f"{r['FS']:.4f}",
                         "—" if r.get("k_y") is None else f"{r['k_y']:.4f}"])
            if r.get("k_y") is not None and abs(r["k_y"] - k_y) < 1e-12:
                best = i + 1
        sub.blocks.append(Table(
            ["Search", "Made at k", "Critical F", f"k_y on that {noun}"], rows,
            "The searches that located the minimum yield coefficient",
            table_number, bold_rows=[best]))
        items = [("Yield coefficient k_y", f"{k_y:.4f}"),
                 (f"F on that {noun} {zero}", f"{info['FS_k0']:.3f}"),
                 (f"k_y on the critical {noun} {zero}",
                  f"{static.get('k_y', float('nan')):.4f}")]
        sub.blocks.append(KeyValues(items))
        if not info.get("converged"):
            sub.blocks.append(Prose(
                f"The searches did not settle in {len(info.get('rounds') or [])} "
                f"rounds, so k_y is the lowest they found and may not be the "
                f"minimum."))
    else:
        sub.blocks.append(Prose(
            f"The {term} k_y is the seismic coefficient at which the factor of "
            f"safety is 1 (Duncan, Wright, and Brandon 2014). It was found on the "
            f"{noun} specified in the input by solving it at a sequence of "
            f"coefficients until the factor of safety reached 1. {where} lists "
            f"them.", links=links))
        trace = [(k, f) for k, f in (info.get("trace") or [])]
        rows = [[f"{k:.4f}", "no solution" if f is None else f"{f:.4f}"]
                for k, f in trace]
        sub.blocks.append(Table(
            ["k", "F"], rows,
            "Factor of safety at each seismic coefficient tried",
            table_number, bold_rows=[len(rows) - 1] if rows else []))
        sub.blocks.append(KeyValues([
            ("Yield coefficient k_y", f"{k_y:.4f}"),
            (f"F on the {noun} {zero}", f"{info['FS_k0']:.3f}")]))
    return sub


def _seismic2_section(results, counter, slope_data=None, slice_df=None,
                      surface="surface"):
    """The two-stage pseudostatic seismic detail, when the run was one.

    One row per stage — the seismic force it carries, the strengths it uses and
    its factor of safety — then the factor of safety reported, which is stage
    2's. ``surface`` names the surface analyzed, for the sentence that says when
    it crosses no material with d and ψ.
    """
    if not results or "seismic_stage1_FS" not in results:
        return None
    from .advanced import SEISMIC2_STRENGTHS
    sub = Section("Two-Stage Seismic Analysis")
    s1, s2 = results["seismic_stage1_FS"], results["seismic_stage2_FS"]
    strength = results.get("seismic_strength", "interpolated")
    factor = results.get("seismic_factor", 1.0)
    low_k = _rapid_flags(results, slice_df, "seismic_low_k")
    if low_k is None and slice_df is not None and {"d", "psi"} <= set(slice_df.columns):
        low_k = [bool(d > 0 or p > 0) for d, p in zip(slice_df["d"], slice_df["psi"])]
    fallback = _rapid_flags(results, slice_df, "seismic_fallback")
    n_low = sum(low_k) if low_k is not None else None
    k = _num((slope_data or {}).get("k_seismic"))
    k_txt = f"k = {abs(k):g}" if k is not None else "the model's seismic coefficient"

    table_number = counter.next_table()
    where, links = cite("Table", table_number)
    url = docs_url(SEISMIC2_DOC_PAGE)
    procedure = "two-stage procedure of Duncan, Wright, and Brandon (2014)"
    links = [(procedure, url)] + links
    if strength == "kc1":
        how = ("from the K_c = 1 envelope at its stage 1 stresses, "
               "τ_ff = d + σ′_fc tan ψ")
    else:
        how = ("interpolated from its stage 1 stresses between the K_c = 1 "
               "envelope (d, ψ) and the K_c = K_f envelope (c′, φ′), as in rapid "
               "drawdown")
    sub.blocks.append(Prose(
        f"The surface was analyzed for the earthquake by the {procedure}. Stage 1 "
        f"solves the section with no seismic force and the drained strength "
        f"(c′, φ′) in every material, and gives the effective normal and shear "
        f"stress on each slice base before the earthquake. Stage 2 gives each "
        f"slice whose base is in a material with a nonzero d or ψ an undrained "
        f"strength τ_ff, {how}"
        + (f", multiplied by the stage 2 strength factor, {factor:.2f}, the strength "
           f"reduction of a screening method" if factor != 1.0 else "")
        + (f"; cp and ratio materials keep their undrained strength, times the same "
           f"factor in stage 2" if factor != 1.0 and slice_df is not None and any(
               f in slice_df.columns and bool(slice_df[f].any())
               for f in ("cp_flag", "ratio_flag")) else "")
        + f"; free-draining materials keep c′, φ′. Stage 2 "
        f"adds the seismic force k_hW with {k_txt}, and its factor of safety is the "
        f"one reported. {where} gives the strengths and F for each stage.",
        links=links))

    if (slope_data and low_k is not None and slice_df is not None
            and "mat" in slice_df.columns):
        mats = _slice_materials(slope_data, slice_df, keep=low_k)
    else:
        mats = [(i, m) for i, m in referenced_materials(slope_data or {})
                if (_num(m.get("d")) or 0) > 0 or (_num(m.get("psi")) or 0) > 0]
    names = [str(m.get("name") or "") for _i, m in mats]
    if n_low == 0:
        strengths2 = "c′, φ′ in all materials"
    else:
        undrained = ("undrained (τ_ff from d, ψ" if strength == "kc1"
                     else "undrained (τ_ff from d, ψ and c′, φ′")
        undrained += f", × {factor:.2f})" if factor != 1.0 else ")"
        strengths2 = (f"{undrained} in {_join(names)}" if names else
                      f"{undrained} in the low-permeability materials")
        if low_k is None or n_low < len(low_k):
            strengths2 += "; c′, φ′ elsewhere"
    rows = [["1", "none", "c′, φ′ in all materials", f"{s1:.3f}"],
            ["2", k_txt, strengths2, f"{s2:.3f}"]]
    sub.blocks.append(Table(
        ["Stage", "Seismic force", "Strengths", "F"], rows,
        "Factor of safety at each stage of the two-stage seismic analysis",
        table_number, bold_rows=[1], align=["c", "l", "l", "c"]))
    sub.blocks.append(KeyValues([("Pseudostatic factor of safety — stage 2",
                                  f"{results['FS']:.3f}")]))

    if n_low == 0:
        sub.blocks.append(Prose(
            f"The {surface} crosses no material with d and ψ, so both stages used "
            f"drained strengths, and stage 2 is a single-stage pseudostatic "
            f"analysis."))

    if fallback is not None and low_k is not None:
        n_fallback = sum(f for f, kk in zip(fallback, low_k) if kk)
        if n_fallback:
            rule = "the lower of the two envelopes"
            sub.blocks.append(Prose(
                f"On {_slice_share(n_fallback, n_low)}, the minor principal "
                f"effective stress at the end of consolidation computes as zero "
                f"or negative on one of the two envelopes, which leaves the "
                f"interpolation for τ_ff undefined; stage 2 used {rule}, "
                f"K_c = 1 (d, ψ) or K_c = K_f (c′, φ′), on "
                f"{'that slice' if n_fallback == 1 else 'those slices'}.",
                links=[(rule, docs_url(RAPID_DOC_PAGE) + RAPID_NEGATIVE_STRESS_ANCHOR)]))
    return sub


def _surface_family(slice_df, slope_data):
    """``"circular"`` or ``"noncircular"`` for the surface a slice table describes.

    Read from the slice table's own circle center where there is one, because that
    is what the moment methods actually test; the model's declared family is the
    fallback for a bundle that carries no slices.
    """
    if slice_df is not None and len(slice_df) and "r" in slice_df.columns:
        import pandas as pd
        r = slice_df["r"].iloc[0]
        return "noncircular" if r is None or pd.isna(r) else "circular"
    return "circular" if (slope_data or {}).get("circular") else "noncircular"


def detail_bundle(slope_data, solutions, method):
    """``(bundle, note)`` — what the report documents in detail for one method.

    A method is documented from its OWN bundle — the run the analysis made, or
    the run the report made for it (:func:`run_requested_methods`) — and ``note``
    is empty. Never from another method's critical surface: a factor of safety
    worked out on a surface some other method found is not that method's answer
    (the owner's ruling, fem_piles review). A method with no bundle of its own
    never reaches here, :func:`featured_methods` having dropped it, and the empty
    bundle below is the belt-and-braces answer for a caller that asks anyway.
    """
    method = str(method or "").lower()
    for b in lem_bundles(solutions):
        if bundle_method(b) == method:
            return b, ""
    return None, (f"{method_label(method)} was not run in this analysis, so it "
                  f"is not reported.")


def _solution_parameters(res):
    """The method-specific numbers that go beside a factor of safety."""
    extra = []
    if _num(res.get("theta")) is not None:
        extra.append(f"θ = {_num(res['theta']):.2f} deg")
    if _num(res.get("fo")) is not None:
        extra.append(f"f₀ = {_num(res['fo']):.3f}")
    if _num(res.get("lambda")) is not None:
        extra.append(f"λ = {_num(res['lambda']):.3f}")
    return ", ".join(extra)


def _fs_table(slope_data, solutions, opts, counter):
    """The factor of safety each documented method reported, on its own surface.

    Only the methods this report documents, and only their own answers — every
    one of them from a run of that method's own, on the surface that run found
    (:func:`run_requested_methods`). The summary used to list every method xslope
    offers, filling in the ones that had not been run by solving them on the
    surface the featured method had found, which made a column of numbers that
    were not comparable in the way a column of numbers reads as: each method has
    its own critical surface, and a method solved on somebody else's is not
    reporting its factor of safety. Which methods a reader wants compared is a
    decision the reader makes, by choosing what the report documents.

    None for a report of a single method: two rows are a comparison, one row is
    the same number the method's own section states, and a table that restates it
    is a table that can disagree with it.

    Where the surface each row stands on came from is stated in the paragraph
    above the table, not in a column of it. Every row of a table like this is
    arrived at the same way — a report either searched or it did not — so the
    column repeated one sentence down every row and pushed the numbers a reader
    came for out to the margin.
    """
    methods = featured_methods(solutions, opts)
    if len(methods) < 2:
        return None

    solved = {}
    for b in lem_bundles(solutions):
        name = bundle_method(b)
        if name and name not in solved:
            solved[name] = b

    rows = []
    ky = False
    for name in methods:
        bundle = solved.get(name) or {}
        # Every row is a method that RAN — for this analysis or for this report,
        # which are the same run made at two moments. "did not converge" is
        # therefore what it says: the solver was given this method on this
        # surface and returned no factor of safety.
        res = bundle.get("results")
        res = res if isinstance(res, dict) else {}
        fs = _num(res.get("FS"))
        info = bundle.get("yield")
        if info:
            ky = True
            rows.append([method_label(name), f"{info['k_y']:.4f}",
                         _solution_parameters(res)])
            continue
        rows.append([method_label(name),
                     "did not converge" if fs is None else f"{fs:.3f}",
                     "" if fs is None else _solution_parameters(res)])

    if not rows:
        return None
    if ky:
        # A yield coefficient run has F = 1 on every row by construction; the
        # answer each method gives is its k_y.
        return Table(["Method", "Yield coefficient k_y", "Solution parameters at k_y"],
                     rows, "Computed yield coefficients", counter.next_table())
    return Table(["Method", "Factor of safety", "Solution parameters"],
                 rows, "Computed factors of safety", counter.next_table())


# ---------------------------------------------------------------------------
# The calculation
#
# The section prints the equation the SOLVER evaluates, with the converged
# numbers in it. Two things keep it from drifting into a textbook:
#
# 1. Every per-slice term is built here from the columns the solver wrote —
#    ``n_eff`` above all, which is the base normal at the converged factor of
#    safety — and the sums are formed from those arrays. Nothing is re-derived.
# 2. The quotient is evaluated and compared with the solver's own factor of
#    safety before anything is printed (:func:`_closes`). A model whose terms
#    this module does not carry fails that comparison and gets no calculation
#    rather than a wrong one. The comparison is made against the tolerance the
#    solver itself converged to, so a solution that came as close as it was
#    asked to is never refused.
#
# The equations themselves are the ones on the method's documentation page, in
# that page's own symbols, so the report and the derivation can be read side by
# side. Where the code and the page differ the code wins and the page is the bug.
# The three methods whose page publishes a march rather than a quotient are the
# exception, and their section says what its equation is instead of citing the
# page for it — see :data:`WHOLE_MASS_BALANCE_METHODS`.
# ---------------------------------------------------------------------------

#: The Word bookmark placed on the slice table, and linked to from the
#: calculations — the per-slice terms of every sum are columns of that table.
SLICE_TABLE_BOOKMARK = "xslope_slice_table"

# ---------------------------------------------------------------------------
# THE FORCE REGISTRY
#
# One table of the forces a slice can carry, and what each of them contributes
# to every equation this module prints. The equations are many — two moment
# sums, a horizontal balance, Spencer's two force sums, the base-normal equation
# — and each carries a different subset of the forces in a different notation, so
# the term set used to be five parallel hand-kept lists plus the arrays, the
# omission sentence, the passive gate and the nomenclature. A force added to some
# of them and not the rest is printed in one equation and denied in the next,
# which is a defect the reader can see and the code could not.
#
# Every force is one :class:`ForceTerm`, and every equation is assembled from the
# same entries. A contribution is either a :class:`Term` — the sign, how it is
# written, and the per-slice values it is formed from — or a
# :class:`NotApplicable` carrying the reason, which is a statement about the
# mechanics rather than a gap: Spencer's F_h and F_v exclude the base normal
# because equations (1) and (2) are defined that way, and the shear on the top of
# the slice is in those published equations and in no xslope model.
# ---------------------------------------------------------------------------

#: The equations the registry feeds, by the name every entry gives its
#: contribution to each. :class:`ForceTerm` gives none of them a default, so a
#: force added to the moment sums and forgotten in the horizontal balance is a
#: TypeError at import rather than a silent omission on the page.
CONSUMERS = ("moment_res", "moment_drv", "force_res", "force_drv",
             "spencer_h", "spencer_v", "march_x", "march_y", "normal",
             "oms_num", "bishop_num", "page_drv")


@dataclass(frozen=True)
class NotApplicable:
    """Why a force contributes nothing to one of the equations.

    Not a blank: a reason, in the mechanics of the equation it is absent from.

    ``published`` is the terms the equation carries AS PUBLISHED for a force the
    solver does not carry — the shear on the top of the slice, which is in
    Spencer's equations (1) and (2) and in no xslope model. A section that
    transcribes the published equation before reducing it to this model needs
    both: the term, so the transcription is complete, and the reason, so the
    reduction can state why it went. Empty for every absence that is a statement
    about the equation itself, where the published form carries no such term.
    """

    reason: str
    published: tuple = ()


@dataclass(frozen=True)
class Term:
    """One printed term of one equation.

    ``values`` is called with the calculation context (:class:`_Calc`) and
    returns the term's value on every slice — what decides whether the model
    exercises it, and what the sum is formed from.

    ``rank`` places the term inside its own equation where that is not the order
    of the registry. Each equation is printed in the order its own derivation
    writes it, and they do not agree: the moment sum opens with the weight, the
    horizontal balance carries the surface loads after the body forces, and the
    base-normal equation ends with the two terms that come off the base.

    ``always`` prints the term whether or not this model exercises it. Only the
    base-normal equation has such terms — it is a statement of vertical
    equilibrium rather than a sum over the forces this model applies, and the
    weight and the mobilized cohesion are in it however small they are.
    """

    sign: int
    symbol: str
    values: object
    rank: float = None
    always: bool = False


@dataclass(frozen=True)
class Symbol:
    """A symbol one force introduces into the equations, and what it means.

    ``group`` is where the nomenclature lists it: the angles, then the moment
    arms and the quantities that live in the equation alone, then the letters
    that rename a slice-table column, then the letters Spencer's page takes from
    UTEXAS. Within a group the order is the registry's — which is the order the
    equations carry the forces in — unless ``rank`` says otherwise, as it does
    for the UTEXAS letters: those are listed in the order Spencer's own symbol
    list introduces them.

    Symbols that are slice-table COLUMNS are not declared here. Their definitions
    come from the column registry (:mod:`xslope.columns`), which is what the
    table's legend is written from, so the equation and the table cannot describe
    the same quantity two different ways.

    A symbol in a group of :data:`SECTION_SYMBOL_GROUPS` is defined for one
    section rather than for the report: T is the shear on the top of the slice on
    Spencer's page and the tension-crack water force on every other, and a letter
    that means two things cannot go in one nomenclature.
    """

    name: str
    group: str
    meaning: str
    rank: float = None


#: The nomenclature's groups, in the order it prints them.
SYMBOL_GROUPS = ("angle", "arm", "letter", "spencer")

#: Groups that do NOT go into :data:`EQUATION_SYMBOLS`: a letter one derivation
#: gives a force the others give another, which the section that prints it hands
#: to :func:`equation_symbols` as an override.
SECTION_SYMBOL_GROUPS = ("spencer_only",)


@dataclass(frozen=True)
class ForceTerm:
    """One force a slice can carry, and its part in every printed equation.

    ``columns`` are the slice-table columns the force's magnitude arrives in:
    what makes it present in a model, what the omission sentence is decided by,
    and — for the passive entries — what the passive gate is built from.
    ``arrays`` are the named per-slice arrays its contributions read, as
    ``(name, column, degrees)``; ``degrees`` converts on the way in.

    ``feature`` is what the omission sentence calls the force. The empty string
    is a force every model has, which is never reported absent. Active and
    passive support share a feature name: a model reinforced entirely by passive
    capacity prints its P_p terms, and testing the tangent column alone denied
    the reinforcement in the equation directly above the sentence.

    ``passive`` marks capacity that mobilizes with the soil and so carries 1/F.
    """

    key: str
    columns: tuple
    arrays: tuple
    symbols: tuple
    feature: str
    passive: bool
    moment_res: object
    moment_drv: object
    force_res: object
    force_drv: object
    spencer_h: object
    spencer_v: object
    march_x: object
    march_y: object
    normal: object
    oms_num: object
    bishop_num: object
    page_drv: object


#: Excluded from Spencer's F_h and F_v by the definition of equations (1) and
#: (2): they are the forces on the slice OTHER than the base normal, the base
#: shear and the interslice forces, which is what makes Q solvable from them.
_NOT_IN_SPENCER_SUMS = NotApplicable(
    "equations (1) and (2) sum the forces on the slice other than the base "
    "normal, the base shear and the interslice forces")

#: A passive force divides by the factor of safety, so it stands on both sides
#: of every equation it enters. The moment methods can still show it — it makes
#: a resisting moment of its own — but no quotient and no force sum can.
_PASSIVE_CARRIES_F = NotApplicable(
    "passive capacity mobilizes with the soil and enters divided by F, which "
    "the compact form cannot show")

#: Horizontal forces have no vertical component to give the base-normal equation
#: or Spencer's F_v, and vertical forces none to give the horizontal balance.
_NO_VERTICAL_COMPONENT = NotApplicable("the force is horizontal")
_NO_HORIZONTAL_COMPONENT = NotApplicable("the force is vertical")

#: A force xslope's solver does not simulate, in an equation that publishes no
#: term for it either.
_NOT_SIMULATED = NotApplicable("xslope does not simulate it")

#: The cohesion on the base stands beside the group the base normal force is
#: formed from, not inside it: both pages write c·Δl outside the bracket whose
#: contents multiply tan φ.
_OUTSIDE_THE_NORMAL_GROUP = NotApplicable(
    "the cohesion on the base is written outside the group the normal force is "
    "formed from")

#: The base normal makes no moment about the center of a circular surface — it
#: points at that center — which is why neither page's factor-of-safety equation
#: carries a term for it.
_NORMAL_THROUGH_THE_CENTER = NotApplicable(
    "the base normal force points at the center of rotation and makes no "
    "moment about it")

#: Both pages write their factor-of-safety equation for active support. Passive
#: capacity mobilizes with the soil, so it carries 1/F and stands on both sides;
#: it reaches the report through the general moment arms below the quotient.
_ACTIVE_FORM = NotApplicable(
    "the equation is published for active support, and passive capacity "
    "mobilizes with the soil and enters divided by F")


def _wv(C):
    """The slice weight with the vertical seismic force through the same center
    of gravity: W(1 + k_v) = W + k_vW, per slice."""
    return C.A["W"] + C.A["kvW"]


def _unexercised(C):
    """A published term no model carries: zero on every slice, every time.

    The transcription of a published equation prints it; nothing sums it. Written
    as a per-slice array like every other contribution so that the registry's own
    check can evaluate it alongside them.
    """
    return C.A["W"] * 0.0

#: Every force of the general equations, in the order the equations carry them:
#: what comes off the base first, then the body forces, then the forces applied
#: to the slice, then the support that mobilizes with the soil.
FORCE_TERMS = (
    ForceTerm(
        key="strength",
        columns=("c", "phi", "dl", "n_eff"),
        arrays=(("dl", "dl", False), ("N", "n_eff", False)),
        symbols=(Symbol("a_S", "arm",
                        "moment arm of the base shear about the center of "
                        "rotation"),),
        feature="", passive=False,
        moment_res=(Term(+1, "(c·Δl + N'·tan φ)·a_S",
                         lambda C: (C.A["c"] * C.A["dl"]
                                    + C.A["N"] * C.A["tan_phi"])
                         * C.arms["a_S"]),),
        moment_drv=NotApplicable("the mobilized strength resists"),
        force_res=(Term(+1, "(c·Δl + N'·tan φ)·cos α",
                        lambda C: (C.A["c"] * C.A["dl"]
                                   + C.A["N"] * C.A["tan_phi"])
                        * C.A["cos_a"]),),
        force_drv=NotApplicable("the mobilized strength resists"),
        spencer_h=_NOT_IN_SPENCER_SUMS,
        spencer_v=_NOT_IN_SPENCER_SUMS,
        # The march writes the strength mobilized on the base, c_m = c/F and
        # tan φ_m = tan φ/F: the cohesion on the right of each equation and the
        # friction on the left, with the base normal it multiplies. Both are in
        # the equilibrium of every slice however small this model's cohesion is.
        march_x=(Term(-1, "c_m·Δl·cos α",
                      lambda C: C.A["c"] * C.A["dl"] * C.A["cos_a"],
                      rank=0, always=True),),
        march_y=(Term(-1, "c_m·Δl·sin α",
                      lambda C: C.A["c"] * C.A["dl"] * C.A["sin_a"],
                      rank=0, always=True),),
        # The mobilized cohesion is the term that puts F in the base-normal
        # equation and makes the solution iterative, and it is printed whether
        # or not this model's soils have any.
        normal=(Term(-1, "frac{c·Δl·sin α}{F}",
                     lambda C: C.A["c"] * C.A["dl"] * C.A["sin_a"],
                     rank=99, always=True),),
        oms_num=_OUTSIDE_THE_NORMAL_GROUP,
        bishop_num=_OUTSIDE_THE_NORMAL_GROUP,
        page_drv=NotApplicable("the mobilized strength resists"),
    ),
    ForceTerm(
        key="normal",
        columns=("n_eff", "u", "dl"),
        arrays=(("u", "u", False),),
        symbols=(Symbol("a_N", "arm",
                        "moment arm of the total base normal force about the "
                        "center of rotation"),),
        feature="", passive=False,
        moment_res=NotApplicable("the total base normal force drives"),
        moment_drv=(Term(-1, "(N' + u·Δl)·a_N",
                         lambda C: (C.A["N"] + C.A["u"] * C.A["dl"])
                         * C.arms["a_N"]),),
        force_res=NotApplicable("the total base normal force drives"),
        # The horizontal thrust of the total base normal, in the two parts the
        # force-equilibrium page's equation (12) writes it in. Janbu's page
        # writes the same thrust as ΣN sin α and states N = N' + u·Δl one line
        # below it, which is these two added. Written apart because they are two
        # forces: the effective normal is on every slice of every model, and the
        # water on the base is on none of a dry one — where the combined symbol
        # printed a pore-pressure term in an equation the section had just
        # finished saying carried no pore pressure.
        force_drv=(Term(+1, "N'·sin α",
                        lambda C: C.A["N"] * C.A["sin_a"]),
                   Term(+1, "u·Δl·sin α",
                        lambda C: C.A["u"] * C.A["dl"] * C.A["sin_a"]),),
        spencer_h=_NOT_IN_SPENCER_SUMS,
        spencer_v=_NOT_IN_SPENCER_SUMS,
        # The pore water on the base is known ahead of the march, so it is on
        # the right of each equation with the other knowns; the effective
        # normal, which is not, is on the left.
        march_x=(Term(+1, "u·Δl·sin α",
                      lambda C: C.A["u"] * C.A["dl"] * C.A["sin_a"],
                      rank=4, always=True),),
        march_y=(Term(-1, "u·Δl·cos α",
                      lambda C: C.A["u"] * C.A["dl"] * C.A["cos_a"],
                      rank=4, always=True),),
        # The water on the base is the one part of the total normal force that
        # is known ahead of the solution, so it is on the numerator's side.
        normal=(Term(-1, "u·Δl·cos α",
                     lambda C: C.A["u"] * C.A["dl"] * C.A["cos_a"], rank=98),),
        # Equation (4) subtracts the pore-water force at full value; equation
        # (10) resolves it vertically. Each is last in its own group.
        oms_num=(Term(-1, "u·Δl",
                      lambda C: C.A["u"] * C.A["dl"], rank=99, always=True),),
        bishop_num=(Term(-1, "u·Δl·cos α",
                         lambda C: C.A["u"] * C.A["dl"] * C.A["cos_a"],
                         rank=99, always=True),),
        page_drv=_NORMAL_THROUGH_THE_CENTER,
    ),
    ForceTerm(
        key="W",
        columns=("w",),
        # The vertical seismic force k_v·W acts through the same center of
        # gravity, so every equation carries the two together as W(1 + k_v),
        # as the documentation writes them: its column is read here, not
        # registered as a force of its own.
        arrays=(("W", "w", False), ("kvW", "kvw", False)),
        symbols=(Symbol("x_r", "arm",
                        "horizontal moment arm of the slice weight about the "
                        "center of rotation"),),
        feature="", passive=False,
        moment_res=NotApplicable("the weight drives"),
        # Equation (8a) opens with the weight, ahead of the base terms.
        moment_drv=(Term(+1, "W(1 + k_v)·x_r", lambda C: _wv(C) * C.arms["x_r"],
                         rank=-1),),
        force_res=_NO_HORIZONTAL_COMPONENT,
        force_drv=_NO_HORIZONTAL_COMPONENT,
        spencer_h=_NO_HORIZONTAL_COMPONENT,
        spencer_v=(Term(-1, "W(1 + k_v)", _wv),),
        march_x=_NO_HORIZONTAL_COMPONENT,
        march_y=(Term(+1, "W(1 + k_v)", _wv, rank=5),),
        normal=(Term(+1, "W(1 + k_v)", _wv, always=True),),
        # The weight opens all three: equation (4) resolves it perpendicular to
        # the base, equation (10) vertically, and the driving side takes its
        # moment as W·sin α with the radius factored out.
        oms_num=(Term(+1, "W(1 + k_v) cos α", lambda C: _wv(C) * C.A["cos_a"],
                      rank=-1, always=True),),
        bishop_num=(Term(+1, "W(1 + k_v)", _wv, rank=-1, always=True),),
        page_drv=(Term(+1, "W(1 + k_v)·sin α", lambda C: _wv(C) * C.A["sin_a"],
                       rank=-1, always=True),),
    ),
    ForceTerm(
        key="D",
        columns=("dload",),
        arrays=(("D", "dload", False), ("beta", "beta", True),
                ("d_x", "d_x", False), ("d_y", "d_y", False)),
        symbols=(Symbol("β", "angle",
                        "inclination of the distributed load from vertical "
                        "(perpendicular to the slope)"),
                 # The transcribed equations carry the surface load whether or
                 # not this model applies one, and a model that applies none has
                 # no column for the letter to be defined from.
                 Symbol("D", "letter",
                        "resultant of the distributed load acting on the top "
                        "of the slice, per unit thickness"),
                 Symbol("a_dx", "arm",
                        "horizontal moment arm of the distributed load"),
                 Symbol("a_dy", "arm",
                        "vertical moment arm of the distributed load")),
        feature="distributed load", passive=False,
        moment_res=NotApplicable(
            "a surface load is carried on the driving side, where its two "
            "components enter with their own signs"),
        moment_drv=(Term(+1, "D·cos β·a_dx",
                         lambda C: C.A["D"] * C.cos("beta") * C.arms["a_dx"]),
                    Term(-1, "D·sin β·a_dy",
                         lambda C: C.A["D"] * C.sin("beta") * C.arms["a_dy"])),
        force_res=NotApplicable(
            "a surface load is carried on the driving side, where the sign of "
            "its horizontal component decides which way it acts"),
        # The horizontal balance and Spencer's equation (1) both write the
        # surface loads after the body forces.
        force_drv=(Term(-1, "D·sin β",
                        lambda C: C.A["D"] * C.sin("beta"), rank=5.5),),
        spencer_h=(Term(+1, "P sin β",
                        lambda C: C.A["D"] * C.sin("beta"), rank=5.5),),
        spencer_v=(Term(-1, "P cos β", lambda C: C.A["D"] * C.cos("beta")),),
        march_x=(Term(-1, "D sin β",
                      lambda C: C.A["D"] * C.sin("beta"), rank=6),),
        march_y=(Term(+1, "D cos β",
                      lambda C: C.A["D"] * C.cos("beta"), rank=7),),
        normal=(Term(+1, "D cos β", lambda C: C.A["D"] * C.cos("beta")),),
        oms_num=(Term(+1, "D cos(α − β)",
                      lambda C: C.A["D"] * C.cos_from_base("beta"), rank=3),),
        bishop_num=(Term(+1, "D cos β",
                         lambda C: C.A["D"] * C.cos("beta"), rank=3),),
        # The driving side carries both components, each with its own arm, the
        # vertical one resisting.
        page_drv=(Term(+1, "D cos β·a_dx",
                       lambda C: C.A["D"] * C.cos("beta") * C.arms["a_dx"]),
                  Term(-1, "D sin β·a_dy",
                       lambda C: C.A["D"] * C.sin("beta") * C.arms["a_dy"])),
    ),
    ForceTerm(
        key="kW",
        columns=("kw",),
        arrays=(("kW", "kw", False), ("y_cg", "y_cg", False)),
        symbols=(Symbol("a_k", "arm",
                        "moment arm of the seismic force, taken at the slice "
                        "center of gravity"),
                 # Spencer's section transcribes the published equations before
                 # reducing them, so k_hW is printed on a model with no seismic
                 # load, where the column it would be read from is not.
                 Symbol("k_hW", "letter",
                        "horizontal seismic force on the slice, per unit "
                        "thickness — column k_hW of the slice table")),
        feature="seismic load", passive=False,
        moment_res=NotApplicable("the seismic force drives"),
        moment_drv=(Term(+1, "k_hW·a_k", lambda C: C.A["kW"] * C.arms["a_k"]),),
        force_res=NotApplicable("the seismic force drives"),
        force_drv=(Term(+1, "k_hW", lambda C: C.A["kW"]),),
        spencer_h=(Term(-1, "k_hW", lambda C: C.A["kW"]),),
        spencer_v=_NO_VERTICAL_COMPONENT,
        march_x=(Term(+1, "k_hW", lambda C: C.A["kW"], rank=7),),
        march_y=_NO_VERTICAL_COMPONENT,
        normal=_NO_VERTICAL_COMPONENT,
        oms_num=(Term(-1, "k_hW sin α", lambda C: C.A["kW"] * C.A["sin_a"],
                      rank=4),),
        bishop_num=_NO_VERTICAL_COMPONENT,
        page_drv=(Term(+1, "W·a_k", lambda C: C.A["kW"] * C.arms["a_k"]),),
    ),
    ForceTerm(
        key="T",
        columns=("t",),
        arrays=(("T", "t", False), ("y_t", "y_t", False)),
        symbols=(Symbol("a_t", "arm",
                        "moment arm of the tension-crack water force"),
                 Symbol("T", "letter",
                        "resultant force of the water in a tension crack — "
                        "column T_c of the slice table"),
                 # "written T below" while T stands two rows above it as the
                 # shear on the top of the slice is a nomenclature contradicting
                 # itself; the other derivations are named instead.
                 Symbol("V", "spencer",
                        "resultant force of the water in a tension crack — "
                        "column T_c of the slice table, which the other "
                        "methods' equations write T", rank=2)),
        feature="tension-crack water force", passive=False,
        moment_res=NotApplicable("the water in the crack drives"),
        moment_drv=(Term(+1, "T·a_t", lambda C: C.A["T"] * C.arms["a_t"]),),
        force_res=NotApplicable("the water in the crack drives"),
        force_drv=(Term(+1, "T", lambda C: C.A["T"]),),
        spencer_h=(Term(-1, "V", lambda C: C.A["T"]),),
        spencer_v=_NO_VERTICAL_COMPONENT,
        march_x=(Term(+1, "T", lambda C: C.A["T"], rank=8),),
        march_y=_NO_VERTICAL_COMPONENT,
        normal=_NO_VERTICAL_COMPONENT,
        oms_num=(Term(-1, "T sin α", lambda C: C.A["T"] * C.A["sin_a"],
                      rank=5),),
        bishop_num=_NO_VERTICAL_COMPONENT,
        # The crack force acts on one slice, so its moment carries no sum.
        page_drv=(Term(+1, "T·a_t", lambda C: C.A["T"] * C.arms["a_t"]),),
    ),
    ForceTerm(
        key="P",
        # Tangent reinforcement arrives in P and axial in the pa_ columns; the
        # equations write both with the one letter, at the angle ψ.
        columns=("p", "pa_cx", "pa_cy"),
        arrays=(("P", "p", False), ("pa_cx", "pa_cx", False),
                ("pa_cy", "pa_cy", False), ("pa_mx", "pa_mx", False),
                ("pa_my", "pa_my", False)),
        symbols=(Symbol("ψ", "angle",
                        "angle of the reinforcement force from horizontal"),
                 Symbol("a_rx", "arm",
                        "horizontal moment arm of the reinforcement force"),
                 Symbol("a_ry", "arm",
                        "vertical moment arm of the reinforcement force"),
                 # On an axially reinforced model the tangent column P is zero
                 # on every slice and is not printed, so the letter is defined
                 # here rather than left to the column registry.
                 Symbol("P", "letter",
                        "reinforcement force crossing the failure surface, at "
                        "the angle ψ from horizontal"),
                 Symbol("R", "spencer",
                        "reinforcement force on the slice base, at the angle ψ "
                        "from horizontal — column P of the slice table, and "
                        "written P below", rank=1)),
        feature="reinforcement crossing the failure surface", passive=False,
        moment_res=NotApplicable(
            "active reinforcement is carried on the driving side, where its "
            "negative sign makes it resist"),
        moment_drv=(Term(-1, "P·a_S", lambda C: C.A["P"] * C.arms["a_S"]),
                    Term(-1, "(P cos ψ·a_ry + P sin ψ·a_rx)",
                         lambda C: C.A["pa_cx"] * C.arms["Yo"] - C.A["pa_my"]
                         + C.A["pa_mx"] - C.arms["Xo"] * C.A["pa_cy"])),
        force_res=NotApplicable(
            "active reinforcement is carried on the driving side, where its "
            "negative sign makes it resist"),
        force_drv=(Term(-1, "P cos ψ",
                        lambda C: C.A["P"] * C.A["cos_a"] + C.A["pa_cx"]),),
        spencer_h=(Term(+1, "R cos ψ",
                        lambda C: C.A["P"] * C.A["cos_a"] + C.A["pa_cx"]),),
        spencer_v=(Term(+1, "R sin ψ",
                        lambda C: C.A["P"] * C.A["sin_a"] + C.A["pa_cy"]),),
        march_x=(Term(-1, "P cos ψ",
                      lambda C: C.A["P"] * C.A["cos_a"] + C.A["pa_cx"],
                      rank=1),),
        march_y=(Term(-1, "P sin ψ",
                      lambda C: C.A["P"] * C.A["sin_a"] + C.pa_cy_v(),
                      rank=1),),
        normal=(Term(-1, "P sin ψ",
                     lambda C: C.A["P"] * C.A["sin_a"] + C.pa_cy_v()),),
        # Resolved perpendicular to the base the reinforcement contributes
        # sin α·(P cos ψ) − cos α·(P sin ψ), which vanishes term for term where
        # the force is tangent to the base (ψ = α) and is carried by the axial
        # components otherwise.
        oms_num=(Term(+1, "P sin(α − ψ)",
                      lambda C: C.A["sin_a"] * C.A["pa_cx"]
                      - C.A["cos_a"] * C.pa_cy_v(), rank=7),),
        bishop_num=(Term(-1, "P sin ψ",
                         lambda C: C.A["P"] * C.A["sin_a"] + C.pa_cy_v(),
                         rank=6),),
        page_drv=(Term(-1, "(P cos ψ·a_ry + P sin ψ·a_rx)",
                       lambda C: C.A["pa_cx"] * C.arms["Yo"] - C.A["pa_my"]
                       + C.A["pa_mx"] - C.arms["Xo"] * C.A["pa_cy"]
                       + C.A["P"] * C.arms["a_S"]),),
    ),
    ForceTerm(
        key="H",
        columns=("h_pile",),
        arrays=(("H", "h_pile", False), ("theta_p", "theta_p", False),
                ("x_pile", "x_pile", False), ("y_pile", "y_pile", False)),
        symbols=(Symbol("θ_p", "angle",
                        "angle of the pile force from horizontal "
                        "(positive counterclockwise, upward)"),
                 Symbol("a_ex", "arm",
                        "horizontal moment arm of the pile force"),
                 Symbol("a_ey", "arm",
                        "vertical moment arm of the pile force"),
                 Symbol("H", "spencer",
                        "pile or pier force on the slice at the failure "
                        "surface — column H_p of the slice table", rank=3)),
        feature="pile force", passive=False,
        moment_res=NotApplicable(
            "an active pile force is carried on the driving side, where its "
            "negative sign makes it resist"),
        # The column carries the passive share too, and that share is on the
        # resisting side under its own entry.
        moment_drv=(Term(-1, "(H cos θ_p·a_ey + H sin θ_p·a_ex)",
                         lambda C: (C.A["H"] - C.A["H_p"]) * C.cos("theta_p")
                         * C.arms["a_ey"]
                         + (C.A["H"] - C.A["H_p"]) * C.sin("theta_p")
                         * C.arms["a_ex"]),),
        force_res=NotApplicable(
            "an active pile force is carried on the driving side, where its "
            "negative sign makes it resist"),
        force_drv=(Term(-1, "H cos θ_p",
                        lambda C: C.A["H"] * C.cos("theta_p")),),
        spencer_h=(Term(+1, "H cos θ_p",
                        lambda C: C.A["H"] * C.cos("theta_p")),),
        spencer_v=(Term(+1, "H sin θ_p",
                        lambda C: C.A["H"] * C.sin("theta_p")),),
        march_x=(Term(-1, "H cos θ_p",
                      lambda C: C.A["H"] * C.cos("theta_p"), rank=2),),
        march_y=(Term(-1, "H sin θ_p",
                      lambda C: C.A["H"] * C.sin("theta_p"), rank=2),),
        normal=(Term(-1, "H sin θ_p",
                     lambda C: C.A["H"] * C.sin("theta_p")),),
        oms_num=(Term(+1, "H sin(α − θ_p)",
                      lambda C: C.A["H"] * C.sin_from_base("theta_p"),
                      rank=6),),
        bishop_num=(Term(-1, "H sin θ_p",
                         lambda C: C.A["H"] * C.sin("theta_p"), rank=7),),
        # The published equation is the active one, and the column carries the
        # passive share too, so that share is taken back out.
        page_drv=(Term(-1, "(H cos θ_p·a_ey + H sin θ_p·a_ex)",
                       lambda C: (C.A["H"] - C.A["H_p"]) * C.cos("theta_p")
                       * C.arms["a_ey"]
                       + (C.A["H"] - C.A["H_p"]) * C.sin("theta_p")
                       * C.arms["a_ex"]),),
    ),
    ForceTerm(
        key="L",
        columns=("lload",),
        arrays=(("L", "lload", False), ("ll_b", "ll_beta", True),
                ("ll_x", "ll_x", False), ("ll_y", "ll_y", False)),
        symbols=(Symbol("δ", "angle",
                        "angle of the line load from horizontal "
                        "(−90° is straight down)"),
                 Symbol("a_fx", "arm",
                        "horizontal moment arm of the line load"),
                 Symbol("a_fy", "arm", "vertical moment arm of the line load"),
                 Symbol("L", "arm",
                        "line load applied on top of the slice, per unit "
                        "thickness")),
        feature="line load", passive=False,
        moment_res=NotApplicable(
            "a surface load is carried on the driving side, where its two "
            "components enter with their own signs"),
        moment_drv=(Term(+1, "L·a_fx",
                         lambda C: C.A["L"] * C.cos("ll_b") * C.arms["a_fx"]),
                    Term(-1, "L·a_fy",
                         lambda C: C.A["L"] * C.sin("ll_b") * C.arms["a_fy"])),
        force_res=NotApplicable(
            "a surface load is carried on the driving side, where the sign of "
            "its horizontal component decides which way it acts"),
        force_drv=(Term(-1, "L cos δ", lambda C: C.l_cos_delta()),),
        spencer_h=(Term(+1, "L cos δ", lambda C: C.l_cos_delta()),),
        spencer_v=(Term(+1, "L sin δ", lambda C: C.l_sin_delta()),),
        march_x=(Term(-1, "L cos δ", lambda C: C.l_cos_delta(), rank=3),),
        march_y=(Term(-1, "L sin δ", lambda C: C.l_sin_delta(), rank=3),),
        normal=(Term(-1, "L sin δ", lambda C: C.l_sin_delta()),),
        oms_num=(Term(+1, "L sin(α − δ)",
                      lambda C: C.A["sin_a"] * C.l_cos_delta()
                      - C.A["cos_a"] * C.l_sin_delta(), rank=8),),
        bishop_num=(Term(-1, "L sin δ", lambda C: C.l_sin_delta(), rank=8),),
        # The page carries both components of the line load's moment on the
        # driving side, at the arms above; the mirror a right-facing slope is
        # solved as is already in ll_β and in a_fx (solve.py, ll_x_arm). Written
        # from the stored angle without the mapping above, the vertical
        # component's moment came out with its sign reversed, and a model with a
        # line load got two different denominators from the page's sums and the
        # solver's arms.
        page_drv=(Term(-1, "(L cos δ·a_fy + L sin δ·a_fx)",
                       lambda C: C.l_cos_delta() * C.arms["a_fy"]
                       + C.l_sin_delta() * C.arms["a_fx"]),),
    ),
    ForceTerm(
        # In the published equations (1) and (2) and in no xslope model: the
        # solver does not simulate a shear force on the top of the slice, and a
        # force no model can carry is not an omission the report can report.
        key="T_top",
        columns=(), arrays=(),
        # Spencer's page writes the tension-crack water force V and the shear on
        # the top of the slice T; every other page writes that same crack force
        # T. So this letter is defined for Spencer's section alone.
        symbols=(Symbol("T", "spencer_only",
                        "shear force on the top of the slice"),),
        feature="", passive=False,
        moment_res=NotApplicable("xslope does not simulate it"),
        moment_drv=NotApplicable("xslope does not simulate it"),
        force_res=NotApplicable("xslope does not simulate it"),
        force_drv=NotApplicable("xslope does not simulate it"),
        # In the published equations and in no model: the terms are transcribed,
        # and the reduction below them says they are not simulated. The ranks put
        # each one where its own equation writes it — after the distributed load
        # in (1), and after it again in (2), where that load is ranked earlier.
        spencer_h=NotApplicable(
            "the shear on the top of the slice is in equation (1) as published "
            "and is not simulated",
            published=(Term(+1, "T cos β", _unexercised, rank=5.75),)),
        spencer_v=NotApplicable(
            "the shear on the top of the slice is in equation (2) as published "
            "and is not simulated",
            published=(Term(+1, "T sin β", _unexercised, rank=3.5),)),
        march_x=_NOT_SIMULATED,
        march_y=_NOT_SIMULATED,
        normal=_NOT_SIMULATED,
        oms_num=_NOT_SIMULATED,
        bishop_num=_NOT_SIMULATED,
        page_drv=_NOT_SIMULATED,
    ),
    ForceTerm(
        key="P_p",
        columns=("p_pt", "pp_cx", "pp_cy", "pp_mx", "pp_my"),
        arrays=(("P_pt", "p_pt", False), ("pp_cx", "pp_cx", False),
                ("pp_cy", "pp_cy", False), ("pp_mx", "pp_mx", False),
                ("pp_my", "pp_my", False)),
        symbols=(Symbol("P_p", "letter",
                        "passive reinforcement force, which mobilizes with the "
                        "soil and so carries 1/F"),),
        feature="reinforcement crossing the failure surface", passive=True,
        moment_res=(Term(+1, "P_p·a_S",
                         lambda C: C.A["P_pt"] * C.arms["a_S"]),
                    Term(+1, "(P_p cos ψ·a_ry + P_p sin ψ·a_rx)",
                         lambda C: C.A["pp_cx"] * C.arms["Yo"] - C.A["pp_my"]
                         + C.A["pp_mx"] - C.arms["Xo"] * C.A["pp_cy"])),
        moment_drv=NotApplicable("passive capacity resists"),
        force_res=_PASSIVE_CARRIES_F,
        force_drv=_PASSIVE_CARRIES_F,
        spencer_h=_PASSIVE_CARRIES_F,
        spencer_v=_PASSIVE_CARRIES_F,
        march_x=_PASSIVE_CARRIES_F,
        march_y=_PASSIVE_CARRIES_F,
        normal=_PASSIVE_CARRIES_F,
        oms_num=_ACTIVE_FORM,
        bishop_num=_ACTIVE_FORM,
        page_drv=_ACTIVE_FORM,
    ),
    ForceTerm(
        key="H_p",
        columns=("h_pile_pas",),
        arrays=(("H_p", "h_pile_pas", False),),
        symbols=(Symbol("H_p", "letter",
                        "passive pile force, which mobilizes with the soil and "
                        "so carries 1/F"),),
        feature="pile force", passive=True,
        moment_res=(Term(+1, "(H_p cos θ_p·a_ey + H_p sin θ_p·a_ex)",
                         lambda C: C.A["H_p"] * C.cos("theta_p")
                         * C.arms["a_ey"]
                         + C.A["H_p"] * C.sin("theta_p") * C.arms["a_ex"]),),
        moment_drv=NotApplicable("passive capacity resists"),
        force_res=_PASSIVE_CARRIES_F,
        force_drv=_PASSIVE_CARRIES_F,
        spencer_h=_PASSIVE_CARRIES_F,
        spencer_v=_PASSIVE_CARRIES_F,
        march_x=_PASSIVE_CARRIES_F,
        march_y=_PASSIVE_CARRIES_F,
        normal=_PASSIVE_CARRIES_F,
        oms_num=_ACTIVE_FORM,
        bishop_num=_ACTIVE_FORM,
        page_drv=_ACTIVE_FORM,
    ),
)


def _group_symbols(group):
    """The registry's symbols of one nomenclature group, in printed order."""
    rows = [(index if s.rank is None else s.rank, place, s)
            for index, term in enumerate(FORCE_TERMS)
            for place, s in enumerate(term.symbols) if s.group == group]
    return {s.name: s.meaning
            for _rank, _place, s in sorted(rows, key=lambda r: (r[0], r[1]))}


#: What every symbol in a printed equation means, in the words the derivation
#: pages use. The calculations section prints the ones its own equation carries,
#: and nothing else, so a reader never has to guess what a letter stands for and
#: never has to read past ten definitions to find the one they wanted.
#:
#: The forces' own symbols — their angles, their moment arms, and the letters
#: that rename a column — come from :data:`FORCE_TERMS`, so a force arrives
#: defined. What is written out here is what belongs to no one force: the factor
#: of safety, the geometry of the base, the interslice inclination, and the
#: quantities the iterations are judged by.
EQUATION_SYMBOLS = {
    "F": "factor of safety",
    # The named sums the two moment methods' own equation is printed in. Each is
    # defined on a line of its own under that equation; what is written here is
    # what each one is.
    "N_S": "the strength mobilized on the slice bases, summed over the slices — "
           "the numerator of the factor of safety",
    "N_v": "the vertical forces on the slice other than the base reaction and "
           "the mobilized cohesion, which the base normal force is formed from",
    "D_W": "driving term of the slice weights",
    "D_D": "driving term of the distributed load, both components",
    "D_k": "driving term of the seismic force",
    "D_T": "driving term of the water in the tension crack",
    "D_P": "resisting term of the reinforcement crossing the failure surface",
    "D_H": "resisting term of the pile force",
    "D_L": "term of the line load, whose sign follows its own inclination",
    "N_P": "resisting term of the passive reinforcement, which mobilizes with "
           "the soil and so stands on the mobilized side",
    "N_H": "resisting term of the passive pile capacity, which mobilizes with "
           "the soil and so stands on the mobilized side",
    "k": "seismic coefficient, the fraction of the slice weight applied "
         "horizontally",
    "k_h": "horizontal seismic coefficient, the fraction of the slice weight "
           "applied horizontally",
    "k_v": "vertical seismic coefficient, the fraction of the slice weight "
           "applied vertically, positive downward",
    "α": "inclination of the slice base from horizontal",
    **_group_symbols("angle"),
    "θ": "inclination of the interslice forces from horizontal",
    "θ_i": "inclination of the interslice resultant on the left side of the "
           "slice",
    "θ_{i+1}": "inclination of the interslice resultant on the right side of "
               "the slice",
    "θ_j": "inclination of the interslice forces at slice boundary j, which the "
           "method's assumption fixes from f and λ",
    "λ": "scaling factor on the interslice force function f(x)",
    "f(x)": "the interslice force function; tan θ = λ·f(x)",
    "f(x_j)": "the interslice force function at slice boundary j",
    "x_j": "horizontal coordinate of slice boundary j",
    "x_L": "horizontal coordinate of the left end of the failure surface",
    "x_R": "horizontal coordinate of the right end of the failure surface",
    "c_m": "cohesion mobilized on the slice base, c/F",
    "φ_m": "friction mobilized on the slice base, tan φ_m = tan φ/F",
    "Z_i": "interslice resultant on the left side of the slice, carried in from "
           "the slice before it",
    "Z_{i+1}": "interslice resultant on the right side of the slice, which the "
               "slice-by-slice sweep solves for and carries into the next slice",
    "m_α": "the base-normal denominator, which carries the factor of safety and "
           "is what makes the solution iterative",
    "f_o": "Janbu's empirical correction factor for the neglected interslice shear",
    "F_corr": "factor of safety after Janbu's correction",
    **_group_symbols("arm"),
    **_group_symbols("letter"),
    **_group_symbols("spencer"),
    "Q": "resultant of the interslice forces on the slice, at the inclination θ "
         "— column Q_s of the slice table",
    "y_Q": "elevation at which the interslice resultant Q acts",
    "x_b": "horizontal coordinate of the slice base mid-point",
    "R_1": "force imbalance of the whole sliding mass at a trial (F, θ) — zero "
           "at the solution",
    "R_2": "moment imbalance of the whole sliding mass at a trial (F, θ) — zero "
           "at the solution",
    "Z_n": "interslice force left over at the far end of the sweep — zero at the "
           "solution",
    "M_O": "moment about the coordinate origin O of one force acting on the "
           "sliding mass; the sum over every force is the moment of the mass "
           "itself, and is zero at the solution",
    "F_x": "horizontal component of a force acting on the sliding mass",
    "F_y": "vertical component of a force acting on the sliding mass",
    "x_F": "horizontal coordinate of the point that force acts at",
    "y_F": "elevation of the point that force acts at",
}


def equation_symbols(notation, slice_df=None, unit_labels=None, overrides=None):
    """``[(symbol, meaning), ...]`` for the symbols a printed equation uses.

    The equation is scanned for every symbol the report can define, and only
    those are returned, in the order they are defined here — a nomenclature that
    listed every symbol xslope knows would be a glossary, and the reader is
    holding one equation.

    A symbol that is a column of the slice table is defined from the column
    registry and marked as such, so a reader who wants the number goes to the
    table rather than looking for it in the prose.

    ``overrides`` is a ``{symbol: meaning}`` mapping that wins over both, for a
    section whose equations are published in a notation of their own. Spencer's
    page follows UTEXAS, in which P is the distributed-load resultant and R the
    reinforcement force — the two letters every other derivation here writes D
    and P — and a row that says so is the only way the printed equations and the
    slice table can be read side by side.
    """
    from .columns import header, selected_columns

    text = str(notation or "")
    out = []
    seen = set()

    by_label = {}
    for c in (selected_columns(slice_df) if slice_df is not None else ()):
        by_label.setdefault(c.label, c)
    present = _present_symbols(
        text, list(overrides or ()) + list(by_label) + list(EQUATION_SYMBOLS))

    for symbol, meaning in (overrides or {}).items():
        if symbol in present and symbol not in seen:
            seen.add(symbol)
            out.append((symbol, meaning))

    # The slice table's own columns first: those are the ones a reader can look
    # up a value for. Only the columns the table PRINTS — one dropped for being
    # zero on every slice is not where anybody will find a number, and pointing
    # at it sends the reader looking for a column that is not there.
    for label, c in by_label.items():
        if label in present and label not in seen:
            seen.add(label)
            out.append((header(c, unit_labels), c.description.rstrip(".")))

    for symbol, meaning in EQUATION_SYMBOLS.items():
        if symbol in present and symbol not in seen:
            seen.add(symbol)
            out.append((symbol, meaning))
    return out


def _present_symbols(text, candidates):
    """Which of ``candidates`` an equation really uses — longest match wins.

    A plain substring test reads the residual R_1 as the reinforcement force R,
    and defines, under an equation about equilibrium, a force that equation never
    mentions. Each symbol claims its characters longest first, and a shorter one
    is present only where a longer has left something for it: R_1 takes both of
    its characters, so R is present only if it stands somewhere on its own.
    """
    masked = text
    present = set()
    for symbol in sorted(set(candidates), key=len, reverse=True):
        if symbol and symbol in masked:
            present.add(symbol)
            masked = masked.replace(symbol, "\x00" * len(symbol))
    return present

#: How closely the printed quotient must reproduce the solver's factor of safety
#: before the calculation is shown at all. This is the arithmetic identity, in
#: exact floats — not the printed-precision reproduction, which is looser and is
#: what the checks assert. A relative 1e-6 catches a missing term, which moves a
#: factor of safety in the third digit or worse.
#:
#: It is one of the two statements :func:`_closes` will take; the other is the
#: solver's own tolerance, because a report that demands more than the solver
#: was asked to deliver refuses converged solutions.
CALC_TOLERANCE = 1e-6

#: How much looser than the solver the report's own check is.
#:
#: Bishop's and Janbu's iterations stop when the STEP in F falls below their
#: tolerance, and the force-equilibrium march and Morgenstern-Price when the
#: root-finder's step does. A step of that size does not put the answer that
#: close to the exact root: the remaining distance is the step over the rate the
#: iteration contracts at, which on a slowly contracting surface is tens of times
#: larger. Bishop's solution on the deep-seated vp061a sits 15 tolerances from
#: its own fixed point, and its quotient was refused for it.
#:
#: A hundred covers that, and still refuses an error a tenth the size of the
#: smallest a missing term can make.
CALC_SAFETY_FACTOR = 100

#: Which solver's convergence a method's printed numbers come out of. Corps of
#: Engineers and Lowe & Karafiath are two conventions for the interslice
#: inclination, and both are marched by ``force_equilibrium``.
SOLVER_FUNCTIONS = {"corps": "force_equilibrium", "lowe": "force_equilibrium"}


def _solver_tolerance(method):
    """The tolerance the solver behind ``method`` converges to, read off its own
    signature.

    Read rather than restated, so the two cannot drift: if a solver is retuned,
    the gate that judges its answers moves with it.

    Zero for the Ordinary Method of Slices, which is closed form and does not
    iterate at all; its arithmetic identity is exact to the last bit.
    """
    import inspect

    from . import solve

    fn = getattr(solve, SOLVER_FUNCTIONS.get(method, method), None)
    if fn is None:
        return 0.0
    tol = inspect.signature(fn).parameters.get("tol")
    if tol is None or tol.default is inspect.Parameter.empty:
        return 0.0
    return float(tol.default)


def _closes(residual, scale, method):
    """Is a residual small enough for the calculation to be printed?

    Two statements, and either one will do.

    The first is relative: the residual is nothing against the magnitudes it
    cancels within. That is what catches a term this module does not carry.

    The second is absolute and is the solver's own. Spencer's Newton pair stops
    when both imbalances fall below 1e-4 in force and moment units; the iterative
    quotient methods stop at a step in F below 1e-6. A solution that converged
    exactly as far as it was asked to has to be printable, and a relative 1e-6
    was refusing several: Spencer's on gs2_46 and vp037, Janbu's on vp040, and
    Bishop's and Janbu's on vp061a.

    The absolute statement is also what a collapsed scale needs. On a surface
    where every slice's Q acts along a line through the coordinate origin, its
    moment about that origin vanishes on every slice and the sum of the
    magnitudes comes to a few parts in a billion of one force-length unit. A
    relative test there compares rounding with rounding — 5e-10 against 2e-9
    reads as a quarter — and refused a solution whose moment equation is
    satisfied identically.
    """
    return abs(float(residual)) <= max(
        CALC_TOLERANCE * abs(float(scale)),
        CALC_SAFETY_FACTOR * _solver_tolerance(method))

#: Methods that take moments about the center of rotation, and methods that
#: balance horizontal forces over the whole sliding mass. Every method xslope
#: offers is in one list or the other.
MOMENT_METHODS = ("oms", "bishop")
FORCE_METHODS = ("janbu", "corps", "lowe", "spencer", "mprice")

#: Methods whose printed equation is not the equation their own page publishes.
#:
#: The force-equilibrium page derives a slice-by-slice march — its equations (6)
#: and (10), each slice's interslice force from the one before it — and
#: Morgenstern-Price's page derives no quotient at all. What the section prints
#: for these three is the horizontal force balance of the whole sliding mass at
#: the converged solution: true BECAUSE the march closed, since the interslice
#: forces cancel in the sum over the slices, but not the equation the derivation
#: publishes. Citing the page for it was citing it for something it does not
#: contain.
#:
#: Janbu's page writes that balance directly, as its equation (7), so Janbu's is
#: the published equation and is cited as one.
WHOLE_MASS_BALANCE_METHODS = ("corps", "lowe", "mprice")

#: The derivation the whole-mass balance is published on, and how the sentence
#: that introduces it names that page.
WHOLE_MASS_BALANCE_PAGE = "lem/force_eq.md"
WHOLE_MASS_BALANCE_PHRASE = "the force-equilibrium derivation"

#: What the quotient under a march is, said where it is used.
#:
#: The three marching methods print it, and it is not the equation any of them
#: solves. Summing the march's per-slice horizontal equilibrium over the slices
#: cancels the interslice forces — each enters one slice with the value it left
#: the one before — and what remains is the horizontal equilibrium of the whole
#: sliding mass, which rearranged for F is equation (12) of the
#: force-equilibrium derivation. F stands on both sides of it, in the mobilized
#: strength that sets N', so it is not a formula the factor of safety is
#: computed from; the march is what computes it. What it is instead is the
#: balance that holds at the factor of safety the march reaches — which is what
#: makes it worth printing and what has to be said before it is read.
#:
#: Written as short sentences on purpose. The one sentence this replaced ran the
#: cancellation, what survives it, and which numbered equation that is together
#: over 57 words, and used "leaves" twice in two senses: a force leaving a slice,
#: and a sum leaving a balance behind. On a first pass the second attached itself
#: to the first, and the reader had the interslice forces leaving the equilibrium
#: of the mass.
WHOLE_MASS_BALANCE_LEAD = (
    "Summing the per-slice equation (6) over the slices cancels the interslice "
    "forces, since each enters one slice with the value it left the one "
    "before. What remains is the horizontal equilibrium of the whole sliding "
    "mass. Rearranged for the factor of safety, it is equation (12) of the "
    "force-equilibrium derivation, which carries every force a slice can take. "
    "It is not solved directly for F: the factor of safety stands on both "
    "sides, inside N' and in the strength mobilized on the slice bases. The "
    "sweep is what solves for F, and equation (12) is the balance that holds "
    "at the factor of safety the sweep reaches:")

#: The registry contributions equation (12) is assembled from. They are the same
#: two the evaluated quotient below it is formed from, so the published form and
#: this model's cannot drift apart or away from the page — the discipline every
#: other transcription in this module is held to.
WHOLE_MASS_CONSUMERS = ("force_res", "force_drv")

#: The sentence that takes equation (12) down to this model, after the clause
#: naming what the model does not carry. Its shape is Janbu's, whose section
#: prints the same balance under its own page's number.
WHOLE_MASS_BALANCE_REDUCES = "so equation (12) reduces to:"

#: Support features whose forces mobilize with the soil and so carry 1/F. They
#: put the factor of safety on both sides of every term they touch, which the
#: compact form cannot show; a model that uses one gets no worked calculation
#: from the methods that close on a quotient.
PASSIVE_COLUMNS = tuple(column for term in FORCE_TERMS if term.passive
                        for column in term.columns)


def _column(df, name, n=None):
    """One column as a float array, or zeros when the model does not carry it."""
    import numpy as np
    if name in df.columns:
        return df[name].values.astype(float)
    return np.zeros(len(df) if n is None else n)


def _any(values):
    import numpy as np
    return bool(np.any(np.abs(np.asarray(values, dtype=float)) > 1e-12))


def _calc_state(bundle):
    """The per-slice state the reported factor of safety was computed from.

    For an ordinary run that is the slice table as solved. For a rapid drawdown
    run the reported factor of safety belongs to a drawn-down stage: the solver
    hands back that stage's strengths, pore pressures and base normals in the
    caller's table, but the drawn-down loads live in the stage-2 columns, so they
    are read from there. Returns ``(DataFrame, stage label or "")``.
    """
    df = bundle.get("slice_df")
    results = bundle.get("results") or {}
    if df is None or "stage1_FS" not in results:
        return df, ""
    stage2 = _num(results.get("stage2_FS"))
    stage3 = _num(results.get("stage3_FS"))
    if stage2 is None or stage3 is None:
        return df, ""
    stage = 2 if stage2 <= stage3 else 3
    df = df.copy()
    for base, stage2 in (("u", "u2"), ("dload", "dload2"), ("d_x", "d_x2"),
                         ("d_y", "d_y2"), ("beta", "beta2")):
        if stage2 in df.columns:
            df[base] = df[stage2].values
    return df, (f"Stage {stage} — the drawn-down section with "
                f"{'undrained' if stage == 2 else 'drained'} strengths")


def _calc_arrays(df):
    """Every per-slice quantity the factor of safety equation needs, by the
    symbol the documentation gives it.

    The base geometry and the mobilized strength are formed here, because they
    are read by every equation and by the registry's own arithmetic. Everything
    else is the array a force declares in :data:`FORCE_TERMS`, so a force added
    there arrives with its columns and needs nothing added here.
    """
    import numpy as np

    n = len(df)
    alpha = np.radians(df["alpha"].values.astype(float))
    c = df["c"].values.astype(float)
    if "c_suction" in df.columns:
        c = c + df["c_suction"].values.astype(float)
    A = {
        "n": n,
        "alpha": alpha, "sin_a": np.sin(alpha), "cos_a": np.cos(alpha),
        "tan_phi": np.tan(np.radians(df["phi"].values.astype(float))),
        "c": c,
    }
    for term in FORCE_TERMS:
        for name, column, degrees in term.arrays:
            values = _column(df, column, n)
            A[name] = np.radians(values) if degrees else values
    return A


class _Calc:
    """The state one model's terms are evaluated on.

    Handed to every :class:`Term`'s ``values``. ``A`` is the named arrays; the
    moment arms need the center of rotation and the facing, so they are formed
    only when a moment equation asks for them — the force methods have no center
    of rotation to form them about.
    """

    def __init__(self, df, A, right_facing=False):
        self.df = df
        self.A = A
        self.right_facing = right_facing
        self._arms = None

    def sin(self, name):
        import numpy as np
        return np.sin(self.A[name])

    def cos(self, name):
        import numpy as np
        return np.cos(self.A[name])

    def cos_from_base(self, name):
        """``cos(α − x)`` — a force resolved perpendicular to the slice base,
        which is the frame the Ordinary Method's normal force is formed in."""
        import numpy as np
        return np.cos(self.A["alpha"] - self.A[name])

    def sin_from_base(self, name):
        """``sin(α − x)`` — a force resolved perpendicular to the slice base."""
        import numpy as np
        return np.sin(self.A["alpha"] - self.A[name])

    # --- the line load, in the symbols its equations are published in ---
    #
    # A line load is applied as a magnitude L at an angle δ from the horizontal
    # (−90° is straight down), and every equation that carries it is written in
    # L cos δ and L sin δ. It is not STORED that way: generate_slices folds it
    # into the distributed-load convention it reuses the D-term machinery of — a
    # resultant ``lload`` at an equivalent inclination ``ll_beta``, with the
    # horizontal component mirrored on a right-facing slope exactly as the
    # top-edge β is (:mod:`xslope.slice`, "Line loads") — so that
    #
    #     L cos δ = LL·sin(ll_β)      L sin δ = −LL·cos(ll_β)
    #
    # and the vertical component's sign is absorbed into the stored angle. Both
    # published symbols go through these two methods, so a term evaluates the
    # letters it prints. Read straight off the stored arrays, LL·cos(ll_β) is
    # the NEGATIVE of the page's L sin δ, and a moment written from it put a
    # line load's driving moment on the wrong side of the bar.

    def l_cos_delta(self):
        """``L cos δ`` — the line load's horizontal component, as published."""
        return self.A["L"] * self.sin("ll_b")

    def l_sin_delta(self):
        """``L sin δ`` — the line load's vertical component, as published."""
        return -self.A["L"] * self.cos("ll_b")

    # --- the axial reinforcement's vertical component ---
    #
    # generate_slices stores an axial force's components with the horizontal
    # one positive (cos ψ > 0). On a right-facing slope the tension on the
    # sliding mass points the other way along the bar, so its vertical
    # component is the negation of the stored one. The solver flips it wherever
    # vertical equilibrium is written (solve.oms, bishop, janbu and the force
    # march), and every term here that writes the same equilibrium goes through
    # this method. The moment terms and Spencer's vector take the stored value,
    # as the solver's do.

    def pa_cy_v(self):
        """``P sin ψ`` of the axial reinforcement, as it acts on the mass."""
        return -self.A["pa_cy"] if self.right_facing else self.A["pa_cy"]

    @property
    def arms(self):
        if self._arms is None:
            self._arms = _moment_arms_table(self.df, self.A, self.right_facing)
        return self._arms


def _moment_arms_table(df, A, right_facing):
    """Every moment arm of the equations, about the center of rotation.

    The x-arms are mirrored on a right-facing slope, which is the frame the
    solver's own arms and the slice inclinations live in.
    """
    from .solve import _moment_arms

    Xo = float(df["xo"].iloc[0])
    Yo = float(df["yo"].iloc[0])
    mirror = -1.0 if right_facing else 1.0
    x_r, a_S, a_N = _moment_arms(df, Xo, Yo, A["alpha"], right_facing)
    return {
        "Xo": Xo, "Yo": Yo, "x_r": x_r, "a_S": a_S, "a_N": a_N,
        "a_dx": (A["d_x"] - Xo) * mirror, "a_dy": Yo - A["d_y"],
        "a_k": Yo - A["y_cg"], "a_t": Yo - A["y_t"],
        "a_ex": (A["x_pile"] - Xo) * mirror, "a_ey": Yo - A["y_pile"],
        "a_fx": (A["ll_x"] - Xo) * mirror, "a_fy": Yo - A["ll_y"],
    }


def _equation_terms(consumer, C):
    """The terms of one equation, in the order that equation is published in.

    Every entry of :data:`FORCE_TERMS` contributes terms or says why it does
    not, and the terms are gathered in the registry's order except where one
    carries a rank of its own.
    """
    return _ordered_terms(consumer, published=False)


def _published_terms(consumer):
    """The terms of one equation AS PUBLISHED — including the ones no xslope
    model carries.

    :func:`_equation_terms` gives the equation the solver evaluates; this gives
    the equation the derivation prints, which is the same table plus whatever a
    :class:`NotApplicable` records as published. The two are assembled from the
    one registry so that a section can transcribe the published form and then
    reduce it without the two forms drifting apart.
    """
    return _ordered_terms(consumer, published=True)


def _ordered_terms(consumer, published):
    """One equation's terms, in the order that equation is published in."""
    rows = []
    for index, term in enumerate(FORCE_TERMS):
        got = getattr(term, consumer)
        if isinstance(got, NotApplicable):
            if not published:
                continue
            got = got.published
        rows.extend((index if t.rank is None else t.rank, place, t)
                    for place, t in enumerate(got))
    return [t for _rank, _place, t in sorted(rows, key=lambda r: (r[0], r[1]))]


def _evaluate(terms, C):
    """``[(sign, symbol, values), ...]`` — one equation's terms on this model."""
    return [(t.sign, t.symbol, t.values(C)) for t in terms]


def _keep(terms, scale):
    """The terms this model actually exercises.

    A term that is zero on every slice describes something the model does not do,
    and a column of zeros in a submittal is a question rather than an answer. The
    test is against the size of the largest term, not against zero: on a true
    circular arc the base normal's moment is zero by construction and arrives as
    float noise a few parts in 1e17 of the driving moment, which is an absence
    however it rounds.
    """
    import numpy as np

    floor = 1e-9 * abs(scale)
    return [t for t in terms
            if float(np.max(np.abs(np.asarray(t[2], dtype=float)))) > floor]


def _features():
    """``[(plain name, columns), ...]`` — every force the omission sentence can
    name, with every column it can arrive in, in the order the sentence lists
    them.

    A feature is present if ANY of its columns carries a value. Reinforcement is
    tangent, axial or passive and piles are active or passive, so each of those
    is two registry entries under one name: a model reinforced entirely by
    passive capacity has zero in the tangent and axial columns while the printed
    equation carries its P_p terms, and testing one entry alone denied a force
    the equation directly above the sentence was printing.
    """
    out = {}
    for term in FORCE_TERMS:
        if term.feature:
            out[term.feature] = out.get(term.feature, ()) + term.columns
    return list(out.items())


def _absent_features(A, df):
    """The forces of the general equation this model does not carry at all."""
    return [name for name, columns in _features()
            if not any(_any(_column(df, col, A["n"])) for col in columns)]


def _moment_terms(df, A, right_facing):
    """``(resisting_terms, driving_terms)`` for a moment method, as equation (8a)
    of the Ordinary Method of Slices page writes them.

    Each list is ``[(sign, symbol, values), ...]`` and each moment is the signed
    sum of its terms' values. Passive support — capacity that mobilizes with the
    soil — contributes a resisting moment of its own, which is why the resisting
    side is a list rather than one term.
    """
    C = _Calc(df, A, right_facing)
    return (_evaluate(_equation_terms("moment_res", C), C),
            _evaluate(_equation_terms("moment_drv", C), C))


def _force_terms(A):
    """``(resisting, driving_terms)`` for a force-equilibrium method.

    Janbu's page writes the balance directly (its equation 7); the march the
    other four run is the force-equilibrium page's equations (6) and (10), and
    the same march under Spencer's and Morgenstern-Price's converged interslice
    forces. All five carry the horizontal component of the surface loads on the
    driving side: a load written as (D·sin β, −D·cos β) has a SIGNED horizontal
    component in the sliding-direction frame, and a load normal to a slope face
    (β > 0) pushes into the slope.
    """
    C = _Calc(None, A)
    return (_evaluate(_equation_terms("force_res", C), C),
            _evaluate(_equation_terms("force_drv", C), C))


def _signed_notation(kept):
    """A plain signed sum of the live terms — ``−W − P cos β``. The sibling of
    :func:`_sum_notation` for an equation whose terms are per-slice forces rather
    than sums over the slices."""
    out = ""
    for sign, symbol, _values in kept:
        if not out:
            out = symbol if sign > 0 else f"−{symbol}"
        else:
            out += f" + {symbol}" if sign > 0 else f" − {symbol}"
    return out or "0"


def _reduction(printed, consumers, absent):
    """The clause that takes a published equation down to this model.

    Read off the same registry the published form is assembled from, so that what
    the sentence says went is what went. Three things can take a term out of the
    published form, and each is stated as what it is: a force the model does not
    carry at all, named as a force; the shear on the top of the slice, which is
    in Spencer's published equations and in no xslope model; and a term of a
    force the model DOES carry that happens to be zero on every slice — a
    distributed load applied vertically has no horizontal component, and its
    P sin β goes while its P cos β stays.

    ``absent`` is what the model carries none of at all, by feature, so that the
    sentence names a FORCE where the force is missing and a TERM where the force
    is there and one of its components is not. A model with active reinforcement
    and no passive capacity carries reinforcement: its P_p terms are dropped as
    terms, not as a reinforcement the equation directly above prints.

    Empty when nothing went, which is when the published equation is already this
    model's and stands alone.
    """
    wholly, partly, top = [], [], False
    for term in FORCE_TERMS:
        published = []
        for consumer in consumers:
            got = getattr(term, consumer)
            published.extend(got.published if isinstance(got, NotApplicable)
                             else got)
        gone = [t.symbol for t in published if t.symbol not in printed]
        if not gone:
            continue
        if term.key == "T_top":
            top = True
        elif term.feature in absent:
            if term.feature not in wholly:
                wholly.append(term.feature)
        else:
            partly.extend(gone)

    parts = []
    if wholly:
        parts.append(f"the model carries no {_join(wholly)}")
    if top:
        parts.append("no shear on the top of the slice is simulated")
    if partly:
        parts.append(f"{_join(partly)} "
                     f"{'is' if len(partly) == 1 else 'are'} zero on every "
                     f"slice")
    if not parts:
        return ""
    lead = (parts[0] if len(parts) == 1
            else ", ".join(parts[:-1] + [f"and {parts[-1]}"]))
    return f"{lead[0].upper()}{lead[1:]}"


@dataclass(frozen=True)
class Transcription:
    """The published equations one method's section prints in full before it
    prints this model's, and the sentences that name them.

    ``consumers`` are the registry's contributions the full form is assembled
    from — the same ones the model's own equation is assembled from, so the two
    cannot drift apart or away from the page.

    ``build`` is the shape the derivation publishes the equation in: a quotient
    for F, a balance of two sides, or the pair of per-slice equations a march
    solves. ``lead`` introduces the transcription and names the equation the
    derivation numbers it; ``reduces`` finishes the sentence that follows it,
    after the clause saying what this model does not carry; ``solved`` is that
    sentence where nothing was dropped and the model's own equation still has to
    follow, which is so wherever the published form and the printed one are
    different shapes.

    ``link`` is a page other than the method's own that the lead names, as
    ``(phrase, page)``: Bishop's moment arms come from the Ordinary Method's
    derivation and Morgenstern-Price's march from the force-equilibrium page,
    and a number cited from another document has to say which.
    """

    consumers: tuple
    build: str
    lead: str
    reduces: str
    solved: str = ""
    link: tuple = ()
    evaluates: str = ""


#: What each method transcribes, and from which of its derivation's equations.
#:
#: The two moment methods print the moment equilibrium their pages publish and
#: then that equation solved for F, because the solved form is a single quotient
#: whose driving side, written out for every force a slice can carry, is wider
#: than any page. Janbu's page publishes the solved form itself. The three
#: methods that march print the per-slice equilibrium the march solves: the
#: force-equilibrium page's equations (6) and (7), which is the derivation Corps
#: of Engineers and Lowe & Karafiath are documented on and the one
#: Morgenstern-Price's own page sends the reader to for its march. What those
#: three print BELOW their transcription is not a published equation at all — it
#: is the horizontal balance of the whole mass at the converged solution, and the
#: section says so (:data:`WHOLE_MASS_BALANCE_METHODS`).
TRANSCRIPTIONS = {
    "oms": Transcription(
        consumers=("oms_num", "page_drv"), build="parts",
        lead="Equation (8) of the derivation is the factor of safety this "
             "method solves: the strength mobilized on the slice bases over the "
             "forces that drive the mass, both sides written as moments about "
             "the center of rotation divided by the radius. Its numerator N_S "
             "and the driving terms below it are one sum per force, and N' is the "
             "normal force on the base of the slice (equation 4):",
        reduces="so equation (8) is:",
        evaluates="On a composite surface the moment arms replace the radius: "
                  "the base shear acts at an arm a_S that is not the radius, "
                  "and the base normal makes a moment of its own. Equation (8a) "
                  "of the derivation is the same equilibrium in those arms:"),
    "bishop": Transcription(
        consumers=("bishop_num", "page_drv"), build="parts",
        lead="Equation (10) of the derivation is the factor of safety this "
             "method solves: the strength mobilized on the slice bases over the "
             "forces that drive the mass, both sides written as moments about "
             "the center of rotation divided by the radius. Its numerator N_S "
             "and the driving terms below it are one sum per force, and N_v is "
             "the group of vertical forces that equation (8) forms the base normal "
             "from:",
        reduces="so equation (10) is:",
        evaluates="On a composite surface the moment arms replace the radius: "
                  "the base shear acts at an arm a_S that is not the radius, "
                  "and the base normal makes a moment of its own. The "
                  "derivation's composite form is the same equilibrium in those "
                  "arms:"),
    "janbu": Transcription(
        consumers=("force_res", "force_drv"), build="quotient",
        lead="Equation (7) of the derivation balances the horizontal forces on "
             "the whole sliding mass, with the total base normal "
             "N = N' + u·Δl written out:",
        reduces="so equation (7) reduces to:"),
    "corps": Transcription(
        consumers=("march_x", "march_y"), build="march",
        lead="Equations (6) and (7) of the derivation are the horizontal and "
             "vertical equilibrium of one slice. The sweep solves them on each "
             "slice in turn for the base normal N' and the interslice resultant "
             "Z_{i+1} on its right, given the Z_i carried in from the slice "
             "before it:",
        reduces="so equations (6) and (7) reduce to:"),
    "lowe": Transcription(
        consumers=("march_x", "march_y"), build="march",
        lead="Equations (6) and (7) of the derivation are the horizontal and "
             "vertical equilibrium of one slice. The sweep solves them on each "
             "slice in turn for the base normal N' and the interslice resultant "
             "Z_{i+1} on its right, given the Z_i carried in from the slice "
             "before it:",
        reduces="so equations (6) and (7) reduce to:"),
    "mprice": Transcription(
        consumers=("march_x", "march_y"), build="march",
        lead="The sweep solves the same per-slice system as the "
             "force-equilibrium methods — equations (6) and (7) of that "
             "derivation, the horizontal and vertical equilibrium of one slice "
             "— for the base normal N' and the interslice resultant Z_{i+1} on "
             "its right, given the Z_i carried in from the slice before it:",
        reduces="so equations (6) and (7) reduce to:",
        link=("force-equilibrium methods", "lem/force_eq.md")),
    "spencer": Transcription(
        consumers=("spencer_h", "spencer_v"), build="spencer",
        lead="", reduces="so equations (1) and (2) reduce to:"),
}


#: The unknowns of the per-slice march, which are not forces the model applies
#: but what the march computes: the effective base normal and the interslice
#: resultant on the right of the slice, both on the left of each equation, and
#: the resultant carried in from the slice before, on the right among the knowns
#: at the rank the page writes it.
_MARCH_FRAME = {
    "march_x": ("N'·(tan φ_m·cos α − sin α) − Z_{i+1}·cos θ_{i+1}",
                Term(-1, "Z_i·cos θ_i", _unexercised, rank=5, always=True)),
    "march_y": ("N'·(tan φ_m·sin α + cos α) − Z_{i+1}·sin θ_{i+1}",
                Term(-1, "Z_i·sin θ_i", _unexercised, rank=6, always=True)),
}


def _march_equations(A):
    """``(full, reduced, printed)`` — equations (6) and (7) of the
    force-equilibrium derivation as published, this model's reduction of them,
    and the terms that reduction keeps.

    Both forms come off the one registry, as Spencer's two do: the published pair
    from every contribution the registry declares, the model's from the ones it
    exercises. The strength, the pore pressure and the interslice resultants are
    in the equilibrium of every slice whatever their size, so they are kept
    however small they come out.
    """
    C = _Calc(None, A)
    full, reduced, printed = [], [], []
    for consumer, (frame, carried) in _MARCH_FRAME.items():
        terms = sorted(list(_published_terms(consumer)) + [carried],
                       key=lambda t: 0 if t.rank is None else t.rank)
        kept = [t for t in terms if t.always or _any(t.values(C))]
        printed += [t.symbol for t in kept]
        full.append(f"{frame} = "
                    f"{_signed_notation([(t.sign, t.symbol, None) for t in terms])}")
        reduced.append(f"{frame} = "
                       f"{_signed_notation([(t.sign, t.symbol, None) for t in kept])}")
    return full, reduced, printed


def _quotient_full(res_consumer, drv_consumer):
    """One method's factor of safety as its derivation publishes it: every force
    a slice can take, in the quotient the page solves for F."""
    res = [(t.sign, t.symbol, None) for t in _published_terms(res_consumer)]
    drv = [(t.sign, t.symbol, None) for t in _published_terms(drv_consumer)]
    return f"F = frac{{{_sum_notation(res)}}}{{{_sum_notation(drv)}}}"


# ---------------------------------------------------------------------------
# THE MOMENT METHODS' OWN EQUATION, IN NAMED PARTS
#
# Equation (8) of the Ordinary Method of Slices derivation and equation (10) of
# Bishop's are each one quotient carrying every force a slice can take, and
# neither fits a text column set whole. Printing something else instead is what
# put a reconstruction of Bishop's equation, assembled out of another page's
# moment arms, where Bishop's own equation belonged.
#
# So each is printed as the quotient of its named sums — F = N_S/(D_W + D_D +
# ...) — with every part defined on a line of its own. The split is by force:
# one part per force, which is how the derivations group the driving side and
# what makes each line readable on its own. Nothing is dropped and nothing is
# rewritten; substituting the parts back gives the page's equation term for
# term, which is what pins this to the documentation.
# ---------------------------------------------------------------------------

#: The driving side of equations (8) and (10) is the driving moment about the
#: center of rotation, divided by the radius. Each force's share is one named
#: part: the letter it is written as, the force it belongs to, the sign it
#: enters the quotient with, the factor the derivations write outside its sum,
#: and whether there is a sum — the tension-crack water force acts on one slice,
#: and both pages write its moment without one.
_DRIVING_PARTS = (
    ("D_W", "W", +1, "", True),
    ("D_D", "D", +1, "frac{1}{R}·", True),
    ("D_k", "kW", +1, "frac{k_h}{R}·", True),
    ("D_T", "T", +1, "frac{1}{R}·", False),
    ("D_P", "P", -1, "frac{1}{R}·", True),
    ("D_H", "H", -1, "frac{1}{R}·", True),
    ("D_L", "L", -1, "frac{1}{R}·", True),
)

#: What each page's numerator is written as, and where the base normal force in
#: it comes from. The Ordinary Method's group IS its equation (4) — the normal
#: force on the base, which is why it is printed under that page's own letter
#: N'. Bishop's is the group equation (10) forms N' from, one step before the
#: division by cos α + sin α·tan φ/F, and has no letter on the page.
_NUMERATOR_FORM = {
    "oms": ("oms_num", "N'", "N_S = sum{[c·Δl + N'·tan φ]}"),
    "bishop": ("bishop_num", "N_v",
               "N_S = sum{frac{c·Δl·cos α + N_v·tan φ}"
               "{cos α + frac{sin α·tan φ}{F}}}"),
}

#: The mobilized side of both moment equilibria carries the strength on the
#: bases AND any support that mobilizes with it. Both pages write their
#: factor-of-safety equation for the active case and state the rule for passive
#: support in prose — the Ordinary Method's: "when Appl = Passive, the P terms
#: join the shear term on the mobilized side and are divided by F"; Bishop's: "a
#: Passive reinforcement force instead joins the mobilized side and is divided by
#: F". Multiplying the equilibrium through by F puts that moment in the numerator
#: at its full value, and dividing by the radius gives the parts below.
#:
#: They stand in the reduced form only, on a model that carries passive support,
#: because the published equation is the active one. The sentence between the two
#: forms says so: a term used in the numerator has to be introduced before it is
#: used, which is what these are for.
_RESISTING_PARTS = (("N_P", "P_p", "reinforcement"), ("N_H", "H_p", "piles"))

#: The letters the named parts are written with. Introduced here rather than by
#: either derivation — the pages write the equation out — so what pins them is
#: the recomposition: substituted back, they have to give the published equation.
MOMENT_PART_SYMBOLS = (("N_S", "N_v")
                       + tuple(name for name, *_rest in _DRIVING_PARTS)
                       + tuple(name for name, *_rest in _RESISTING_PARTS))


def _passive_moments(kept_res):
    """``{force key: [(sign, symbol, values), ...]}`` — the passive support in the
    numerator, by the force it belongs to.

    Read off the terms the arithmetic below actually printed, not off the
    registry alone, so that what the reduced quotient introduces and what the
    evaluated quotient uses are the same terms and cannot be one term apart.
    """
    owner = {t.symbol: term.key for term in FORCE_TERMS if term.passive
             for t in (term.moment_res if isinstance(term.moment_res, tuple)
                       else ())}
    out = {}
    for sign, symbol, values in kept_res:
        if symbol in owner:
            out.setdefault(owner[symbol], []).append((sign, symbol, values))
    return out


#: How closely every slice base has to stand where a circle puts it before the
#: named parts of equations (8) and (10) are printed as this solution's working.
#:
#: Both pages factor the radius out of the moment equilibrium, which they may do
#: because every base of a circular arc is at radius R and the base normal points
#: at the center. A circle is cut into chords, and the forces on each base act at
#: the middle of its chord, R·cos(Δθ/2) from the center, where Δθ = Δl/R is the
#: angle of arc the base spans; the normal still points at the center. On a
#: COMPOSITE surface — a circle truncated at bedrock — the run along the floor is
#: at neither, and Σ W·sin α is no longer the weight's moment over R. That
#: surface is shown the general moment arms instead.
TRUE_CIRCLE_TOLERANCE = 1e-9


def _circle_radius(C):
    """``(R, true circle)`` — the radius the two moment pages factor out of their
    equilibrium, and whether this surface is a circle.

    ``a_S`` is the moment arm of the base shear and ``a_N`` the offset of the base
    normal from the center (:func:`xslope.solve._moment_arms`). On a circle cut
    into chords ``a_S`` is R·cos(Δθ/2) on every slice and ``a_N`` is zero, so
    W·x_r is a_S·W·sin α slice by slice: the pages' named sums are the solver's
    moments with every base taken at R instead of at its chord's middle
    (:func:`_differs_only_at_the_chords`).
    """
    import numpy as np

    df = C.df
    if df is None or "r" not in df.columns:
        return 0.0, False
    R = abs(float(df["r"].iloc[0]))
    if not np.isfinite(R) or not R:
        return 0.0, False
    a_S = np.asarray(C.arms["a_S"], dtype=float)
    a_N = np.asarray(C.arms["a_N"], dtype=float)
    chord = R * np.cos(np.asarray(C.A["dl"], dtype=float) / (2.0 * R))
    floor = TRUE_CIRCLE_TOLERANCE * R
    return R, bool(np.max(np.abs(a_S - chord)) <= floor
                   and np.max(np.abs(a_N)) <= floor)


def _differs_only_at_the_chords(method, C, passive, FS, R, quotient):
    """Do a circle's named sums differ from its solution only by where each base
    is taken?

    The pages take every base at the radius; the solver takes it at the middle
    of its chord, R·cos(Δθ/2) from the center (:func:`_circle_radius`). Where
    the slices span different angles, as they do on either side of a ground
    vertex or a material boundary, the named sums' quotient differs from the
    solver's in about the fifth digit. True where the same sums with each base
    at its chord's middle return the solution; False where they do not, which
    is a force the page does not carry rather than the arm.
    """
    import numpy as np

    weights = np.asarray(C.arms["a_S"], dtype=float) / R
    *_rest, values = _page_quotient(method, C, passive, FS, R, weights=weights)
    if not values:
        return False
    top = sum(sign * value for sign, _n, value in values[0])
    bottom = sum(sign * value for sign, _n, value in values[1])
    return bool(bottom) and _closes(top / bottom - quotient, quotient, method)


def _numerator_value(method, C, FS, weights=None):
    """``N_S`` on this model — the strength mobilized on the slice bases, as the
    method's own page writes it.

    Equation (8) sums c·Δl + N'·tan φ over the slices with N' its own equation
    (4); equation (10) sums the same strength over the base-normal denominator,
    which carries the factor of safety. Each is its page's expression evaluated,
    and not the other's.

    ``weights`` scales each slice's term before the sum: a_S/R, on a circle, is
    the page's expression with each base at its chord's middle.
    """
    import numpy as np

    A = C.A
    w = 1.0 if weights is None else np.asarray(weights, dtype=float)
    strength = A["c"] * A["dl"]
    if method == "oms":
        return float(np.sum((strength + A["N"] * A["tan_phi"]) * w))
    group = np.zeros(A["n"])
    for term in _published_terms("bishop_num"):
        group = group + term.sign * np.asarray(term.values(C), dtype=float)
    m = A["cos_a"] + A["sin_a"] * A["tan_phi"] / FS
    return float(np.sum((strength * A["cos_a"] + group * A["tan_phi"]) / m * w))


def _page_quotient(method, C=None, passive=None, FS=None, R=0.0, weights=None):
    """``(lines, symbols, mobilized, parts)`` — one moment method's factor of
    safety as its own page publishes it, written as a quotient of named sums.

    ``C`` of None gives the published form, carrying every force a slice can
    take; a calculation context gives this model's, carrying only the terms it
    exercises. Both come off :data:`FORCE_TERMS`, so the transcription and the
    reduction below it cannot drift apart or away from the page.

    ``passive`` is :func:`_passive_moments` for this model — the support that
    mobilizes with the soil, which both pages put on the mobilized side in prose
    and neither carries in its published equation. It joins the numerator of the
    reduced form and of nothing else. ``mobilized`` names the forces it came
    from, for the sentence that has to account for it.

    ``symbols`` is every registry term the returned lines print, which is what
    that sentence is written from.

    ``parts`` is ``(numerator, driving)``, each ``[(sign, name, value), ...]``,
    where a value is the part's own printed expression evaluated on this model:
    a moment about the center of rotation over the radius ``R`` wherever the
    line prints that 1/R, and the sum as written where it does not. The
    quotient of those values is what the arithmetic at the foot of the section
    divides, so the letters a reader is shown and the numbers they are given are
    the same statement. Empty values where there is no model to evaluate on.

    ``weights`` scales each slice's term in the sums that do not divide by R,
    which are the ones that take every base at the radius (N_S and D_W); the
    parts over R are moments at the arms the solver formed them at already.
    """
    import numpy as np

    by_key = {term.key: term for term in FORCE_TERMS}
    consumer, group_name, numerator = _NUMERATOR_FORM[method]

    def kept(contribution):
        published = (contribution.published
                     if isinstance(contribution, NotApplicable)
                     else contribution)
        if C is None:
            return list(published)
        return [t for t in published if t.always or _any(t.values(C))]

    def written(terms, sign, factor, summed):
        """One named sum's right-hand side, and the symbols it prints."""
        body, printed = "", []
        for term_sign, symbol in terms:
            piece = (f"{factor}sum{{{symbol}}}" if summed
                     else f"{factor}{symbol}")
            # The part's own sign is carried on the quotient line above, so each
            # term inside it is written relative to that sign.
            positive = term_sign * sign > 0
            if not body:
                body = piece if positive else f"−{piece}"
            else:
                body += f" + {piece}" if positive else f" − {piece}"
            printed.append(symbol)
        return body, printed

    def value(terms, sign, over_R):
        """One named sum, evaluated: its terms added with their own signs, taken
        relative to the sign the part enters the quotient with, and divided by
        the radius where the printed line divides by it."""
        if C is None or not R:
            return None
        w = 1.0 if weights is None or over_R else np.asarray(weights, dtype=float)
        total = sum(float(np.sum(np.asarray(v, dtype=float) * w)) * s
                    for s, _symbol, v in terms)
        return sign * total / (R if over_R else 1.0)

    symbols, parts, lines = [], [], []
    numerators = [(+1, "N_S",
                   None if C is None or FS is None
                   else _numerator_value(method, C, FS, weights))]
    for name, key, label in _RESISTING_PARTS:
        terms = (passive or {}).get(key) or []
        if not terms:
            continue
        numerators.append((+1, name, value(terms, +1, True)))
        body, printed = written([(s, symbol) for s, symbol, _v in terms],
                                +1, "frac{1}{R}·", True)
        symbols += printed
        lines.append(f"{name} = {body}")
    mobilized = [label for name, key, label in _RESISTING_PARTS
                 if (passive or {}).get(key)]

    for name, key, sign, factor, summed in _DRIVING_PARTS:
        terms = sorted(kept(by_key[key].page_drv),
                       key=lambda t: 0 if t.rank is None else t.rank)
        if not terms:
            continue
        parts.append((sign, name,
                      value([(t.sign, t.symbol,
                              t.values(C) if C is not None else 0.0)
                             for t in terms], sign, bool(factor))))
        body, printed = written([(t.sign, t.symbol) for t in terms], sign,
                                factor, summed)
        symbols += printed
        lines.append(f"{name} = {body}")

    group = [t for t in _published_terms(consumer)
             if C is None or t.always or _any(t.values(C))]
    symbols += [t.symbol for t in group]
    head = [f"F = frac{{{_signed_notation(numerators)}}}"
            f"{{{_signed_notation(parts)}}}", numerator,
            f"{group_name} = "
            f"{_signed_notation([(t.sign, t.symbol, None) for t in group])}"]
    # The numerator's own parts are defined directly under it, ahead of the
    # driving ones, in the order the quotient names them.
    values = () if C is None or FS is None or not R else (numerators, parts)
    return head + lines, symbols, mobilized, values


def _mobilized_clause(mobilized):
    """What the reduced quotient gains that the published one does not.

    Both pages write their factor-of-safety equation for active support and
    give the rule for passive in prose: capacity that mobilizes with the soil
    joins the strength on the mobilized side and is divided by F. Multiplying
    through by F carries its moment into the numerator, where the published
    equation has no term for it — so it is named here, before it is used.
    """
    if not mobilized:
        return ""
    letters = [name for name, key, label in _RESISTING_PARTS
               if label in mobilized]
    one = len(letters) == 1
    return (f"the {_join(mobilized)} in this model "
            f"{'mobilizes' if one else 'mobilize'} with the soil, which the "
            f"derivation carries on the mobilized side divided by F, and "
            f"{'its moment' if one else 'their moments'} {_join(letters)} "
            f"{'stands' if one else 'stand'} in the numerator")


def _transcription(method, A, printed, absent, C=None, passive=None,
                   FS=None, R=0.0):
    """``(full, reduced, sentence, parts)`` for one method's Calculations section.

    ``full`` is what the derivation publishes, ``reduced`` what is left of it on
    this model where the two are the same shape, and ``sentence`` says what went,
    what joined it, and what is below it. An empty sentence is a model that
    changes nothing: the published equation is this model's.

    ``parts`` is the named sums of the two moment methods' quotient, evaluated —
    the numbers the arithmetic at the foot of their sections divides — and empty
    for every method that publishes its equation whole.
    """
    spec = TRANSCRIPTIONS[method]
    reduced, mobilized, parts = [], [], ()
    if spec.build == "march":
        full, reduced, printed = _march_equations(A)
    elif spec.build == "parts":
        full, _all, _none, _values = _page_quotient(method)
        reduced, printed, mobilized, parts = _page_quotient(
            method, C, passive, FS, R)
        if reduced == full:
            reduced = []
    else:
        full = [_quotient_full(*spec.consumers)]
    clauses = [c for c in (_reduction(printed, spec.consumers, absent),
                           _mobilized_clause(mobilized)) if c]
    if clauses:
        lead = "; ".join(clauses)
        sentence = f"{lead[0].upper()}{lead[1:]}, {spec.reduces}"
    else:
        sentence = spec.solved
    return full, reduced, sentence, parts


def _spencer_force_sums(A, absent):
    """Equations (1) and (2) of the Spencer page, this model's reduction of them,
    and the symbols they need defining.

    The published equations are transcribed in full — every force the derivation
    carries, in the order that page writes them — and then reduced to the terms
    this model has, with a sentence between saying what went and why. Both forms
    are assembled from :data:`FORCE_TERMS`: the full one from
    :func:`_published_terms`, the reduced one from :func:`_equation_terms` with
    the zero terms dropped, so the transcription and the model's own arithmetic
    cannot drift from each other or from the page.

    That page follows UTEXAS, in which P is the distributed-load resultant, R the
    reinforcement force and V the tension-crack water force — three letters the
    other derivations here write D, P and T — and writes T for the shear on the
    top of the slice, which every other page writes for the crack force. The
    returned symbol definitions are what let the two be read side by side; they
    are handed to :func:`equation_symbols`, which prefers them to the column
    registry.

    Returns ``(blocks, symbols)``.
    """
    import numpy as np

    from .columns import BY_KEY

    C = _Calc(None, A)
    horizontal = _evaluate(_equation_terms("spencer_h", C), C)
    vertical = _evaluate(_equation_terms("spencer_v", C), C)
    scale = max(float(np.max(np.abs(np.asarray(v, dtype=float))))
                for _s, _sym, v in horizontal + vertical)

    kept_h = _keep(horizontal, scale)
    kept_v = _keep(vertical, scale)
    printed = [sym for _s, sym, _v in kept_h + kept_v]

    full = {name: [(t.sign, t.symbol, None) for t in _published_terms(name)]
            for name in ("spencer_h", "spencer_v")}
    blocks = [Math(f"F_h = {_signed_notation(full['spencer_h'])}"),
              Math(f"F_v = {_signed_notation(full['spencer_v'])}")]
    clause = _reduction(printed, ("spencer_h", "spencer_v"), absent)
    if clause:
        blocks.append(Prose(f"{clause}, {TRANSCRIPTIONS['spencer'].reduces}"))
        blocks.append(Math(f"F_h = {_signed_notation(kept_h)}"))
        blocks.append(Math(f"F_v = {_signed_notation(kept_v)}"))

    # T is the shear on the top of the slice here and the tension-crack water
    # force everywhere else, so its definition is the section's and not the
    # report's.
    symbols = dict(_group_symbols("spencer_only"))
    transcribed = [sym for _s, sym, _v in full["spencer_h"] + full["spencer_v"]]
    if any(sym.startswith("P ") for sym in transcribed + printed):
        # P is the one letter the section would otherwise use for two different
        # forces: the load on top of the slice here, the reinforcement below.
        dload, reinf = BY_KEY["dload"].label, BY_KEY["p_active"].label
        meaning = (f"resultant of the distributed load on the top of the slice, "
                   f"in the symbols of equations (1) and (2) — column {dload} of "
                   f"the slice table")
        if any(sym.startswith("R ") for sym in transcribed + printed):
            meaning += (f", and written {dload} below, where {reinf} is instead "
                        f"the reinforcement force")
        symbols["P"] = meaning
    return blocks, symbols


def _sum_notation(kept):
    """One side of the printed equation: one Σ per live term, signed."""
    out = ""
    for sign, symbol, _values in kept:
        joiner = "" if not out else (" + " if sign > 0 else " − ")
        if not out and sign < 0:
            joiner = "−"
        out += f"{joiner}sum{{{symbol}}}"
    return out or "0"


#: Equations (27) and (28) of the Spencer page — the two equilibrium equations
#: whose common root IS the solution. The page writes them for an assumed pair
#: (F_0, θ_0), because that is what a Newton step is taken from; the report
#: prints them at the pair that was found, so they are written in F and θ.
SPENCER_EQUILIBRIUM = ("R_1 = sum{Q}",
                       "R_2 = sum{Q·(x_b·sin θ − y_Q·cos θ)}")


def _spencer_state(df):
    """Spencer's per-slice ``F_h``, ``F_v``, ``Q`` and ``y_Q`` at the converged
    solution.

    Taken from the solver rather than rebuilt: its debug level writes ``F_h``,
    ``F_v``, ``Q``, ``y_q`` and the slice moment ``Mo`` into the table it is
    given, and the residuals the section prints are sums of exactly those
    numbers. The solve is repeated on a copy for that reason alone, and its
    console output — the whole point of a debug level — is swallowed.

    The force sums are lifted for the same reason the rest is: a second
    implementation of equations (1) and (2) here would be free to drift from the
    one the factor of safety came out of, which is the drift this whole section
    exists to make impossible. They are the solver's EFFECTIVE values — passive
    support at its mobilized 1/F share — so that equation (23) reproduces the Q
    beside them row by row.
    """
    import contextlib
    import io

    from .solve import spencer
    work = df.copy()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ok, res = spencer(work, debug_level=2)
    except Exception:
        return None
    if not ok or not {"Q", "F_h", "F_v"} <= set(work.columns):
        return None
    import numpy as np
    Q = work["Q"].values.astype(float)
    y_q = work["y_q"].values.astype(float)
    theta = np.radians(res["theta"])
    x_b = work["x_c"].values.astype(float)
    return {
        "Q": Q, "y_q": y_q, "FS": res["FS"], "theta": res["theta"],
        "F_h": work["F_h"].values.astype(float),
        "F_v": work["F_v"].values.astype(float),
        # The solver's own facing test, not a second opinion on it: on a
        # right-facing surface every value above belongs to the mirrored slice,
        # and the section has to say so for a reader to check a row.
        "right_facing": bool(work.attrs.get(
            "right_facing", work["y_cb"].values[0] > work["y_cb"].values[-1])),
        # Equations (27) and (28): the force and moment imbalances the solver
        # drove to zero, recomputed from the same per-slice values the table
        # prints so that the section's numbers and its columns are one thing.
        "R1": float(np.sum(Q)),
        "R2": float(np.sum(Q * (x_b * np.sin(theta) - y_q * np.cos(theta)))),
        # What each residual is small COMPARED WITH. A number near zero says
        # nothing on its own; these are the sums of the magnitudes the
        # cancellation happens in, and they are what the section is gated on.
        "scale": float(np.sum(np.abs(Q))),
        "m_scale": float(np.sum(np.abs(
            Q * (x_b * np.sin(theta) - y_q * np.cos(theta))))),
    }


def _mp_residuals_for(df, results):
    """Morgenstern-Price's two equilibrium residuals at its converged solution,
    from the solver's own march — the force closure Z_n and the moment of the
    whole mass about the origin. ``(force, moment)``, or None."""
    from .solve import _mp_f_vals, _mp_march
    try:
        lam = float(results["lambda"])
        FS = float(results["FS"])
        f_vals = _mp_f_vals(df, results.get("f_type", "half_sine"))
        right_facing = bool(df.attrs.get(
            "right_facing", df["y_cb"].values[0] > df["y_cb"].values[-1]))
        _N, _Z, force, moment = _mp_march(df, lam, f_vals, FS, right_facing)
    except Exception:
        return None
    return float(force), float(moment)


#: What is true of a solution the equations cannot be worked through for. Each
#: is a fact about the analysis, printed where the working would have been, so
#: that a method block never goes quiet without saying why.
#:
#: Passive support is the common one. Its capacity mobilizes with the soil, so it
#: enters divided by the factor of safety and stands on both sides of the balance
#: the method solves; there is no quotient to evaluate and no pair of sums to
#: print. The moment methods CAN show it — it makes a resisting moment of its own
#: — so this is said only of the methods that close on a force balance.
PASSIVE_NOTE = (
    "The support in this model is passive: it mobilizes with the soil, so its "
    "force enters the equilibrium of every slice divided by the factor of "
    "safety and stands on both sides of the balance this method solves. There "
    "is no quotient of two sums behind this factor of safety to work through.")

NO_BASE_NORMAL_NOTE = (
    "The base normal force at the converged factor of safety is not among this "
    "solution's per-slice values, and every term of the equilibrium is formed "
    "from it, so no working is printed for it.")

NO_CENTER_NOTE = (
    "This surface has no center of rotation, and the equilibrium this method "
    "solves is taken in moments about one, so no working is printed for it.")

NO_QUOTIENT_NOTE = (
    "The driving terms of this model sum to zero over the slices, so the "
    "quotient this method closes on has no value to print.")

NO_INTERSLICE_NOTE = (
    "The interslice resultants this method's equations are written in did not "
    "re-form on this surface, so no working is printed for it.")

#: The range a number has to fall in to be quoted as a factor of safety.
#:
#: A slope at 0.01 carries a hundredth of the strength it needs and one at 100 a
#: hundred times, and neither is a slope: no model of a real section solves to
#: either, and no design decision turns on the difference between them and the
#: numbers further out. What lies outside is the arithmetic of a frame that was
#: never solved — an equation evaluated on initial values divides by a driving
#: sum near zero and comes out at 1e14 — and quoting that to six decimals dresses
#: a nonsense magnitude as a measurement. So the mismatch is stated instead, and
#: the only factor of safety printed is the one the solution reports.
CREDIBLE_FS = (0.01, 100.0)


def _mismatch_note(computed, FS):
    """What is true when the equation, evaluated on this solution's own values,
    does not return the solution.

    Both numbers are the statement when both are factors of safety — 1.752
    against 1.760 is a mismatch that can be sized by eye. A value outside
    :data:`CREDIBLE_FS` is not a factor of safety to compare, and what it is
    outside is stated in its place.
    """
    low, high = CREDIBLE_FS
    if low <= computed <= high:
        what = (f"gives a factor of safety of {computed:.6f}, and the solution "
                f"reports {FS:.6f}")
    else:
        what = (f"comes out outside the range a factor of safety can take "
                f"({low:g} to {high:g}), and the solution reports {FS:.6f}")
    return (f"Evaluated on this model's converged values the equation {what}. A "
            f"quotient that does not return the solution is not the working "
            f"behind it, and none is printed.")


def calculation(slope_data, bundle, method):
    """The factor of safety calculation the report prints, or None.

    Returns a dict carrying the slice table with the per-slice contribution
    columns added, the sums, the equation notation, and everything the section
    needs to write itself. None means the calculation could not be shown for this
    model — see :func:`_closes` and :data:`PASSIVE_COLUMNS`.
    """
    return _calculation(slope_data, bundle, method)[0]


def _calculation(slope_data, bundle, method):
    """``(calculation, note)`` — the working, or what is true instead.

    A solution whose equilibrium this module cannot work through is not a
    solution to go quiet over. Every refusal below carries the fact that
    produced it, and that fact is printed where the working would have been, so
    the two can never disagree: the note comes out of the same test that
    withheld the calculation.
    """
    import numpy as np

    method = str(method or "").lower()
    df, stage = _calc_state(bundle)
    results = bundle.get("results") or {}
    FS = _num(results.get("FS"))
    if df is None or not len(df) or FS is None or FS <= 0:
        return None, ""
    if method not in MOMENT_METHODS + FORCE_METHODS:
        return None, ""
    if "n_eff" not in df.columns or not np.all(np.isfinite(df["n_eff"].values)):
        return None, NO_BASE_NORMAL_NOTE
    if method in MOMENT_METHODS and "xo" not in df.columns:
        return None, NO_CENTER_NOTE

    A = _calc_arrays(df)
    right_facing = bool(df.attrs.get(
        "right_facing", df["y_lb"].iat[0] > df["y_rb"].iat[-1]))

    if method == "spencer":
        return _spencer_calculation(df, A, FS, stage)

    if method in MOMENT_METHODS:
        # Passive capacity contributes a resisting MOMENT here, so the moment
        # methods can show it. In the force methods it divides by F on the
        # driving side, which no quotient can print.
        res_terms, terms = _moment_terms(df, A, right_facing)
        res_key, drv_key = "m_res", "m_drv"
    else:
        if any(_any(_column(df, name)) for name in PASSIVE_COLUMNS):
            return None, PASSIVE_NOTE
        res_terms, terms = _force_terms(A)
        res_key, drv_key = "f_res", "f_drv"

    scale = max([float(np.max(np.abs(values)))
                 for _s, _sym, values in terms + res_terms])
    kept = _keep(terms, scale)
    kept_res = _keep(res_terms, scale)
    resisting = sum((sign * values for sign, _s, values in kept_res),
                    np.zeros(A["n"]))
    driving = sum((sign * values for sign, _s, values in kept),
                  np.zeros(A["n"]))
    sum_res = float(np.sum(resisting))
    sum_drv = float(np.sum(driving))
    if not np.isfinite(sum_res) or not np.isfinite(sum_drv) or sum_drv == 0:
        return None, NO_QUOTIENT_NOTE

    quotient = sum_res / sum_drv
    fo = _num(results.get("fo")) if method == "janbu" else None
    computed = quotient * fo if fo else quotient
    if not _closes(computed - FS, FS, method):
        return None, _mismatch_note(computed, FS)

    out = df.copy()
    out[res_key] = resisting
    out[drv_key] = driving

    absent = _absent_features(A, df)
    printed = [sym for _s, sym, _v in kept + kept_res]
    C = _Calc(df, A, right_facing)
    # The two moment methods print their page's quotient in named sums and then
    # evaluate those sums. That is the equilibrium the solver evaluated only
    # where the surface is a true circle, which is what lets both pages factor
    # the radius out; a composite surface is shown the general moment arms
    # instead (:func:`_circle_radius`).
    radius, true_circle = (_circle_radius(C) if method in MOMENT_METHODS
                           else (0.0, False))
    full, reduced, sentence, parts = _transcription(
        method, A, printed, absent, C, _passive_moments(kept_res),
        FS, radius if true_circle else 0.0)
    # And the named sums have to RETURN the solution before they are printed as
    # the working behind it. They are read off the equation each page publishes;
    # the sums the solver formed are read off the general moment arms. Where the
    # two disagree, the page's are not this solution's working, and the section
    # prints the arms instead (:data:`ARMS_INSTEAD`).
    #
    # On a circle the page takes every base at the radius and the solver at the
    # middle of its chord, so the named sums can differ from the solution in the
    # fifth digit. They are printed wherever that is the only difference, with
    # their own quotient, and the sentence under them gives the solution's F
    # (:func:`_named_part_close`); on a rare model the two print 0.001 apart.
    arms = ""
    if method in MOMENT_METHODS and not true_circle:
        arms = "composite"
    elif parts:
        top = sum(sign * value for sign, _n, value in parts[0])
        bottom = sum(sign * value for sign, _n, value in parts[1])
        if not (bottom and (_closes(top / bottom - quotient, quotient, method)
                            or _differs_only_at_the_chords(
                                method, C, _passive_moments(kept_res), FS,
                                radius, quotient))):
            parts, arms = (), "mismatch"

    # The three methods that march print the whole-mass balance under their
    # march, and it is a published equation like any other: equation (12) of the
    # force-equilibrium derivation, which carries the seismic force, the
    # tension-crack water force and the support this model may have none of.
    # Printed reduced-only under that number it was a citation of terms the page
    # does not stop at, so it is transcribed in full first and then reduced by
    # the same sentence every other transcription is reduced by, off the same
    # registry the evaluated quotient below it comes from.
    #
    # Passive support never reaches here: a force method carrying any returns
    # PASSIVE_NOTE above, because capacity that mobilizes with the soil divides
    # by F and stands on both sides of the quotient. Equation (12) is published
    # for active support for the same reason, and the registry's passive entries
    # publish nothing into it.
    whole_mass = None
    if method in WHOLE_MASS_BALANCE_METHODS:
        clause = _reduction(printed, WHOLE_MASS_CONSUMERS, absent)
        whole_mass = (_quotient_full(*WHOLE_MASS_CONSUMERS),
                      f"{clause}, {WHOLE_MASS_BALANCE_REDUCES}" if clause else "")

    return {
        "method": method, "slice_df": out, "FS": FS, "stage": stage,
        "whole_mass": whole_mass,
        "resisting": sum_res, "driving": sum_drv, "quotient": quotient,
        "fo": fo, "spencer": None,
        # The named sums evaluated, the radius they were taken over, and — where
        # they are not printed — why the general moment arms are printed instead.
        "parts": parts, "radius": radius if true_circle else 0.0, "arms": arms,
        "transcribed": full, "reduced": reduced, "reduction": sentence,
        "theta": _num(results.get("theta")) if method in ("corps", "lowe") else None,
        "lambda": _num(results.get("lambda")),
        "f_type": results.get("f_type") if method == "mprice" else None,
        "residuals": _mp_residuals_for(df, results) if method == "mprice" else None,
        "equation": (f"F = frac{{{_sum_notation(kept_res)}}}"
                     f"{{{_sum_notation(kept)}}}"),
        "kept": kept, "absent": absent,
        "res_key": res_key, "drv_key": drv_key,
        # Only the two that solve the base normal alongside the quotient print
        # one; the rest reach N' another way and print no such equation.
        "normal_force": (_normal_force_equations(A, method, absent)
                         if method in _NORMAL_DENOMINATOR else None),
        "equilibrium": None, "force_sums": None,
        # R is the radius of the circle on the two moment methods' pages and the
        # reinforcement force on Spencer's, and a letter that means two things
        # cannot go in one nomenclature.
        "symbols": ({"R": "radius of the circular failure surface",
                     "Δθ": "angle of arc a slice base spans, Δl/R"}
                    if method in MOMENT_METHODS and true_circle
                    else {"R": "radius of the circular failure surface"}
                    if method in MOMENT_METHODS else {}),
    }, ""


def _spencer_calculation(df, A, FS, stage):
    """Spencer's calculation, which does not end in a quotient.

    Every other method the report documents closes on a ratio of two sums, and
    that ratio IS the method: reproduce it and you have reproduced the factor of
    safety. Spencer's has no such form. F and θ are the pair at which the two
    equilibrium equations (27) and (28) both vanish, found by Newton's method,
    and the section says so rather than dividing two sums that happen to be
    lying around — which is a general horizontal balance, true of any solution,
    and no more Spencer's method than it is anybody else's.

    So this carries no ``F_R``/``F_D`` columns: those two exist to be divided.
    What takes the quotient's place, here and in the section's verification, is
    the pair of residuals, each of which has to vanish against the sum of the
    magnitudes it cancels within, or against the tolerance the Newton pair was
    driven to (:func:`_closes`).
    """
    state = _spencer_state(df)
    if state is None:
        return None, NO_INTERSLICE_NOTE
    # Passive support mobilizes with the soil and carries 1/F, which the printed
    # equations cannot show — the same exclusion the force methods make.
    if any(_any(_column(df, name)) for name in PASSIVE_COLUMNS):
        return None, PASSIVE_NOTE
    for residual, scale, what in (("R1", "scale", "force"),
                                  ("R2", "m_scale", "moment")):
        if not _closes(state[residual], state[scale], "spencer"):
            from .columns import format_residual, format_sum
            return None, (
                f"At the reported solution the {what} imbalance of the sliding "
                f"mass is {format_residual(state[residual])}, against the "
                f"{format_sum(state[scale])} the magnitudes it cancels within "
                f"come to. The solution is the pair at which it vanishes, and "
                f"no working is printed for one at which it does not.")

    absent = _absent_features(A, df)
    force_sums, force_symbols = _spencer_force_sums(A, absent)
    out = df.copy()
    out["F_h"] = state["F_h"]
    out["F_v"] = state["F_v"]
    out["q_s"] = state["Q"]
    out["y_q"] = state["y_q"]
    return {
        "method": "spencer", "slice_df": out, "FS": FS, "stage": stage,
        "spencer": state, "absent": absent,
        "equilibrium": list(SPENCER_EQUILIBRIUM),
        "force_sums": force_sums, "symbols": force_symbols,
        "transcribed": [], "reduced": [], "reduction": "",
        # No quotient, and so no columns to divide and no correction factor.
        "resisting": None, "driving": None, "quotient": None, "fo": None,
        "res_key": None, "drv_key": None, "equation": None, "kept": None,
        "theta": None, "lambda": None, "residuals": None, "normal_force": None,
        "whole_mass": None, "parts": (), "radius": 0.0, "arms": "",
    }, ""


#: How the base normal's page writes its denominator, by method: the
#: denominator, and whether the page names it. Janbu's calls it m_α and gives it
#: a line of its own — its equation (1).
#:
#: Janbu's is the only one. Bishop's page publishes a base normal too, and this
#: report does not print it: what Bishop's section solves is its equation (10),
#: which is written in N_v — the GROUP of vertical forces the base normal is
#: formed from — and never in N' itself. An equation for a quantity none of the
#: printed equations carries is a page the reader has no use for. Janbu's balance
#: is written in ΣN'·sin α, so its section prints N' where that sum is met.
_NORMAL_DENOMINATOR = {
    "janbu": ("m_α", ["m_α = cos α + frac{sin α·tan φ}{F}"]),
}


def _normal_force_equations(A, method, absent=()):
    """``(published, reduced, sentence)`` — the base-normal equation Janbu's
    section solves alongside its quotient.

    Janbu's equation (6) is printed as every other published equation in the
    section is: the page's own form first, carrying every vertical force a slice
    can take, then what is left of it on this model, with a sentence between
    saying what went. A section that printed the reduced form alone put an
    equation with the pore pressure and the reinforcement missing under the
    number a reader looks the full one up by.

    Both forms come off :data:`FORCE_TERMS` — the published one from
    :func:`_published_terms`, this model's from the terms it exercises — so the
    two cannot drift from each other or from the page, and nothing here is a
    second transcription of either.
    """
    C = _Calc(None, A)
    full_terms = _published_terms("normal")
    kept = [t for t in _equation_terms("normal", C)
            if t.always or _any(t.values(C))]
    denominator, extra = _NORMAL_DENOMINATOR[method]

    def written(terms):
        numerator = _signed_notation([(t.sign, t.symbol, None) for t in terms])
        return f"N' = frac{{{numerator}}}{{{denominator}}}"

    # The named denominator is a line of the published form and is not reprinted
    # under the reduction: nothing in this model changes it, and an equation
    # printed twice unchanged is a second thing to keep in step with the first.
    full = [written(full_terms)] + list(extra)
    reduced = [written(kept)]
    if reduced[0] == full[0]:
        return full, [], ""
    clause = _reduction([t.symbol for t in kept], ("normal",), absent)
    sentence = ("%s, so equation (6) reduces to:" % clause if clause
                else "On this model equation (6) is:")
    return full, reduced, sentence


#: What is printed above the general moment arms on a TRUE CIRCLE, where the
#: named sums of the page's own equation and the moment sums the solver formed do
#: not agree.
#:
#: Both pages publish the ACTIVE form of their equilibrium, and support that
#: mobilizes with the soil carries 1/F. On Bishop's page that support stands
#: inside the base normal, in a group of vertical forces the published equation
#: writes for the active case alone, so a model whose passive support has a
#: vertical component gets two different numerators from the two forms. The
#: Ordinary Method's numerator is the solver's own N' column and carries it
#: either way. Where the two disagree the page's sums are not this solution's
#: working, and the section prints the sums the solution was computed from and
#: says that is what it is doing.
ARMS_INSTEAD = ("On this model the named sums of equation (%s) do not return "
                "the solution. The factor of safety below is the same "
                "equilibrium in the general moment arms, which is what the "
                "solution was computed from:")

#: The arm the resisting-moment column is defined at, in the two shapes a
#: failure surface comes in. The column registry writes the general one; on a
#: circular surface it is the distance to the middle of the base's chord, written
#: in the radius the section prints and defines and the angle of arc the base
#: spans.
_BASE_SHEAR_ARM = ("·a_S", "·R cos(Δθ/2)")


def _legend_arm(legend, calc):
    """The slice table's legend, with the base shear's arm named as this surface
    has it.

    The resisting moment is ``(c·Δl + N'·tan φ)·a_S``, and ``a_S`` is the arm of
    the base shear: on a circular surface it is R·cos(Δθ/2), the distance to the
    middle of the base's chord, in the letter the section's equations print and
    its nomenclature defines. Left as ``a_S``
    there, the footnote used a symbol that report defines nowhere. On a composite
    surface the arm is not the radius, and it stays ``a_S``: that section prints
    the general moment arms, so the letter is defined where it is used.
    """
    general, circular = _BASE_SHEAR_ARM
    if not calc or not calc.get("radius"):
        return legend
    return [(label, str(text).replace(general, circular))
            for label, text in legend]


#: How closely a sum rebuilt from the PRINTED per-slice values has to close, as
#: a fraction of the sum of their magnitudes. The solver's own residual is
#: vanishingly small; a sum re-formed from values rounded to a tenth of a force
#: unit carries that rounding, and this is the size it can carry. Stated in the
#: section itself, in words, because a reader who adds the column up gets this
#: number and not zero.
PRINTED_RESIDUAL_TOLERANCE = 1e-3


def _transcribed_blocks(calc, then=()):
    """The published equations, the sentence that reduces them to this model, and
    what is left of them — the shape every method's section prints.

    ``then`` is the general moment arms, which only a composite surface is shown:
    there the base shear's arm is not the radius and the base normal makes a
    moment of its own, so the named sums the two moment pages factor the radius
    out of are not the equilibrium the solver evaluated, and the section prints
    that equilibrium in the arms instead. On a true circle the named sums ARE it,
    and the arithmetic evaluates them directly (:func:`_quotient_close`). Where
    the transcription and the model's equation are the same shape there is
    nothing to print here, and a model that drops nothing has already been shown
    its own equation.
    """
    spec = TRANSCRIPTIONS[calc["method"]]
    url = docs_url(spec.link[1]) if spec.link else ""
    blocks = [Prose(spec.lead, links=[(spec.link[0], url)] if url else [])]
    blocks += [Math(line) for line in calc["transcribed"]]
    below = list(calc["reduced"]) or list(then)
    if calc["reduction"]:
        blocks.append(Prose(calc["reduction"]))
        blocks += [Math(line) for line in below]
    # A method whose published form and model's own are the same shape has
    # nothing to say between them: ``then`` is the equation itself, printed under
    # the reduction above. Only the two moment methods print a SECOND equation
    # here, and only where the named sums are not what the solver evaluated.
    if then and (spec.evaluates or calc.get("arms") == "mismatch"):
        blocks.append(Prose(spec.evaluates if calc.get("arms") != "mismatch"
                            else ARMS_INSTEAD
                            % EVALUATED_EQUATION.get(calc["method"], "")))
        blocks += [Math(line) for line in then]
    return blocks


def _method_preamble(calc, method, figure_number=0):
    """What this method solves, ahead of the equation — one short block, in the
    method's own terms.

    ``figure_number`` is the free-body diagram the section opens on, cited by
    every method where the forces it draws are first spoken of. Zero where the
    section is built without a figure counter, and then not cited: a report that
    names Figure 0 is worse than one that names none.
    """
    from .columns import format_fs, format_residual, format_sum

    where, links = cite("Figure", figure_number)
    on_slice = f" of {where}" if where else ""
    blocks = []
    if method == "oms":
        # What the diagram is for, in the one method whose block would otherwise
        # not speak of it: the summary above states the method's assumptions,
        # and this states where the terms of the sums come from.
        blocks.append(Prose(
            f"Every sum below is formed, slice by slice, from the forces on the "
            f"slice{on_slice}.", links=links))
    elif method == "bishop":
        # Bishop's section prints no base-normal equation at all. Its equation
        # (10) is written in N_v, the group of vertical forces the base normal is
        # formed from, and the sentence that introduces the equation says so and
        # names the derivation's equation (8) for a reader who wants it. What the
        # preamble says is the same thing the Ordinary Method's does — where the
        # terms of the sums come from — so the free body is met before any of
        # them.
        blocks.append(Prose(
            f"Every sum below is formed, slice by slice, from the forces on the "
            f"slice{on_slice}.", links=links))
    elif method == "janbu":
        # Janbu's base-normal equation stands here because the balance below it
        # is written IN N': the reader meets ΣN'·sin α having just been shown
        # what N' is. It is the derivation's own — equation (6), with the m_α of
        # its equation (1) — so the number it is named by is the number a reader
        # looks it up under.
        full, reduced, sentence = calc["normal_force"]
        blocks.append(Prose(
            f"The base normal force N' comes from vertical equilibrium of the "
            f"slice{on_slice} and depends on the factor of safety itself, so it "
            f"and the quotient are solved together by iteration. As the "
            f"derivation publishes it, that equation carries every vertical "
            f"force a slice can take — equation (6) of the derivation, whose "
            f"denominator m_α is its equation (1):", links=links))
        blocks.extend(Math(line) for line in full)
        # And then this model's, the same discipline the quotient below is held
        # to: the page's equation, what this model drops, what is left.
        if reduced:
            blocks.append(Prose(sentence))
            blocks.extend(Math(line) for line in reduced)
        blocks.append(Prose(
            "Every N' below is that value at the converged factor of safety, so "
            "the sums formed from it return the F it was evaluated at."))
    elif method in ("corps", "lowe"):
        theta = calc.get("theta")
        stated = (f", averaging {theta:.2f} degrees on this surface"
                  if theta is not None else "")
        blocks.append(Prose(
            f"The interslice forces on the slice{on_slice} are taken at an "
            f"inclination θ that the method's own convention fixes from the "
            f"geometry{stated}. The solver marches the slices at a trial factor "
            f"of safety and adjusts it until the interslice force left over at "
            f"the far end is zero.", links=links))
        blocks.extend(_transcribed_blocks(calc))
    elif method == "mprice":
        lam = calc.get("lambda")
        half = calc.get("f_type") != "constant"
        blocks.append(Prose(
            f"The interslice forces on the slice{on_slice} are inclined at a θ "
            f"that varies along the surface. Equation (2) of the derivation "
            f"fixes it at every slice boundary j from a prescribed interslice "
            f"force function f and a single scalar λ, and equation "
            f"({'4' if half else '3'}) is the function this solution was solved "
            f"with" +
            (", in which x_L and x_R are the ends of the failure surface"
             if half else "") + ":", links=links))
        blocks.append(Math("tan θ_j = λ·f(x_j)"))
        blocks.append(Math("f(x_j) = sin(π·frac{x_j − x_L}{x_R − x_L})"
                           if half else "f(x_j) = 1"))
        blocks.append(Prose(
            (f"λ = {lam:.4f} at the converged solution. "
             if lam is not None else "") +
            f"λ and F are solved together so that force and moment "
            f"equilibrium of the whole sliding mass are satisfied at once."))
        blocks.extend(_transcribed_blocks(calc))
    elif method == "spencer":
        state = calc["spencer"]
        blocks.append(Prose(
            f"Spencer's method lumps the interslice forces on each slice into a "
            f"single resultant Q acting at the constant inclination θ, so that "
            f"force and moment equilibrium of the whole sliding mass are two "
            f"equations in the two unknowns F and θ. F_h and F_v are the sums "
            f"of the forces on the slice{on_slice} other than the base normal, "
            f"the base shear and the interslice forces, as equations (1) and "
            f"(2) of the derivation write them:", links=links))
        blocks.extend(calc["force_sums"])
        blocks.append(Prose(
            "Equations (23) and (24) give Q on each slice from them and from "
            "the strength mobilized on its base:"))
        blocks.append(Math(
            "Q = [−F_v·sin α − F_h·cos α − frac{c·Δl}{F} + "
            "(F_v·cos α − F_h·sin α + u·Δl)·frac{tan φ}{F}]·m_α"))
        blocks.append(Math(
            "m_α = frac{1}{cos (α − θ) + sin (α − θ)·frac{tan φ}{F}}"))
        blocks.append(Prose(
            "There is no equation for F: it appears inside Q, in the mobilized "
            "cohesion c·Δl/F and the friction tan φ/F, and again with θ in m_α. "
            "A trial pair (F, θ) fixes Q on every slice."))
        blocks.append(Prose(
            "F_h, F_v, Q and y_Q are columns F_h, F_v, Q_s and y_Q of the slice "
            "table; each row's Q follows from that row through the two "
            "equations above, at the converged F and θ."))
        if state["right_facing"]:
            # The moment equation is written for a slice of a left-facing
            # slope, so a right-facing section is solved as its mirror image.
            # Which quantities have to be mirrored to reproduce a row, and which
            # are ALREADY mirrored, is the whole content of this paragraph:
            # α, c and tan φ are printed as the slope has them, and the solver
            # negates them for the mirror; F_h and F_v are formed AFTER that
            # negation — the horizontal forces summed into F_h have already
            # changed sign — so they, and the Q and y_Q that follow from them,
            # go into equations (23) and (24) exactly as printed. Naming the
            # horizontal forces among the reversals had them reversed twice.
            blocks.append(Prose(
                "The derivation is written for a slice of a left-facing slope; "
                "this slope faces right and is solved as its mirror image. α, "
                "c and tan φ enter the equations above with their signs "
                "reversed. F_h, F_v, Q_s and y_Q are the mirrored slice's own "
                "values and enter as printed. The factor of safety, a ratio, "
                "is unaffected."))
    return blocks


#: The magnitudes a closure ratio is spoken in. A residual is one part in some
#: number of these; the word is what makes the size of that number readable.
_MAGNITUDES = ((1e12, "trillion"), (1e9, "billion"),
               (1e6, "million"), (1e3, "thousand"))

#: The small counts, spelled. "One part in a billion" and "one part in eight
#: billion" are sentences; "1e9" and "8e9" are not.
_SPELLED = {1: "a", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six",
            7: "seven", 8: "eight", 9: "nine", 10: "ten"}


def _closure_phrase(residual, scale):
    """How small ``residual`` is against ``scale``, as "one part in eight
    billion".

    A residual is only ever small compared with something. The count is one
    figure — the sentence is an order of magnitude, and the exact ratio is
    available to anyone who divides the two numbers printed beside it.
    """
    size, against = abs(float(residual)), abs(float(scale))
    if not size or not against:
        return ""
    ratio = against / size
    for unit, word in _MAGNITUDES:
        if ratio >= unit:
            count = round(ratio / unit)
            spelled = _SPELLED.get(count, f"{count:,}")
            return f"one part in {spelled} {word}"
    return f"one part in {round(ratio):,}"


def _spencer_close(calc, table_number, bookmark):
    """How Spencer's calculation ends: the pair the iteration reached, and each
    of the two equilibrium equations evaluated there.

    This is what the other methods' arithmetic is — the last line of the working,
    the one a reviewer checks the answer on. There it is a division; here it is
    the two equations balancing, because the solution was found by driving them
    to zero and not by evaluating a formula. So each is printed the way the
    quotient is: the equation, the number it comes out at, and the size of the
    sums that number cancels within — a residual against no scale is a digit a
    reader has no way to judge. Both are re-formable from the printed table, and
    the section says which columns.
    """
    from .columns import format_fs, format_residual, format_sum

    state = calc["spencer"]
    fs = format_fs(state["FS"])
    where = f"Table {table_number}" if table_number else "the slice table"
    link = [(where, f"#{bookmark}")] if table_number else []
    # The count belongs to the method, not to the section: run a search per
    # method and each solves on its own critical surface with its own slices.
    # Every other method's arithmetic states it where its sums are taken; this
    # one has no such sum, so it is stated on the column that is added up.
    n_slices = len(calc["slice_df"])
    blocks = [Prose(
        f"The iteration converged at F = {fs} with θ = {state['theta']:.2f} "
        f"degrees. The force equation is the Q_s column of {where} added up "
        f"over the {n_slices} slices, printed as the total at the foot of that "
        f"column:",
        bold=[fs], links=link)]
    blocks.append(Math(f"R_1 = sum{{Q}} = {format_residual(state['R1'])}"))
    blocks.append(Prose(
        f"That is {_closure_phrase(state['R1'], state['scale'])} of the "
        f"{format_sum(state['scale'])} the magnitudes of Q come to. The moment "
        f"equation weights the same column by x_c — the x_b of equation (28) — "
        f"and by y_Q, at the θ above:"))
    blocks.append(Math(
        f"R_2 = sum{{Q·(x_b·sin θ − y_Q·cos θ)}} = "
        f"{format_residual(state['R2'])}"))
    if _moment_arms_vanish(state):
        blocks.append(Prose(
            f"Q acts along a line through the coordinate origin on every slice "
            f"of this surface, so its moment about that origin vanishes term by "
            f"term; the terms come to {format_sum(state['m_scale'])} in total, "
            f"and the moment equation is satisfied identically rather than by "
            f"cancellation. Sums re-formed from the printed, rounded columns "
            f"carry that rounding and close to within a thousandth of the force "
            f"total above."))
    else:
        blocks.append(Prose(
            f"That is {_closure_phrase(state['R2'], state['m_scale'])} of the "
            f"{format_sum(state['m_scale'])} its moment terms come to. Sums "
            f"re-formed from the printed, rounded columns carry that rounding "
            f"and close to within a thousandth of these totals."))
    return blocks


def _moment_arms_vanish(state):
    """Does Q act along a line through the coordinate origin on every slice?

    The moment of Q about the origin is ``Q·(x_b·sin θ − y_Q·cos θ)``, which is
    zero exactly when its line of action passes through that origin. Where that
    happens on every slice the moment terms sum to nothing while the forces they
    are formed from do not, and the moment equation is satisfied identically —
    which is a different statement from a residual that cancels, and the reason
    the ratio of the two is not one to make.
    """
    floor = CALC_SAFETY_FACTOR * _solver_tolerance("spencer")
    return abs(state["m_scale"]) <= floor < abs(state["scale"])


def _calculations_section(calc, slope_data, table_number, unit_labels,
                          bookmark=SLICE_TABLE_BOOKMARK, counter=None):
    """The Calculations section: what the method solves, the equation, the sums,
    the arithmetic, the factor of safety.

    ``bookmark`` is the slice table this method's per-slice terms are columns of.
    A report that documents several methods carries a slice table for each, and a
    cross-reference has to land on the one whose numbers the sums came from.

    The blocks are built before any of them is placed, because the nomenclature
    in the middle of the section has to be drawn from ALL of them — including the
    arithmetic below it.
    """
    method = calc["method"]
    label = method_label(method)
    sec = Section("Calculations")

    # --- the slice the equations are written about ---
    #
    # The section heads on the free body the derivation draws, so every symbol
    # below meets its picture before it is used rather than a page or a browser
    # away from it. It is the first block of the section and the section is only
    # built where the working is: a method whose equilibrium cannot be worked
    # through gets no diagram, because it gets no Calculations section.
    diagram = force_diagram(method)
    figure_number = 0
    if diagram:
        figure_number = counter.next_figure() if counter is not None else 0
        sec.blocks.append(Figure(
            diagram, f"Forces on a slice — {label}", figure_number,
            source=f"{method} force diagram",
            width_in=force_diagram_width(method)))

    preamble = _method_preamble(calc, method, figure_number)

    url = method_doc_url(method)
    # Three methods print an equation their own derivation does not publish, and
    # say so: what reaches their solution is a slice-by-slice march, and the
    # quotient under it is a balance that holds because the march closed.
    if method in WHOLE_MASS_BALANCE_METHODS:
        intro = (f"The slice-by-slice sweep that reaches this solution is the "
                 f"derivation published for {label}, in the symbols of the "
                 f"XSLOPE documentation; the numbers below are the converged "
                 f"values.")
    else:
        intro = (f"The equations below are in the symbols of the derivation "
                 f"published for {label} in the XSLOPE documentation; the "
                 f"numbers in them are the converged values.")
    # What the model does not carry is stated once, in the sentence that reduces
    # the published equations to it. Saying it here as well would say it twice,
    # the first time about equations the reader has not reached yet.
    if calc["stage"]:
        intro += (f" The governing stage is {calc['stage']}, and every number "
                  f"below is that stage's.")
    sec.blocks.append(Prose(intro, links=[(label, url)] if url else []))

    # --- the equation, or the two equations the solution is the root of ---
    #
    # Every method but one closes on a quotient, and that quotient IS the method.
    # Spencer's does not: F and θ are the pair at which two equilibrium equations
    # both vanish, which is how the derivation presents it and the only honest
    # thing to print.
    #
    # The published equation comes first and this model's below it. The three
    # that march print two such pairs: the per-slice equations (6) and (7) the
    # march solves, transcribed in the preamble where the march is described,
    # and here the whole-mass balance those sum to — equation (12) of the same
    # derivation, published in full and then reduced to this model exactly as
    # Janbu's section prints the identical balance under its own page's number.
    equation = []
    if calc["equation"] and method not in WHOLE_MASS_BALANCE_METHODS:
        # The general moment arms are printed for a composite surface only; on a
        # true circle the page's own named sums are the equilibrium the solver
        # evaluated, and the arithmetic evaluates them.
        arms = [] if calc.get("parts") else [calc["equation"]]
        equation.extend(_transcribed_blocks(calc, then=arms))
    elif calc["equation"]:
        # Where the quotient below comes from, said where it is used. Printed
        # bare under a march it is not the solution of, it read as an equation
        # arriving from nowhere.
        equation.append(Prose(WHOLE_MASS_BALANCE_LEAD, links=[
            (WHOLE_MASS_BALANCE_PHRASE, docs_url(WHOLE_MASS_BALANCE_PAGE))]))
        published, sentence = calc["whole_mass"]
        equation.append(Math(published))
        if sentence:
            equation.append(Prose(sentence))
        # A model that drops nothing has already been shown its own equation:
        # the published form IS this model's, and printing it twice would say so
        # twice.
        if sentence or calc["equation"] != published:
            equation.append(Math(calc["equation"]))
    else:
        equation.append(Prose(
            "Substituting Q and y_Q into the equilibrium of the whole sliding "
            "mass gives equations (27) and (28) of the derivation, two "
            "equations in the two unknowns. R_1 is the force imbalance and R_2 "
            "the moment imbalance, and the solution is the pair (F, θ) at which "
            "both are zero:"))
        equation.extend(Math(line) for line in calc["equilibrium"])
        equation.append(Prose(
            "F and θ are iterated together: each trial pair recomputes both "
            "sums, and the pair is adjusted until both vanish."))

    # --- what the solution came out at ---
    close = (_spencer_close(calc, table_number, bookmark)
             if calc["equation"] is None
             else _quotient_close(calc, table_number, bookmark, unit_labels))

    # --- what every letter means ---
    #
    # An equation printed without its nomenclature is a wall the reader either
    # already knows how to climb or does not. Only the symbols the section's own
    # equations carry are defined, and the ones that are slice-table columns are
    # marked as such, so a reader who wants a value knows to go to the table.
    #
    # Every equation the section PRINTS, which is why the whole of it is built
    # before this point: the preamble's, the equation itself, and the arithmetic
    # that closes it — Janbu's f_o line and Morgenstern-Price's two residuals are
    # down there, and drawing the nomenclature from the equation alone left their
    # letters standing in the section undefined. Nothing that is not printed goes
    # into the pool: calc["normal_force"] on Spencer's section, which prints no
    # such equation, put in a row for the distributed load under both of the
    # letters the two derivations give it.
    symbols = equation_symbols(
        " ".join(b.notation for b in preamble + equation + close
                 if b.kind == "math"),
        calc["slice_df"], unit_labels, calc.get("symbols"))
    nomenclature = []
    if symbols:
        where = f"Table {table_number}" if table_number else "the slice table"
        nomen_number = counter.next_table() if counter is not None else 0
        nomen_where, links = cite("Table", nomen_number)
        # The slice table's own cross-reference lands on the bookmark that names
        # THIS method's table, not on the number alone: a report of several
        # methods carries one slice table each.
        links = links + ([(where, f"#{bookmark}")] if table_number else [])
        defined_in = (f"are defined in {nomen_where}" if nomen_where
                      else "are defined below")
        nomenclature.append(Prose(
            f"The symbols used above {defined_in}. Those that are columns of "
            f"{where} carry a value for every slice.",
            links=links))
        nomenclature.append(Table(
            ["Symbol", "Meaning"], [[s, m] for s, m in symbols],
            f"Nomenclature — {label}", nomen_number))

    sec.blocks.extend(preamble + equation + nomenclature + close)
    return sec


#: Which of its derivation's equations each method's arithmetic evaluates.
#:
#: The two moment methods evaluate the quotient they printed in named sums; the
#: force methods the balance they printed whole. A composite surface is evaluated
#: in the general moment arms instead — one page numbers those (8a) and the other
#: publishes them without a number — so the sentence there names no equation.
EVALUATED_EQUATION = {"oms": "8", "bishop": "10", "janbu": "7",
                      "corps": "12", "lowe": "12", "mprice": "12"}

def _evaluated_intro(number):
    """The sentence that turns a printed equation into the numbers under it.

    One sentence for every method, because it says the one thing true of all of
    them: the equation above holds at the solution, and what follows is that
    equation with the solved values in it.

    An empty ``number`` names no equation, which is what the general moment arms
    are evaluated under: one page numbers them (8a) and the other publishes them
    without a number, and the section directly above has just said that the
    named sums of the numbered equation are not this solution's working. Naming
    it here contradicted that two pages later.
    """
    what = f"equation ({number})" if number else "the balance"
    return (f"Once the converged factor of safety is known, {what} can be "
            f"evaluated with the solved values.")


def _named_part_close(calc, where, links, unit_labels):
    """The two moment methods' arithmetic: each named sum of their page's own
    quotient evaluated, and the quotient of those numbers.

    The parts are the equation the section printed two paragraphs above, so the
    answer is checked against the equation that was shown rather than against a
    second one written in another page's moment arms. Each is a moment about the
    center of rotation over the radius, which is what the printed line for it
    says it is and what the slice table's own moment columns add up to.
    """
    from .columns import BY_KEY, format_fs, format_sum, unit_label

    numerators, driving = calc["parts"]
    res_col = BY_KEY.get(calc["res_key"])
    drv_col = BY_KEY.get(calc["drv_key"])
    unit = unit_label(res_col, unit_labels) if res_col is not None else ""
    blocks = []
    number = EVALUATED_EQUATION.get(calc["method"], "")
    said = _evaluated_intro(number)
    said += (f" Summed over the {len(calc['slice_df'])} slices, the named sums "
             f"are:")
    blocks.append(Prose(said))
    blocks += [Math(f"{name} = {format_sum(value)}")
               for _sign, name, value in list(numerators) + list(driving)]
    top = sum(sign * value for sign, _n, value in numerators)
    bottom = sum(sign * value for sign, _n, value in driving)
    # The named sums' own quotient: on a circle it can differ from the solution
    # in the fifth digit, and on a rare model print 0.001 away from it. The
    # sentence below gives the solution's F.
    blocks.append(Math(
        f"F = frac{{{_signed_notation(numerators)}}}"
        f"{{{_signed_notation(driving)}}} = "
        f"frac{{{format_sum(top)}}}{{{format_sum(bottom)}}} = "
        f"{format_fs(top / bottom)}"))
    # Equation (8) takes every base at the radius; the slices are chords, and
    # their moments are taken at each chord's middle (:func:`_circle_radius`).
    if where and res_col is not None and drv_col is not None:
        in_units = f", in {unit}," if unit else ""
        blocks.append(Prose(
            f"Equation ({number}) takes every slice base at the radius R. Each "
            f"base is the chord of its arc, and the forces on it act at the "
            f"middle of the chord, R cos(Δθ/2) from the center of rotation, "
            f"where Δθ = Δl/R is the angle of arc the base spans. Columns "
            f"{res_col.label} and {drv_col.label} of {where} are each slice's "
            f"moments about the center{in_units} with the base forces at that "
            f"distance; their sums give F = {format_fs(calc['FS'])}.",
            links=links))
    return blocks


def _quotient_close(calc, table_number, bookmark, unit_labels):
    """How every method but Spencer's ends: the two sums, the division, and — for
    the methods that carry one — the correction or the second residual."""
    from .columns import BY_KEY, format_fs, format_residual, format_sum, unit_label

    # --- the sums, and where their per-slice terms are ---
    res_col = BY_KEY.get(calc["res_key"])
    drv_col = BY_KEY.get(calc["drv_key"])
    unit = unit_label(res_col, unit_labels) if res_col is not None else ""
    n_slices = len(calc["slice_df"])
    where = f"Table {table_number}" if table_number else ""
    links = [(where, f"#{bookmark}")] if where else []
    # The two moment methods close on their own page's named sums, evaluated.
    if calc.get("parts"):
        return _named_part_close(calc, where, links, unit_labels)

    blocks = []
    # A moment method that reaches here is being shown the general moment arms
    # (:data:`calc["arms"]`), and the sums below are those arms — not the
    # method's own numbered equation, whose named sums the section has either
    # replaced for a composite surface or just said do not return this solution.
    # So the sentence names no equation on that branch.
    evaluated = _evaluated_intro(
        "" if calc.get("arms") else EVALUATED_EQUATION.get(calc["method"], ""))
    if where and res_col is not None and drv_col is not None:
        in_units = f", both in {unit}" if unit else ""
        blocks.append(Prose(
            evaluated +
            f" Each slice's contribution to the two sums is a column of "
            f"{where}: {res_col.label} is the resisting term and "
            f"{drv_col.label} is the net driving term{in_units}. Summed over "
            f"the {n_slices} slices:", links=links))
    else:
        blocks.append(Prose(
            f"Summing the per-slice terms over the {n_slices} slices:"))

    blocks.append(Math(
        f"F = frac{{{format_sum(calc['resisting'])}}}"
        f"{{{format_sum(calc['driving'])}}}"))
    if calc["fo"]:
        blocks.append(Math(f"F = {format_fs(calc['quotient'])}"))
        blocks.append(Prose(
            "Janbu's correction factor f_o compensates for the neglected "
            "interslice shear. Equation (4) of the derivation reads it from the "
            "method's chart fit for this surface's depth-to-length ratio and "
            "the soil type, and equation (5) applies it to the factor of safety "
            "above:"))
        blocks.append(Math(
            f"F_corr = f_o·F = {format_sum(calc['fo'])}·"
            f"{format_fs(calc['quotient'])} = {format_fs(calc['FS'])}"))
    else:
        blocks.append(Math(f"F = {format_fs(calc['FS'])}"))

    # --- Morgenstern-Price: the moment condition the force balance is solved
    # jointly with, and what each residual came out at ---
    residuals = calc.get("residuals")
    if residuals is not None:
        # The march above was transcribed from another page, and this equation
        # is the method's own derivation again: the sentence links it, so the
        # number in it resolves where it belongs and not on the last page named.
        blocks.append(Prose(
            "The moment of the whole sliding mass about the coordinate origin "
            "closes at the same (F, λ). Equation (8) of the derivation is the "
            "moment about that origin of one force acting on the mass, with "
            "global components (F_x, F_y) at the point (x_F, y_F):",
            links=[("the derivation", method_doc_url(calc["method"]))]))
        blocks.append(Math("M_O = x_F·F_y − y_F·F_x"))
        blocks.append(Prose(
            "Summed over every force on every slice it vanishes at the "
            "solution, as does the interslice force left at the far end of the "
            "sweep:"))
        blocks.append(Math(f"Z_n = {format_residual(residuals[0])}"))
        blocks.append(Math(f"sum{{M_O}} = {format_residual(residuals[1])}"))
    return blocks


def _crossings_section(slope_data, slice_df, results, named, label, counter):
    """Where one method's surface crosses each reinforcement line, the tension
    the line can develop there, what limits it, and the force applied.

    The slice table totals the reinforcement on each slice base; it does not say
    which line a force came from, how much of the line's capacity reached the
    surface, or why. This table does, one row per crossing, from the records
    :func:`xslope.slice.generate_slices` keeps (:mod:`xslope.crossings`). A model
    without reinforcement lines gets no section.
    """
    from .crossings import DEFINITIONS, HEADERS, crossing_table
    fs = _num(results.get("FS"))
    made = crossing_table(slice_df, slope_data, fs, _unit_labels(slope_data))
    if made is None:
        return None
    headers, rows, found = made
    # Named for the crossings: "Reinforcement Forces" is the finite element
    # section's subsection, the forces along each bar.
    sub = Section("Reinforcement Forces at the Crossings")
    uncrossed = found["uncrossed"]
    if not rows:
        sub.blocks.append(Prose(
            f"The {named} crosses none of the reinforcement lines, so the "
            f"reinforcement applies no force to it."))
        return sub
    number = counter.next_table()
    where, links = cite("Table", number)
    text = (f"{where} lists each point where the {named} crosses a "
            f"reinforcement line, the tension available in the line there, and "
            f"the force applied to the sliding mass. The available tension is "
            f"the line's capacity envelope at the crossing: Tmax, unless the "
            f"crossing is close enough to an end that the pullout resistance "
            f"between that end and the crossing, with any end anchorage, "
            f"develops less. The last column names the term that governs.")
    if found["passive"] and fs is not None:
        text += (f" A passive line is mobilized with the soil, so the force "
                 f"applied is its available tension divided by the factor of "
                 f"safety, F = {fs:.3f}.")
    if uncrossed:
        they = "it applies" if len(uncrossed) == 1 else "they apply"
        text += (f" The {named} does not cross {_join(uncrossed)}, so {they} "
                 f"no force to it.")
    sub.blocks.append(Prose(text, links=links))
    keep = {"Appl", "Available T", "Applied force", "Limited by"}
    legend = [(shown, d) for h, shown, d in zip(HEADERS, headers, DEFINITIONS)
              if h in keep]
    sub.blocks.append(Table(headers, rows,
                            f"Reinforcement forces at the {named} — {label}",
                            number, legend=legend))
    return sub


def _method_section(slope_data, bundle, note, method, opts, counter, figure_dir,
                    progress=None):
    """Everything the report says about ONE method, under that method's heading.

    A report that documents several methods is this section repeated, and the
    heading is the method's name — a reader who opens the document at a slice
    table must never have to page backwards to learn whose numbers are on it. The
    figures and tables inside carry the name for the same reason, and take their
    numbers from the report-wide counter, so the sequence runs unbroken through
    however many methods there are.

    **The search belongs here, not above.** A search finds the critical surface
    FOR A METHOD: run the same model under Spencer and under Bishop and the two
    searches settle on different surfaces. Documenting one search above all the
    method blocks said that every method below shared it, which is true only when
    one method was run. Each block now carries the search that produced ITS
    surface, and a method the report solved on another method's surface says so
    instead.
    """
    label = method_label(method)
    sec = Section(label)
    summary = method_summary(method)
    if summary:
        sec.blocks.append(Prose(summary))
    if bundle is None:
        # The note is a whole sentence and names the method itself; the heading
        # above it does too, so it is printed as it stands.
        sec.blocks.append(Prose(note))
        return sec

    results = bundle.get("results") or {}
    slice_df = bundle.get("slice_df")
    # A yield coefficient run was solved at k = k_y, and its figures say so.
    ky_info = bundle.get("yield")
    from .seismic import model_at
    sd_run = (model_at(slope_data, ky_info["k_y"]) if ky_info
              else slope_data)

    # --- the search that found THIS method's surface ---
    if opts["lem_search"] and bundle.get("search"):
        search = _search_section(slope_data, bundle, opts, counter, figure_dir,
                                 method, progress)
        if search is not None:
            sec.children.append(search)

    res = Section("Results")

    # Whether this method's surface was SEARCHED for or entered decides how the
    # answer may be described. "Critical" means least of a family, which is a
    # word a search earns; a factor of safety on a surface the user drew is the
    # factor of safety of that surface and of nothing else.
    searched = bool(bundle.get("search"))
    named = "critical surface" if searched else "specified surface"

    # The figure is rendered ahead of the sentence that reports the answer, so
    # that sentence can name the figure the surface is drawn on.
    figure = None
    if opts["lem_solution_figure"] and slice_df is not None:
        fpath = os.path.join(figure_dir, f"solution_{method or 'lem'}.png")

        def draw(fig):
            from .plot import plot_solution
            plot_solution(sd_run, slice_df, bundle.get("failure_surface"),
                          results, fig=fig, show_title=False,
                          style=opts.get("style"))

        if progress:
            progress(f"the {named} — {label}")
        if _render(draw, fpath, opts):
            figure = Figure(
                fpath,
                f"{named.capitalize()} and slice forces — {label}",
                # The source names what the figure IS, not what this run's
                # surface is called, so a caller looking for a method's solution
                # plot finds it whether or not that method searched.
                counter.next_figure(), source=f"{method} solution surface")
    where, links = cite("Figure", figure.number if figure is not None else 0)

    fs = _num(results.get("FS"))
    if fs is not None and ky_info:
        surface = f"the {named} of {where}" if where else f"the {named}"
        k_y = f"{ky_info['k_y']:.4f}"
        text = (f"{label} gives a seismic yield coefficient of k_y = {k_y} on "
                f"{surface}, where the factor of safety is {fs:.3f} at k = k_y.")
        if not searched:
            text += (" No search was performed: this yield coefficient is for the "
                     "surface entered in the input and is not a minimum over any "
                     "family of surfaces.")
        res.blocks.append(Prose(
            text + (f" {note}" if note else ""), bold=[k_y], links=links))
    elif fs is not None:
        surface = f"the {named} of {where}" if where else f"the {named}"
        text = f"{label} gives a factor of safety of {fs:.3f} on {surface}."
        if not searched:
            text += (" No search for a critical surface was performed: this "
                     "factor of safety is for the surface entered in the input "
                     "and is not a minimum over any family of surfaces.")
        res.blocks.append(Prose(
            text + (f" {note}" if note else ""),
            bold=[f"{fs:.3f}"], links=links))
    elif figure is not None:
        text = (f"{where} draws the {named} with the force on the base of each "
                f"slice.")
        if not searched:
            text += (" The surface is the one entered in the input; no search "
                     "for a critical surface was performed.")
        res.blocks.append(Prose(text + (f" {note}" if note else ""), links=links))

    warns = results.get("warnings") or []
    if warns:
        res.blocks.append(Prose(
            "The solution reported the following admissibility notes, where the "
            "computed stresses depart from what the method assumes:"))
        res.blocks.append(Bullets([str(w) for w in warns]))

    if figure is not None:
        res.blocks.append(figure)
    sec.children.append(res)

    # --- the reinforcement force at each crossing of this surface ---
    if opts["lem_crossings"] and slice_df is not None:
        crossings = _crossings_section(slope_data, slice_df, results, named,
                                       label, counter)
        if crossings is not None:
            sec.children.append(crossings)

    # --- rapid drawdown ---
    if opts["lem_rapid"]:
        family = _surface_family(slice_df, slope_data)
        rapid = _rapid_section(
            results, counter, slope_data, slice_df,
            surface=(f"{'critical' if searched else 'specified'} "
                     f"{'circle' if family == 'circular' else 'surface'}"))
        if rapid is not None:
            sec.children.append(rapid)

    # --- two-stage seismic ---
    if opts["lem_seismic2"]:
        family = _surface_family(slice_df, slope_data)
        seismic2 = _seismic2_section(
            results, counter, sd_run, slice_df,
            surface=(f"{'critical' if searched else 'specified'} "
                     f"{'circle' if family == 'circular' else 'surface'}"))
        if seismic2 is not None:
            sec.children.append(seismic2)

    # --- the yield coefficient ---
    if opts["lem_ky"] and ky_info:
        family = _surface_family(slice_df, slope_data)
        ky_sec = _ky_section(
            ky_info, results, counter,
            noun="circle" if family == "circular" else "surface")
        if ky_sec is not None:
            sec.children.append(ky_sec)

    # --- slice table and calculations ---
    # The calculation is worked out first: it adds the per-slice terms of the
    # factor of safety equation to the table, which is how the section can point
    # at a column instead of walking the reader through fifteen slices.
    calc, calc_note = None, ""
    if opts["lem_calculations"]:
        try:
            calc, calc_note = _calculation(slope_data, bundle, method)
        except Exception:
            import traceback
            traceback.print_exc()
    table_df = calc["slice_df"] if calc is not None else slice_df

    bookmark = f"{SLICE_TABLE_BOOKMARK}_{method}"
    table_number = 0
    if opts["lem_slice_table"] and table_df is not None:
        from .columns import slice_table, slice_totals
        headers, rows, legend = slice_table(table_df, _unit_labels(slope_data))
        legend = _legend_arm(legend, calc)
        totals = slice_totals(table_df)
        sub_tab = Section("Slice Table")

        # The key to the table's first column, immediately above it: the same
        # plot the results section carries, framed on the sliced mass alone and
        # with every slice labeled, so a row of the table can be found on the
        # section it describes. It is drawn — and the table's own number taken —
        # before the paragraph that introduces the two, which cites both.
        key = None
        if opts["lem_slice_key"]:
            kpath = os.path.join(figure_dir, f"slice_key_{method or 'lem'}.png")

            # The size the plot sets its numbers at is what decides how wide the
            # key is printed, so it is read off the figure that was drawn rather
            # than assumed: the autosizer takes them down as the slices crowd,
            # and a width picked without it prints a crowded key unreadable.
            label_pt = []

            def draw_key(fig):
                from .plot import plot_solution
                plot_solution(slope_data, table_df, bundle.get("failure_surface"),
                              results, fig=fig, show_title=False,
                              slice_numbers=True, frame="slices",
                              style=opts.get("style"))
                fig.canvas.draw()
                label_pt.append(min(
                    (t.get_fontsize() for ax in fig.axes for t in ax.texts
                     if t.get_gid() == "SLICE_NUMBER"), default=0.0))

            if progress:
                progress(f"the slice key — {label}")
            if _render(draw_key, kpath, opts, figsize=SLICE_KEY_SIZE):
                # Drawn small and printed to the size its numbers need
                # (:func:`slice_key_width`). At the text width every other plot
                # takes, a picture of fifteen numbered slices cost a sheet of its
                # own — the landscape table it keys cannot share a page with it.
                key = Figure(
                    kpath, f"Slice numbering for the table below — {label}",
                    counter.next_figure(), source=f"{method} slice key",
                    width_in=slice_key_width(label_pt[0] if label_pt else 0.0))

        table_number = counter.next_table()
        table_where, links = cite("Table", table_number)
        key_where, key_links = cite("Figure", key.number if key is not None else 0)
        links = links + key_links
        numbered = f", numbered as in {key_where}" if key_where else ""
        sub_tab.blocks.append(Prose(
            f"The geometry, forces and strengths of every slice on the {named} "
            f"as solved by {label} are listed in {table_where}{numbered}. "
            f"Forces are per unit thickness of section.", links=links))
        if key is not None:
            sub_tab.blocks.append(key)
        sub_tab.blocks.append(Table(
            headers, rows, f"Slice data — {label}", table_number,
            landscape=True, legend=legend, bookmark=bookmark,
            # Every column holds one short number, so the report's own policy
            # centers them all; nothing here has to say so. The totals are the
            # sums the calculations divide, at the foot of the table the terms
            # came from.
            totals=totals))
        sec.children.append(sub_tab)

    if calc is not None:
        # The force diagram is a figure like any other as far as a caller
        # counting them is concerned, even though it is drawn by hand and shipped
        # rather than rendered here.
        if progress and force_diagram(method):
            progress(f"the force diagram — {label}")
        sec.children.append(_calculations_section(
            calc, slope_data, table_number, _unit_labels(slope_data), bookmark,
            counter))
    elif calc_note:
        # A method whose equilibrium cannot be worked through says what is true
        # of it instead, at the foot of its own block — where the working would
        # have stood. A factor of safety with nothing after it reads as an
        # omission, and a passive model's is not one.
        (sec.children[-1] if sec.children else sec).blocks.append(
            Prose(calc_note))
    return sec


def _lem_section(slope_data, solutions, opts, counter, figure_dir, progress=None):
    bundle = select_bundle(solutions, opts.get("method"))
    if bundle is None:
        return None
    methods = featured_methods(solutions, opts)

    sec = Section("Limit Equilibrium Analysis", anchor=section_anchor(LEM_ANCHOR))
    # A yield coefficient run finds k instead of reading it, and its factor of
    # safety is 1 by construction: the inputs, the loads, and the comparison
    # table all say so.
    ky = bool(bundle.get("yield"))
    # The definition is the ratio the LEM overview publishes — F = s/τ, the
    # available strength over the shear the surface has to carry to stand. A
    # factor the strength is DIVIDED by until the mass fails is the strength
    # reduction method's definition, and this section is not that method.
    sec.blocks.append(Prose(
        "The stability of the section was evaluated by the method of slices. The "
        "factor of safety is the ratio of the shear strength available along the "
        "failure surface to the shear required along it to hold the sliding mass "
        "in static equilibrium."))

    # --- engine inputs ---
    #
    # A circle a search started from and a circle that IS the analysis are the
    # same row of the input sheet and two different statements about the answer,
    # so the row says which it was.
    any_search = any((select_bundle(solutions, m) or {}).get("search")
                     for m in methods)
    # What the model says about water, read once: the inputs figure's caption,
    # the materials block and the loads section are all written from it, so they
    # cannot disagree about whether this section has water in it.
    feats = water_features(slope_data)
    items = [(("Method" if len(methods) == 1 else "Methods") + " reported in detail",
              _join([method_label(m) for m in methods]))]
    # The number of slices is a shared input only where the featured methods
    # share a surface. Run a search per method and each finds its own critical
    # circle, cut into its own number of slices; one of those counts printed
    # here as the section's is false of every other method the section documents.
    # Where they agree — a single method, or several on one specified surface —
    # it is the one count and it stands. Where they do not, the row goes: every
    # method's own Calculations state the count its own sums were formed over.
    counts = {len(b["slice_df"]) for b in
              (select_bundle(solutions, m) for m in methods)
              if b is not None and b.get("slice_df") is not None}
    if len(counts) == 1:
        items.append(("Slices", str(counts.pop())))
    circular = bool(slope_data.get("circular"))
    items.append(("Surface family", "circular" if circular else "non-circular"))
    if circular and slope_data.get("circles"):
        c = slope_data["circles"][0]
        items.append(("Starting circle" if any_search else "Specified circle",
                      f"center ({_fmt(c.get('Xo'), '{:g}')}, "
                      f"{_fmt(c.get('Yo'), '{:g}')}), R = {_fmt(c.get('R'), '{:g}')}"))
    elif slope_data.get("non_circ"):
        items.append(("Non-circular surface",
                      f"{len(slope_data['non_circ'])} defining points"))
    k = _num(slope_data.get("k_seismic"))
    items.append(("Surface", "located by search" if any_search
                  else "specified in the input; no search was performed"))
    kv = _num(slope_data.get("k_vertical")) or 0.0
    if ky:
        items.append(("Seismic coefficient",
                      "found by the analysis (the yield coefficient k_y)"
                      + (f"; the model's k = {k:g} is not used" if k and not kv else "")))
        if kv and k:
            items.append(("Vertical seismic coefficient",
                          f"{abs(kv) / abs(k):.3g}·k_y, "
                          f"{'downward' if kv > 0 else 'upward'}"))
    else:
        items.append(("Seismic coefficient", f"{k:g}" if k else "none"))
        if kv:
            items.append(("Vertical seismic coefficient",
                          f"{abs(kv):g}, {'downward' if kv > 0 else 'upward'}"))
    tc = _num(slope_data.get("tcrack_depth"))
    if tc:
        items.append(("Tension crack depth", f"{tc:g}"))
        items.append(("Tension crack water", f"{_num(slope_data.get('tcrack_water')) or 0:g}"))
    # An ELEVATION, so zero is a value and not an absence: a model whose maximum
    # depth is elevation 0.0 is as constrained as one whose depth is -15, and it
    # is the same line the model figure draws and the Project Definition names.
    # Read as a truth value, that model stated no depth here while the figure
    # beside it drew one.
    md = _num(slope_data.get("max_depth"))
    if md is not None:
        items.append(("Maximum surface depth (elevation)", f"{md:g}"))
    sub_inputs = Section("Analysis Inputs")

    # The model as the method of slices reads it — the section, its water and its
    # loads, and the surface family the analysis is run over, which the shared
    # figure of the Project Definition deliberately leaves out. It belongs to the
    # section, not to a method: every method here is run on this one model, and a
    # copy of it under each method's heading would be the same picture again. The
    # background mesh is left off for the same reason the other engines leave it
    # off — the mesh is documented where it is solved on.
    model = None
    if opts["lem_inputs_figure"]:
        mpath = os.path.join(figure_dir, "lem_inputs.png")

        def draw_lem_model(fig):
            from .plot import plot_inputs
            plot_inputs(slope_data, fig=fig, mode="lem", show_title=False,
                        frame="content", style=opts.get("style"),
                        show_mesh=False)

        if progress:
            progress("the limit equilibrium model")
        if _render(draw_lem_model, mpath, opts):
            model = Figure(mpath, "Limit equilibrium model",
                           counter.next_figure(), source="lem model")
    if model is not None:
        # Named for what the LEM view actually draws, from the one list both
        # stability engines' sentences are built from
        # (:func:`_model_figure_shows`).
        shows = ["the section and its materials"] + \
            _model_figure_shows(slope_data, feats)
        # The tension crack is drawn on this figure alone — no other engine reads
        # it — so it is named in this sentence alone (:func:`~xslope.plot.
        # plot_inputs`, mode="lem").
        if tc:
            shows.append("the depth the tension crack reaches")
        # Named for what it is on the plot: a circle a search departed from and a
        # circle that IS the analysis are the same drawn arc and two different
        # statements. A model that carries neither gets no clause.
        if circular and slope_data.get("circles"):
            shows.append("the starting circle for the search" if any_search
                         else "the specified circle")
        elif slope_data.get("non_circ"):
            shows.append("the specified non-circular surface")
        where, links = cite("Figure", model.number)
        sub_inputs.blocks.append(Prose(
            f"The problem inputs specific to the limit equilibrium model are "
            f"shown in {where}, including {_join(shows)}.", links=links))
        sub_inputs.blocks.append(model)

    sub_inputs.blocks.append(KeyValues(items))
    sec.children.append(sub_inputs)

    # --- the properties and the water this engine reads ---
    #
    # A material's shear strength and its pore pressure are limit equilibrium
    # inputs, so they are stated where the limit equilibrium analysis is
    # documented rather than as a general description of the section: the
    # seepage analysis reads neither, and gives its conductivities in its own
    # section.
    if opts["lem_materials"]:
        sub = Section("Materials")
        table = _materials_table(slope_data, counter)
        if table is not None:
            where, links = cite("Table", table.number)
            sub.blocks.append(Prose(
                f"The material properties associated with the limit equilibrium "
                f"analysis are shown in {where}, including the strength option "
                f"each material is analyzed under, the properties that option "
                f"uses, and how its pore pressure is taken.", links=links))
            notes = _strength_option_notes(slope_data)
            if notes:
                sub.blocks.append(Prose(notes))
            sub.blocks.append(table)
        else:
            sub.blocks.append(Prose("The model defines no materials."))
        if not feats["any"]:
            sub.blocks.append(Prose(
                "The model defines no groundwater and no external water; the "
                "section is analyzed dry, with zero pore pressure throughout."))
        else:
            if feats["pore"]:
                # In words, not in the sheet's own codes: the table prints the
                # code against each material, and the sentence says what it is.
                said = _join([PORE_SOURCES.get(p, p) for p in feats["pore"]])
                sub.blocks.append(Prose(
                    f"Pore pressure on the base of a slice is taken from "
                    f"{said}, as the table states for each material."))
            # A report that documents the flow solution states the head
            # boundaries there. Here the water surface is named as what it is —
            # an outcome of that analysis — and the reader is sent to it.
            has_seepage = bool(opts["seep"] and seepage_documented(solutions))
            rows = _water_items(slope_data, feats, seepage_section=has_seepage)
            # Only where a water surface actually comes from the head
            # boundaries: heads that put no water above the ground surface give
            # the stability analysis no surface to stand under, and there is
            # nothing to send the reader anywhere for.
            from_heads = [s for s in feats["surfaces"] if s in feats["heads"]]
            if has_seepage and from_heads:
                there, section_links = cite_section(SEEPAGE_ANCHOR)
                sub.blocks.append(Prose(
                    f"The water surface the section stands under is the one the "
                    f"seepage analysis of {there} computes from its head "
                    f"boundaries.", links=section_links))
            if rows:
                sub.blocks.append(KeyValues(rows))
            # The water surface the loads are derived from has now been named
            # here; the Loads section below does not name it again.
            if any(str(label).startswith("Water surface") for label, _v in rows):
                opts["_water_source_stated"] = True
        sec.children.append(sub)

    # Where the piezometric lines run, in full: the figure draws them and the
    # materials table says which materials read them, and nothing said where
    # they are.
    piezo, numbered = _piezo_sections(slope_data, counter)
    if piezo:
        opts["_piezo_tables"] = numbered
    sec.children.extend(piezo)

    if opts["lem_loads"]:
        loads = _loads_section(
            slope_data, feats, counter,
            source_stated=bool(opts.get("_water_source_stated")), ky=ky)
        sec.children.append(loads)
        printed = [b.number for b in loads.blocks if b.kind == "table"]
        if printed:
            # The finite element section applies the same blocks; it cites this
            # table rather than setting the same numbers again.
            opts["_loads_table_number"] = printed[0]
        # The derived water load is applied by both engines and derived one way;
        # this section has now said how, and the other points no reader at it
        # twice.
        opts["_water_load_stated"] = True

    # The structure this engine acts on, with the properties this engine reads
    # off it. The finite element section states its own, off the same lines.
    sec.children.extend(_member_sections(slope_data, opts, counter, "lem"))

    # --- every method's answer, once, ahead of the detail ---
    #
    # The search does NOT belong here. It finds the critical surface for one
    # METHOD, and two methods searched separately generally settle on different
    # surfaces; each method's block carries its own search.
    table = _fs_table(slope_data, solutions, opts, counter)
    if table is not None:
        sub_fs = Section("Yield Coefficients" if ky else "Factors of Safety")
        searched = [m for m in methods if method_searched(solutions, m)]
        where, links = cite("Table", table.number)
        # Three provenances, and exactly one of them is true of any one table.
        # Saying that every method finds its own surface AND that no search was
        # performed said both at once, on a report where the second was the true
        # one.
        if ky:
            text = (f"The seismic yield coefficient k_y found by each method, the "
                    f"coefficient at which its factor of safety is 1, is listed in "
                    f"{where}.")
            if searched and len(searched) == len(methods):
                text += (" Each method searched for the surface with its own "
                         "lowest k_y.")
            elif not searched:
                text += (" Each was found on the surface specified in the input, "
                         "which is not a minimum over any family.")
        elif searched and len(searched) == len(methods):
            # Separate searches usually settle on different surfaces, but not
            # always: on some models two methods land on the same circle, and the
            # sentence has to say which happened.
            same = _searched_surfaces_coincide(solutions, methods)
            text = (f"The critical factor of safety reported by each method is "
                    f"listed in {where}. Each method searched for its own "
                    f"critical surface")
            if same is True:
                text += "; the searches settled on the same surface."
            elif same is False:
                text += "; the surfaces differ from method to method."
            else:
                text += "."
        elif searched:
            text = (f"The factor of safety reported by each method is listed in "
                    f"{where}. "
                    f"{_join([method_label(m) for m in searched])} searched for "
                    f"{'its own critical surface' if len(searched) == 1 else 'their own critical surfaces'}; "
                    f"the rest were solved on the surface specified in the "
                    f"input, which is not a minimum over any family.")
        else:
            text = (f"The factor of safety reported by each method is listed in "
                    f"{where}. No search was performed: every row is for the "
                    f"surface specified in the input, and is not a minimum over "
                    f"any family.")
        text += " Each method is then reported in full below."
        sub_fs.blocks.append(Prose(text, links=links))
        sub_fs.blocks.append(table)
        sec.children.append(sub_fs)

    # --- one full detail block per featured method ---
    for name in methods:
        detail, note = detail_bundle(slope_data, solutions, name)
        sec.children.append(_method_section(
            slope_data, detail, note, name, opts, counter, figure_dir, progress))

    return sec


# ---------------------------------------------------------------------------
# Seepage
# ---------------------------------------------------------------------------

def _bc_counts(seep_data):
    """``(specified-head nodes, exit-face nodes)`` — the boundary of the flow
    problem as the solver reads it, counted off the same array the solve used."""
    bc_type = (seep_data or {}).get("bc_type")
    if bc_type is None:
        return 0, 0
    head = exit_face = 0
    for t in bc_type:
        if int(t) == 1:
            head += 1
        elif int(t) == 2:
            exit_face += 1
    return head, exit_face


def _seep_unconfined(seep_data, solution):
    """Whether the flow was solved unconfined — ``True``, ``False``, or ``None``
    where nothing recorded on the solve says which.

    ONE answer, for the paragraph and for the figure both. The solver records the
    branch it took and :func:`~xslope.seep.export_seep_solution` writes it into the
    solution file, so a solve that says what it was is taken at its word. A file
    written before that footer existed says nothing, and the boundary array is read
    instead: the solver of that time made a problem unconfined by its exit face
    alone, the face the phreatic surface is located against. A solution with neither — a pore
    pressure field imported from another program, which arrives without the boundary
    conditions that produced it — is unknown, and unknown is not confined.
    """
    flag = (solution or {}).get("unconfined")
    if flag is not None:
        return bool(flag)
    n_head, n_exit = _bc_counts(seep_data)
    if n_exit:
        return True
    if n_head:
        return False
    return None


def _seep_is_confined(bundles):
    """Whether the seepage analysis is a confined one — every set it was solved
    for a saturated solve — decided by the same :func:`_seep_unconfined` the
    results paragraph and the flow net are decided by.

    A confined solve is a single saturated Laplace solve: it never evaluates an
    unsaturated conductivity, and k_r is 1 everywhere in it by construction. The
    section printed the apparatus anyway — the unsaturated columns of the
    materials table, and two pages of flat k_r = 1.0 curves — two pages before the
    results correctly said that every node of the mesh flows saturated.

    A solve whose branch is not on record is not confined: unknown is no licence
    to rule off what the model carries.
    """
    bundles = list(bundles or [])
    return bool(bundles) and all(
        _seep_unconfined(b.get("seep_data") or {}, b.get("solution") or {}) is False
        for b in bundles)


def _seep_bc_stale(seep_data, solution):
    """Whether the boundary conditions now on the model contradict what the saved
    solution records the solve as.

    A solution file records the branch the solver took; the mesh and its boundary
    arrays are rebuilt from the spreadsheet each time the model is opened. Edit the
    boundaries after the solution was saved and the two no longer describe the same
    problem — the record says confined while an exit face stands on the mesh — and
    the paragraph stated both as fact: "Flow was solved as a confined problem: every
    node of the mesh flows saturated. 50 nodes carry a specified head and 57 lie on
    an exit face." Only the record can speak for what was solved, so where the two
    disagree the counts are presented as what the model carries NOW and the
    disagreement is stated, rather than the two halves being read as one story.

    An exit face always makes the solve unconfined, so a record of a confined solve
    is contradicted by an exit face on the mesh. A record of an unconfined solve is
    contradicted only by a model that has nothing left to desaturate -- no exit face
    and no material carrying an unsaturated law (see
    :func:`~xslope.seep.seep_flow_regime`): a model with no exit face is solved
    unconfined whenever one of its materials carries a law. A confined record over
    such a model is not a contradiction of its boundaries either; it is a solve of
    the same boundaries made before every model was solved saturated-unsaturated.
    A solve that records nothing cannot disagree with
    anything — the counts are then the only answer there is — and neither can a mesh
    that carries no boundary at all.
    """
    flag = (solution or {}).get("unconfined")
    if flag is None:
        return False
    n_head, n_exit = _bc_counts(seep_data)
    if not (n_head or n_exit):
        return False
    if not flag:
        return bool(n_exit)
    from .seep import seep_flow_regime
    try:
        unconfined_now, _held = seep_flow_regime(seep_data)
    except (KeyError, TypeError, ValueError, IndexError):
        return False
    return not unconfined_now


def _seep_bc_phrase(n_head, n_exit):
    """The flow problem's boundary, counted out — and empty where the mesh carries
    no boundary to count.

    Enumerates only what is there: a mesh with an exit face and no specified head
    on it was given "0 nodes carry a specified head", a boundary condition the
    model does not have.
    """
    leaving = "an exit face, where water leaves the section at atmospheric pressure"
    if n_head and n_exit:
        return (f"{n_head:,} nodes carry a specified head and {n_exit:,} lie on "
                f"{leaving}")
    if n_head:
        return f"{n_head:,} nodes carry a specified head"
    if n_exit:
        return f"{n_exit:,} nodes lie on {leaving}"
    return ""


def _seep_bc_marked(n_head, n_exit):
    """What the mesh figure marks, of the two boundary types — empty for a mesh
    that carries neither."""
    return _join([name for name, count in (("specified-head", n_head),
                                           ("exit-face", n_exit)) if count])


#: Every field a solved flow problem is presented as, in the order the results
#: subsection prints them. The four are the four Studio's seepage results view
#: offers (``studio.dialogs.SEEP_VARIABLES``), so the report of a run and the screen
#: it was read on show the same run.
#:
#: ``variable`` is :func:`~xslope.plot_seep.plot_seep_solution`'s own ``variable``
#: value. ``field`` is what the field is called wherever it is written for a reader
#: — the seepage documentation, Studio's own control (``studio.dialogs
#: .SEEP_VARIABLES``, held against this list by name), and the sentence that
#: introduces the figure. ``caption`` is what the figure is called. ``option`` is
#: the option the panel is printed under: the head field is the flow net and keeps
#: the option it has always had, and the other three share one, the way the finite
#: element panels do. ``draws`` is what the figure draws, in the words the sentence
#: uses — the flow net's is written by the results paragraph itself, which names the
#: phreatic surface, the flow lines and the boundary water levels only where the
#: figure carries them, so there is none here. ``vectors`` overlays the velocity
#: arrows, which belong on the field whose magnitude they are.
#:
#: Every sentence the section writes about a figure says what the figure CONTAINS,
#: and nothing else. The gradient panel was introduced as showing where the section
#: is checked against piping, which is a claim about the field: on all four solved
#: sets in the corpus the largest gradient is inside the section — at the core, at a
#: boundary discontinuity, on the drawn-down face — and never at the exit face a
#: piping check is made on. A sentence that cannot be derived from the solution
#: cannot be held to it, so none is written.
def _shown_in(subjects, where, when="", tail="", plural=None):
    """``"The pore pressure field is shown in Figure 5."`` — one figure sentence
    in the register the owner set: the subject first, the figure reference inside
    the sentence, and the verb agreeing with the subject.

    ``subjects`` is one phrase or a list of them, written the way the figure's own
    overlays are named. ``when`` is a time the subject is qualified by ("at
    t = 15 days"), which belongs to the subject and not to the figure. ``tail`` is
    a clause the sentence ends on.

    ``plural`` is the subject's own number, for the case the item count cannot
    settle: a list of one whose one member is itself plural — "the head contours"
    on a frame carrying neither a phreatic surface nor a boundary water level —
    takes a plural verb, and counting the list would have written "The head
    contours is shown". A caller that knows says so; otherwise the count decides.
    """
    if isinstance(subjects, str):
        subjects = [subjects] if subjects else []
    subjects = [s for s in subjects if s]
    if not subjects:
        return ""
    named = _join(subjects)
    named = named[0].upper() + named[1:]
    many = len(subjects) > 1 if plural is None else plural
    verb = "are shown" if many else "is shown"
    at = f" at {when}" if when else ""
    return f"{named}{at} {verb} in {where}{tail}."


SEEP_PANELS = (
    {"variable": "head", "caption": "Flow net", "field": "total head",
     "option": "seep_flownet", "draws": None, "vectors": False},
    {"variable": "u", "caption": "Pore pressure", "field": "pore pressure",
     "option": "seep_variable_figures", "draws": "the pore pressure field",
     "vectors": False},
    {"variable": "v_mag", "caption": "Velocity magnitude",
     "field": "velocity magnitude", "option": "seep_variable_figures",
     "draws": "the magnitude of the seepage velocity", "vectors": True},
    {"variable": "i_mag", "caption": "Hydraulic gradient magnitude",
     "field": "hydraulic gradient magnitude", "option": "seep_variable_figures",
     "draws": "the magnitude of the hydraulic gradient", "vectors": False},
)

#: Why a panel the options ask for is not drawn, keyed by the sentence that says so.
#: ``"absent"`` — the saved solution does not carry the field at all: a pore
#: pressure field imported from another program
#: (:func:`~xslope.seep.export_seep_u`, e.g. a SEEP/W field) carries head and pore
#: pressure, and :func:`~xslope.seep.import_seep_solution` fills the flow quantities
#: with NaN rather than inventing zeros. ``"uniform"`` — the field is there and has
#: one value everywhere, which has no contour in it: several saved solutions in the
#: corpus record a velocity and a gradient of zero at every node. Either way the
#: figure would be blank, so it is not drawn and the subsection says which fields
#: are missing and which are flat. Each reason is written one way for a single
#: field and another for several, and names them with the conjunction that reads.
SEEP_PANEL_ABSENT = {
    "absent": {
        "conj": "or",
        "one": "The saved solution carries no {fields} field, so there is no "
               "figure of it.",
        "many": "The saved solution carries no {fields} field, so there is no "
                "figure of them.",
    },
    "uniform": {
        "conj": "and",
        "one": "The {fields} field is one value everywhere, so there is nothing "
               "to contour and no figure of it.",
        "many": "The {fields} fields are one value everywhere, so there is "
                "nothing to contour and no figure of them.",
    },
}


def _seep_panel_fields(panel):
    """The solution fields a panel needs to draw — the variable it contours, and
    the velocity it overlays as arrows where it overlays one."""
    return (panel["variable"],) + (("velocity",) if panel["vectors"] else ())


def _seep_panel_absence(solution, panel):
    """Why this panel cannot be drawn from this solution — ``"absent"``,
    ``"uniform"``, or ``None`` where it can (see :data:`SEEP_PANEL_ABSENT`)."""
    import numpy as np
    for key in _seep_panel_fields(panel):
        field = (solution or {}).get(key)
        if field is None:
            return "absent"
        field = np.asarray(field, dtype=float)
        field = field[np.isfinite(field)]
        if not field.size:
            return "absent"
        if not float(np.ptp(field)) > 0.0:
            return "uniform"
    return None


def seep_panels(solution, opts):
    """The result panels one solved boundary condition set prints, in order.

    ONE answer, for the subsection that draws the figures and for
    :func:`planned_figures`, which promises how many there will be: a panel dropped
    for want of a field would otherwise leave the progress bar counting a figure
    nobody ever draws.
    """
    return [panel for panel in SEEP_PANELS
            if opts.get(panel["option"], True)
            and _seep_panel_absence(solution, panel) is None]


def _seep_panels_absent(solution, opts):
    """``{reason: [panel, …]}`` for every panel the reader asked for that the saved
    solution cannot supply. What the honest sentence is written from; empty for a
    solution every asked-for panel can be drawn from."""
    out = {}
    for panel in SEEP_PANELS:
        if not opts.get(panel["option"], True):
            continue
        why = _seep_panel_absence(solution, panel)
        if why is not None:
            out.setdefault(why, []).append(panel)
    return out


def _seep_shown(seep_data, solution):
    """The solution as the figures are drawn from it: the same dict, carrying the
    confined-or-unconfined answer :func:`_seep_unconfined` decided.

    Decided ONCE and travelling on the solution itself, so the plotter cannot fall
    back to its own default on any panel — every panel of a confined solve is drawn
    without a phreatic surface, not just the flow net.
    """
    unconfined = _seep_unconfined(seep_data, solution)
    return (solution if unconfined is None
            else dict(solution, unconfined=unconfined))


#: What a report says where nothing on record answers which boundary conditions a
#: saved solution was solved under. One sentence, said once, in the results: the
#: fact is about the saved solution, and the results are where the boundary counts
#: are stated. Said in the inputs as well, it stood on the facing page from the
#: same sentence.
SEEP_BC_UNRECORDED = ("The saved solution does not record the boundary conditions "
                      "the flow was solved under.")


def _seep_results_section(slope_data, bundle, title, tag, named, opts, counter,
                          figure_dir, mesh_numbers, progress=None, shared=None,
                          basis_named=False):
    """One solved boundary condition set: what it was, its flow net, its flow.

    ``named`` is what the figure caption calls this set, and is empty for a model
    solved for one: a caption reading "Flow net" on the only flow net there is
    needs no qualifier. ``mesh_numbers`` maps each set's tag to the figure number
    its mesh and boundary conditions were drawn under, among the inputs.

    ``shared`` is the base material and the per-variable contour ranges a model
    solved for more than one set draws every one of its panels on (see
    :func:`_seep_section`); ``None`` leaves each panel scaled to its own field,
    which is what a model solved once wants.
    """
    seep_data = bundle.get("seep_data") or {}
    solution = bundle.get("solution") or {}
    sub = Section(title)

    # Confined or unconfined, decided ONCE: the paragraph below describes the solve
    # and the figures draw it, and the two reading different sources gave a section
    # whose prose said confined over a figure carrying a phreatic surface. The
    # decided value travels to the plotter on the solution it is handed, so no panel
    # can fall back to a different default.
    unconfined = _seep_unconfined(seep_data, solution)
    shown = _seep_shown(seep_data, solution)

    from .plot_seep import (flownet_base_material, flownet_has_flowlines,
                            flownet_has_head_contours, flownet_has_phreatic,
                            seep_has_bc_levels)
    # The base material is the zone the net is scaled to. A model solved for more
    # than one boundary condition set scales every one of its nets to the same
    # zone, and every panel of the pair to the same range for that variable, so the
    # sets are read against each other.
    base_mat = (shared["base_mat"] if shared
                else flownet_base_material(seep_data, shown))
    ranges = (shared or {}).get("range") or {}

    # The water levels the head boundaries hold, over the head field: the reservoir
    # a flow net is driven by is otherwise readable only off the contour values. The
    # overlay is asked for only where there is a level to draw, so what the figure
    # is drawn with and what the paragraph says it carries are one answer.
    levels_drawn = seep_has_bc_levels(seep_data, shown)

    # What the head figure carries is what it is called. A solution that records no
    # flow rate has no flow lines to space, and the head contours alone are not a
    # flow net.
    lines = flownet_has_flowlines(seep_data, shown)
    # Water standing level has one head everywhere, and its figure has no contours.
    contours = flownet_has_head_contours(seep_data, shown)

    # Each field the solve carries, one to a figure and each at the size every other
    # figure in the report is, rather than three of them stacked into a third of a
    # page. A panel the solution has nothing to draw for is not drawn at all (see
    # :func:`_seep_panel_absence`).
    figures = {}
    for panel in seep_panels(shown, opts):
        variable = panel["variable"]
        path = os.path.join(figure_dir, f"seep_{tag}_{variable}.png")
        vmin, vmax = ranges.get(variable, (None, None))

        # An arrow's length is scaled to a velocity, and a pair of sets scaled to
        # its own each would draw the longest arrow the same length for 109 ft/day
        # and for 269. The pair's maximum pins them, so the arrows shorten as the
        # pool falls — the same rule the contours are held to.
        vector_max = (ranges.get("v_mag", (None, None))[1]
                      if panel["vectors"] else None)

        def draw(fig, panel=panel, variable=variable, vmin=vmin, vmax=vmax,
                 vector_max=vector_max):
            from .plot_seep import plot_seep_solution
            # mesh=False: these are field plots. Element edges chop the contours
            # and the flow lines into a dashed look and hide the field under a
            # grid — the same call the shipped seepage figures make.
            plot_seep_solution(seep_data, shown, fig=fig, show_title=False,
                               mesh=False, base_mat=base_mat,
                               variable=variable, vectors=panel["vectors"],
                               vector_max=vector_max,
                               show_bc_levels=(levels_drawn
                                               and variable == "head"),
                               vmin=vmin, vmax=vmax,
                               style=opts.get("style"))

        caption = (("Flow net" if lines else "Head contours" if contours else "Total head")
                   if variable == "head" else panel["caption"])
        if progress:
            progress("the " + caption[0].lower() + caption[1:]
                     + (f" — {named}" if named else ""))
        if _render(draw, path, opts):
            figures[variable] = Figure(
                path, caption + (f" — {named}" if named else ""),
                counter.next_figure(), source=f"seepage {tag} {variable}")
    figure = figures.get("head")
    where, links = cite("Figure", figure.number if figure is not None else 0)

    # What was solved. Unknown is its own answer: a solution restored from a bare
    # pore pressure field arrives without the boundary conditions that produced it,
    # and "every node of the mesh flows saturated, and 0 of them carry a specified
    # head" describes no boundary problem that exists.
    n_head, n_exit = _bc_counts(seep_data)
    # Which basis this field came from, said only where the report carries more
    # than one: a model documented on the steady states alone has no other basis
    # for the sentence to distinguish it from.
    basis = ("This is a steady state: the field was solved with the boundary "
             "conditions held where this set puts them. "
             if basis_named else "")
    if unconfined is None:
        text = basis + SEEP_BC_UNRECORDED
    elif unconfined:
        text = basis + ("Flow was solved as an unconfined problem: the phreatic "
                        "surface is located as part of the solution rather than "
                        "prescribed.")
    else:
        text = basis + ("Flow was solved as a confined problem: every node of "
                        "the mesh flows saturated.")
    phrase = _seep_bc_phrase(n_head, n_exit)
    if phrase:
        # ONE story. Where the boundaries on the model are the ones the solution
        # was solved under, they are the solve's own boundaries and are stated as
        # such; where they disagree with what the solve recorded itself as, they
        # are what the model carries now and are stated as that (see
        # :func:`_seep_bc_stale`). Stating both as fact described a problem that
        # was confined and had an exit face on it at once.
        mesh_where, mesh_links = cite("Figure", mesh_numbers.get(tag, 0))
        if _seep_bc_stale(seep_data, solution):
            text += (f" The boundary conditions now on the model are not the "
                     f"ones the saved solution was solved under: {phrase}.")
            falls = "The position of those boundaries is marked in"
        else:
            text += f" {phrase}."
            falls = "The position of each of those boundaries is marked in"
        # The mesh figure is pointed at only where there are boundaries on it to
        # point at.
        if mesh_where:
            text += f" {falls} {mesh_where}."
            links = list(links) + mesh_links
    if where:
        drawn = [item for item in
                 ["the head contours" if contours else "",
                  "the phreatic surface"
                  if flownet_has_phreatic(seep_data, shown) else "",
                  "the flow lines" if lines else "",
                  # Named only where the overlay drew one: a mesh whose
                  # boundaries are not on record has no level to draw, and the
                  # figure was still credited with them.
                  "the water level held by each specified-head boundary"
                  if levels_drawn else ""] if item]
        # Plural whatever else the figure carries when the head contours are on it,
        # since they are contours. Level water has none, and its figure may carry
        # nothing to name.
        shown_in = _shown_in(drawn, where, plural=True if contours else None)
        if shown_in:
            text += f" {shown_in}"
    sub.blocks.append(Prose(text, links=links))

    q = _num(solution.get("flowrate"))
    if q is not None:
        lbl = _unit_labels(slope_data) or {}
        unit = lbl.get("flowrate") or ""
        amount = f"{q:.4g} {unit}".strip()
        tail = "" if unit else " per unit thickness"
        sub.blocks.append(Prose(
            f"The flow through the section is {amount}{tail}.", bold=[amount]))
    else:
        # The flow is the subsection's one number, and a solution that does not
        # carry it says so rather than leaving the reader to notice the absence.
        sub.blocks.append(Prose("The saved solution records no flow rate."))

    # Whether the solve closed, where the solution records it. An unconfined solve
    # is iterative and can stop short; a confined one is a single direct solve and
    # closes exactly, which is why the closure error is named only when there is one.
    converged = solution.get("converged")
    if converged is not None:
        if not converged:
            sub.blocks.append(Prose(
                "The solution did not converge, and the flow it reports is not "
                "reliable."))
        else:
            closure = _num(solution.get("closure_error"))
            if closure:
                lbl = _unit_labels(slope_data) or {}
                unit = lbl.get("flowrate") or ""
                sub.blocks.append(Prose(
                    f"The solution converged, closing the boundary inflow "
                    f"against the outflow to within "
                    f"{f'{closure:.3g} {unit}'.strip()}."))
            else:
                sub.blocks.append(Prose("The solution converged."))

    # The fields there is no figure of, said once, beside the other facts about what
    # the saved solution holds. A pore pressure field imported from another program
    # has no velocity and no gradient in it, and a solution that records a velocity
    # of zero at every node has no contour to draw: the alternative to saying so is
    # a run of blank figures.
    for why, panels in _seep_panels_absent(shown, opts).items():
        said = SEEP_PANEL_ABSENT[why]
        names = [panel["field"] for panel in panels]
        fields = (names[0] if len(names) == 1 else
                  f"{', '.join(names[:-1])} {said['conj']} {names[-1]}")
        sub.blocks.append(Prose(
            said["one" if len(panels) == 1 else "many"].format(fields=fields)))

    if figure is not None:
        sub.blocks.append(figure)

    # The other fields the same solve produced, each named for what its figure
    # draws and then drawn. The flow net is above: it is the field the paragraph
    # describing the solve is written about. Each sentence is assembled the way that
    # one is — from what the figure was drawn with — so it cannot describe an
    # overlay the figure does not carry.
    for panel in SEEP_PANELS:
        if panel["variable"] == "head":
            continue
        drawn = figures.get(panel["variable"])
        if drawn is None:
            continue
        panel_where, panel_links = cite("Figure", drawn.number)
        sub.blocks.append(Prose(
            _shown_in(panel["draws"], panel_where,
                      tail=(", with the velocity vectors drawn over it"
                            if panel["vectors"] else "")),
            links=panel_links))
        sub.blocks.append(drawn)
    return sub


def transient_ledger(bundle):
    """What a transient march recorded of itself: ``duration``, ``converged`` and
    the ``mass_balance`` closure, as one dict.

    ONE reading, whether the march is the one in memory or the one read back from
    the file beside the model. A run holds those on itself; a march restored from
    a saved file holds them on the ``meta`` ledger that was written with it. A key
    neither carries is ``None``, and the sentence that would have stated it is not
    written.
    """
    march = (bundle or {}).get("transient") or {}
    meta = march.get("meta") or {}

    def read(key):
        value = march.get(key)
        return meta.get(key) if value is None else value

    closure = ((read("mass_balance") or {}).get("final_closure"))
    return {"duration": _num(read("duration")),
            "converged": read("converged"),
            "closure": _num(closure),
            "times": list(march.get("times") or [])}


def _spread_states(states, wanted):
    """``wanted`` of ``states``, spread through the run and standing clear of both
    of its ends.

    The ends are the states already documented on either side of the run — the
    first and last saved states, or the drawdown the run is picked around — so the
    picks are placed at the positions that divide what is left into equal parts
    rather than at the ends, which would double a state already chosen or crowd it.
    Exactly ``wanted`` distinct states come back while there are that many to give.
    """
    import numpy as np
    n = len(states)
    if wanted <= 0 or not n:
        return []
    if wanted >= n:
        return list(states)
    taken = []
    for at in np.linspace(0, n - 1, wanted + 2)[1:-1]:
        free = [i for i in range(n) if i not in taken]
        taken.append(min(free, key=lambda i: (abs(i - at), i)))
    return [states[i] for i in sorted(taken)]


def _drawdown_states(during, start, end, wanted):
    """``wanted`` of the saved states the pool falls over, chosen so the fall is
    seen happening.

    A state strictly inside the fall is the only one that shows the pool part way
    down: at ``start`` it is still full and at ``end`` it has already arrived, and
    a drawdown documented at its two ends alone is documented as two steady states.
    So the first state chosen is one strictly inside the fall, and the drawn-down
    state the fall ends at is the second — that pair being the drawdown itself —
    with any further states spread through the fall between them.
    """
    if wanted <= 0 or not during:
        return []
    inside = [t for t in during if start < t < end]
    if not inside:
        return _spread_states(during, wanted)
    if wanted == 1:
        return _spread_states(inside, 1)
    picks = [t for t in during if t >= end][:1]
    picks += _spread_states(inside, min(wanted - len(picks), len(inside)))
    if len(picks) < wanted:
        picks += _spread_states([t for t in during if t not in picks],
                                wanted - len(picks))
    return sorted(picks)


def transient_frame_times(bundle, opts):
    """The saved states a transient march is documented at: the first, the last,
    and the rest weighted onto the drawdown the march was run for.

    Chosen among the SAVED states rather than at equal times, because the save
    schedule is the modeller's own statement of where the answer moves: a drawdown
    saves densely while the pool falls and sparsely through the long relaxation
    after, and states picked at equal times step over the drawdown entirely.

    Spacing through the saved states is not enough on its own. The zoned Johnson
    Reservoir saves twelve states of which three are the drawdown, and evenly
    through the twelve took 0, 80, 300 and 1000 — the pool falls between t = 5 and
    t = 50 and not one state of the fall was documented, so the drawdown report
    never showed the drawdown. Where a reservoir series falls, the states between
    the first and the last are therefore split at that interval: half the remaining
    states, and never fewer than two where the run saved that many, go to the fall,
    and the rest are spread through the relaxation after it. The fall's own share is
    :func:`_drawdown_states`. A march no series falls in has no such interval and is
    spaced evenly through its saved states.

    ONE answer, for the subsection that draws them and for :func:`planned_figures`,
    which promises how many figures there will be. A count of one is the LAST saved
    state, which is where a march that is documented at a single instant has got to;
    a count at or above the number saved documents every one of them.
    """
    import numpy as np
    from .plot_seep import level_fall_interval
    if not opts.get("seep_transient_figures", True):
        return []
    times = [float(t) for t in ((bundle or {}).get("transient") or {})
             .get("times") or []]
    wanted = int(opts.get("seep_transient_frames", 0) or 0)
    if not times or wanted <= 0:
        return []
    if wanted >= len(times):
        return times
    if wanted == 1:
        return [times[-1]]

    fall = level_fall_interval((bundle or {}).get("seep_data") or {})
    middle = times[1:-1]
    during = ([t for t in middle if fall[0] <= t <= fall[1]] if fall else [])
    if during:
        start, end = fall
        after = [t for t in middle if t < start or t > end]
        room = wanted - 2
        n_fall = min(len(during), room, max(2, room // 2))
        n_after = min(len(after), room - n_fall)
        n_fall = min(len(during), room - n_after)
        picks = (_drawdown_states(during, start, end, n_fall)
                 + _spread_states(after, n_after))
        return sorted({times[0], times[-1], *picks})

    picks = np.linspace(0, len(times) - 1, wanted).round().astype(int)
    return [times[i] for i in sorted(set(int(i) for i in picks))]


def _transient_frames_at(bundle, times):
    """``[(time, frame), ...]`` for the saved states named, in time order."""
    frames = list((bundle or {}).get("frames") or [])
    by_time = {round(float(fr.get("time", 0.0)), 12): fr for fr in frames}
    out = []
    for t in times:
        frame = by_time.get(round(float(t), 12))
        if frame is not None:
            out.append((float(t), frame))
    return out


#: The plural of a time label, for the labels that are words. The template offers
#: sec, min, hr and day, and only the last is a word an English sentence
#: pluralizes — "360 days" but not "360 secs" — so the abbreviations are left as
#: they are declared and an undeclared label is left alone too.
TIME_PLURALS = {"day": "days"}


def _time_phrase(slope_data, t, plural=False):
    """One saved state, named the way every transient figure names it.

    ``plural`` is for prose: a caption is a stamp and carries the unit as the axis
    carries it, while a sentence that says how long the march was reads it as an
    amount of time and pluralizes it.
    """
    unit = (_unit_labels(slope_data) or {}).get("time") or ""
    if plural and t != 1:
        unit = TIME_PLURALS.get(unit, unit)
    return f"t = {t:g} {unit}".strip()


def _transient_head_draws(seep_data, frame):
    """What a transient head figure carries, as the list the sentence reads out.

    The same reading the steady flow net is described by, minus the flow lines: a
    state releasing water from storage carries no stream function, so there are
    none to name.
    """
    from .plot_seep import flownet_has_head_contours, flownet_has_phreatic, seep_has_bc_levels
    return [item for item in
            ["the head contours" if flownet_has_head_contours(seep_data, frame) else "",
             "the phreatic surface"
             if flownet_has_phreatic(seep_data, frame) else "",
             "the water level held by each specified-head boundary"
             if seep_has_bc_levels(seep_data, frame) else ""] if item]


def _transient_shared_ranges(frames):
    """The contour range each variable is drawn on across every state documented.

    The drawdown is one story, and states scaled to their own fields each would
    give the same colour to different heads: the late frames, whose field is nearly
    flat, would re-normalize into a bullseye and the fall of the water table would
    be invisible. Held to one range per variable, a colour means the same amount at
    every time and the change between states is the change in the field.
    """
    import numpy as np
    ranges = {}
    for panel in SEEP_PANELS:
        lo, hi = [], []
        for frame in frames:
            field = np.asarray(frame.get(panel["variable"]), dtype=float)
            field = field[np.isfinite(field)]
            if field.size:
                lo.append(float(field.min()))
                hi.append(float(field.max()))
        if lo and max(hi) > min(lo):
            ranges[panel["variable"]] = (min(lo), max(hi))
    return ranges


def _seep_transient_section(slope_data, bundle, title, opts, counter, figure_dir,
                            progress=None):
    """A transient march: what it was, the section at selected times, and its
    history.

    The march is the basis the pore pressures came from, so the subsection states
    that first: a transient analysis is a different thing from a steady one solved
    at a single pool, and a reader who is not told which they are looking at cannot
    tell from a head figure.
    """
    seep_data = bundle.get("seep_data") or {}
    march = bundle.get("transient") or {}
    sub = Section(title)

    ledger = transient_ledger(bundle)
    times = transient_frame_times(bundle, opts)
    drawn = _transient_frames_at(bundle, times)

    # What was solved. Every number in it is the march's own: how long it ran, and
    # how many states it kept.
    saved = len(ledger["times"])
    text = ("Flow was solved as a transient analysis: the head field is marched "
            "through time rather than solved at a single state.")
    if ledger["duration"] is not None:
        text += (f" The analysis ran from t = 0 to "
                 f"{_time_phrase(slope_data, ledger['duration'], plural=True)}")
        text += (f" and saved {saved:,} states." if saved
                 else " and saved no states.")
    elif saved:
        text += f" It saved {saved:,} states."
    sub.blocks.append(Prose(text))

    # The boundary the march is driven by, and the law each of its nodes follows.
    # How many nodes it has is stated with the mesh figure, which is where it is
    # read against the boundary types that figure does mark; here it is what the
    # march is driven by, so what is stated is what the level does to it.
    from .plot_seep import reservoir_face_mask, _reservoir_level
    face = reservoir_face_mask(seep_data)
    if face is not None and face.any():
        text = ("The reservoir face follows the level the schedule sets: each "
                "of its nodes is held at that level while it is submerged, and "
                "drains freely once the level falls below it.")
        # Where the face stands above the starting level, its upper nodes wait
        # for the water: they are no-flow until the level first reaches them.
        import numpy as np
        level0 = _reservoir_level(seep_data, 0.0)
        y_face = np.asarray(seep_data["nodes"], dtype=float)[face, 1]
        if level0 is not None and np.any(y_face > level0):
            text += (" A node the water has not yet reached is no-flow, and "
                     "becomes a seepage face only after it has been submerged.")
        sub.blocks.append(Prose(text))

    # Whether the march closed. The closure is the disagreement between the water
    # the section took in or let out at its boundary and the water its storage
    # accounts for, as a fraction of the first — a transient solve's own statement
    # of how well it conserved water. Silent where the march recorded neither.
    converged = ledger["converged"]
    if converged is not None:
        if not converged:
            sub.blocks.append(Prose(
                "The analysis did not converge at every step, and the fields it "
                "reports are not reliable."))
        elif ledger["closure"] is not None:
            sub.blocks.append(Prose(
                f"The analysis converged, closing the change in stored water "
                f"against the net boundary flow to within "
                f"{100.0 * ledger['closure']:.3g} percent."))
        else:
            sub.blocks.append(Prose("The analysis converged."))
    elif ledger["closure"] is not None:
        sub.blocks.append(Prose(
            f"The analysis closed the change in stored water against the net "
            f"boundary flow to within {100.0 * ledger['closure']:.3g} percent."))

    # A transient state has no flow net, and the head figures below say so before
    # the first of them rather than being left to look like one that lost its flow
    # lines. Said only where a head figure is drawn.
    from .plot_seep import flownet_base_material, flownet_has_head_contours
    head_drawn = any(panel["variable"] == "head"
                     for _t, frame in drawn
                     for panel in seep_panels(frame, opts))
    if head_drawn:
        sub.blocks.append(Prose(
            "A state releasing water from storage carries no stream function, so "
            "the head figures are contours of total head with no flow lines on "
            "them."))

    # Every state on ONE range per variable, and one base material.
    ranges = _transient_shared_ranges([f for _t, f in drawn])
    base_mat = (flownet_base_material(seep_data, drawn[0][1]) if drawn else 1)

    # One sentence per figure, each standing directly above the figure it names.
    # Named four at a time — one sentence for a state and then its four figures —
    # the group was too tall to follow its own sentence onto the page, and every
    # state left a page carrying a sentence and nothing else.
    for t, frame in drawn:
        # The caption is a stamp and carries the unit as the time axis carries it;
        # the sentence reads it as an amount of time and pluralizes it.
        when = _time_phrase(slope_data, t)
        said_when = _time_phrase(slope_data, t, plural=True)
        for panel in seep_panels(frame, opts):
            variable = panel["variable"]
            path = os.path.join(figure_dir, f"seep_tseep_{t:g}_{variable}.png")
            vmin, vmax = ranges.get(variable, (None, None))
            vector_max = (ranges.get("v_mag", (None, None))[1]
                          if panel["vectors"] else None)

            def draw(fig, panel=panel, variable=variable, frame=frame,
                     vmin=vmin, vmax=vmax, vector_max=vector_max):
                from .plot_seep import plot_seep_solution
                plot_seep_solution(seep_data, frame, fig=fig, show_title=False,
                                   mesh=False, base_mat=base_mat,
                                   variable=variable, vectors=panel["vectors"],
                                   vector_max=vector_max,
                                   show_bc_levels=(variable == "head"),
                                   vmin=vmin, vmax=vmax,
                                   style=opts.get("style"))

            contours = variable == "head" and flownet_has_head_contours(seep_data, frame)
            caption = (("Head contours" if contours else "Total head") if variable == "head"
                       else panel["caption"])
            if progress:
                progress("the " + caption[0].lower() + caption[1:] + f" — {when}")
            if not _render(draw, path, opts):
                continue
            figure = Figure(path, f"{caption} — {when}", counter.next_figure(),
                            source=f"seepage tseep {t:g} {variable}")
            shows = (_transient_head_draws(seep_data, frame)
                     if variable == "head" else panel["draws"])
            where, links = cite("Figure", figure.number)
            shown_in = _shown_in(shows, where, when=said_when,
                                 tail=(", with the velocity vectors drawn over it"
                                       if panel["vectors"] else ""),
                                 # The head figure's subject opens on the contours,
                                 # however few overlays a given state carries.
                                 plural=True if contours else None)
            if shown_in:
                sub.blocks.append(Prose(shown_in, links=links))
            sub.blocks.append(figure)

    # The march itself, over time. The frames are the field at four instants; this
    # is every instant the march saved, of the quantities that have one number.
    if opts.get("seep_transient_history"):
        from .plot_seep import plot_transient_history, transient_has_history
        if transient_has_history(seep_data, march):
            path = os.path.join(figure_dir, "seep_tseep_history.png")
            history = {}

            def draw_history(fig):
                history.update(plot_transient_history(seep_data, march, fig=fig,
                                                      show_title=False))

            if progress:
                progress("the transient history")
            if _render(draw_history, path, opts):
                figure = Figure(path, "Transient history", counter.next_figure(),
                                source="seepage tseep history")
                where, links = cite("Figure", figure.number)
                length = (_unit_labels(slope_data) or {}).get("length") or ""
                station = history.get("station")
                traces = _join([
                    "the level the reservoir boundary is held at"
                    if history.get("level") is not None else "",
                    (f"the phreatic elevation at x = "
                     f"{f'{station:.4g} {length}'.strip()}")
                    if history.get("phreatic") is not None else "",
                    "the top of the seepage face"
                    if history.get("exit_point") is not None else "",
                    "the boundary inflow"
                    if history.get("inflow") is not None else "",
                    "the boundary outflow"
                    if history.get("outflow") is not None else "",
                ])
                sub.blocks.append(Prose(
                    f"The transient solution over time is shown in {where}, including "
                    f"{traces}.", links=links))
                sub.blocks.append(figure)
    return sub


def _seep_section(slope_data, solutions, opts, counter, figure_dir, progress=None):
    """What the seepage analysis solved, on what mesh, and what came out of it.

    The section stands ahead of the stability analyses because that is the order
    the numbers flow in: a material whose pore pressure is taken from seepage is
    analyzed on the field computed here.
    """
    bundles = seep_bundles(solutions)
    transients = tseep_bundles(solutions)
    if not bundles and not transients:
        return None

    # The two bases a flow field can come from, and a model can carry both: a rapid
    # drawdown solved for its full and drawn-down pools, and the same section
    # marched through the drawdown between them. Both are documented, the march
    # after the states it runs between, and each says which it is — a head figure
    # does not say whether the field under it was solved at one instant or reached
    # through time, and a pore pressure read off the wrong basis is a different
    # number.
    both_bases = bool(bundles and transients)

    # This is the section a stability analysis standing on the computed field
    # sends its reader to, so it carries the bookmark that citation lands on.
    sec = Section("Seepage Analysis", anchor=section_anchor(SEEPAGE_ANCHOR))
    text = ("Flow through the section was solved by the finite element method. "
            "The unknown at every node is total head, and the pore pressure at a "
            "node is the height of head above it times the unit weight of water.")
    if "seep" in water_features(slope_data)["pore"]:
        text += (" Every material whose pore pressure is taken from seepage "
                 "reads it from this field.")
    sec.blocks.append(Prose(text))

    # --- engine inputs ---
    sub_inputs = Section("Analysis Inputs")
    seep_data = ((bundles[0] if bundles else transients[0]).get("seep_data")
                 or {})

    # The model as the flow solver reads it: the same section the stability
    # analysis runs on, but carrying the water surfaces the head boundaries
    # state instead of the trial surfaces and the loads.
    model = None
    if opts["seep_inputs_figure"]:
        mpath = os.path.join(figure_dir, "seep_inputs.png")

        def draw_model(fig):
            from .plot import plot_inputs
            plot_inputs(slope_data, fig=fig, mode="seep", show_title=False,
                        frame="content", style=opts.get("style"),
                        show_mesh=False)

        if progress:
            progress("the seepage model")
        if _render(draw_model, mpath, opts):
            model = Figure(mpath, "Seepage model", counter.next_figure(),
                           source="seep model")
    # What the model figure carries: the water surfaces are the ones the head
    # boundaries state, so they are named only where the model has such a boundary
    # — a mesh with none was still credited with "the water surface each
    # specified-head boundary states".
    heads_anywhere = any(_bc_counts(b.get("seep_data") or {})[0]
                         for b in bundles + transients)
    if model is not None:
        where, links = cite("Figure", model.number)
        sub_inputs.blocks.append(Prose(
            f"The problem inputs specific to the seepage model are shown in "
            f"{where}, including the flow domain, its material zones and the "
            f"water surface set by each specified-head boundary."
            if heads_anywhere else
            f"The problem inputs specific to the seepage model are shown in "
            f"{where}, including the flow domain and its material zones.",
            links=links))
        sub_inputs.blocks.append(model)

    items = []
    summary = mesh_summary(seep_data)
    if summary:
        items.append(("Mesh", summary))
        # The finite element section is built after this one and cites this
        # statement where it was run on the same mesh, rather than making a
        # second one of the same counts.
        opts["_mesh_stated"] = summary
    gamma_w = _num(seep_data.get("unit_weight"))
    if gamma_w is not None:
        lbl = _unit_labels(slope_data) or {}
        items.append(("Unit weight of water",
                      f"{gamma_w:g} {lbl.get('unit_weight', '')}".strip()))
    if items:
        sub_inputs.blocks.append(KeyValues(items))
    # A confined analysis is solved saturated throughout, so none of the
    # unsaturated apparatus is part of it: the table rules off the conductivities
    # alone and the curves are not drawn (see :func:`_seep_is_confined`).
    # A march is read for confined-or-unconfined the same way a steady set is, off
    # the record the solve kept of the branch it took.
    graded = bundles + [{"seep_data": b.get("seep_data"),
                         "solution": {"unconfined":
                                      (b.get("transient") or {}).get("unconfined")}}
                        for b in transients]
    confined = _seep_is_confined(graded)
    if opts["seep_materials"]:
        table = _seep_materials_table(slope_data, counter,
                                      unsaturated=not confined)
        if table is not None:
            where, links = cite("Table", table.number)
            # What the table actually carries, column for column. Naming only
            # the conductivities left the unsaturated columns — the ones that
            # decide where the phreatic surface settles — printed and
            # unaccounted for.
            heads = " ".join(table.headers)
            text = (f"The material properties associated with the seepage "
                    f"analysis are shown in {where}, including the major and "
                    f"minor saturated conductivities of every material in the "
                    f"flow domain and the angle its major axis makes with the "
                    f"horizontal.")
            unsat = []
            if "Unsaturated" in heads:
                unsat.append("the unsaturated model it is assigned")
            for key, name in (("k_r0", "the relative conductivity it falls to "
                               "when dry"),
                              ("h₀", "the pressure head over which it falls "
                               "off"),
                              ("a", "the curve parameters that shape the "
                               "fall-off")):
                if any(h == key or h.startswith(key + " ") for h in table.headers):
                    unsat.append(name)
            if unsat:
                text += (f" Above the phreatic surface the conductivity is "
                         f"reduced, so the table also carries, for each "
                         f"material, {_join(unsat)}.")
            sub_inputs.blocks.append(Prose(text, links=links))
            sub_inputs.blocks.append(table)

    # The unsaturated models, drawn: the parameters in the table are three
    # different functions, and what they mean is the shape of the curve. All the
    # materials go on one axes, so they are read against each other. A model
    # whose materials are all saturated has no curve, and no figure.
    #
    # The pair is one set of curves under the two sign conventions the field is
    # read in — matric suction, positive as the material dries, and pressure
    # head, negative above the phreatic surface — because the solver works in
    # pressure head and the laboratory curves are published against suction. One
    # option governs both: they are the same information, and a reader who wants
    # the conductivity model wants it in the convention they work in, which is
    # not a choice the report can make for them.
    kr_materials = (_kr_materials(slope_data, graded)
                    if opts["seep_kr_figure"] else [])
    if kr_materials:
        drawn = []
        for abscissa, named, tag in (("suction", "matric suction", "kr"),
                                     ("head", "pressure head", "kr_head")):
            kpath = os.path.join(figure_dir, f"seep_{tag}.png")

            def draw_kr(fig, abscissa=abscissa):
                from .plot import plot_material_kr_set
                plot_material_kr_set(kr_materials, fig=fig, show_title=False,
                                     style=opts.get("style"), abscissa=abscissa,
                                     unit_labels=_unit_labels(slope_data))

            if progress:
                progress(f"the unsaturated conductivity curves — {named}")
            if _render(draw_kr, kpath, opts):
                drawn.append(Figure(
                    kpath, f"Unsaturated relative conductivity — {named}",
                    counter.next_figure(), source=f"seep {tag}"))
        if drawn:
            wheres, links = [], []
            for figure in drawn:
                where, link = cite("Figure", figure.number)
                wheres.append(where)
                links += link
            sub_inputs.blocks.append(Prose(
                f"The reduction each material's unsaturated model applies — the "
                f"factor multiplying its saturated conductivity — is shown in "
                f"{_join(wheres)}, against matric suction and against the "
                f"pressure head the solver works in. Both curves are evaluated "
                f"with the functions the flow solver itself uses."
                if len(drawn) > 1 else
                f"The reduction each material's unsaturated model applies — the "
                f"factor multiplying its saturated conductivity — is shown in "
                f"{wheres[0]}, against matric suction. The curve is evaluated "
                f"with the functions the flow solver itself uses.", links=links))
            sub_inputs.blocks.extend(drawn)

    # The mesh and the boundary conditions on it: an input to the flow problem,
    # not an outcome of it, so it stands with the inputs. One per solved set — a
    # rapid drawdown model is two different boundary problems on one mesh, and a
    # figure of the mesh alone would show neither.
    tags = []
    for i, bundle in enumerate(bundles):
        bc = (bundle.get("options") or {}).get("bc")
        number = bc if bc is not None else i + 1
        tags.append((bundle, f"bc{number}",
                     "" if len(bundles) == 1
                     else f"boundary condition set {number}", number))

    # A march is run on the first boundary condition set's own mesh and boundaries,
    # so a model that carries both bases has that figure already; one solved for
    # the march alone gets it here, and unqualified, being the only one.
    meshed = tags if tags else [(transients[0], "bc1", "", 1)]

    # The mesh comes last of the inputs, under a heading of its own — what the
    # flow domain and the properties it carries were discretized onto, met after
    # them (the owner's sequencing on the finite element section, which is the
    # same sequencing here).
    sub_mesh = Section("Seepage Mesh")
    mesh_numbers = {}
    if opts["seep_mesh_figure"]:
        for bundle, tag, named, _number in meshed:
            data = bundle.get("seep_data") or {}
            mpath = os.path.join(figure_dir, f"seep_mesh_{tag}.png")

            def draw_mesh(fig, data=data):
                from .plot_seep import plot_seep_data
                plot_seep_data(data, fig=fig, show_title=False, show_bc=True,
                               style=opts.get("style"))

            if progress:
                progress("the seepage mesh" + (f" — {named}" if named else ""))
            if _render(draw_mesh, mpath, opts):
                # Only the boundary types the mesh carries are said to be marked:
                # a blanket solved with no exit face anywhere on it was described
                # as having every exit-face node marked. A mesh carrying neither
                # is drawn and captioned as a mesh, and the sentence about the
                # boundary conditions not being on record is left to the results,
                # where the boundary counts belong and where the fact — about the
                # saved solution — is stated once.
                marked = _seep_bc_marked(*_bc_counts(data))
                # And a march's reservoir face is marked nowhere on it, because no
                # node of it carries a type to mark: which type each has is decided
                # at every step by where the water line stands. The figure was
                # captioned for the boundary conditions and credited with "every
                # specified-head and exit-face node marked" over a mesh whose
                # 28 reservoir-face nodes — 35 on the zoned sample — are drawn as
                # plain mesh, and a reader counting the marks against the counts
                # stated above would come up short by exactly that face.
                from .plot_seep import reservoir_face_mask
                face = reservoir_face_mask(data) if transients else None
                n_face = int(face.sum()) if face is not None else 0
                figure = Figure(
                    mpath,
                    ("Seepage mesh and the boundary conditions fixed on it"
                     if marked and n_face else
                     "Seepage mesh and boundary conditions" if marked
                     else "Seepage mesh")
                    + (f" — {named}" if named else ""),
                    counter.next_figure(), source=f"seepage {tag} mesh")
                mesh_numbers[tag] = figure.number
                where, links = cite("Figure", figure.number)
                # The mesh is counted out once, above, where it is a property of
                # the analysis rather than of a figure. Restated here it printed
                # three times in a report of one solved set and four in a report of
                # two, the same sentence each time — which is why the counts stay
                # in the key-value line above and only the register changes here.
                # (The finite element mesh is drawn once per report and carries
                # its counts in its own sentence; this one cannot.)
                for_set = f" for {named}." if named else "."
                lead = (f"The seepage mesh constructed for the problem is shown "
                        f"in {where}, colored by material")
                if marked and n_face:
                    lead += (f", with the nodes that keep one boundary type "
                             f"throughout the run marked: the {marked} "
                             f"nodes" + for_set)
                    lead += (f" The {n_face:,} nodes of the reservoir face are not "
                             f"marked: each takes its boundary type at every step "
                             f"of the run from where the water line stands at "
                             f"that step.")
                elif marked:
                    lead += f", with every {marked} node marked" + for_set
                else:
                    lead += for_set
                sub_mesh.blocks.append(Prose(lead, links=links))
                sub_mesh.blocks.append(figure)
    sec.children.append(sub_inputs)
    if sub_mesh.blocks:
        sec.children.append(sub_mesh)

    # --- one block per solved boundary condition set ---
    #
    # The runner emits one bundle per set, and a rapid drawdown model is run for
    # two: the full pool and the drawn-down pool are different flow problems on
    # the same mesh, so each gets its own block rather than a shared one that
    # would have to describe both.
    #
    # Every panel of a model solved for more than one set is drawn on ONE contour
    # range for its variable, and every net scaled to ONE zone. Auto-scaled
    # independently, the drawn-down state re-normalized onto its own smaller head
    # range: the two figures then carried the same colors for different heads and
    # their flow lines were spaced by different amounts of flow, so the pair read as
    # two unrelated problems rather than as one section before and after. Held to
    # one range, a contour means the same head in both and a flow channel the same
    # flow, and the drawdown is the difference between them. The same rule governs
    # each of the other fields: a pore pressure colour, a velocity, a gradient, all
    # mean the same amount in both sets. Each range spans every set's field so
    # nothing is clipped, and the zone is the one the first set's conductivities
    # call for.
    shared = None
    if len(tags) > 1:
        import numpy as np
        from .plot_seep import flownet_base_material
        ranges = {}
        for panel in SEEP_PANELS:
            lo, hi = [], []
            for bundle, _tag, _named, _number in tags:
                field = np.asarray((bundle.get("solution") or {})
                                   .get(panel["variable"]), dtype=float)
                field = field[np.isfinite(field)]
                if field.size:
                    lo.append(float(field.min()))
                    hi.append(float(field.max()))
            # A variable one set does not carry, or one that is flat across the
            # pair, has no shared range to hold: the panels that are drawn scale
            # themselves, as a model solved once does.
            if len(lo) == len(tags) and max(hi) > min(lo):
                ranges[panel["variable"]] = (min(lo), max(hi))
        first = tags[0][0]
        shared = {"range": ranges,
                  "base_mat": flownet_base_material(
                      first.get("seep_data") or {},
                      first.get("solution") or {})}

    for bundle, tag, named, number in tags:
        title = ("Results" if len(bundles) == 1
                 else f"Boundary Condition Set {number}")
        sec.children.append(_seep_results_section(
            slope_data, bundle, title, tag, named, opts, counter,
            figure_dir, mesh_numbers, progress, shared=shared,
            basis_named=both_bases))
    # The march last: it runs between the states above, so it is read after them.
    for bundle in transients:
        sec.children.append(_seep_transient_section(
            slope_data, bundle, "Transient Analysis" if both_bases else "Results",
            opts, counter, figure_dir, progress))
    return sec


# ---------------------------------------------------------------------------
# Finite element deformation and strength reduction
# ---------------------------------------------------------------------------

#: What each finite element results panel is called and what it draws, in the
#: order the report prints them. The panel names are :func:`plot_fem_results`'s
#: own ``plot_type`` values.
#:
#: The keys, the order and the names are the finite element results view's own —
#: :data:`studio.display_panels.FEM_PLOT_TYPES` — held against them by
#: ``test_fem_panels_mirror_the_fem_view``, so a reader who picked a plot on the
#: screen finds the same plot under the same name in the same place in the
#: report. The two lists disagreed on order: the report led with the deformed
#: mesh and the view leads with the strain field.
#:
#: The strain panel is named once, here and in
#: :data:`xslope.plot_fem.SHEAR_STRAIN_LABEL`, which the colorbar and the results
#: view read — the same literal, held together by
#: ``test_one_name_for_the_shear_strain_field``. It is written out rather than
#: imported because report.py loads without matplotlib and plot_fem does not.
#: The field had four names: this caption said "Maximum shear strain", which is
#: the name of the OTHER strain column.
#:
#: The fourth is not a field. It is drawn from the run's trial record — every
#: trial's maximum displacement against its factor — once per run rather than
#: once per field state, and only where the record carries the displacements
#: (:func:`_fem_search_figure`). Its name is
#: :data:`xslope.plot_fem.SSRM_CURVE_LABEL`, written out for the same reason.
FEM_PANELS = (
    ("shear_strain", "Viscoplastic shear strain",
     "the viscoplastic shear strain — where the section is shearing"),
    ("deformation", "Deformed mesh",
     "the deformed mesh over the original section"),
    ("displace_vector", "Displacement vectors",
     "the displacement at every node as an arrow — how the section is moving"),
    ("ssrm_curve", "Displacement vs F",
     "the maximum displacement of every trial against its strength reduction "
     "factor"),
    ("pore_pressure", "Pore pressure",
     "the pore pressure each element is given"),
)

#: The panels drawn from a solved FIELD, once per field state: every entry of
#: :data:`FEM_PANELS` but the displacement curve, which is drawn from the trials,
#: and the pore pressure, an input the same in every state, each drawn once.
FEM_FIELD_PANELS = tuple(entry for entry in FEM_PANELS
                         if entry[0] not in ("ssrm_curve", "pore_pressure"))

#: The published page each kind of one-dimensional member is modelled after.
#: Both formulations differ from the limit equilibrium treatment of the same
#: member, so the paragraph that describes one links the page that derives it.
FEM_DETAIL_DOC_PAGES = {
    "reinforcement": "reinforcement/fem.md",
    "pile": "piles/fem.md",
}

#: What a run records itself as when it solved the section once, at one strength.
#: Studio's own FEM runner writes ``"single"``; ``"fem"`` is the same statement
#: written by the engine's name. A run whose companions record no analysis at all
#: arrives as ``"loaded"`` (see :func:`_fem_sidecar_bundle`), which is the ABSENCE
#: of this fact rather than one of these values, and is what the reinforcement
#: sample — which ships no meta sidecar — comes back as.
FEM_SOLVE_KINDS = ("single", "fem")

#: The field the member profiles are read at. A strength reduction run is asked
#: about the mechanism it developed, and where no at-failure snapshot was
#: captured :func:`xslope.fem_details.effective_field_state` falls back to the
#: converged field — the selection, and the fallback, the results view's own
#: Field state control opens on.
DETAIL_FIELD_STATE = "failure"

#: The two kinds of one-dimensional member a finite element run can carry: the
#: option that prints the member's subsection, the option that prints its detail
#: figures, the heading it takes, the stem its figures are written under, what
#: one member is called and what several are.
DETAIL_KINDS = {
    "reinforcement": {
        "option": "fem_reinforcement",
        "figure_option": "fem_reinforcement_figure",
        # Headed apart from the Project Definition section of the same name: one
        # is the reinforcement as entered, this one is what the analysis put in
        # it, and a contents page with two "Reinforcement" entries says neither.
        "title": "Reinforcement Forces",
        "tag": "reinf",
        "one": "line",
        "many": "lines",
        # What the locator's caption and sentence call them. "Lines" alone is
        # what the subsection's own prose can say, having been headed
        # Reinforcement Forces; a figure caption is read out of that context.
        "mapped": "reinforcement lines",
    },
    "pile": {
        "option": "fem_piles",
        "figure_option": "fem_piles_figure",
        "title": "Pile Forces",
        "tag": "pile",
        "one": "pile",
        "many": "piles",
        "mapped": "piles",
    },
}

#: How each kind of member is modelled, in the terms its documentation page
#: uses. The linked phrase is the element formulation itself, which is what
#: separates this treatment from the limit equilibrium one. ``{nodes}`` is
#: filled in from the mesh by :func:`detail_modelling`, since a member on a
#: quadratic mesh stands on three nodes per element and on a linear mesh on two.
DETAIL_MODELLING = {
    "reinforcement": (
        "{nodes} truss elements",
        "Each reinforcement line is modeled as a chain of {nodes} truss "
        "elements on the mesh's own nodes, and carries axial tension only. The force it can "
        "hold at a point along the line is the smaller of the tensile capacity "
        "T_max and the pullout resistance developed from the nearer free end "
        "over the length between that end and the point. The bond transfer rate "
        "is the force the soil passes to the line per unit of its length: where "
        "the axial force builds along the line the soil is loading it, and where "
        "the force holds steady the soil is passing it nothing."),
    "pile": (
        "{nodes} Euler-Bernoulli beam elements",
        "Each pile is modeled as a chain of {nodes} Euler-Bernoulli beam "
        "elements on the mesh's own nodes, with a rotational degree of freedom "
        "at each. The pile "
        "resists the moving ground through its own bending stiffness rather "
        "than through a force applied to it, and the shear and moment "
        "capacities the model declares limit what it can carry."),
}


def detail_modelling(kind, fem_data):
    """``(phrase, prose)`` for one member kind, with the element named for the
    number of nodes it stands on in this mesh."""
    nodes = one_d_node_phrase(fem_data, pile=(kind == "pile"))
    phrase, prose = DETAIL_MODELLING[kind]
    return phrase.format(nodes=nodes), prose.format(nodes=nodes)

#: What one detail figure draws, per kind, as the sentence that cites it is
#: built: the subject, the verb agreeing with it, and the clause the sentence
#: ends on. The verb belongs to the subject and not to the count of figures — a
#: single quantity drawn over six figures is still drawn, not are drawn.
DETAIL_FIGURE_SHOWS = {
    "reinforcement": ("Each line's mobilized axial force against the declared "
                      "capacity envelope", "is drawn",
                      ", with the bond transfer rate beneath it"),
    "pile": ("Each pile's lateral displacement, shear, bending moment and "
             "mobilized soil reaction against depth", "are drawn", ""),
}

#: How to read one detail figure — what each panel or curve is, and what the
#: marks on it mean. The ban on self-narration is a ban on writing about the
#: document; explaining what an engineering figure plots is the opposite of that,
#: and the owner asked for it on these two (fem_piles review, 2026-08-09).
#:
#: Only what every such figure carries is stated. The marks a figure carries
#: conditionally — the shear band's crossing, the softened and pulled-out
#: elements, the peak-utilization ring — are named where the run that produced
#: them is described, so a figure with none of them is not credited with them.
DETAIL_FIGURE_READING = {
    "reinforcement": (
        "The upper panel plots the axial force the line has mobilized along its "
        "length, over the dashed capacity envelope. The envelope ramps up from "
        "each free end at the rate the pullout law declared for that line "
        "develops — a constant rate over the pullout length, or the interface "
        "resistance the effective overburden supports at each point where the "
        "line states an adhesion and an interface friction angle — and levels "
        "off at the tensile capacity T_max between them, so the force a line "
        "can hold near an end is the pullout resistance and not the capacity of "
        "the bar. Where the two meet, the line is holding everything available "
        "to it there. The point of greatest utilization is ringed, and where the "
        "line holds that utilization over a stretch every sample on the stretch "
        "is ringed and the run of curve between them thickened, so a break in "
        "the thickened curve is where the line comes off capacity. The lower panel "
        "plots the bond transfer rate dT/ds — the force the ground hands the "
        "line per unit of its length — which is how fast the force in the panel "
        "above is building: a steep stretch of force is a stretch the ground is "
        "loading, and a flat one passes its force through."),
    "pile": (
        "The four panels share one depth axis, the pile head at the top, and "
        "are read down it together: the lateral displacement of the pile, the "
        "shear and the bending moment carried through its section, and the "
        "lateral resistance the soil mobilizes against it. The shear and moment "
        "panels carry a dashed line at each declared capacity, Vcap and Mcap, "
        "drawn on both sides of the axis because either sign reaches it; a "
        "profile inside them is inside capacity. The depth of the largest "
        "moment is ringed and ruled across all four panels, and the largest "
        "shear is ringed at its own depth on its own panel. On the soil "
        "reaction panel the dashed Ito and Matsui limiting resistance is the "
        "most the ground can offer at that depth, and the panel states the peak "
        "of the mobilized reaction as a fraction of it."),
}

#: What utilization is, in the terms the kind of member it is measured on is
#: measured in. Written once per report, by the first member subsection that
#: needs it (:func:`_detail_section`), because the word is one word: a report of
#: both kinds defines it where the reinforcement is and the pile table's own
#: sentence then says what a pile's is measured against.
UTILIZATION_DEFINED = {
    "reinforcement": (
        "The utilization at a point is the force mobilized there against the "
        "capacity available there. A line's capacity ramps up from each end "
        "over the pullout length declared for that end, so the point of "
        "greatest utilization is generally not the point of greatest force."),
    "pile": (
        "The utilization is what the pile has mobilized against the capacity it "
        "is measured by: the shear against Vcap or the moment against Mcap "
        "where the model declares them, and the soil reaction against its "
        "limiting resistance where it does not."),
}

#: What the mark a figure's legend calls the shear band crossing is, per the
#: field it was read from (:func:`xslope.fem_details.band_state`). A strength
#: reduction run captured a mechanism and the mark is where it crosses the
#: member. A run that converged under gravity found no failure at all, and the
#: band it carries is where the computed shear strain concentrates — the same
#: reading, of a section that is standing. One name serves both on the figure
#: (:data:`xslope.plot_fem_details.BAND_LABEL`), because the mark is the
#: crossing and not the verdict; the sentence is what says which field the
#: crossing was read from.
#:
#: One sentence per state, because there is one mark: the shaded stretch of the
#: member the band crosses. It is measured by walking the member and sampling
#: the shear strain field along it (:func:`xslope.fem_details._band_walk`), so
#: it is where the band crosses rather than which of the member's elements the
#: crossing falls on — and the dashed rule a crossing inside one element used to
#: be drawn as, with the sentence that described it, is gone.
BAND_DEFINED = {
    "failure": (
        "The stretch shaded on a figure and labeled Shear band crossing is where "
        "the failure mechanism passes through the member, read from the shear "
        "strain field; a member the mechanism does not reach carries none."),
    "converged": (
        "The stretch shaded on a figure and labeled Shear band crossing is where "
        "the computed shear strain concentrates along the member; a member the "
        "concentration does not reach carries none."),
}


def _band_marked(profiles):
    """Whether the detail figures of these members carry the band's mark at all.

    The plotters shade the stretch the band crosses a member over
    (:mod:`xslope.plot_fem_details`), and a run whose mechanism reaches none of
    these members draws nothing. The sentence that explains the mark follows
    what was drawn, so a reader is never told to look for a mark no figure
    carries.
    """
    # A pile figure draws no mark (the owner's ruling: a pile's actions are set
    # by the soil moving past its whole length, and the mark said nothing the
    # shear-strain field does not), so only reinforcement members count here.
    # No detail figure draws the mark any more (the owner's ruling, 2026-08-25:
    # the shaded stretch was a threshold on a sampled field that no reader
    # could recover from its legend), so no page carries the sentence.
    return False
    profiles = [p for p in profiles if p.get("kind") != "pile"]
    return any(p.get("band_lo") is not None and p.get("band_hi") is not None
               for p in profiles)

#: What one detail figure's caption calls it, before the member's own name.
DETAIL_FIGURE_CAPTIONS = {
    "reinforcement": "Axial force and bond transfer along",
    "pile": "Displacement, shear, moment and soil reaction along",
}


def _percent(value):
    """``0.62`` -> ``"62%"``, and ``""`` for an unmeasurable utilization."""
    n = _num(value)
    return "" if n is None else f"{n:.0%}"


def _series(profile, key):
    """One of a profile's along-the-member series, as a plain list. The series
    are numpy arrays, which have no truth value, so an empty one is asked for by
    its length and never by ``or []``."""
    values = (profile or {}).get(key)
    return [] if values is None or len(values) == 0 else list(values)


def _detail_members(slope_data, bundle, kind, field_state=DETAIL_FIELD_STATE):
    """Every reinforcement line, or every pile, one finite element run carries.

    Enumerated through :func:`xslope.fem_details.list_lines`, which is what the
    results view's details panel lists, at the same field state — so a member the
    report describes is one the solved model actually owns elements for, and not
    a row of an input sheet the mesh never reached.

    ``field_state`` is the state the run's results are being read at — the
    section's PRIMARY state (see :func:`_fem_primary_state`), so the members and
    the fields drawn above them are the same solve.
    """
    try:
        from .fem_details import list_lines
        found = list_lines(bundle.get("fem_data") or {},
                           bundle.get("solution") or {}, slope_data,
                           field_state=field_state,
                           failure_solution=bundle.get("failure_solution"))
    except Exception:
        import traceback
        traceback.print_exc()
        return []
    return [m for m in found if m.get("kind") == kind]


def _detail_profiles(slope_data, bundle, kind, field_state=DETAIL_FIELD_STATE):
    """The along-the-member profile of every member of one kind, in list order.

    One profile is everything both the table and the detail figure read, so the
    number in a row and the curve in the figure beside it are the same series.
    """
    from . import fem_details
    out = []
    for member in _detail_members(slope_data, bundle, kind, field_state):
        read = (fem_details.pile_profile if kind == "pile"
                else fem_details.reinforcement_profile)
        try:
            out.append(read(bundle.get("fem_data") or {},
                            bundle.get("solution") or {}, member["index"],
                            slope_data, field_state=field_state,
                            failure_solution=bundle.get("failure_solution")))
        except Exception:
            import traceback
            traceback.print_exc()
    return out


#: The solved array each kind of member's forces are read out of.
_MEMBER_FORCE_KEYS = {
    "reinforcement": ("forces_1d",),
    "pile": ("forces_pile_lateral", "forces_pile_moment"),
}


def _member_forces_recorded(bundle, kind, field_state=DETAIL_FIELD_STATE):
    """Whether the field the profiles are read at carries the member forces.

    A run reloaded from companions written before the member results existed has
    the nodal and element fields and nothing else. :mod:`xslope.fem_details`
    substitutes zeros for the arrays it cannot find, so a profile is still built
    and a table of it still prints — six bars at 0.0 force and 0% of capacity,
    under a sentence saying the forces were read from the last converged field.
    Nothing was read. Where the arrays are absent the subsection says so and
    prints neither the table nor the figures.
    """
    from .fem_details import field_solution
    field = field_solution(bundle.get("solution") or {},
                           field_state=field_state,
                           failure_solution=bundle.get("failure_solution")) or {}
    for key in _MEMBER_FORCE_KEYS[kind]:
        values = field.get(key)
        if values is None or len(values) == 0:
            return False
    return True


def _figured_members(profiles):
    """Which members of one kind get a detail figure: every one of them.

    A member the analysis solved is a member the report draws. The detail figure
    is what says where along a bar the force peaks and whether the bond carried
    it there, and that question is asked of each bar separately — a table row
    gives the peak, not the profile that produced it.
    """
    return list(profiles)


def _detail_units(profiles):
    """``(force, length, moment)`` unit suffixes for the member tables, from the
    model's own declared system."""
    u = (profiles[0].get("units") if profiles else None) or {}

    def suffix(key):
        return f" ({u[key]})" if u.get(key) else ""

    return suffix("force"), suffix("length"), suffix("moment")


def _own_lines(slope_data, profiles):
    """The model's reinforcement input row behind each profile, in profile
    order — empty where the model carries no row for it."""
    lines = slope_data.get("reinforcement_lines") or []
    return [lines[p["index"] - 1] if 0 <= p["index"] - 1 < len(lines) else {}
            for p in profiles]


def _declares_residual(slope_data, profiles):
    """Whether any of these lines declares a residual capacity.

    A line that never softens has no residual: it gets no T_res column, and the
    states softening leads to are states this model cannot reach.
    """
    return _populated(_own_lines(slope_data, profiles), "t_res")


def _pile_forces_table(profiles, counter):
    """What the solution put in every pile: the largest shear and moment along
    it, the depth of each of them, and how far its head moved.

    Each peak carries its own depth. A shear reported without one cannot be
    found on the pile it came from, and reporting the moment's depth beside a
    shear with none says the two were read differently — they are not.
    """
    fu, lu, mu = _detail_units(profiles)
    headers = ["Pile", f"Length{lu}", f"Peak shear{fu}", f"At depth{lu}",
               f"Peak moment{mu}", f"At depth{lu}", f"Head movement{lu}",
               "Utilization", "State"]
    rows = []
    for profile in profiles:
        lateral = _series(profile, "u_lateral")
        head = _num(lateral[0]) if lateral else None
        rows.append([
            profile["label"], _fmt(profile.get("length"), "{:.2f}"),
            _fmt(profile.get("max_shear"), "{:,.1f}"),
            _fmt(profile.get("max_shear_depth"), "{:.2f}"),
            _fmt(profile.get("max_moment"), "{:,.1f}"),
            _fmt(profile.get("max_moment_depth"), "{:.2f}"),
            _fmt(head, "{:.4g}"),
            _percent(profile.get("peak_utilization")),
            str(profile.get("status") or ""),
        ])
    return Table(headers, rows, "Pile forces", counter.next_table())


def _joint_profiles(slope_data, bundle, field_state):
    """The interface profile of every jointed line in one run, in line order."""
    from .fem_details import joint_line_ids, joint_profile
    fem_data = bundle.get("fem_data") or {}
    solution = bundle.get("solution") or {}
    out = []
    for line_id in joint_line_ids(fem_data, solution):
        out.append(joint_profile(fem_data, solution, line_id, slope_data,
                                 field_state=field_state,
                                 failure_solution=bundle.get("failure_solution")))
    return [p for p in out if len(p.get("s", []))]


def _joint_table(profiles, counter):
    """What the interfaces did: how much of each line slid, and how far.

    The share is measured on the stations, which is where the state is decided:
    a line whose whole length is at its Mohr-Coulomb limit reads 100%, and one
    the surface merely touches reads the fraction it touched.
    """
    import numpy as _np
    lu = ""
    for profile in profiles:
        u = profile.get("units", {}) or {}
        if u.get("length"):
            lu = f" ({u['length']})"
            break
    headers = ["Line", f"Length{lu}", "Slipping", f"Peak slip{lu}", "State"]
    rows = []
    for profile in profiles:
        slipping = _np.asarray(profile.get("slipping", []), dtype=bool)
        opened = _np.asarray(profile.get("open", []), dtype=bool)
        moving = slipping | opened
        share = (float(moving.sum()) / len(moving)) if len(moving) else None
        slip = _np.abs(_np.asarray(profile.get("slip", []), dtype=float))
        rows.append([
            profile["label"],
            _fmt(profile.get("length"), "{:.2f}"),
            _percent(share),
            _fmt(float(slip.max()) if len(slip) else None, "{:.4g}"),
            str(profile.get("status") or ""),
        ])
    return Table(headers, rows, "Interface (joint) response", counter.next_table())


def _detail_section(slope_data, bundle, kind, tag, opts, counter, figure_dir,
                    progress=None, field_state=DETAIL_FIELD_STATE, defined=None):
    """One kind of one-dimensional member in one finite element run.

    Returns None where the run carries no member of this kind, or where the
    options switched the subsection off: a model with no reinforcement gets no
    reinforcement heading, on the same rule the Project Definition sections
    follow.
    """
    spec = DETAIL_KINDS[kind]
    if not opts[spec["option"]]:
        return None
    profiles = _detail_profiles(slope_data, bundle, kind, field_state)
    if not profiles:
        return None

    sec = Section(spec["title"])
    phrase, modelling = detail_modelling(kind, bundle.get("fem_data") or {})
    url = docs_url(FEM_DETAIL_DOC_PAGES[kind])
    sec.blocks.append(Prose(modelling, links=[(phrase, url)] if url else []))

    # Nothing was measured, so nothing is reported. See
    # :func:`_member_forces_recorded`: the profiles a field carrying no member
    # forces yields are zeros substituted for an absent array, and a table of
    # them reads as members the analysis found at rest.
    if not _member_forces_recorded(bundle, kind, field_state):
        sec.blocks.append(Prose(
            f"The saved solution records no forces in the {spec['many']}, so "
            f"none are reported."))
        return sec

    # Which field the forces were read from, named the way the results view
    # names it: the developed mechanism where the run captured one, and the
    # converged field where it did not.
    from .fem_details import band_state, field_state_label
    state = field_state_label(profiles[0].get("field_state", "converged"))
    read_at = ("The forces are read from the developed mechanism at failure."
               if state == "at failure" else
               "The forces are read from the last converged field.")

    # Where the members are. A table row and a detail figure both name a member,
    # and nothing in the report said where on the slope that member is — the
    # locator does, once, above the details it locates, and under the same option
    # they are drawn by.
    locator = None
    if opts[spec["figure_option"]]:
        path = os.path.join(figure_dir, f"fem_{tag}_{spec['tag']}_map.png")

        def draw_map(fig):
            from .plot_fem_details import plot_member_map
            plot_member_map(bundle.get("fem_data") or {}, slope_data, kind,
                            fig=fig)

        if progress:
            progress(f"where the {spec['many']} are")
        if _render(draw_map, path, opts):
            locator = Figure(path, f"The {spec['mapped']} in the section",
                             counter.next_figure(),
                             source=f"fem {tag} {kind} map")

    # The two terms the table and the figures are read in. Each is written the
    # first time the report needs it and not again (``defined``), which for a
    # report of one run carrying both kinds of member puts them in the
    # reinforcement subsection and leaves the pile subsection to its own facts.
    if defined is None:
        defined = set()
    definitions = []
    if "utilization" not in defined:
        defined.add("utilization")
        definitions.append(UTILIZATION_DEFINED[kind])

    # The reinforcement carries NO summary table. Its capacities are already in
    # the properties table of this engine's own inputs, and where the force
    # peaks, how far it is utilized and what state it is in are read off the
    # annotated figure of the line itself — a row per line restated them at one
    # point apiece (the owner's ruling, fem_reinforce review). The piles keep
    # theirs: their peaks are numbers a reader checks against capacities and
    # cannot take off four stacked panels.
    table = None
    if kind == "pile":
        table = _pile_forces_table(profiles, counter)
        gives = ("its length, the largest shear and bending moment along it, "
                 "the depth of each of them, the lateral displacement of its "
                 "head, and the utilization it reaches")
    # What each state a figure reports means, defined in the words the solver's
    # own summary and the Studio panel use (there is one vocabulary, held in
    # xslope.fem_details.REINFORCEMENT_STATES). Only the states this model can
    # reach are defined: without a residual capacity a line cannot soften or
    # rupture, and defining those two would describe behavior the run has none of.
    states = ""
    if kind == "reinforcement":
        from .fem_details import REINFORCEMENT_STATES
        reachable = ["near capacity", "pullout", "yielded"]
        if _declares_residual(slope_data, profiles):
            reachable += ["softened", "ruptured"]
        states = "".join(f" A line reported {REINFORCEMENT_STATES[key][0]} "
                         f"{REINFORCEMENT_STATES[key][1]}."
                         for key in reachable)

    # What a member is NAMED by, for the locator to send a reader to. With a
    # summary table that is the table; without one it is the properties table
    # this engine's inputs printed, which carries the same labels.
    if table is not None:
        where, table_links = cite("Table", table.number)
    else:
        named_in = (opts.get("_fem_member_tables") or {}).get(kind)
        where, table_links = cite("Table", named_in or 0)

    figures = []
    if opts[spec["figure_option"]]:
        chosen = _figured_members(profiles)
        for profile in chosen:
            path = os.path.join(
                figure_dir, f"fem_{tag}_{spec['tag']}{profile['index']}.png")

            def draw(fig, profile=profile):
                from .plot_fem_details import plot_detail
                plot_detail(profile, fig=fig)

            if progress:
                progress(f"the {spec['one']} detail — {profile['label']}")
            if _render(draw, path, opts):
                figures.append(Figure(
                    path,
                    f"{DETAIL_FIGURE_CAPTIONS[kind]} {profile['label']}",
                    counter.next_figure(),
                    source=f"fem {tag} {kind} {profile['index']}"))

    # Six bars printed "Figure 8, Figure 9, Figure 10, Figure 11, Figure 12
    # and Figure 13", which is the word Figure six times for one fact. A run
    # of consecutive numbers is cited as a range; see :func:`cite_range`.
    named, figure_links = cite_range(
        "Figure", [figure.number for figure in figures])

    # The locator's sentence names the table and the detail figures by their
    # numbers, so both are numbered before it is written — the blocks still
    # print locator first. A pair of figures is cited as "Figure 8 and Figure
    # 9", and joining the table on with a second "and" would stack the
    # conjunctions; the comma reads the three as one list.
    if locator is not None:
        shown, map_links = cite("Figure", locator.number)
        pieces = [p for p in (where, named) if p]
        labeled_in = (f"{pieces[0]}, {pieces[1]}"
                      if len(pieces) == 2 and " and " in pieces[1]
                      else " and ".join(pieces))
        sec.blocks.append(Prose(
            f"The {spec['mapped']} the analysis carries are shown in their "
            f"positions on the section in {shown}"
            + (f", labeled with the names used in {labeled_in}." if labeled_in
               else "."),
            links=map_links + list(table_links) + list(figure_links)))
        sec.blocks.append(locator)

    # The table first, then the terms it is read in. Leading with the definition
    # of utilization put a term in front of a reader who had not yet been told
    # anything was being measured; a definition arrives where the word it defines
    # has just been used.
    if table is not None:
        sec.blocks.append(Prose(
            f"The forces developed in each {spec['one']} are listed in {where}, "
            f"including {gives}. "
            f"{' '.join(definitions)}{states} {read_at}".strip(),
            links=table_links))
        sec.blocks.append(table)

    if figures:
        links = (list(table_links) if table is not None else []) + figure_links
        subject, verb, tail = DETAIL_FIGURE_SHOWS[kind]
        text = (f"{subject} {verb} in {named}{tail}. "
                f"{DETAIL_FIGURE_READING[kind]}")
        # Where there is no summary table, the terms the figures are read in
        # arrive here — with the word each defines in front of the reader.
        if table is None:
            # A capacity envelope that is flat along the middle of a line, and a
            # force capped by it, put the greatest utilization along a stretch
            # of the line rather than at one point of it, and the figure draws
            # the stretch. Said only where some line does that, and once for
            # however many do.
            stretch = ""
            if any(p.get("peak_span") for p in (chosen or profiles)):
                stretch = (
                    " A line that reaches its greatest utilization at more than "
                    "one point has every one of those points ringed and the run "
                    "of curve between them thickened, so what the mark shows is "
                    "the whole stretch the line holds that utilization over.")
                if any(len(_series(p, "peak_gap_s"))
                       for p in (chosen or profiles)):
                    stretch += (
                        " A point inside that stretch which stands below them "
                        "breaks the thickened run, so the mark comes in pieces "
                        "where the line comes off capacity.")
            trailing = " ".join(
                part.strip() for part in
                [stretch, " ".join(definitions), states, read_at]
                if part.strip())
            if trailing:
                text += f" {trailing}"
        # The mark the figures carry that nothing else in the report explains,
        # written the first time a figure carries it — and it does not mean the
        # same thing on every run, so the definition follows the run. A run that
        # converged under gravity reached no failure, and calling the band it
        # carries a failure mechanism describes a collapse the analysis never
        # found. Keyed by which sentence it is, so a report carrying both kinds
        # of run writes each once rather than letting the first silence the
        # second.
        # Written only where the figures below carry the mark at all.
        band = BAND_DEFINED.get(
            band_state(bundle.get("solution") or {},
                       bundle.get("failure_solution"))
        ) if _band_marked(chosen or profiles) else None
        if band and band not in defined:
            defined.add(band)
            text += f" {band}"
        if len(figures) < len(profiles):
            # A profile whose plot could not be produced is still part of the
            # run, and the sentence says how many are not drawn — pointing at
            # the table that does hold them where there is one.
            rest = len(profiles) - len(figures)
            text += (f" The remaining {rest} of the {len(profiles)} "
                     f"{spec['many']} are given in {where} alone."
                     if table is not None else
                     f" The remaining {rest} of the {len(profiles)} "
                     f"{spec['many']} could not be drawn.")
        sec.blocks.append(Prose(text, links=links))
        for figure in figures:
            sec.blocks.append(figure)
    elif table is None:
        # No table and no figure: the terms are owed to a reader who has been
        # told the analysis carries these members and shown nothing of them.
        trailing = " ".join(part.strip() for part in
                            [" ".join(definitions), states, read_at]
                            if part.strip())
        if trailing:
            sec.blocks.append(Prose(trailing))

    # The interfaces, where the mesh was split along a line. They belong under
    # the reinforcement heading because a phase 1 joint IS a reinforcement line:
    # the sheet is the bar the table above reports, and this is what the soil on
    # either side of it did.
    if kind == "reinforcement":
        for block in _joint_blocks(slope_data, bundle, counter, field_state):
            sec.blocks.append(block)
    return sec


def _joint_blocks(slope_data, bundle, counter, field_state):
    """The interface paragraph and table for one run, or an empty list.

    The lines the mesh was split along, whichever sheet they came from: a
    reinforcement line whose Joint column is set, which keeps its sheet between
    the two faces, and a line off the joints sheet, which has nothing between
    them. Both are interfaces and both are read the same way.
    """
    joints = _joint_profiles(slope_data, bundle, field_state)
    if not joints:
        return []
    jt = _joint_table(joints, counter)
    at, at_links = cite("Table", jt.number)
    return [Prose(
        f"The mesh is split along {len(joints)} of the model's lines, so the "
        f"material on one side of each is a separate body from the material on "
        f"the other, joined by interface elements carrying that line's own "
        f"Mohr-Coulomb strength. What those interfaces did is listed in {at} — "
        f"the share of each line's length standing at its limit, and the "
        f"largest tangential offset the two faces reached.",
        links=at_links), jt]


def _deformation_exaggeration(scale, stated=None):
    """`" The deformed grid is drawn at 54 times the computed displacement."`, or
    `""` where the panel is drawn at true scale or the field cannot be measured.

    The multiplier is the one the panel was drawn at — resolved in
    :func:`_fem_state_scales` and handed both to the plotter and to here, so the
    sentence and the figure cannot state two different exaggerations. A section
    drawn at two states is drawn at two multipliers, each chosen so that state's
    own displacements can be seen, and each is stated with the state it belongs
    to.

    ``stated`` is the set of multipliers already written in this paragraph: two
    states that landed on the same one say it once.
    """
    scale = _num(scale)
    if not scale:
        return ""
    from .plot_fem import format_deform_scale
    shown = format_deform_scale(scale)
    if shown == "1.0":
        return ""
    if stated is not None:
        if shown in stated:
            return ""
        stated.add(shown)
    return (f" The deformed grid is drawn at {shown} times the computed "
            f"displacement.")


def _fem_state_scales(fem_data, field):
    """The contour range, exaggeration and arrow scale ONE state's panels are
    drawn at.

    Each state is scaled to its own field. A strength reduction run drawn at
    both states carries a mechanism whose strains and displacements are orders
    above the standing section's: pinned to the pair, the last converged trial's
    strain panel is one flat colour under a colorbar it never reaches, its
    deformed grid is drawn at an exaggeration chosen for the collapse and shows
    no deformation at all, and its arrows are dust (the owner's reading of
    fem_griffiths1_load, Figures 7-9). A picture of the standing section that
    cannot be read is not a comparison; it is a blank page with a legend.

    Only the exaggeration is resolved here for the plotter — the rest are left
    ``None``, which is each panel scaling itself — because the paragraph states
    the multiplier and the number it states must be the number the panel was
    drawn at.
    """
    from .plot_fem import deformation_scale
    scales = {"vmin": None, "vmax": None, "deform_scale": None,
              "vector_max": None}
    if field is None:
        return scales
    try:
        scales["deform_scale"] = deformation_scale(fem_data, field)
    except Exception:
        import traceback
        traceback.print_exc()
    return scales


#: The field states the results panels can be drawn at, in the order they are
#: printed, with the option that asks for each. "At failure" is the developed
#: mechanism a strength reduction run captured beyond its critical factor; "last
#: converged" is the sub-critical field the bisection kept. They are different
#: pictures of one run and a reader may want either or both, so each is a box
#: (Norm's ruling): at failure on by default, last converged off.
FEM_FIELD_STATES = (("failure", "fem_state_failure"),
                    ("converged", "fem_state_converged"))

#: How the sentence naming a state's figures opens, where a run is drawn at more
#: than one. The results view's own names for the states read as qualifiers on a
#: control ("at failure", "last converged") and not as the start of a sentence.
FEM_STATE_LEADS = {"failure": "At failure",
                   "converged": "At the last converged trial"}
#: The "failure" state's lead and name on a run that found no failure, whose
#: failure field is the undecided top trial of its final bracket.
FEM_UNDECIDED_LEAD = "At the last trial, which the search could not decide"
FEM_UNDECIDED_NAME = "last trial (undecided)"


def _fs_is_lower_bound(bundle):
    """Did this run find no failure, so that its factor of safety is a lower
    bound? Read off the bundle, then the run record it carries."""
    return bool(bundle.get("fs_is_lower_bound")
                or (bundle.get("meta") or {}).get("fs_is_lower_bound"))


def _fem_states(bundle, opts):
    """Which field states one run's result panels are drawn at, in print order.

    The selection is the user's; the answer is what the run can actually show for
    it. A state asked for that the run never captured falls back to the converged
    field — there is only one field to read — and the two selections then name one
    picture, which is drawn once. A section that printed the same three panels
    twice under two headings would be claiming a comparison it does not have.
    """
    from .fem_details import effective_field_state
    solution = bundle.get("solution") or {}
    failure = bundle.get("failure_solution")
    out = []
    for state, option in FEM_FIELD_STATES:
        if not opts[option]:
            continue
        effective = effective_field_state(solution, state,
                                          failure_solution=failure)
        if effective not in out:
            out.append(effective)
    return out


def _fem_primary_state(bundle, opts):
    """The state the member forces are read at: at failure where that was asked
    for AND captured, the converged field otherwise.

    ONE state, so there is one table of member forces and one sentence saying
    which field it was read from — a run drawn at both states does not get two
    tables of the same bars.
    """
    states = _fem_states(bundle, opts)
    return states[0] if states else "converged"


def _fem_state_sentence(states, wanted, ssrm, lower=False):
    """What the panels below are drawn from, in the words the results view's own
    Field state control uses.

    Four cases, and each of them is a different fact: the mechanism at failure;
    the last converged trial; both, drawn against each other; and a mechanism that
    was asked for and never captured, where the converged field is drawn and the
    sentence says why it is the one there.
    """
    if not states:
        return ""
    missed = "failure" in wanted and "failure" not in states
    if lower and "failure" in states:
        # A run that found no failure draws its undecided top trial there.
        if len(states) > 1:
            return ("The plots below are drawn twice: first the last trial the "
                    "search solved, which it could not decide, and then the last "
                    "trial that reached equilibrium. Each state is drawn on its "
                    "own scale.")
        return ("The plots below show the last trial the search solved, which "
                "it could not decide.")
    if states == ["failure"]:
        return ("The plots below show the mechanism at failure — the trial at "
                "which the section could not reach equilibrium.")
    if len(states) > 1:
        return ("The plots below are drawn twice: first the mechanism at "
                "failure — the trial at which the section could not reach "
                "equilibrium — and then the last trial that reached "
                "equilibrium. Each state is drawn on its own scale, so the "
                "smaller displacements of the standing section can be read.")
    if missed:
        return ("No at-failure snapshot was captured for this run, so the "
                "plots below show the last trial that reached equilibrium."
                if ssrm else
                "No at-failure snapshot was captured for this run, so the "
                "plots below show the solution the run carries.")
    return "The plots below show the last trial that reached equilibrium."


def _fem_results_section(slope_data, bundle, title, tag, opts, counter,
                         figure_dir, progress=None, defined=None):
    """One finite element run: its figures and the answer it reached.

    ``defined`` is the set of terms the report has already defined, carried in
    so that a definition a member subsection owes its reader is written once
    however many runs and however many kinds of member the report describes.
    """
    fem_data = bundle.get("fem_data") or {}
    solution = bundle.get("solution") or {}
    failure = bundle.get("failure_solution")
    ssrm = str(bundle.get("analysis")) == "ssrm"
    label = "strength reduction" if ssrm else "finite element"
    sub = Section(title)

    from .fem_details import field_solution, field_state_label
    states = _fem_states(bundle, opts)
    wanted = [state for state, option in FEM_FIELD_STATES if opts[option]]
    fields = {state: field_solution(solution, state, failure_solution=failure)
                     or {} for state in states}
    # Each state scaled to its OWN field: the contour range, the exaggeration
    # and the arrow scale of a mechanism are not the ones a standing section can
    # be read at (:func:`_fem_state_scales`).
    scales = {state: _fem_state_scales(fem_data, fields[state])
              for state in states}

    # The panels are rendered one to a figure rather than stacked into one: each
    # is then the size every other figure in the report is, instead of a third of
    # it. They are drawn ahead of the paragraph that reports the answer, which
    # names them. A state is qualified in the caption only where more than one is
    # drawn — the rule the paired seepage sets follow, and for the same reason: a
    # caption reading "at failure" on the only field there is qualifies nothing.
    figures = []
    lower = ssrm and _fs_is_lower_bound(bundle)
    if opts["fem_figure"]:
        for state in states:
            named_state = (FEM_UNDECIDED_NAME if (lower and state == "failure")
                           else field_state_label(state))
            for panel, caption, shows in FEM_FIELD_PANELS:
                stem = (f"fem_{tag}_{panel}" if len(states) == 1
                        else f"fem_{tag}_{panel}_{state}")
                path = os.path.join(figure_dir, f"{stem}.png")

                def draw(fig, panel=panel, state=state):
                    from .plot_fem import plot_fem_results
                    # No in-figure title. Every other figure in the report is
                    # captioned and left to its caption; these three carried a
                    # title as well, which stated the factor of safety a third
                    # time and at a different rounding from the paragraph above.
                    plot_fem_results(fem_data, solution, plot_type=[panel],
                                     fig=fig, fs=_num(bundle.get("FS")),
                                     fs_is_lower_bound=lower,
                                     failure_solution=failure, show_title=False,
                                     field_state=state,
                                     deform_scale=scales[state]["deform_scale"],
                                     vmin=scales[state]["vmin"],
                                     vmax=scales[state]["vmax"],
                                     vector_max=scales[state]["vector_max"])

                at = f" — {named_state}" if len(states) > 1 else ""
                if progress:
                    progress(f"the {caption.lower()}{at} — {label}")
                if _render(draw, path, opts):
                    figures.append((panel, state, Figure(
                        path, f"{caption} — {label} analysis{at}",
                        counter.next_figure(),
                        source=f"fem {tag} {panel}"
                               + ("" if len(states) == 1 else f" {state}"))))

    # One sentence per state: six figures named in a single sentence, each with
    # its state hung off the end of what it draws, gave "where the section is
    # shearing at failure … how the section is moving last converged". The state
    # leads its own sentence instead, and a run drawn at one state keeps the
    # sentence it has always had. What each panel draws is said ONCE, in the
    # first state's sentence: the second state's cites its figures and no more,
    # rather than repeating the three descriptions verbatim in one paragraph.
    links = []
    sentences = []
    described = False
    stated = set()
    for state in states:
        named = []
        wheres = []
        for panel, panel_state, figure in figures:
            if panel_state != state:
                continue
            shows = next(s for p, _c, s in FEM_PANELS if p == panel)
            where, link = cite("Figure", figure.number)
            links += link
            named.append(f"{where} shows {shows}")
            wheres.append(where)
        if not named:
            continue
        lead_words = (FEM_UNDECIDED_LEAD if (lower and state == "failure")
                      else FEM_STATE_LEADS[state])
        lead = f"{lead_words}, " if len(states) > 1 else ""
        if described:
            draw = "show" if len(wheres) > 1 else "shows"
            said = (f"{lead}{_join(wheres)} {draw} the same "
                    f"{'quantities' if len(wheres) > 1 else 'quantity'}.")
        else:
            said = f"{lead}{_join_clauses(named)}."
            described = True
        # A deformed grid is drawn at an exaggeration and its shape is not the
        # shape of the slope, so the multiplier is stated with the state it
        # belongs to — each state is scaled to its own field, and one number
        # standing for both would be true of neither. Stated once per value: two
        # states that landed on the same multiplier say it once.
        if any(p == "deformation" and s == state for p, s, _f in figures):
            said += _deformation_exaggeration(scales[state]["deform_scale"],
                                              stated)
        sentences.append(said)
    drawn = (" " + " ".join(sentences)) if sentences else ""

    fs = _num(bundle.get("FS"))
    if ssrm and fs is not None:
        # The state sentence is empty where no panels were asked for: there is
        # then no field drawn to say anything about.
        state = _fem_state_sentence(states, wanted, ssrm, lower=lower)
        if lower:
            # The search found no failure, so the number is the highest
            # strength the slope was confirmed to stand at: a lower bound, cut
            # down to the closing summary's two decimals.
            from .fem import ssrm_bound_text
            bound = ssrm_bound_text(fs)
            top = (ssrm_record(bundle).get("final_interval") or (fs, fs))[1]
            sub.blocks.append(Prose(
                f"The shear strength reduction search found no failure up to "
                f"F = {float(top):.4f}, so it "
                f"gives a lower bound on the factor of safety: at least {bound}."
                + (f" {state}" if state else "") + drawn,
                bold=[bound], links=links))
        else:
            sub.blocks.append(Prose(
                f"The shear strength reduction method gives a factor of safety of "
                f"{fs:.3f}." + (f" {state}" if state else "") + drawn,
                bold=[f"{fs:.3f}"], links=links))
    else:
        F = _num(solution.get("F"))
        at = f" at a strength reduction factor of {F:.3f}" if F is not None else ""
        u_max = _num(solution.get("max_displacement"))
        lbl = _unit_labels(slope_data) or {}
        length = lbl.get("length") or ""
        moved = (f" The largest computed displacement is {u_max:.4g} "
                 f"{length}.".replace(" .", ".") if u_max is not None else "")
        # Whether a strength reduction was run is a fact about the run, and a
        # solution restored from files that record no analysis type does not
        # carry it. "No strength reduction was run" was printed on every
        # solution without a factor of safety, including reinforce_fem's, whose
        # companions carry no meta at all — an assertion about a run made from
        # the silence of the file that saved it.
        if str(bundle.get("analysis") or "").strip().lower() in FEM_SOLVE_KINDS:
            says = ("No strength reduction was run, so this analysis reports no "
                    "factor of safety.")
        else:
            says = ("The saved solution does not record which analysis produced "
                    "it, and carries no factor of safety.")
        sub.blocks.append(Prose(
            f"The section was solved for its displacements under gravity{at}. "
            f"{says}{moved}{drawn}", links=links))
        # Whether the trial closed, where the solution records it. A trial that
        # stopped short reports displacements that are not an equilibrium state,
        # and one whose file never recorded the fact is left unclaimed: the
        # sentence follows the record, not the existence of a saved field.
        converged = solution.get("converged")
        if converged is not None:
            sub.blocks.append(Prose(
                "The solution converged." if converged else
                "The solution did not converge, and the displacements it "
                "reports are not an equilibrium state."))

    for _panel, _state, figure in figures:
        sub.blocks.append(figure)

    # The fourth plot, where the run kept a record of its trials with their
    # displacements: every trial's maximum displacement against its factor. A run
    # that kept no trials — a displacement catastrophe run keeps none, and so does
    # one saved before the record was persisted, or before trials carried their
    # displacement — has nothing to draw and no sentence about it.
    search = _fem_search_figure(bundle, tag, opts, counter, figure_dir, progress)
    if search is not None:
        sub.blocks.append(search[0])
        sub.blocks.append(search[1])

    # The fifth: the pore pressure the run gave each element, once — it is an
    # input, the same at every F and in either field state.
    water = _fem_pore_pressure_figure(slope_data, bundle, tag, opts, counter,
                                      figure_dir, progress)
    if water is not None:
        sub.blocks.append(water[0])
        sub.blocks.append(water[1])

    # The members the run carries, after the fields it solved: what a bar or a
    # pile ended up holding is read off the same solution the fields are.
    _saw_reinforcement = False
    for kind in DETAIL_KINDS:
        child = _detail_section(slope_data, bundle, kind, tag, opts, counter,
                                figure_dir, progress, _fem_primary_state(bundle, opts),
                                defined)
        if child is not None:
            sub.children.append(child)
            _saw_reinforcement = _saw_reinforcement or kind == "reinforcement"
    # A model whose only lines are joints has no reinforcement subsection to put
    # the interface table in, and the interfaces are still what its mesh was
    # split along, so the table gets a heading of its own.
    if not _saw_reinforcement:
        blocks = _joint_blocks(slope_data, bundle, counter,
                               _fem_primary_state(bundle, opts))
        if blocks:
            joint_sec = Section("Interfaces")
            for block in blocks:
                joint_sec.blocks.append(block)
            sub.children.append(joint_sec)
    return sub


def _fem_search_drawn(bundle, opts):
    """Will this run's block carry the displacement-vs-F figure? The option, and
    whether the run kept trials with displacements to draw — the one question,
    asked by the builder and by :func:`planned_figures`, so the count and the
    build cannot disagree."""
    if not opts["fem_convergence_figure"]:
        return False
    if str(bundle.get("analysis")) != "ssrm":
        return False
    try:
        from .plot_fem import ssrm_curve_unavailable
        return ssrm_curve_unavailable(ssrm_record(bundle)) is None
    except Exception:
        return False


def _fem_pore_pressure_drawn(bundle, opts):
    """Will this run's block carry the pore-pressure figure? The option, and
    whether any element is given a pore pressure at all: a dry model's figure
    would be white. Asked by the builder and by :func:`planned_figures`."""
    if not opts.get("fem_pore_pressure_figure", True):
        return False
    fem_data = bundle.get("fem_data")
    if not fem_data or fem_data.get("nodes") is None:
        return False
    try:
        from .fem import pore_pressure_by_material
        return any(float(p["u"].max()) > 0.0
                   for p in pore_pressure_by_material(fem_data))
    except Exception:
        return False


#: How the pore-pressure figure's sentence says where each material's water
#: comes from.
_PP_SOURCE_WORDS = {
    "piezo": "from the piezometric line, drawn in blue",
    "seep": "from the seepage solution, whose phreatic surface is drawn in black",
    "ru": "from a pore pressure ratio",
}


def _fem_pore_pressure_figure(slope_data, bundle, tag, opts, counter, figure_dir,
                              progress=None):
    """``(sentence, figure)`` for the pore pressure each element is given, or
    ``None`` when the option is off or no element carries any."""
    if not _fem_pore_pressure_drawn(bundle, opts):
        return None
    from .fem import pore_pressure_by_material
    from .plot_fem import plot_fem_results
    fem_data = bundle["fem_data"]
    path = os.path.join(figure_dir, f"fem_{tag}_pore_pressure.png")
    caption, shows = next((c, s) for p, c, s in FEM_PANELS if p == "pore_pressure")

    def draw(fig):
        plot_fem_results(fem_data, bundle.get("solution") or {},
                         plot_type=["pore_pressure"], fig=fig, show_title=False)

    if progress:
        progress(f"the {caption.lower()} plot")
    if not _render(draw, path, opts):
        return None
    figure = Figure(path, f"{caption} — the finite element model",
                    counter.next_figure(), source=f"fem {tag} pore_pressure")
    where, links = cite("Figure", figure.number)

    # Where each material's water comes from, by name, grouped by source.
    names = [m.get("name") or f"material {i + 1}"
             for i, m in enumerate(slope_data.get("materials") or [])]
    by_source = {}
    for p in pore_pressure_by_material(fem_data):
        i = p["material"] - 1
        by_source.setdefault(p["source"], []).append(
            names[i] if 0 <= i < len(names) else f"material {p['material']}")
    parts = []
    for src in ("piezo", "seep", "ru", "none"):
        mats = by_source.get(src)
        if not mats:
            continue
        many = len(mats) > 1
        if src == "none":
            parts.append(f"{_join(mats)} {'carry' if many else 'carries'} none")
        else:
            parts.append(f"{_join(mats)} {'take' if many else 'takes'} it "
                         f"{_PP_SOURCE_WORDS[src]}")
    said = (f"{where} shows {shows}: {'; '.join(parts)}. Ground with no pore "
            f"pressure is white.")
    return Prose(said, links=links), figure


def _fem_search_figure(bundle, tag, opts, counter, figure_dir, progress=None):
    """``(sentence, figure)`` for the displacement of every trial against its
    strength reduction factor, or ``None``."""
    if not _fem_search_drawn(bundle, opts):
        return None
    from .plot_fem import plot_ssrm_curve, ssrm_curve_points
    record = ssrm_record(bundle)
    fem_data = bundle.get("fem_data") or {}
    path = os.path.join(figure_dir, f"fem_{tag}_ssrm_curve.png")
    caption, shows = next((c, s) for p, c, s in FEM_PANELS if p == "ssrm_curve")

    def draw(fig):
        ax = fig.add_subplot(111)
        plot_ssrm_curve(ax, record, fem_data=fem_data, show_title=False)
        fig.tight_layout()

    if progress:
        progress(f"the {caption.lower()} plot")
    if not _render(draw, path, opts):
        return None
    figure = Figure(path, f"{caption} — strength reduction analysis",
                    counter.next_figure(), source=f"fem {tag} ssrm_curve")
    where, links = cite("Figure", figure.number)
    points = ssrm_curve_points(record)
    open_ = any(not p["stood"] for p in points)
    said = (f"{where} shows {shows}, for each of the {len(points)} trials the "
            f"search solved. The line joins the trials in which the slope reached "
            f"equilibrium"
            + ("; an open marker is a trial that was stopped before it did, drawn "
               "where it was when it was stopped, still moving" if open_ else "")
            + ".")
    interval = record.get("final_interval")
    if record.get("fs_is_lower_bound") and interval:
        # The ruled line is the lower bound; say what it is and why.
        said += (f" The dashed line marks the lower bound on the factor of "
                 f"safety, F = {float(interval[0]):.4f}, the highest strength at "
                 f"which the slope came to rest. The trial above it, at "
                 f"F = {float(interval[1]):.4f}, ended undecided, so the search "
                 f"found no failure up to that strength.")
    cycled = _standing_edge_cycled(record)
    if cycled is not None:
        said += " " + cycled
    limited = _failing_edge_on_budget(record)
    if limited is not None:
        F, iterations = limited
        said += (f" At F = {F:.3f}, the top of the bracket, the trial hit the "
                 f"{iterations:,}-iteration limit while the slope was still moving "
                 f"slowly. The factor of safety depends on the iteration limit "
                 f"here.")
    return Prose(said, links=links), figure


def _standing_edge_cycled(record):
    """The contact-cycle verdict of the standing bracket edge, as the sentence
    :func:`xslope.fem.contact_cycle_sentence` gives it, when that trial stood on
    the contact-cycle reading (see ``xslope.fem.JOINT_CYCLE_ON``); else ``None``.
    The run log and :func:`xslope.fem.ssrm_run_summary` give the same words."""
    interval = record.get("final_interval")
    if not interval:
        return None
    from .fem import _edge_trial, _stop_reading, contact_cycle_sentence
    trial = _edge_trial([t for t in (record.get("trials") or [])
                         if isinstance(t, dict)], float(interval[0]), True)
    reading = None if trial is None else _stop_reading(trial, "contact_cycle")
    if reading is None:
        return None
    return contact_cycle_sentence(reading, float(trial["F"]))


def _failing_edge_on_budget(record):
    """``(F, iterations)`` for a run whose failing bracket edge is a trial the
    iteration limit stopped while the slope was still moving slowly, else
    ``None`` — the reading
    :func:`xslope.fem.ssrm_run_summary` gives the same trial."""
    interval = record.get("final_interval")
    if not interval:
        return None
    from .fem import _HYBRID_GROWTH_MIN, _edge_trial
    trial = _edge_trial([t for t in (record.get("trials") or [])
                         if isinstance(t, dict)], float(interval[1]), False)
    if trial is None or trial.get("exit_reason") in (
            "diverging", "disp_limit", "displacement_limit", "steady_slip",
            "nonfinite", "yield_gate", "inconclusive"):
        return None
    # A trial still moving fast when the iteration limit stopped it was failing;
    # only one still moving slowly leaves the answer depending on the limit.
    if trial.get("verdict") in ("FAILED", "STABLE_STUCK", "JOINT_SETTLED"):
        return None
    growth = _num(trial.get("growth"))
    if growth is None or growth <= _HYBRID_GROWTH_MIN:
        return None
    return float(trial["F"]), int(trial.get("iterations") or 0)


#: What each failure criterion decides, in one sentence, keyed by the value
#: :func:`xslope.fem.solve_ssrm` records under ``failure_criterion``. Which one
#: was used changes the answer, so it is stated where the run recorded it — and
#: nothing is said about it where the run did not.
#:
#: The three here are the three that BISECT A BRACKET, and each is a rule for
#: reading one trial's verdict; the search they share is described once, in
#: :data:`SSRM_BISECTION`. The fourth criterion, ``displacement_increase``, does
#: not bisect a bracket of stood-and-fell trials at all, and is described whole
#: in :data:`SSRM_CATASTROPHE`.
SSRM_CRITERIA = {
    # The rule is written from the direction the code decides it in. `stable` is
    # true only for a converged trial or a STABLE_STUCK one, and
    # :func:`xslope.fem.classify_nonconvergence` returns STABLE_STUCK only where
    # BOTH displacement signals are absent — at elastic scale and no longer
    # growing. Everything else counts as failed, AMBIGUOUS included, and
    # AMBIGUOUS is exactly one signal without the other. So a sentence demanding
    # both signals to fail a trial ("displacements are both large and still
    # growing") claims a stricter test than the one that ran: noncircular_fem
    # fails two trials whose displacements were past elastic scale and not
    # growing at all, and one of them is the bracket end its factor of safety is
    # the midpoint of.
    "hybrid": ("A trial that cannot reach equilibrium counts as failed unless "
               "its computed displacements both stayed at the elastic scale of "
               "that same trial and stopped growing. Where they did, the "
               "non-convergence is read as a failure to settle rather than a "
               "failure of the slope, and the trial is counted as standing."),
    "non_convergence": ("A trial counts as failed when the viscoplastic "
                        "solution cannot reach equilibrium at that factor "
                        "within the iteration budget it was given."),
    "displacement_limit": ("A trial counts as failed when its viscoplastic "
                           "displacement passes the limit set for the run."),
}

#: How a bracketing run searches, with ``{narrower}`` and ``{bracket}`` filled
#: from the record it kept. It is followed by the one sentence of
#: :data:`SSRM_CRITERIA` that says what a failed trial was.
SSRM_BISECTION = (
    "The critical factor is bracketed between a trial the section stands under "
    "and one it does not, and the bracket is halved until it is {narrower}. The "
    "factor of safety is the midpoint of the final bracket{bracket}.")

#: How a displacement catastrophe run searches — :func:`xslope.fem.solve_ssrm`'s
#: ``displacement_increase`` criterion, which is not a bracketing run and was
#: described as one. It sweeps a series of factors across the search range,
#: reads the viscoplastic displacement of a characteristic point on the
#: developing mechanism off each, takes the interval where that displacement
#: jumps hardest, and halves THAT interval. Both of its ends can reach
#: equilibrium, so the sentence about a trial the section does not stand under
#: describes nothing that happened.
SSRM_CATASTROPHE = (
    "The section is solved at a series of factors across the search range, and "
    "the viscoplastic displacement of a characteristic point on the developing "
    "mechanism is read off each. The critical factor lies in the interval where "
    "that displacement jumps hardest, and that interval is halved until it is "
    "{narrower}. The factor of safety is the midpoint of that final "
    "interval{bracket}. What locates it is the jump in displacement across the "
    "interval. It is not located by a trial that failed to reach equilibrium: both "
    "ends of the interval may have reached one.")

#: The opening of the procedure paragraph: the method named in full and defined,
#: which is true of every criterion. A reader who has not met the method before
#: met it as "in the strength reduction method the cohesion and the tangent of
#: the friction angle of every material are divided by a trial factor" — a
#: mechanism with no statement of what the mechanism is for, and no definition of
#: the number the section goes on to report.
SSRM_REDUCTION = (
    "The factor of safety was computed by the shear strength reduction method. "
    "The shear strength of every material is divided by a trial factor — both "
    "the cohesion and the tangent of the friction angle — and the section is "
    "solved again at that reduced strength; the factor of safety is the largest "
    "reduction the section can withstand.")

#: The finite element model itself, in one sentence after its lead. The lead
#: differs with what was run: a strength reduction analysis solves the section
#: many times over, and "the section was solved" would be describing one of its
#: trials as the whole analysis.
FEM_MODEL = (
    "Each material is linearly elastic below its Mohr-Coulomb yield surface and "
    "perfectly plastic on it, and the viscoplastic algorithm of Griffiths and "
    "Lane finds the stresses that satisfy equilibrium under gravity without "
    "exceeding that surface. No failure surface is assumed: where the section "
    "shears is an outcome of the solution.")
FEM_MODEL_LEADS = {True: "Each trial is solved by the finite element method.",
                   False: "The section was solved by the finite element method."}


#: Everything the report reads off the record a strength reduction run kept of
#: itself. The keys are :func:`xslope.fem.ssrm_run_record`'s, which is what a
#: saved run's meta sidecar carries and what a live run hands over on its bundle.
SSRM_RECORD_KEYS = ("trials", "FS", "tolerance", "final_interval",
                    "failure_criterion", "method", "ssr_zones", "ssr_exclude",
                    "fs_is_lower_bound")


def ssrm_record(bundle):
    """What one strength reduction bundle records about how it was solved.

    Read from the meta sidecar first, then the bundle, then the solution, per key
    — so a live run and a restored one are the same argument, and a fact none of
    the three carries stays absent rather than becoming a default. The paragraph
    that describes the run and the figure that draws its search read the one
    record, so they cannot describe two different searches.
    """
    sources = [bundle.get("meta") or {}, bundle, bundle.get("solution") or {}]
    out = {}
    for key in SSRM_RECORD_KEYS:
        for source in sources:
            if source.get(key) is not None:
                out[key] = source[key]
                break
    return out


def _ssrm_criterion(record):
    """Which failure criterion a run was solved under, or ``None``.

    A live run records the criterion by name. A saved one records the ``method``
    string solve_ssrm emits alongside it — "SSRM — Hybrid (non-convergence
    corroborated by displacement evidence)" and the like — which names the same
    thing in the same vocabulary. Hybrid is matched first: its own method string
    contains the word non-convergence.

    The displacement catastrophe criterion is recorded as
    ``displacement_increase`` by name and as "SSRM — Displacement Catastrophe
    (Sun et al. 2021)" by method string, and only the first of those was matched:
    a saved catastrophe run read as no criterion at all.
    """
    name = str(record or "").lower()
    for key, words in (("hybrid", ("hybrid",)),
                       ("displacement_limit", ("displacement limit",)),
                       ("displacement_increase", ("displacement increase",
                                                  "displacement catastrophe")),
                       ("non_convergence", ("non-convergence",))):
        if key in name or any(word in name for word in words):
            return key
    return None


def _ssrm_procedure(bundle, model=""):
    """How the strength reduction run was solved, in the terms it ran in.

    The paragraph is ordered as a reader meets the analysis: the method named in
    full and defined (:data:`SSRM_REDUCTION`), then ``model`` — how one trial is
    solved — then the search that ran over those trials, then what a failed trial
    was. The method used to arrive fourth, after two sentences of elasticity and
    viscoplasticity, so the report described the machinery of a method it had not
    yet said the name or the purpose of.

    The paragraph used to say the solution was "repeated at increasing factors
    until equilibrium can no longer be reached", which is not what runs:
    :func:`xslope.fem.solve_ssrm` narrows an interval around the critical factor
    to a tolerance, under a failure criterion that decides how the interval moves.
    Three of the four criteria bracket the factor between a trial that stood and
    one that did not; the fourth locates it at a jump in displacement, where both
    ends of the interval can have stood. Which search is described follows the
    criterion the run recorded, and the tolerance, the criterion and the final
    interval are read off the record the run kept — its meta sidecar, or the
    solution a live run hands over — and stated only where it kept them.
    """
    record = ssrm_record(bundle)

    def recorded(*keys):
        for key in keys:
            if record.get(key) is not None:
                return record[key]
        return None

    tolerance = _num(recorded("tolerance"))
    narrower = (f"narrower than {tolerance:g}" if tolerance is not None
                else "narrower than the solution tolerance")

    interval = recorded("final_interval")
    bracket = ""
    try:
        low, high = (_num(interval[0]), _num(interval[1]))
        if low is not None and high is not None:
            bracket = f", which spans {low:.3f} to {high:.3f}"
    except (TypeError, IndexError, ValueError):
        pass

    criterion = _ssrm_criterion(recorded("failure_criterion", "method"))
    search = (SSRM_CATASTROPHE if criterion == "displacement_increase"
              else SSRM_BISECTION)
    text = (f" {SSRM_REDUCTION} " + (f"{model} " if model else "")
            + search.format(narrower=narrower, bracket=bracket))
    # What a failed trial was, for the searches that have one. The catastrophe
    # run has no such trial, and its own paragraph has already said what moves
    # its interval.
    said = SSRM_CRITERIA.get(criterion)
    text += f" {said}" if said else ""
    return text + _ssrm_scope(recorded)


#: How the strength reduction was confined, where the run recorded a confinement.
#: A factor of safety found with part of the section held at full strength is a
#: different number from one found with all of it reduced, and a reviewer cannot
#: tell them apart from the figures.
SSRM_ZONE_WORDS = {
    "reduce": "inside the strength reduction search area the model carries",
    "hold": "outside the zones the model holds at full strength",
    "hold_elastic": "outside the zones the model holds elastic",
}


def _ssrm_scope(recorded):
    """`" Strength was reduced only …"`, or ``""`` — what the run held back.

    Read off the run record (see :func:`xslope.fem.ssrm_run_record`), so a run
    that recorded no confinement is not credited with one and a run that recorded
    one does not pass as a whole-section answer.
    """
    parts = []
    zones = recorded("ssr_zones")
    if isinstance(zones, dict):
        for kind in ("reduce", "hold", "hold_elastic"):
            if _num(zones.get(kind)):
                parts.append(SSRM_ZONE_WORDS[kind])
    held = [str(name) for name in (recorded("ssr_exclude") or [])]
    text = ""
    if parts:
        text += (f" Strength was reduced only {_join(parts)}, so the factor of "
                 f"safety is the one that region reaches.")
    if held:
        text += (f" The {_join(held)} material"
                 f"{'s were' if len(held) > 1 else ' was'} held at full "
                 f"strength throughout.")
    return text


#: Where the finite element analysis takes pore pressure from, in the same words
#: the limit equilibrium section uses for the same sources. Keyed by each
#: material's source as build_fem_data recorded it (``fem_data['pp_option_by_mat']``),
#: which is what the assembly reads, element by element — so the sentence names
#: the field the elements were actually solved with. The consolidation ratio the
#: limit equilibrium slicer reads is not here: the finite element assembly has no
#: branch for it.
FEM_PORE_SOURCES = {key: PORE_SOURCES[key] for key in ("piezo", "seep", "ru")}


def _fem_pore_groups(fem_data):
    """``{source: [material names]}`` over the materials the mesh uses, in
    materials order, or ``None`` for a fem_data that records only one source for
    the whole model (one built before each material took its own)."""
    by_mat = fem_data.get("pp_option_by_mat")
    if by_mat is None:
        return None
    names = list(fem_data.get("material_names") or [])
    em = fem_data.get("element_materials")
    used = (sorted({int(v) for v in em}) if em is not None
            else range(1, len(by_mat) + 1))
    groups = {}
    for k in used:
        if 1 <= k <= len(by_mat):
            src = str(by_mat[k - 1] or "none").strip().lower()
            name = names[k - 1] if k - 1 < len(names) else f"Material {k}"
            groups.setdefault(src, []).append(str(name))
    return groups


def _fem_pore_basis(fem_data, solutions, opts):
    """Where the elements' pore pressure came from, as a sentence, or ``None``.

    A section solved with water in it is a different problem from the same
    section solved dry, and the finite element section said nothing at all about
    which one it was. A model whose materials take no pore pressure says nothing
    — there is nothing to state — and one whose option the assembly has no
    branch for is not credited with a source it never read.

    Each material takes pore pressure from its own source. Where every material
    in the mesh shares one, the sentence says so for the whole section; where
    they differ, or some carry none, it names each source with its materials,
    since "every node" would put water where there is none.
    """
    groups = _fem_pore_groups(fem_data)
    if groups is None:
        src = str(fem_data.get("pp_option") or "").lower()
        groups = {src: []}
    credited = [s for s in groups if s in FEM_PORE_SOURCES]
    if not credited:
        return None
    if len(groups) == 1:
        text = f"Pore pressure at every node is taken from {FEM_PORE_SOURCES[credited[0]]}."
    else:
        clauses = [f"in {_join(groups[s])} "
                   f"{'is taken ' if n == 0 else ''}from {FEM_PORE_SOURCES[s]}"
                   for n, s in enumerate(credited)]
        text = f"Pore pressure {_join(clauses)}"
        dry = groups.get("none") or []
        if dry:
            text += f"; {_join(dry)} {'carries' if len(dry) == 1 else 'carry'} none"
        text += "."
    links = []
    # The field is an outcome of the flow analysis, and where this report
    # documents that analysis the reader is sent to it rather than told twice
    # what it computed.
    if "seep" in credited and opts["seep"] and seepage_documented(solutions):
        there, links = cite_section(SEEPAGE_ANCHOR)
        text += (f" That is the field the seepage analysis of {there} reports."
                 if len(groups) == 1 else
                 f" The seepage field is the one the seepage analysis of {there} "
                 f"reports.")
    return Prose(text, links=links)


#: The stress state the section starts from, which is a property of the analysis
#: and not of the soil. A model that names an at-rest coefficient builds its
#: initial stress from the overburden; one that names none starts from zero stress
#: and switches gravity on in one step, and the horizontal stress that leaves
#: behind is set by the STIFFNESS — sigma_h = nu/(1-nu) sigma_v — not by any
#: consolidation history. Two runs of the same section from those two states reach
#: different factors of safety, and the report said which only when the second one
#: was in use, so a reader of the common case could not tell what had been assumed.
#: Both wordings are xslope.fem.solve_fem's own documented behaviour for its ``k0``
#: argument.
FEM_IN_SITU_K0 = (
    "The at-rest coefficient K₀ is specified. The initial stress at every "
    "integration point is computed from the weight of the soil above it, with "
    "the horizontal stress taken as K₀ times the vertical effective stress; the "
    "section is then brought to equilibrium under its own weight from that "
    "state.")
FEM_IN_SITU_GRAVITY = (
    "No at-rest coefficient K₀ is specified. The initial stresses are found by "
    "applying gravity to the unstressed section; plane-strain elasticity then "
    "gives the horizontal stress as σ_h = ν/(1−ν)·σ_v — about 0.43 σ_v at "
    "ν = 0.3.")


def _fem_initial_stress(k0):
    """The in-situ state the run started from, as a sentence — stated either way,
    because a default is an assumption whether or not anyone chose it."""
    return FEM_IN_SITU_K0 if k0 is not None else FEM_IN_SITU_GRAVITY


#: Element kinds that cannot carry a Mohr-Coulomb strength reduction honestly.
LOW_ORDER_ELEMENTS = (3, 4)


def _low_order_caution(fem_data):
    """What a low-order discretization does to the answer, or ``""``.

    tri3 and quad4 carry too few degrees of freedom for the nearly incompressible
    plastic strain Mohr-Coulomb yielding produces; the section responds too stiffly
    and the factor of safety comes out high. solve_ssrm prints this to stdout,
    where a reader of the report never sees it, and the report drew the same mesh
    and reported the same factor of safety without it.
    """
    try:
        types = sorted({int(t) for t in fem_data["element_types"]})
    except Exception:
        return ""
    low = [ELEMENT_NAMES.get(t, str(t)) for t in types if t in LOW_ORDER_ELEMENTS]
    if not low:
        return ""
    return (f"The mesh uses low-order elements ({_join(low)}). These have too "
            f"few degrees of freedom to represent the nearly incompressible "
            f"plastic strains that Mohr-Coulomb yielding produces, so the "
            f"section responds more stiffly than it should and the factor of "
            f"safety is overestimated, by 10 to 20 percent or more. The "
            f"quadratic elements tri6, quad8 and quad9 do not have that defect.")


#: The displacement restraint each ``bc_type`` code fixes, in the terms a reader
#: needs to know what was solved: which way a node on that boundary could move.
#: The codes are :func:`xslope.fem.solve_fem`'s own — 1 fixed in both directions,
#: 2 the roller that holds x and frees y, 3 the roller that holds y and frees x.
FEM_RESTRAINTS = {
    1: "fixed in both directions",
    2: "held horizontally and free to move vertically",
    3: "held vertically and free to move horizontally",
}


def _fem_boundary_conditions(fem_data):
    """What the edges of the mesh were held by, as a sentence, or ``""``.

    Read off the constraint array the solve actually ran on rather than off the
    sheet that asked for it, and written as the restraint rather than as the
    marks: the base of a section is fixed in both directions, and its sides are
    on rollers by default (``main!D22`` = ``rollers``) or clamped where the model
    asks for that (``fixed``), which is a different problem — a clamped side adds
    a shear restraint the ground beyond the mesh does not have.

    The bottom is named as the bottom and the sides as the sides because that is
    where each restraint lands: the fully fixed nodes are the base of the domain,
    and the rollers are the two truncated ends.
    """
    import numpy as np
    bc = fem_data.get("bc_type")
    if bc is None:
        return ""
    try:
        arr = np.asarray(bc).astype(int)
    except Exception:
        return ""
    counts = {code: int((arr == code).sum()) for code in FEM_RESTRAINTS}
    if not counts.get(1):
        return ""
    rollers = [code for code in (2, 3) if counts.get(code)]
    if not rollers:
        return ("Every node on the boundary of the mesh is fixed in both "
                "directions.")
    said = _join([FEM_RESTRAINTS[code] for code in rollers])
    return (f"The nodes along the base of the mesh are fixed in both "
            f"directions, and the nodes on its two sides are on rollers, "
            f"{said}, so the truncated ground can settle under its own weight.")


def _fem_section(slope_data, solutions, opts, counter, figure_dir, progress=None):
    """The finite element analysis: how it models the section, and what it found."""
    bundles = fem_bundles(solutions)
    if not bundles:
        return None
    ssrm = any(str(b.get("analysis")) == "ssrm" for b in bundles)

    sec = Section("Deformation and Strength Reduction" if ssrm
                  else "Deformation Analysis",
                  anchor=section_anchor(FEM_ANCHOR))
    model = f"{FEM_MODEL_LEADS[ssrm]} {FEM_MODEL}"
    if ssrm:
        # The method first, then how one of its trials is solved: see
        # :func:`_ssrm_procedure`.
        run = next((b for b in bundles if str(b.get("analysis")) == "ssrm"), {})
        text = _ssrm_procedure(run, model=model).lstrip()
    else:
        text = model
    sec.blocks.append(Prose(text))

    # --- engine inputs ---
    sub_inputs = Section("Analysis Inputs")
    fem_data = bundles[0].get("fem_data") or {}
    feats = water_features(slope_data)

    # The model as the finite element solver reads it: the section with the
    # strength reduction zones and the members it carries, ahead of the mesh it
    # was discretized onto.
    model = None
    if opts["fem_inputs_figure"]:
        mpath = os.path.join(figure_dir, "fem_inputs.png")

        def draw_model(fig):
            from .plot import plot_inputs
            # No mesh underlay: the mesh gets a figure of its own directly
            # below, and drawn twice it is a grid over the zones this figure is
            # there to show.
            plot_inputs(slope_data, fig=fig, mode="fem", show_title=False,
                        frame="content", style=opts.get("style"),
                        show_mesh=False)

        if progress:
            progress("the finite element model")
        if _render(draw_model, mpath, opts):
            model = Figure(mpath, "Finite element model", counter.next_figure(),
                           source="fem model")
    if model is not None:
        where, links = cite("Figure", model.number)
        # Named for what the figure draws, one plain noun phrase each, from the
        # one list both stability engines' sentences are built from
        # (:func:`_model_figure_shows`). A model with neither a reinforcement
        # line nor a pile was credited with "the members the solution carries"
        # over a figure of bare material zones, and a model whose water and
        # loads the figure drew was credited with neither, so every feature is
        # named exactly where the model carries it.
        shows = ["the material zones"] + _model_figure_shows(slope_data, feats)
        # The strength reduction zones are the one overlay this view draws and
        # the limit equilibrium view does not.
        if slope_data.get("ssr_zones"):
            shows.append("the strength reduction zones")
        sub_inputs.blocks.append(Prose(
            f"The problem inputs specific to the finite element model are shown "
            f"in {where}, including {_join(shows)}.", links=links))
        sub_inputs.blocks.append(model)

    mesh_figure = None
    if opts["fem_mesh_figure"]:
        gpath = os.path.join(figure_dir, "fem_mesh.png")

        def draw_grid(fig):
            # The mesh as the analysis was set up on it — the same presentation
            # Studio's FEM data view draws, from the same function, so a reader
            # comparing the report to the screen is comparing one figure to
            # itself. The fixities are half of what the figure is for: a mesh
            # without them does not say what was held.
            from .plot_fem import plot_fem_data
            plot_fem_data(fem_data, fig=fig, show_title=False, show_bc=True,
                          show_nodes=False, style=opts.get("style"))

        if progress:
            progress("the finite element mesh")
        if _render(draw_grid, gpath, opts):
            mesh_figure = Figure(gpath,
                                 "Finite element mesh and boundary conditions",
                                 counter.next_figure(), source="fem mesh")

    items = []
    summary = mesh_summary(fem_data)
    # One mesh, counted out once. Where the flow was solved on the same mesh this
    # analysis was discretized onto, that section has already counted it and this
    # one cites it; where the two differ, both are counted, because that is two
    # facts. Only the seepage section states a mesh before this one, so the
    # citation has one target.
    #
    # The counts belong to the sentence that introduces the mesh figure, which is
    # where the owner asked for them. This key-value line is what a report with
    # no mesh figure has left, and stating both would be the same two numbers on
    # one page twice.
    shared_mesh = bool(summary) and summary == opts.get("_mesh_stated")
    if summary and not shared_mesh and mesh_figure is None:
        items.append(("Mesh", summary))
    k0 = _num(fem_data.get("k0"))
    if k0 is not None:
        items.append(("Initial stress state", f"K₀ = {k0:g}"))
    if items:
        sub_inputs.blocks.append(KeyValues(items))
    sub_inputs.blocks.append(Prose(_fem_initial_stress(k0)))
    low_order = _low_order_caution(fem_data)
    if low_order:
        sub_inputs.blocks.append(Prose(low_order))
    if opts["fem_materials"]:
        table = _fem_materials_table(slope_data, counter)
        if table is not None:
            where, links = cite("Table", table.number)
            sub_inputs.blocks.append(Prose(
                f"The material properties associated with "
                f"{'SSRM ' if ssrm else ''}finite element analysis are shown in "
                f"{where}, including the unit weight, the strength option and the "
                f"properties it uses, which set when an element yields, and the "
                f"Young's modulus and Poisson's ratio that set how it deforms "
                f"before yielding.",
                links=links))
            notes = _strength_option_notes(slope_data)
            if notes:
                sub_inputs.blocks.append(Prose(notes))
            sub_inputs.blocks.append(table)
    pore = _fem_pore_basis(fem_data, solutions, opts)
    if pore is not None:
        sub_inputs.blocks.append(pore)
    sec.children.append(sub_inputs)

    # Where the piezometric lines run. The limit equilibrium section, where the
    # report carries one, has printed the same coordinates already, and the
    # second engine cites that table rather than setting them out again.
    piezo, numbered = _piezo_sections(slope_data, counter,
                                      opts.get("_piezo_tables"))
    if piezo and numbered:
        opts["_piezo_tables"] = dict(opts.get("_piezo_tables") or {}, **numbered)
    sec.children.extend(piezo)

    # The loads this engine applies. A limit equilibrium report has already
    # presented the same blocks — same points, same pressures — so where both
    # engines are documented the finite element section says which loads it
    # carries and leaves the table where it stands rather than printing it twice.
    if opts["fem_loads"]:
        sec.children.append(_loads_section(
            slope_data, feats, counter, seismic=False,
            already=opts.get("_loads_table_number") or 0,
            water_stated=bool(opts.get("_water_load_stated")),
            source_stated=bool(opts.get("_water_source_stated"))))

    # The members this engine carries, with the properties this engine reads —
    # the stiffnesses it assembles them from, which no limit equilibrium method
    # reads and which its table therefore does not carry.
    sec.children.extend(_member_sections(slope_data, opts, counter, "fem"))

    # The mesh comes last of the inputs, under a heading of its own: it is what
    # the section and everything on it were discretized onto, and a reader meets
    # it having already met the model, the properties, the loads and the members
    # it carries (the owner's sequencing, fem_johnson_res review).
    if mesh_figure is not None or shared_mesh:
        sub_mesh = Section("Finite Element Mesh")
        there, mesh_links = (cite_section(SEEPAGE_ANCHOR) if shared_mesh
                             else ("", []))
        if shared_mesh and mesh_figure is None:
            sub_mesh.blocks.append(Prose(
                f"Both analyses were run on the same mesh, described in "
                f"{there}.", links=mesh_links))
        if mesh_figure is not None:
            where, links = cite("Figure", mesh_figure.number)
            links = list(links) + list(mesh_links)
            # Noun-first, with the figure reference inside the sentence and the
            # mesh counted out in it — the register the owner set, and the counts
            # he asked to read there rather than in a key-value line beside it.
            # The 1D elements are counted per member kind, and the fact that they
            # stand on the same nodes as the 2D elements is the one thing about
            # the mesh that is not visible in the figure.
            #
            # Where the flow was solved on this same mesh the sentence says so
            # and shows it in one breath: a sentence stating the mesh is shared
            # followed by a sentence showing it said the mesh twice with a page
            # break between them (the owner's ruling, fem_johnson_res review).
            text = (f"Both analyses were run on the same mesh, shown in {where} "
                    f"and described in {there}."
                    if shared_mesh else
                    f"The finite element mesh constructed for the problem is "
                    f"shown in {where}.")
            counts = [] if shared_mesh else mesh_counts(fem_data)
            one_d = one_d_counts(fem_data)
            if counts:
                text += f" It consists of {_join(counts + one_d)}."
            elif one_d:
                text += f" It carries {_join(one_d)} on that same mesh."
            if one_d:
                member = "pile" if len(one_d) == 1 and "piles" in one_d[0] \
                    else "reinforcement line" if len(one_d) == 1 else "member"
                text += " " + SHARED_NODES.format(member=member)
            text += " The mesh is colored by material."
            # What was actually held at the edges, read off the constraint array
            # the solve ran on. "The boundary conditions are marked on it" named
            # the marks and not the restraint, which is the fact a reader needs
            # to know what was solved.
            held = _fem_boundary_conditions(fem_data)
            if held:
                text += f" {held}"
            sub_mesh.blocks.append(Prose(text, links=links))
            sub_mesh.blocks.append(mesh_figure)
        sec.children.append(sub_mesh)

    # Terms the member subsections define on first use, shared across every run
    # so the second run's reinforcement does not define utilization again.
    defined = set()
    for i, bundle in enumerate(bundles):
        title = "Results" if len(bundles) == 1 else f"Run {i + 1}"
        sec.children.append(_fem_results_section(
            slope_data, bundle, title, f"run{i + 1}", opts, counter, figure_dir,
            progress, defined))
    return sec


# ---------------------------------------------------------------------------
# The builder and the entry point
# ---------------------------------------------------------------------------

def planned_figures(slope_data, solutions, opts):
    """How many figures a build with these options will attempt.

    A report of one method renders three plots and a report of five renders
    eleven, so a caller that puts a wait cursor up has to be told which one it is
    on rather than left with a bar that never moves. Counted from the same option
    flags the sections are built from — and, for the force diagram, from the same
    refusal that decides whether a Calculations section exists at all — and
    checked against what a build actually produced, so the two cannot drift
    apart.
    """
    n = 0
    if opts["project_definition"] and opts["pd_figure"]:
        n += 1
    seep = seep_bundles(solutions) if opts["seep"] else []
    tseep = tseep_bundles(solutions) if opts["seep"] else []
    if seep or tseep:
        n += 1 if opts["seep_inputs_figure"] else 0
        # The conductivity curves are a pair — the same models against suction
        # and against pressure head — drawn together under the one option.
        graded = seep + [{"seep_data": b.get("seep_data"),
                          "solution": {"unconfined": (b.get("transient") or {})
                                       .get("unconfined")}} for b in tseep]
        n += (2 if opts["seep_kr_figure"] and _kr_materials(slope_data, graded)
              else 0)
        # A march is drawn on the first set's mesh, so it adds a mesh figure only
        # for a model that carries no steady set of its own.
        n += (len(seep) or 1) * (1 if opts["seep_mesh_figure"] else 0)
        # One per field the set carries and the options ask for — counted by the
        # same call the subsection draws from, so a solution that carries no
        # velocity is not counted a figure it never draws.
        for bundle in seep:
            n += len(seep_panels(_seep_shown(bundle.get("seep_data") or {},
                                             bundle.get("solution") or {}),
                                 opts))
        # The same, per state a march is documented at, plus its history.
        for bundle in tseep:
            for _t, frame in _transient_frames_at(
                    bundle, transient_frame_times(bundle, opts)):
                n += len(seep_panels(frame, opts))
            if opts["seep_transient_history"]:
                from .plot_seep import transient_has_history
                n += 1 if transient_has_history(bundle.get("seep_data") or {},
                                                bundle.get("transient") or {}) else 0
    if opts["fem"] and fem_bundles(solutions):
        n += (1 if opts["fem_inputs_figure"] else 0)
        n += (1 if opts["fem_mesh_figure"] else 0)
    if opts["fem"]:
        for bundle in fem_bundles(solutions):
            # Every panel, at every state the run is drawn at — the same call the
            # subsection draws from, so a run drawn twice is counted twice and one
            # whose second state fell back onto the first is counted once.
            if opts["fem_figure"]:
                n += len(FEM_FIELD_PANELS) * len(_fem_states(bundle, opts))
            n += 1 if _fem_search_drawn(bundle, opts) else 0
            n += 1 if _fem_pore_pressure_drawn(bundle, opts) else 0
            state = _fem_primary_state(bundle, opts)
            for kind, spec in DETAIL_KINDS.items():
                if (opts[spec["option"]] and opts[spec["figure_option"]]
                        and _member_forces_recorded(bundle, kind, state)):
                    profiles = _detail_profiles(slope_data, bundle, kind, state)
                    # The locator above them, and one detail apiece. Counted only
                    # where there is a subsection to carry them: a run with no
                    # member of this kind prints neither (:func:`_detail_section`).
                    if profiles:
                        n += 1 + len(_figured_members(profiles))
    if opts["lem"] and select_bundle(solutions, opts.get("method")) is not None:
        # The inputs plot is one per section, not one per method: every method
        # documented here is run on the same model.
        n += 1 if opts["lem_inputs_figure"] else 0
        per = ((1 if opts["lem_solution_figure"] else 0)
               + (1 if opts["lem_slice_table"] and opts["lem_slice_key"] else 0))
        # The search plot is per method, like the solution and slice-key plots:
        # each method that searched documents its own search in its own section.
        # Counting one for the whole section left the progress bar a figure short
        # of what a report of two searched methods draws.
        drawing_search = opts["lem_search"] and opts["lem_search_figure"]
        for name in featured_methods(solutions, opts):
            n += per
            if drawing_search and method_searched(solutions, name):
                n += 1
            if _diagram_is_printed(slope_data, solutions, name, opts):
                n += 1
    if opts["lem"] and opts["lem_newmark"] and newmark_bundles(solutions):
        n += 1
    return n


def _diagram_is_printed(slope_data, solutions, method, opts):
    """Will this method's block carry its force diagram?

    The diagram heads the Calculations section, so it prints exactly where the
    working does — which is a question about the model's forces, not about the
    options: a method whose factor of safety is no quotient of two sums gets the
    sentence that says so, and neither the working nor the picture of it. The
    same two calls the builder makes decide it, so the count cannot say one thing
    and the build another.
    """
    if not opts["lem_calculations"] or not force_diagram(method):
        return False
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            bundle, _note = detail_bundle(slope_data, solutions, method)
            if bundle is None:
                return False
            return calculation(slope_data, bundle, method) is not None
    except Exception:
        return False


def planned_steps(slope_data, solutions, opts):
    """How many steps a build with these options will announce.

    The figures, plus one for every method the report has to run before it can
    draw them (:func:`methods_to_run`). Those runs are steps a caller has to be
    told about — a search is the longest thing in a report, and a bar that
    stands still through it says the build has hung.

    A lower bound while any method is still to be run: what its block draws is
    not knowable until its bundle exists, so the count is revised upward, once,
    as soon as it does. Callers following the build's own progress lines are
    handed the revised total with every step.
    """
    return (planned_figures(slope_data, solutions, opts)
            + len(methods_to_run(slope_data, solutions, opts)))


def _progress_reporter(callback, total):
    """A one-argument ``progress(label)`` that counts its calls off against
    ``total`` and hands ``(done, total, label)`` to ``callback``. None when
    nobody is listening, so the builder can test for it once.

    ``step.retotal(n)`` revises the total the remaining steps are counted
    against: the figures a method the report ran for itself will draw are not
    known until it has been run.
    """
    if not callable(callback):
        return None
    state = {"done": 0, "total": total}

    def step(label):
        state["done"] += 1
        try:
            callback(state["done"], state["total"], label)
        except Exception:
            pass                      # a progress line is never worth the report

    step.retotal = lambda n: state.update(total=int(n))
    return step


def build_report(slope_data, solutions=None, options=None, figure_dir=None):
    """Build the content tree for an Analysis Report.

    Parameters
    ----------
    slope_data : dict
        The model, as :func:`xslope.fileio.load_slope_data` returns it.
    solutions : dict, optional
        What has been solved, keyed by engine. Each value is one bundle or a list
        of them, and each bundle is what that engine's Studio runner emits:

        ``"lem"``
            ``{"slice_df", "failure_surface", "results", "search", "method"}``,
            plus the method's name, and optionally the ``options`` the run was
            made under. One per method — and a method the ``method`` option names
            that is not among them is RUN before the report is built, under those
            same options (:func:`run_requested_methods`).
        ``"seep"``
            ``{"seep_data", "solution", "options"}``, where ``options["bc"]``
            names the boundary condition set. One per set solved.
        ``"fem"``
            ``{"fem_data", "solution", "FS", "analysis", "failure_solution"}``,
            where ``analysis`` is ``"ssrm"`` for a strength reduction run and
            ``"single"`` for one trial at a stated factor.
        ``"newmark"``
            What :func:`xslope.seismic.newmark_displacement` returns, plus
            ``ky_source``. The last one is documented.

        An engine that is absent gets no section.
    options : dict, optional
        See :data:`DEFAULT_OPTIONS`. Unlisted keys are ignored.
    figure_dir : str, optional
        Where the rendered PNGs are written. Defaults to the current directory,
        so a caller that wants them kept must say where; :func:`generate_report`
        always names one. The directory is created when the first figure is
        written, and not at all when the figures are switched off.

    Returns
    -------
    Report
        The content tree, with every figure already rendered to disk.
    """
    opts = resolve_options(options)
    figure_dir = figure_dir or os.getcwd()
    counter = _Counter()

    # Long date, built rather than strftime'd: "%-d" is not portable to Windows.
    now = datetime.now()
    date = opts.get("date") or f"{now.strftime('%B')} {now.day}, {now.year}"
    meta = {
        "title": opts.get("title") or DEFAULT_OPTIONS["title"],
        "project_number": opts.get("project_number") or "",
        "organization": opts.get("organization") or "",
        "author": opts.get("author") or "",
        "date": date,
        "signature_lines": bool(opts.get("signature_lines")),
        "document_type": "Slope Stability Analysis Report",
    }
    report = Report(meta=meta)

    progress = _progress_reporter(opts.get("progress"),
                                  planned_steps(slope_data, solutions, opts))

    # Every method the report was asked for is documented from a run of its own,
    # so the ones the analysis did not run are run now — before the count of what
    # this build draws is taken off the solutions, and before any section reads
    # them (:func:`run_requested_methods`).
    #
    # Called whether or not there is anything to run: it no-ops on nothing to
    # run, and it is also where a method that will NOT be run says why. Guarding
    # the call on the pending count skipped that sentence for exactly the report
    # that needed it — one whose every requested method was declined — and put
    # the silence back that this arrangement removes.
    if opts["lem"]:
        pending = len(methods_to_run(slope_data, solutions, opts))
        solutions = run_requested_methods(slope_data, solutions, opts, progress)
        # The count is revised only where something was added to it.
        if pending and progress:
            progress.retotal(
                planned_figures(slope_data, solutions, opts) + pending)

    if opts["traceability"]:
        report.sections.append(_traceability_section(slope_data, solutions, opts))
    if opts["project_definition"]:
        report.sections.append(_project_definition_section(
            slope_data, solutions, opts, counter, figure_dir, progress))
    # Seepage stands ahead of the analyses that consume it: a stability analysis
    # whose materials take their pore pressure from seepage is run on the field
    # this section documents.
    if opts["seep"]:
        seep = _seep_section(slope_data, solutions, opts, counter, figure_dir,
                             progress)
        if seep is not None:
            report.sections.append(seep)
    if opts["lem"]:
        lem = _lem_section(slope_data, solutions, opts, counter, figure_dir,
                           progress)
        if lem is not None:
            report.sections.append(lem)
    if opts["lem"] and opts["lem_newmark"]:
        newmark = _newmark_section(solutions, opts, counter, figure_dir, progress)
        if newmark is not None:
            report.sections.append(newmark)
    if opts["fem"]:
        fem = _fem_section(slope_data, solutions, opts, counter, figure_dir,
                           progress)
        if fem is not None:
            report.sections.append(fem)
    # Last, on the finished tree: a section's number is a count of the headings
    # above it, so nothing can be numbered until every section that could stand
    # above one has been written or left out.
    _resolve_section_citations(report)
    return report


#: Formats :func:`generate_report` knows about. Only the enabled ones can be
#: rendered; the rest are the seams the later stages fill.
FORMATS = {
    "docx": {"label": "Word document (.docx)", "suffix": ".docx", "enabled": True},
    "pdf": {"label": "PDF (.pdf)", "suffix": ".pdf", "enabled": False},
    "latex": {"label": "LaTeX (.tex)", "suffix": ".tex", "enabled": False},
}


def generate_report(slope_data, solutions=None, options=None, path=None,
                    fmt=None, figure_dir=None):
    """Write an Analysis Report to ``path``.

    A model whose seepage or finite element run is already saved beside it is
    reported without solving anything again::

        slope_data = load_slope_data(xlsx)
        generate_report(slope_data, solutions_from_sidecars(xlsx, slope_data),
                        options, "report.docx")

    Parameters
    ----------
    slope_data, solutions, options
        As for :func:`build_report`. :func:`solutions_from_sidecars` assembles
        ``solutions`` from a solved model's companion files. One option is read
        here rather than by the builder: ``template``, the Word template the
        document is built on, in place of the one shipped with xslope. A
        template that does not declare the styles the report is written in is
        refused before anything is built, naming the style it lacks.
    path : str
        The document to write. Its suffix selects the format unless ``fmt`` says
        otherwise.
    fmt : str, optional
        One of :data:`FORMATS`.
    figure_dir : str, optional
        Where the figures are kept. The figures are embedded in the document, so
        by default they are rendered into a temporary directory that is removed
        once the document is written — a report leaves one file behind, not a
        file and a folder. Naming a directory here keeps the PNGs in it.

    Returns
    -------
    (bool, dict or str)
        ``(True, {"path", "report", "figures"})`` on success, or ``(False,
        message)`` — the package's error convention. ``figures`` is the caption
        of every figure the document carries: the PNGs themselves are inside the
        document, and their files are gone unless ``figure_dir`` asked for them.
    """
    if not path:
        return False, "No output path was given for the report."
    fmt = (fmt or os.path.splitext(path)[1].lstrip(".") or "docx").lower()
    if fmt == "tex":
        fmt = "latex"
    spec = FORMATS.get(fmt)
    if spec is None:
        return False, (f"Unknown report format {fmt!r}; expected one of "
                       f"{', '.join(sorted(FORMATS))}.")
    if not spec["enabled"]:
        return False, f"{spec['label']} reports are not available yet."

    # The template is checked before a figure is drawn: a template that cannot
    # be built on costs the whole build otherwise, and the sentence that says
    # what is wrong with it is the same sentence either way.
    from .report_docx import template_problem

    problem = template_problem((options or {}).get("template"))
    if problem:
        return False, problem

    from .search import AnalysisCancelled

    keep_figures = figure_dir is not None
    if not keep_figures:
        figure_dir = tempfile.mkdtemp(prefix="xslope_report_")
    try:
        try:
            report = build_report(slope_data, solutions, options, figure_dir)
        except AnalysisCancelled:
            # The user stopped a solve this build was making. That is not a
            # report that could not be built; it is a report nobody is waiting
            # for any more, and the caller that asked for the stop is the one
            # that has to hear about it.
            raise
        except Exception as exc:
            import traceback
            traceback.print_exc()
            return False, f"The report content could not be built: {exc}"

        try:
            from .report_docx import render_docx
            render_docx(report, path, template=(options or {}).get("template"))
        except Exception as exc:
            import traceback
            traceback.print_exc()
            return False, f"The report could not be written: {exc}"
    finally:
        if not keep_figures:
            shutil.rmtree(figure_dir, ignore_errors=True)

    return True, {"path": path, "report": report,
                  "figures": [f.caption for f in report.figures()]}
