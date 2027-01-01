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

"""Preflight -- declarative dependency checking for an analysis run.

A model that is missing a required input either crashes with a message naming no
field, or runs and returns a confidently wrong number. The second is worse than the
first: a crash is a bad afternoon, a silent default is a wrong answer in a report.
This module is the single place that decides, *before* a solver starts, whether a
model carries what the analysis it is about to run actually needs.

Two entry points, one rule set
------------------------------

- :func:`preflight` is the **run gate**. It returns a :class:`PreflightReport` of
  findings; an ``ERROR`` finding means the run would crash or would produce a
  provably wrong number, and the solver entry points refuse on it.
- :func:`capabilities` is the **interface query**. It returns per-option
  availability *together with the reason string*, so a dialog can dim an
  unavailable option and explain why in a tooltip rather than letting the user
  choose it and then rejecting the run.

Both read the same registry, so an option that is dimmed is dimmed *because* of the
rule that would have refused the run, and the two can never disagree.

The severity contract
---------------------

``ERROR``
    The run would crash, or would produce a provably wrong number. Refused. The
    test is falsifiability: there has to be a measurement showing the answer is
    wrong, not an opinion that the model is unusual.
``WARNING``
    The run proceeds and the answer may well be fine, but the model matches a
    pattern that has produced wrong answers before. Never blocks in the library.
``INFO``
    A default was applied, or an input is inert. Belongs in a report; never
    interrupts.

Two properties follow, and both are load-bearing:

- **Validation is loud, never silent.** A rule that fires produces a finding the
  caller can see, rather than a ``warnings.warn`` that a GUI or a scripted run
  never surfaces.
- **A rule names the PARAMETER first, in the vocabulary the interface labels it
  with**, and carries the spreadsheet coordinates at the end as a locator --
  "Material 3 ('Core') has no hydraulic conductivity: k1 is 0 ... (Materials table;
  mat sheet)", never ``materials[2]['k1']`` and never a bare "mat!k1" at the front.
  A Studio user edits a named parameter in a named editor; the cell reference is
  what they need only once they go looking for the sheet.

When the gate runs
------------------

**At run time only, never at file load.** Loading keeps its existing structural
checks -- template version, parse, option vocabulary -- which catch *corruption*,
not *incompleteness*. A half-built file must always load, because a model is built
incrementally; it is only when the user asks for an answer that the question "does
this model support that answer?" becomes meaningful.

Writing a rule
--------------

Rules are declared with the :func:`rule` decorator and carry an id, a severity,
the analysis types they apply to, and a check::

    @rule("mat.ru_zero", ERROR, ("lem", "fem"),
          "u = ru with no pore pressure ratio")
    def _check_ru(ctx):
        for i, m in ctx.strength_materials():
            if m.get("u") == "ru" and not _pos(m.get("ru")):
                yield (f"{ctx.mat_label(i)} selects u = ru, but ru is blank or "
                       f"zero, so no pore pressure would be generated.")

A check receives a context object and returns ``None``, a single message string, or
an iterable of messages. A message may be paired with a severity override --
``yield (WARNING, "...")`` -- for the rules whose severity depends on magnitude. A
rule that raises is reported as an INFO naming itself and never blocks a run: a
broken rule must not be able to stop a valid model.

A rule may also carry a **remedy** name: a named fix it can offer but never apply on
its own. The name is declared here (:data:`REMEDIES`, and the ``remedy`` field on a
finding) and the transformation lives in :mod:`xslope.remedies`, which computes what
it would do before it does it. The governing principle is one line: *a remedy is
always offered and never applied silently* -- a fix the user did not ask for is the
silent-default disease wearing a helpful face. In a script that means naming it::

    report = preflight(slope_data, "lem", remedies=["add_ponded_water_load"])
    report.model        # the remedied copy; the original is untouched
    report.applied      # what was applied, and to which target
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Callable, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Vocabulary
# ---------------------------------------------------------------------------

#: Severity: the run would crash or is provably wrong. Refused at the solver entry.
ERROR = "error"
#: Severity: the run proceeds, but the model matches a known bad pattern.
WARNING = "warning"
#: Severity: a default was applied or an input is inert. Never interrupts.
INFO = "info"

#: Severities in decreasing order of urgency, for sorting and filtering.
SEVERITY_ORDER = (ERROR, WARNING, INFO)
_SEVERITY_RANK = {s: i for i, s in enumerate(SEVERITY_ORDER)}

# ---------------------------------------------------------------------------
# Where an input lives: the trailing locator every message ends with.
#
# The message itself leads with the parameter's own name, in the words the
# interface labels it with -- "Tension crack depth", "Horizontal seismic coefficient k_h",
# "Material 3 ('Core')". These say WHERE to go and change it: the Studio editor
# that owns the input, then the sheet cell for anyone working in the spreadsheet
# instead. Both, in that order, because a Studio user never sees a cell reference
# and a spreadsheet user never sees an editor title.
# ---------------------------------------------------------------------------

#: Editor titles, verbatim from the dialogs (``studio.editors.CATEGORY_EDITORS``).
_AT_MAT = "(Materials table; mat sheet)"
_AT_CIRCLES = "(Circles; circles sheet)"
_AT_NONCIRC = "(Non-circular surface; non-circ sheet)"
_AT_PIEZO = "(Piezometric lines; piezo sheet)"
_AT_DLOADS = "(Distributed loads; dloads sheet)"
_AT_DLOADS2 = "(Distributed loads, Set 2; dloads (2) sheet)"
_AT_SEEPBC = "(Seep BC; seep bc sheet)"
_AT_SEEPBC2 = "(Seep BC, Set 2; seep bc (2) sheet)"
_AT_PILES = "(Piles; piles sheet)"
_AT_REINF = "(Reinforcement; reinforce sheet)"
_AT_PROFILE = "(Profile lines; profile sheet)"
_AT_POLYGON = "(Polygons; polygon sheet)"
_AT_TSEEP = "(Transient seepage; tseep sheet)"
#: The mesh is built by a dialog rather than typed on a sheet.
_AT_MESH = "(Build mesh)"


def _at_global(cell):
    """The locator for one Global parameters field, e.g. ``main D11``."""
    return f"(Global parameters; main {cell})"


def _at_run_fem(cell):
    """The locator for a main-sheet option set in Studio's Run FEM dialog."""
    return f"(Run FEM; main {cell})"


def _at_run_lem(cell):
    """The locator for a main-sheet option set in Studio's Run LEM dialog."""
    return f"(Run LEM; main {cell})"


def _at_dloads(stage):
    """The locator for a distributed-load block of ``stage``."""
    return _AT_DLOADS if stage == 1 else _AT_DLOADS2


#: Every analysis type the registry knows. ``rapid``, ``seismic2`` (the two-stage
#: pseudostatic seismic analysis), ``sensitivity`` and ``reliability`` are
#: *composite*: they inherit a base analysis's requirements and add their own (see
#: :func:`expand_analysis`).
ANALYSES = ("lem", "rapid", "seismic2", "seep", "tseep", "fem", "ssrm",
            "sensitivity", "reliability")

#: Composition. A composite analysis satisfies every rule of the analyses it
#: inherits, plus its own. ``sensitivity`` and ``reliability`` inherit whichever
#: base analysis they are sweeping, which the caller names as
#: ``selection={"base": "fem"}`` (default ``lem``).
_INHERITS = {
    "rapid": ("lem",),
    "seismic2": ("lem",),
    "tseep": ("seep",),
    "ssrm": ("fem",),
}

#: The LEM methods, in the template's own vocabulary (``main!D14``). Kept in step
#: with ``fileio.LEM_METHODS`` minus the ``all`` meta-selection.
LEM_METHOD_OPTIONS = ("oms", "bishop", "janbu", "corps", "lowe", "spencer", "mprice")

#: Methods whose formulation takes moments about a circle center and which are
#: therefore valid on the circular surface family ONLY (composite surfaces included
#: -- a circle truncated at bedrock still carries ``Xo``/``Yo``/``R``).
CIRCULAR_ONLY_METHODS = ("oms", "bishop")

#: Methods that FIX the interslice-force inclination from the geometry instead of
#: solving for it, and which stop converging where the friction angle runs much
#: above 55 degrees. That is a standing property of the two force-equilibrium
#: formulations, not of any one strength model -- plain Mohr-Coulomb at phi > 55
#: fails the same way -- but a curved envelope reaches those angles on its own,
#: which is what makes the pairing worth reporting (docs/lem/overview.md).
FIXED_INCLINATION_METHODS = ("corps", "lowe")

#: Display names for the messages, so a refusal reads as the dialog's own label.
_METHOD_NAMES = {
    "oms": "the Ordinary Method of Slices",
    "bishop": "Bishop's Simplified Method",
    "janbu": "the Janbu Method",
    "corps": "the Corps of Engineers Method",
    "lowe": "the Lowe & Karafiath Method",
    "spencer": "Spencer's Method",
    "mprice": "the Morgenstern-Price Method",
}

#: Named remedies a rule may offer. A rule declares the remedy it would offer and
#: a finding carries the name, so that the Studio button and the opt-in script
#: form (``preflight(sd, "lem", remedies=[...])``) have one vocabulary to bind to.
#: The transformations live in :mod:`xslope.remedies`, one for every name here.
REMEDIES = {
    "reverse_polyline": "Reverse a right-to-left load or piezometric line.",
    "add_ponded_water_load": "Add the standing water as a distributed load.",
    "switch_to_auto_water": "Set Water loads to auto (the main sheet's Water loads row) so the engine "
                            "derives them, removing the transcribed blocks they "
                            "replace.",
    "generate_starting_circles": "Generate a starting set of trial circles from "
                                 "the slope geometry.",
    "generate_noncircular_surface": "Generate a non-circular starting surface "
                                    "along the model's weak zone.",
    "delete_duplicate_water_load": "Delete a distributed load that repeats the "
                                   "standing water the automatic water loads "
                                   "already apply.",
    "move_load_to_ground": "Move a distributed load or a line load onto the "
                           "ground surface.",
    "move_seep_bc_to_edge": "Move a seepage boundary line that just misses the "
                            "zone edges onto them.",
}

#: Capability groups and their options, for :func:`capabilities`. A group's options
#: are the choices an interface offers; a rule that carries ``capability=<group>``
#: is evaluated once per option with that option pinned into the selection, and a
#: rule that fires makes the option unavailable with its message as the reason.
CAPABILITY_GROUPS = {
    "analysis": ("lem", "rapid", "seismic2", "seep", "tseep", "fem", "ssrm",
                 "sensitivity", "reliability"),
    "lem_method": LEM_METHOD_OPTIONS,
}

#: Field names a parametric sweep or a reliability perturbation can substitute, in
#: the vocabulary :func:`xslope.sensitivity.resolve_param` addresses them by. A rule
#: declares the fields it reads (``fields=("gamma",)``) and :func:`preflight` can
#: then be filtered to *only* the rules a substituted value can invalidate --
#: which is what makes a per-step re-check inside a sweep cheap enough to run on
#: every point. A rule that declares no fields is never selected by that filter:
#: an undeclared dependency is not a silent one, it is simply not claimed.
SWEEPABLE_FIELDS = (
    "gamma", "gamma_sat", "c", "phi", "cp", "ru", "d", "psi",
    "pow_a", "pow_b", "pow_c", "pow_d", "hb_sci", "hb_gsi", "hb_mi", "hb_d",
    "k1", "k2", "alpha", "kr0", "h0", "head",
    "t_max", "t_res", "lp1", "lp2", "tend1", "tend2", "spacing",
    "adhesion", "delta",
    "H", "theta", "D", "S", "V_cap", "M_cap",
    "k_seismic", "tcrack_depth", "tcrack_water", "piezo",
)


class PreflightError(ValueError):
    """Raised by a solver entry point when preflight found an ``ERROR``.

    Subclasses :class:`ValueError` so that callers already catching a bad-input
    ``ValueError`` keep working unchanged, while a caller that wants the structured
    findings can catch this type and read :attr:`report`.
    """

    def __init__(self, message, report=None):
        super().__init__(message)
        #: The full :class:`PreflightReport`, including warnings and infos.
        self.report = report


# ---------------------------------------------------------------------------
# Findings and reports
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Finding:
    """One thing preflight found, in the template's vocabulary.

    Attributes
    ----------
    rule_id : str
        The rule that produced it (``"mat.ru_zero"``), stable across releases so a
        caller can suppress or test one rule by name.
    severity : {"error", "warning", "info"}
    message : str
        User-facing copy, naming the sheet and field. This is the text a dialog
        shows and the text a refusal carries -- there is no second copy in the GUI.
    remedy : str or None
        The name of the PRIMARY remedy this finding could offer (see
        :data:`REMEDIES`). Never applied automatically.
    remedies : tuple of str
        Every remedy the finding's rule offers, primary first — the same tuple as
        :attr:`Rule.remedies`, carried here so an interface can offer all of them
        without going back to the registry to find out there were more. A fault with
        one repair carries a one-item tuple, and ``remedy`` is always its first
        entry.
    """

    rule_id: str
    severity: str
    message: str
    remedy: Optional[str] = None
    remedies: Tuple[str, ...] = ()

    def __str__(self):
        return f"{self.severity.upper()}: {self.message}  [{self.rule_id}]"


@dataclass
class PreflightReport:
    """The result of a :func:`preflight` run: findings, plus what was checked.

    ``model`` is the model the findings describe. It is the model that was passed
    in, unless remedies were asked for -- in which case it is the remedied copy,
    and :attr:`applied` names what was changed. The caller's model is never
    modified either way, so a run that consumes a remedy has to take
    ``report.model`` deliberately.
    """

    analysis: str
    findings: Sequence[Finding] = field(default_factory=tuple)
    selection: dict = field(default_factory=dict)
    model: Optional[dict] = None
    applied: Tuple[str, ...] = ()

    @property
    def errors(self):
        """Every ``ERROR`` finding -- the ones that refuse a run."""
        return [f for f in self.findings if f.severity == ERROR]

    @property
    def warnings(self):
        """Every ``WARNING`` finding."""
        return [f for f in self.findings if f.severity == WARNING]

    @property
    def infos(self):
        """Every ``INFO`` finding."""
        return [f for f in self.findings if f.severity == INFO]

    @property
    def ok(self):
        """True when nothing would refuse the run (warnings and infos are fine)."""
        return not self.errors

    def __bool__(self):
        return self.ok

    def __len__(self):
        return len(self.findings)

    def __iter__(self):
        return iter(self.findings)

    def format(self, min_severity=INFO):
        """Render the findings as text, most urgent first.

        Parameters
        ----------
        min_severity : {"error", "warning", "info"}
            Drop anything less urgent than this. The default shows everything.
        """
        cut = _SEVERITY_RANK[min_severity]
        rows = [f for f in self.findings if _SEVERITY_RANK[f.severity] <= cut]
        rows.sort(key=lambda f: _SEVERITY_RANK[f.severity])
        if not rows:
            return f"preflight ({self.analysis}): no findings."
        head = (f"preflight ({self.analysis}): {len(self.errors)} error(s), "
                f"{len(self.warnings)} warning(s), {len(self.infos)} info.")
        return "\n".join([head] + [f"  - {r}" for r in rows])

    def raise_for_errors(self):
        """Raise :class:`PreflightError` when any ``ERROR`` finding is present.

        The message carries every error, numbered, so a user fixing a model sees
        the whole list rather than one at a time.
        """
        errs = self.errors
        if not errs:
            return
        lines = [f"  {i + 1}. {e.message}  [{e.rule_id}]"
                 for i, e in enumerate(errs)]
        raise PreflightError(
            f"This model cannot be run as a {self.analysis} analysis "
            f"({len(errs)} problem(s) found):\n" + "\n".join(lines)
            + "\n(Fix the inputs above, or pass check_inputs=False to bypass "
              "these checks.)",
            report=self)


@dataclass(frozen=True)
class Capability:
    """Whether one option is available, and -- when it is not -- why.

    ``reason`` is user-facing copy that comes from the rule definition, so a dimmed
    control's tooltip and the refusal the run would have printed are the same
    sentence.
    """

    available: bool
    reason: str = ""

    def __bool__(self):
        return self.available


# ---------------------------------------------------------------------------
# The registry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Rule:
    """One declarative check.

    Attributes
    ----------
    id : str
        Dotted, stable identifier (``"seep.k1_nonpositive"``).
    severity : {"error", "warning", "info"}
        The default severity of the rule's findings; a check may override it per
        finding by yielding ``(severity, message)``.
    analyses : tuple of str
        Which analysis types the rule applies to. ``("*",)`` means every analysis.
    check : callable
        ``check(ctx)`` returning ``None``, a message, or an iterable of messages
        (optionally ``(severity, message)`` pairs).
    summary : str
        One line describing the rule, for documentation and rule listings.
    remedy : str or None
        Name of the PRIMARY remedy findings from this rule may offer -- the one a
        :class:`Finding` carries, and the one an interface reaches for first.
    remedies : tuple of str
        Every remedy this rule offers, primary first. A fault can have more than
        one sensible repair: an empty surface sheet takes either a starting set of
        circles or a surface tracked along a weak zone, and which is right depends
        on what controls the mechanism rather than on anything the rule can see.
        Defaults to ``(remedy,)``, so a rule offering one remedy declares it once.
    capability : str or None
        The :data:`CAPABILITY_GROUPS` group this rule gates, if any.
    availability : bool
        True for a rule that asks *can this analysis be started at all?* rather
        than *is this model right?* -- a missing mesh is the example. The workflow
        satisfies an availability rule before the run gate is ever reached (the
        mesh is an argument to the seepage entry point), so :func:`preflight`
        leaves these to :func:`capabilities`, which is what an interface dims from.
        Pass ``include_availability=True`` to evaluate them anyway.
    fields : tuple of str
        The sweepable fields this rule reads (see :data:`SWEEPABLE_FIELDS`). A
        parametric sweep substitutes one field per step and re-checks only the
        rules that name it, so this is the declaration that makes the per-step
        gate both cheap and honest.
    """

    id: str
    severity: str
    analyses: Tuple[str, ...]
    check: Callable
    summary: str
    remedy: Optional[str] = None
    capability: Optional[str] = None
    availability: bool = False
    fields: Tuple[str, ...] = ()
    remedies: Tuple[str, ...] = ()

    def applies_to(self, analyses):
        return "*" in self.analyses or bool(set(self.analyses) & analyses)

    def reads(self, fields):
        return bool(set(self.fields) & set(fields))


_REGISTRY = []
_REGISTRY_IDS = set()


def rule(id, severity, analyses, summary, remedy=None, capability=None,
         availability=False, fields=()):
    """Decorator registering a rule's check function.

    Parameters
    ----------
    id : str
        Stable dotted identifier, unique across the registry.
    severity : {"error", "warning", "info"}
    analyses : tuple of str
        Analysis types the rule applies to, or ``("*",)`` for all of them.
    summary : str
        A one-line description, used by :func:`rules` and the docs.
    remedy : str or tuple of str, optional
        Key into :data:`REMEDIES`, or several of them where the fault has more than
        one sensible repair. The first is the primary -- the one a :class:`Finding`
        carries; see :class:`Rule`.
    capability : str, optional
        Key into :data:`CAPABILITY_GROUPS`: this rule gates that group's options.
    availability : bool, optional
        Mark the rule as an availability question rather than a validity one; see
        :class:`Rule`.
    fields : tuple of str, optional
        Sweepable fields this rule reads; see :data:`SWEEPABLE_FIELDS`.
    """
    if severity not in _SEVERITY_RANK:
        raise ValueError(f"unknown severity {severity!r}")
    for f in fields:
        if f not in SWEEPABLE_FIELDS:
            raise ValueError(f"rule {id!r} names unknown sweepable field {f!r}")
    for a in analyses:
        if a != "*" and a not in ANALYSES:
            raise ValueError(f"rule {id!r} names unknown analysis {a!r}")
    if capability is not None and capability not in CAPABILITY_GROUPS:
        raise ValueError(f"rule {id!r} names unknown capability group {capability!r}")
    offered = ((remedy,) if isinstance(remedy, str)
               else tuple(remedy) if remedy is not None else ())
    for name in offered:
        if name not in REMEDIES:
            raise ValueError(f"rule {id!r} names unknown remedy {name!r}")
    if id in _REGISTRY_IDS:
        raise ValueError(f"duplicate preflight rule id {id!r}")

    def _register(fn):
        _REGISTRY.append(Rule(id=id, severity=severity, analyses=tuple(analyses),
                              check=fn, summary=summary,
                              remedy=offered[0] if offered else None,
                              capability=capability, availability=availability,
                              fields=tuple(fields), remedies=offered))
        _REGISTRY_IDS.add(id)
        return fn

    return _register


def rules(analysis=None, fields=None):
    """The registered rules, optionally filtered to one analysis type.

    Returns them in declaration order, which groups related rules together and is
    the order findings come back in. ``fields`` narrows further to the rules that
    read one of the named sweepable fields -- the per-step subset a parametric
    sweep re-checks after substituting a value.
    """
    out = list(_REGISTRY)
    if analysis is not None:
        wanted = expand_analysis(analysis)
        out = [r for r in out if r.applies_to(wanted)]
    if fields is not None:
        want = set(fields)
        out = [r for r in out if r.reads(want)]
    return out


#: Rules a MODEL EDIT cannot answer: their cure is running the upstream analysis
#: that produces the input they are asking for.
#:
#: A pore-pressure field is not a value anybody types -- it is the output of a
#: seepage solve read onto this mesh -- so telling a user (or an assistant) to
#: "fix" one of these invites the wrong repair: silence it by changing the
#: pore-pressure option, which does not supply the missing physics, it removes
#: the requirement and quietly changes what is being analyzed. An interface that
#: reports findings while a model is being BUILT needs to tell the two apart, so
#: the distinction is declared here rather than inferred from wording.
#:
#: Derivation, and how it stays true: these are exactly the rules whose message
#: names an analysis to run ("Run the seepage analysis first", "Re-run the
#: seepage analysis on this mesh"). The guard in
#: ``test/assistant_guardrails_check.py`` reads this module's own source for that
#: phrasing and fails when a rule carries it undeclared, so a sibling added later
#: cannot slip past as a bare error.
STAGED_BY_RUN = {
    "seep_field.missing": "the seepage analysis",
    "seep_field.node_count_mismatch": "the seepage analysis, on this mesh",
}


def rules_for_field(field, analysis="lem", base=None):
    """The rule ids a substituted value of ``field`` can invalidate.

    The per-step gate of a parametric sweep or a reliability perturbation: after a
    setter writes one field, only these rules can have changed their answer, so
    only these are re-evaluated. An unknown field selects nothing, which is the
    honest result -- a field no rule claims to read has no per-step check, and the
    post-step sentinel screen is what still catches it.
    """
    wanted = expand_analysis(analysis, base)
    return [r.id for r in _REGISTRY
            if r.reads({field}) and r.applies_to(wanted) and not r.availability]


def expand_analysis(analysis, base=None):
    """Resolve an analysis name to the full set of rule tags that apply.

    Composite analyses inherit: a rapid-drawdown run must satisfy every LEM rule
    plus its own, and a reliability-on-FEM run must satisfy every FEM rule plus the
    reliability ones. ``base`` names the underlying analysis for the two composites
    that do not imply one (``sensitivity``, ``reliability``); it defaults to
    ``"lem"``.
    """
    if analysis not in ANALYSES:
        raise ValueError(
            f"unknown analysis {analysis!r}; expected one of {', '.join(ANALYSES)}")
    out = set()
    stack = [analysis]
    if analysis in ("sensitivity", "reliability"):
        stack.append(base or "lem")
    while stack:
        a = stack.pop()
        if a in out:
            continue
        out.add(a)
        stack.extend(_INHERITS.get(a, ()))
    return frozenset(out)


# ---------------------------------------------------------------------------
# Small value helpers -- blank-vs-zero is the whole game
# ---------------------------------------------------------------------------

def _num(v):
    """``v`` as a float, or ``None`` when it is blank / non-numeric / non-finite."""
    if v is None:
        return None
    if isinstance(v, str) and not v.strip():
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if math.isnan(f) or math.isinf(f):
        return None
    return f


def _pos(v):
    """True when ``v`` is a finite number greater than zero."""
    f = _num(v)
    return f is not None and f > 0


def _finite(v):
    """True when ``v`` is a finite number (zero and negatives included)."""
    return _num(v) is not None


def _coords(obj):
    """Coordinate list from a shapely geometry, a list of pairs, or ``None``."""
    if obj is None:
        return []
    if hasattr(obj, "coords"):
        try:
            return [(float(x), float(y)) for x, y in obj.coords]
        except Exception:
            return []
    out = []
    for p in obj:
        try:
            if isinstance(p, dict):
                out.append((float(p["X"]), float(p["Y"])))
            else:
                out.append((float(p[0]), float(p[1])))
        except (TypeError, ValueError, KeyError, IndexError):
            continue
    return out


def _extent(pts):
    """``(xmin, xmax)`` of a coordinate list, or ``None`` when it has none."""
    if not pts:
        return None
    xs = [p[0] for p in pts]
    return (min(xs), max(xs))


def _y_at(pts, x):
    """Linear interpolation of ``y`` at ``x`` along a polyline, or ``None``.

    Points are sorted by x first, so a line entered right-to-left still reads
    correctly here -- the ordering rules report that separately rather than letting
    this silently return nothing.
    """
    if len(pts) < 2:
        return None
    s = sorted(pts, key=lambda p: p[0])
    if x < s[0][0] or x > s[-1][0]:
        return None
    for a, b in zip(s, s[1:]):
        if a[0] <= x <= b[0]:
            if b[0] == a[0]:
                return max(a[1], b[1])
            t = (x - a[0]) / (b[0] - a[0])
            return a[1] + t * (b[1] - a[1])
    return s[-1][1]


#: How far a polyline may backtrack in x, as a fraction of its own span, before it
#: counts as genuinely out of order rather than as a near-vertical riser. A water
#: table following a steep face is routinely transcribed with a vertex or two that
#: step back a little -- rs2_65 backtracks 0.83 over a 225-unit span -- and calling
#: that a zig-zag would refuse a correct model. A real reversal is not subtle.
_ORDER_TOL_FRAC = 0.01


def _monotonic_x(pts):
    """``"ascending"``, ``"descending"``, or ``"mixed"`` for a polyline's x values.

    Backtracking below :data:`_ORDER_TOL_FRAC` of the polyline's own span is read as
    a near-vertical riser rather than a reversal, so a water table hugging a steep
    face is not mistaken for a line entered out of order.
    """
    xs = [p[0] for p in pts]
    if len(xs) < 2:
        return "ascending"
    span = max(xs) - min(xs)
    tol = _ORDER_TOL_FRAC * span if span > 0 else 0.0
    up = sum(b - a for a, b in zip(xs, xs[1:]) if b > a)
    down = sum(a - b for a, b in zip(xs, xs[1:]) if a > b)
    if down <= tol:
        return "ascending"
    if up <= tol:
        return "descending"
    return "mixed"


def profile_line_turn_back(coords):
    """The index of the first point of a profile line that lies to the LEFT of the
    point before it, or ``None`` when the x values never decrease.

    A profile line is the top of a layer drawn left to right: each point at or to
    the right of the one before (equal x is a vertical step, as at a wall or a
    sheetpile). The zones are built from the lines by interpolating each one in x
    between its first and last points, so a line that turns back is not the layer
    drawn. Measured on LEM-3's section: a stray (0, 0) left at the end of the
    foundation line builds a self-crossing foundation zone and the search returns
    FS 1.007 against the section's 1.245; on LEM-1 the same stray point turns the
    embankment into a triangle and no trial surface solves. Unlike a piezometric
    line, a profile line gets no allowance for a small backtrack: the zones cannot
    use one, and none of the 916 profile lines in the shipped and corpus models
    has one. The tolerance is only floating-point noise on the line's own span.

    Shared by the model check (``geometry.profile_line_turns_back``) and the
    Profile lines editor, so the editor refuses exactly what the run would."""
    pts = _coords(coords)
    if len(pts) < 2:
        return None
    xs = [p[0] for p in pts]
    tol = 1e-9 * max(1.0, max(xs) - min(xs))
    for i in range(1, len(xs)):
        if xs[i] < xs[i - 1] - tol:
            return i
    return None


def _fmt(v):
    """Format a number the way the messages do -- short, and never ``1.0000000001``."""
    f = _num(v)
    return "blank" if f is None else f"{f:g}"


def _defect_point(poly):
    """Where a polygon's boundary meets itself, as ``(x, y)``, or ``None``.

    Shapely names the offending coordinate in its validity explanation (``"Ring
    Self-intersection[0 0]"``); it is read out here so the message can point at a
    vertex the user can find on the sheet. A format this cannot parse costs the
    location, never the finding.
    """
    try:
        from shapely.validation import explain_validity
        text = explain_validity(poly)
    except Exception:
        return None
    m = re.search(r"\[\s*([-\d.eE+]+)[\s,]+([-\d.eE+]+)", str(text))
    if not m:
        return None
    try:
        return (float(m.group(1)), float(m.group(2)))
    except ValueError:
        return None


def _ring_defect(poly):
    """``(kind, point)`` for a polygon that is not a simple region, else ``None``.

    ``kind`` is ``"zero_area"`` when the ring encloses nothing, or
    ``"self_intersection"`` when it crosses or retraces itself -- the two ways a
    polygon can look like a domain on the sheet and be unusable as one. The test is
    shapely's own ``is_valid`` plus ``is_simple`` on the ring, which is what every
    consumer downstream is implicitly relying on.
    """
    try:
        from shapely.geometry import LinearRing
        area = float(poly.area)
        valid = bool(poly.is_valid)
        simple = bool(LinearRing(poly.exterior.coords).is_simple)
    except Exception:
        return None
    if not area > 0:
        return ("zero_area", None)
    if valid and simple:
        return None
    return ("self_intersection", _defect_point(poly))


# ---------------------------------------------------------------------------
# The evaluation context
# ---------------------------------------------------------------------------

class _Ctx:
    """What a check sees: the model, the run, and the derived facts rules share.

    Derived quantities (ground-surface coordinates, material references, load
    extents) are computed once per :func:`preflight` call and cached here, so a
    registry of several dozen rules costs one pass over the model rather than one
    pass per rule.
    """

    def __init__(self, slope_data, analysis, selection=None):
        self.sd = slope_data or {}
        self.analysis_name = analysis
        self.selection = dict(selection or {})
        self.analyses = expand_analysis(analysis, self.selection.get("base"))
        self._cache = {}

    # -- run selection -----------------------------------------------------
    @property
    def method(self):
        """The LEM method for this run, from the selection or ``main!D14``."""
        m = self.selection.get("method")
        if m is None:
            m = self.sd.get("lem_method")
        return str(m).strip().lower() if m else None

    @property
    def surface_family(self):
        """``"circular"``, ``"noncircular"``, or ``None`` when nothing states one.

        A deck may carry both families, and two things can state which one is meant:
        the model itself (the main sheet's Surface family row) and this run. The file's statement is the
        standing answer -- it is what a run dialog opens on, what a scripted run that
        selects nothing gets, and what every consumer outside a dialog reads -- and a
        run that states a family of its own is a change to it, taken live here and
        written back to the cell when the run starts, so the two never disagree for
        longer than one dialog. With neither stating one this is ``None``, which is
        exactly the condition rule ``surface.family_ambiguous`` reports.
        """
        s = self.selection.get("surface") or self.sd.get("surface_family")
        if s:
            s = str(s).strip().lower()
            return "noncircular" if s.startswith("non") else "circular"
        return None

    @property
    def effective_surface_family(self):
        """The family that would actually be analyzed, applying today's precedence.

        With no explicit selection the circular family wins whenever circles are
        present -- ``generate_slices`` takes the circle branch first -- which is
        the behaviour the ambiguity warning exists to make visible.
        """
        s = self.surface_family
        if s:
            return s
        if self.has_circles:
            return "circular"
        if self.has_non_circ:
            return "noncircular"
        return None

    @property
    def is_search(self):
        """True when the run is an automated search rather than a single surface."""
        return bool(self.selection.get("search"))

    @property
    def surface_supplied(self):
        """True when the caller handed the run its failure surface directly.

        ``generate_slices(slope_data, circle=...)`` and its non-circular twin take
        the surface as an **argument**; the sheet is then not the source, and a
        model whose circles sheet is empty is not missing anything. Every caller
        that builds a surface itself passes through here -- a search evaluating a
        trial circle, a sensitivity sweep re-slicing one surface per step, a plot
        drawing a result -- so the sheet-emptiness rule must ask this before it
        fires. Without it the rule refuses precisely the runs that need it least.
        """
        return bool(self.selection.get("surface_supplied"))

    @property
    def water_loads_mode(self):
        """``"auto"`` or ``"manual"``. Everything at template v21 and earlier is
        manual: the water load is whatever the user typed on the dloads sheet."""
        mode = self.sd.get("water_loads")
        if mode:
            return str(mode).strip().lower()
        return "manual"

    # -- geometry ----------------------------------------------------------
    def _c(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    @property
    def ground(self):
        """Ground-surface coordinates as ``[(x, y), ...]`` (possibly empty)."""
        return self._c("ground", lambda: _coords(self.sd.get("ground_surface")))

    @property
    def ground_extent(self):
        return self._c("ground_ext", lambda: _extent(self.ground))

    @property
    def piezo(self):
        return self._c("piezo", lambda: _coords(self.sd.get("piezo_line")))

    @property
    def piezo2(self):
        return self._c("piezo2", lambda: _coords(self.sd.get("piezo_line2")))

    @property
    def domain(self):
        """The model domain -- the union of the material zones -- or ``None``.

        Everything downstream is bounded by it: a slice is cut between the ground
        surface and a failure surface that has to stay inside this polygon, and a
        mesh fills it. It is derived at load from the zones, never typed.
        """
        return self.sd.get("domain_polygon")

    @property
    def domain_floor(self):
        """The elevation of the lowest point of the domain, or ``None``.

        The same quantity ``search.circular_search`` calls ``depth_floor``
        (``domain_polygon.bounds[1]``), so a rule about a circle's depth and the
        search's own bound are reading one number.
        """
        d = self.domain
        try:
            return float(d.bounds[1])
        except (AttributeError, TypeError, IndexError, ValueError):
            return None

    @property
    def has_circles(self):
        return bool(self.sd.get("circles"))

    def circle_label(self, i):
        """``"Circle 2"`` -- the name the Circles editor gives the row.

        A message leads with this and carries the sheet cell at the end, because a
        Studio user edits a named circle in a named editor and only meets the
        spreadsheet coordinates if they go looking for them.
        """
        return f"Circle {i + 1}"

    def circle_slices(self, circle):
        """True when a stored circle produces slices that stay inside the domain.

        Asked of :func:`xslope.slice.generate_slices` itself rather than guessed
        at, because that function's containment test is what actually decides
        whether a trial surface is admissible -- and it is asked BOTH ways a run
        can consume a circle: as a plain arc, and as a composite surface truncated
        at the domain floor. Either one succeeding means the circle is usable, so a
        rule built on this cannot fire on a model that runs.

        ``check_inputs=False`` because the gate is what is calling: re-entering it
        here would recurse.
        """
        from .slice import generate_slices
        for composite in (False, True):
            try:
                ok, _res = generate_slices(self.sd, circle=dict(circle),
                                           composite=composite, debug=False,
                                           check_inputs=False)
            except Exception:
                ok = False
            if ok:
                return True
        return False

    def circle_slice_failure(self, circle):
        """The slicer's own reason a circle yields no slices, or ``None``.

        The same question as :meth:`circle_slices`, asked so the answer can be
        QUOTED. A rule that refuses a circle has to say what the slicer said,
        because the failure modes here are geometric and various -- an arc that
        never reaches the ground, one that leaves through a vertical edge of the
        section, one that wanders outside the domain polygon -- and a paraphrase
        covering all of them says nothing a user can act on.

        Asked on a copy whose pore pressure is neutralized, which is what makes
        this a question about the CIRCLE. A deck that reads pore pressure from a
        seepage solution built at run time carries no field on disk, so slicing it
        as it sits fails for a reason that has nothing to do with the geometry --
        two dozen of the groundwater and transient decks are exactly this, and
        blaming their circles would report a fault on models whose circles are
        sound. A missing field is the ``seep_field.`` family's business; this asks
        only whether the arc reaches the ground and stays inside the domain.

        Both ways a run can consume a circle are tried, exactly as
        :meth:`circle_slices` tries them: a plain arc, and a composite surface
        truncated at the domain floor. Either one succeeding means the circle is
        usable, so a rule built on this cannot fire on a model that runs.
        """
        from .slice import generate_slices
        sd = dict(self.sd)
        sd["materials"] = [dict(m, u="none") if isinstance(m, dict) else m
                           for m in (self.sd.get("materials") or [])]
        first = None
        for composite in (False, True):
            try:
                ok, res = generate_slices(sd, circle=dict(circle),
                                          composite=composite, debug=False,
                                          check_inputs=False)
            except Exception as exc:
                ok, res = False, f"{type(exc).__name__}: {exc}"
            if ok:
                # "It ran" is not "it produced a failure surface". generate_slices
                # trims slices narrower than an ABSOLUTE 1e-2 (slice.py, "Remove
                # thin slices"), so on a section only centimetres wide every slice
                # is trimmed and the call returns success with an EMPTY table. A
                # circle that yields no slices is dead whichever way it got there,
                # so the emptiness is reported rather than passed on as success.
                try:
                    n = len(res[0])
                except (TypeError, IndexError, KeyError):
                    n = None
                if n:
                    return None
                if first is None:
                    first = ("the slicer accepted the circle but produced no "
                             "slices from it: every slice was narrower than the "
                             "minimum slice width, which is an absolute length, so "
                             "a section this small has no room for one")
                continue
            if first is None:
                first = str(res).strip()
        if not first:
            return "the slicer produced no slices from it"
        # Drop the slicer's own "Failed to generate surface:" lead-in. The sentence
        # quoting this already says the circle produces no failure surface, and
        # repeating it swallows the part that actually identifies the geometry.
        for lead in ("Failed to generate surface:", "Failed to generate surface"):
            if first.startswith(lead):
                first = first[len(lead):].lstrip(": ").strip()
                break
        return first or "the slicer produced no slices from it"

    @property
    def has_non_circ(self):
        return bool(self.sd.get("non_circ"))

    @property
    def materials(self):
        return list(self.sd.get("materials") or [])

    @property
    def mesh(self):
        """The mesh this run will use.

        The selection wins when it carries a ``mesh`` key, because a seepage or
        finite element run is handed its mesh as an argument -- the mesh a run
        uses is frequently built in memory and never stored on the model.
        """
        if "mesh" in self.selection:
            return self.selection["mesh"]
        return self.sd.get("mesh")

    def mat_label(self, i):
        """``"Material 3 ('Core')"`` -- the row as the Materials table names it."""
        try:
            name = self.materials[i].get("name")
        except (IndexError, AttributeError):
            name = None
        base = f"Material {i + 1}"
        return f"{base} ('{name}')" if name else base

    @property
    def referenced_mat_ids(self):
        """Indices of materials a geometry zone actually references.

        A rule about strength or unit weight has to key on this: an unreferenced
        row may legitimately be a seepage-only material or a leftover, and refusing
        a run over a row nothing analyses would be refusing the wrong thing.
        """
        def _build():
            out = set()
            for poly in self.sd.get("polygons") or []:
                mid = poly.get("mat_id") if isinstance(poly, dict) else None
                if mid is not None:
                    out.add(int(mid))
            return out
        return self._c("refmats", _build)

    def strength_materials(self):
        """``(index, material)`` for every material a failure surface could cross.

        Falls back to every material when the model carries no polygon material
        references at all, so a dict built by hand is still checked.
        """
        refs = self.referenced_mat_ids
        for i, m in enumerate(self.materials):
            if refs and i not in refs:
                continue
            yield i, m

    def fem_materials(self):
        """``(index, material)`` for every material the finite element engine reads.

        Deliberately EVERY row, not just the referenced ones: ``build_fem_data``
        loops over the whole material table and demands E, nu and gamma from each,
        so a leftover row with a blank modulus stops a finite element run whether
        or not any zone points at it. That is the behaviour the rules must predict.
        """
        return list(enumerate(self.materials))

    def seepage_materials(self):
        """``(index, material)`` for every material the seepage mesh can reach."""
        mesh = self.mesh
        ids = set()
        if mesh is not None:
            try:
                ids = {int(v) - 1 for v in mesh.get("element_materials", [])}
            except (TypeError, ValueError, AttributeError):
                ids = set()
        if not ids:
            ids = set(self.referenced_mat_ids)
        for i, m in enumerate(self.materials):
            if ids and i not in ids:
                continue
            yield i, m

    def pore_pressure_materials(self):
        """``(index, material)`` for every row whose ``u`` this run's engine reads.

        A limit-equilibrium run reads ``u`` on the rows a failure surface can
        cross (:meth:`strength_materials`) less ``option = elastic``: a surface
        may ride along an elastic zone but never takes a base pore pressure from
        it. A finite element run reads each element's own material's ``u``,
        elastic rows included (a wall in a seepage field takes u = seep), on the
        rows the mesh carries (:meth:`seepage_materials`); a row no zone uses
        chooses nothing. A rule about ``u`` reads these rows, so a ``u`` left on a
        row the engine never asks about can never stop the run.
        """
        if "lem" not in self.analyses:
            yield from self.seepage_materials()
            return
        for i, m in self.strength_materials():
            if str(m.get("option") or "").strip().lower() == "elastic":
                continue
            yield i, m

    # -- water and loads ---------------------------------------------------
    @property
    def uses_piezo(self):
        """True when any material an engine reads takes its pore pressure from a
        piezometric line (:meth:`pore_pressure_materials`)."""
        return any(str(m.get("u", "")).strip().lower() == "piezo"
                   for _, m in self.pore_pressure_materials())

    @property
    def uses_seep_u(self):
        """True when any material an engine reads takes its pore pressure from a
        seepage field (:meth:`pore_pressure_materials`)."""
        return any(str(m.get("u", "")).strip().lower() == "seep"
                   for _, m in self.pore_pressure_materials())

    def dload_blocks(self, stage=1):
        """``(label, points)`` for every distributed-load block of a stage.

        The label is the one the Distributed loads editor shows -- ``"Distributed
        load #2"``, or ``"Stage-2 distributed load #2"`` for the drawdown set --
        and the sheet it lives on is carried at the end of the message instead
        (:data:`_AT_DLOADS` / :data:`_AT_DLOADS2`).
        """
        key = "dloads" if stage == 1 else "dloads2"
        prefix = "Distributed load" if stage == 1 else "Stage-2 distributed load"
        out = []
        for n, blk in enumerate(self.sd.get(key) or []):
            pts = _coords(blk)
            out.append((f"{prefix} #{n + 1}", pts))
        return out

    def dload_resultant(self, stage=1):
        """Total load a stage's distributed-load blocks carry, per unit width.

        The trapezoidal integral of the block's magnitude along its own length --
        the same quantity the slicer distributes onto slice tops, so two stages can
        be compared without caring how many points each was drawn with.
        """
        key = "dloads" if stage == 1 else "dloads2"
        total = 0.0
        for blk in self.sd.get(key) or []:
            pts = []
            for p in blk or []:
                try:
                    pts.append((float(p["X"]), float(p["Y"]), float(p["Normal"])))
                except (TypeError, ValueError, KeyError, IndexError):
                    continue
            for (xa, ya, na), (xb, yb, nb) in zip(pts, pts[1:]):
                total += 0.5 * (na + nb) * math.hypot(xb - xa, yb - ya)
        return total

    @property
    def seep_bc(self):
        return self.sd.get("seepage_bc") or {}

    def bc_counts(self, which=1):
        """``(n_heads, n_fluxes, n_exit_points)`` for a boundary-condition set."""
        bc = self.sd.get("seepage_bc" if which == 1 else "seepage_bc2") or {}
        from .seep import exit_faces
        return (len(bc.get("specified_heads") or []),
                len(bc.get("specified_fluxes") or []),
                sum(len(p) for p in exit_faces(bc)))

    @property
    def unconfined(self):
        """True when either boundary set draws an exit face (desaturation possible)."""
        return bool(self.bc_counts(1)[2] or self.bc_counts(2)[2])

    # -- transient seepage -------------------------------------------------
    @property
    def tseep(self):
        """The ``tseep`` control block, or ``None`` on a steady model.

        Absent OR present-but-empty both parse to ``None`` at load, so this is the
        one test for "is this model transient?".
        """
        return self.sd.get("tseep") or None

    @property
    def seep_frame(self):
        """The transient frame this run will stage, or ``None`` when nothing will.

        A stability run against a transient march does not read a stored
        pore-pressure field: it reads ONE instant out of the march and writes it into
        ``seep_u`` immediately before the solver starts. Scripted runs do that by
        calling :func:`xslope.seep.apply_transient_stability_frame` before the entry
        point whose gate then sees a model carrying the field. An interface cannot --
        it has to decide whether to let the user press Run *before* the frame is
        staged -- so it states the fact instead, as
        ``selection={"seep_frame": {"times": [...]}}``: *a transient solution is
        attached and one of its frames will be staged.*

        Presence is the claim, and ``times`` only names which instant(s) for the
        message. An empty ``times`` still means a frame is coming: an interface whose
        time entry is momentarily unreadable refuses the run in its own words (that
        time is what is unreadable, not the seepage solution), and answering "no
        field at all" there would be the wrong sentence.

        ``None`` -- no key, or an explicit ``None`` -- is the ordinary case: nothing
        will supply a field, so a model that needs one and has none is incomplete.
        """
        f = self.selection.get("seep_frame")
        if f is None:
            return None
        return dict(f) if isinstance(f, dict) else {}

    @property
    def seep_frame_times(self):
        """The instants :attr:`seep_frame` names, as floats. Possibly empty."""
        out = []
        for t in (self.seep_frame or {}).get("times") or []:
            v = _num(t)
            if v is not None:
                out.append(v)
        return out

    @property
    def staged_drawdown(self):
        """True when this rapid drawdown will take BOTH its stages from the march.

        Two routes reach a drawdown's stage 2: boundary set 2, solved on its own,
        and two instants of a transient march. Which one is running is a property of
        the RUN, not of the file -- a model can carry set 2, a pool schedule and
        stage times together and be run either way -- so it is read from the two
        places a run states it. An interface states it ahead of the run, as a
        ``seep_frame`` naming two instants (:attr:`seep_frame`). A scripted run has
        already staged the model by the time it gets here, and states it by the
        stage-2 instant :func:`xslope.seep.stage_transient_for_drawdown` wrote.
        """
        if "rapid" not in self.analyses:
            return False
        return (len(self.seep_frame_times) >= 2
                or self.sd.get("seep_u2_time") is not None)

    @property
    def staged_stage2_time(self):
        """The instant :attr:`staged_drawdown` reads stage 2 at, or ``None``."""
        times = self.seep_frame_times
        if len(times) >= 2:
            return times[1]
        return _num(self.sd.get("seep_u2_time"))

    @property
    def staged_stage1_time(self):
        """The instant :attr:`staged_drawdown` reads stage 1 at, or ``None``.

        The mirror of :attr:`staged_stage2_time`, read from the same three places
        in the same order: the interface's ``seep_frame``, the instant a scripted
        run already wrote, and -- for a run that has named its stage 2 without
        naming its stage 1 -- the ``tseep`` sheet the staging would read.
        """
        times = self.seep_frame_times
        if len(times) >= 2:
            return times[0]
        t = _num(self.sd.get("seep_u_time"))
        if t is not None:
            return t
        return _num((self.tseep or {}).get("stage_1"))

    def series_at_start(self, name):
        """The value a named tseep series holds at t = 0, or ``None`` when it has
        no value at its first time.

        Read the way the transient march reads its initial condition and a steady
        run reads the series (:func:`xslope.seep._eval_series` on the series' own
        anchors), so a step anchored at t = 0 gives the value BEFORE the step."""
        ts = self.tseep or {}
        vals = (ts.get("series") or {}).get(name)
        if not vals or _num(vals[0]) is None:
            return None
        anchors = _series_anchors(self, name)
        if anchors is None:
            return None
        from .seep import _eval_series
        return float(_eval_series(anchors, 0.0))

    # -- structural elements -----------------------------------------------
    @property
    def piles(self):
        return list(self.sd.get("pile_lines") or [])

    @property
    def reinforcement(self):
        """The raw reinforcement lines -- endpoints plus per-unit-width properties."""
        return list(self.sd.get("reinforcement_lines") or [])

    def pile_label(self, i):
        """``"Pile 2 ('pile row')"`` -- the row as the Piles editor names it."""
        try:
            name = self.piles[i].get("label")
        except (IndexError, AttributeError):
            name = None
        base = f"Pile {i + 1}"
        return f"{base} ('{name}')" if name else base

    def reinf_label(self, i):
        try:
            name = self.reinforcement[i].get("label")
        except (IndexError, AttributeError):
            name = None
        base = f"Reinforcement line {i + 1}"
        return f"{base} ('{name}')" if name else base

    @property
    def joints(self):
        """The ``joints`` sheet's lines -- endpoints plus interface properties."""
        return list(self.sd.get("joint_lines") or [])

    @property
    def fem_iteration_budget(self):
        """The most viscoplastic sweeps one finite element trial of this run may
        take, or ``None`` where the run does not say.

        Not the stated number on its own: ``solve_fem`` extends a budget that is
        still making progress and takes ``max(max_iterations_ceiling,
        max_iterations)``, so a run asking for 12 000 actually reaches 50 000, and
        only a request above the ceiling raises it. What a rule about the budget
        has to compare against is that effective figure.
        """
        want = _num(self.selection.get("max_iterations"))
        ceiling = _num(self.selection.get("max_iterations_ceiling"))
        if want is None and ceiling is None:
            return None
        return int(max(want or 0, ceiling or 50000))

    def joint_label(self, i):
        try:
            name = self.joints[i].get("label")
        except (IndexError, AttributeError):
            name = None
        base = f"Joint line {i + 1}"
        return f"{base} ('{name}')" if name else base

    @property
    def surfaces(self):
        """The failure-surface geometries this deck DEFINES, for engagement tests.

        A circle contributes its full boundary and the non-circular sheet its
        polyline. This is what the deck states, not what a search would explore --
        which is why every rule reading it stands down on a search run, where the
        trial set is generated and the deck's circles are only seeds.
        """
        def _build():
            from shapely.geometry import LineString, Point
            out = []
            for c in self.sd.get("circles") or []:
                try:
                    xo, yo, r = float(c["Xo"]), float(c["Yo"]), float(c["R"])
                except (KeyError, TypeError, ValueError):
                    continue
                if r > 0:
                    out.append(Point(xo, yo).buffer(r, 128).boundary)
            pts = []
            for p in self.sd.get("non_circ") or []:
                try:
                    pts.append((float(p["X"]), float(p["Y"])))
                except (KeyError, TypeError, ValueError):
                    continue
            if len(pts) >= 2:
                out.append(LineString(pts))
            return out
        return self._c("surfaces", _build)

    def segment_engages_surface(self, x1, y1, x2, y2):
        """True when a structural line crosses any surface the deck defines.

        ``None`` when there is nothing to test against, so a caller can tell "it
        misses" from "there was no surface".
        """
        from shapely.geometry import LineString
        surf = self.surfaces
        if not surf:
            return None
        try:
            seg = LineString([(float(x1), float(y1)), (float(x2), float(y2))])
        except (TypeError, ValueError):
            return None
        return any(seg.intersects(s) for s in surf)

    @property
    def k0(self):
        """The run's K0 initial stress coefficient, or ``None`` for the gravity
        turn-on. Studio's Run FEM dialog, where K0 is set, names the value it will
        run with in the selection; everyone else reads the model's own."""
        if "k0" in self.selection:
            return _num(self.selection["k0"])
        return _num(self.sd.get("k0"))

    @property
    def tension_srf(self):
        """The run's Tension SRF setting: ``True``, ``False``, or ``None`` when the
        model leaves it blank. Named in the selection by Studio's Run FEM dialog,
        like :attr:`k0`."""
        if "tension_srf" in self.selection:
            return self.selection["tension_srf"]
        return self.sd.get("tension_srf")

    @property
    def tension_cutoff(self):
        """Whether the run has the limit equilibrium tension cutoff on. Named in the
        selection by Studio's Run LEM dialog, where it is set, like :attr:`k0`."""
        return bool(self.selection.get("tension_cutoff", self.sd.get("tension_cutoff")))

    @property
    def slope_height(self):
        """The ground surface's vertical relief, or ``None`` when it has none."""
        ys = [p[1] for p in self.ground]
        return (max(ys) - min(ys)) if len(ys) >= 2 else None

    # -- parametric sweep and reliability run selection ---------------------
    #
    # A sweep is described by the run, never by the file (sensitivity.py:19-22),
    # so these read the selection. They are the only place the sweep vocabulary is
    # interpreted, and every sensitivity/reliability rule reads them rather than
    # reaching into ``selection`` itself.

    @property
    def swept_ref(self):
        """``(kind, name, field)`` for the parameter a sweep varies, or ``None``.

        Accepts the same shapes :func:`xslope.sensitivity.resolve_param` does: a
        canonical ``"mat:Clay:c"`` string, a tuple, or a two-part
        ``"global:k_seismic"``.
        """
        def _build():
            ref = self.selection.get("param")
            if ref is None:
                return None
            parts = list(ref) if isinstance(ref, (tuple, list)) \
                else str(ref).split(":")
            if len(parts) == 2:
                return (str(parts[0]).strip().lower(), "", str(parts[1]).strip())
            if len(parts) == 3:
                return (str(parts[0]).strip().lower(), parts[1], str(parts[2]).strip())
            return None
        return self._c("swept_ref", _build)

    @property
    def swept_field(self):
        """The field name a sweep substitutes, or ``None`` for a ``modify=`` sweep."""
        ref = self.swept_ref
        return ref[2] if ref else None

    @property
    def swept_material(self):
        """``(index, material)`` for the material a sweep varies, or ``(None, None)``.

        Resolved by name, case-insensitively, the way ``resolve_param`` resolves it,
        or by 1-based index when the reference carries one.
        """
        ref = self.swept_ref
        if not ref or ref[0] not in ("mat", "seep"):
            return (None, None)
        name = ref[1]
        if isinstance(name, int) and not isinstance(name, bool):
            i = name - 1
            if 0 <= i < len(self.materials):
                return (i, self.materials[i])
            return (None, None)
        want = str(name).strip().lower()
        for i, m in enumerate(self.materials):
            if str(m.get("name", "")).strip().lower() == want:
                return (i, m)
        return (None, None)

    @property
    def swept_values(self):
        """The values a sweep will step through, as floats (possibly empty)."""
        out = []
        for v in self.selection.get("values") or ():
            f = _num(v)
            if f is not None:
                out.append(f)
        return out

    @property
    def sweep_mode(self):
        """``"lem"``, ``"fem"`` or ``"seep"`` -- which engine evaluates each point."""
        return str(self.selection.get("mode") or "lem").strip().lower()

    @property
    def reliability_engine(self):
        """``"taylor"`` (default), ``"mc"`` or ``"rs"`` -- which reliability engine runs.

        They have genuinely different preconditions: the Taylor series must
        decline a standard deviation larger than its mean, while the two sampling
        engines handle it by truncating the draws at the physical floor.
        """
        key = str(self.selection.get("engine") or "taylor").lower().replace("-", "_")
        if key in ("mc", "monte_carlo", "montecarlo"):
            return "mc"
        if key in ("rs", "rsm", "response_surface", "responsesurface"):
            return "rs"
        return "taylor"

    @property
    def reliability_samples_sigmas(self):
        """True when the selected reliability engine DRAWS from the sigmas rather
        than perturbing them -- Monte Carlo and the response surface both do, and
        every rule about truncation, drawdown or the fixed surface applies to both.
        """
        return self.reliability_engine in ("mc", "rs")

    # -- mesh --------------------------------------------------------------
    def element_centroids(self):
        """``[(x, y), ...]`` per mesh element, or ``[]`` when there is no usable mesh.

        The mean of an element's active nodes, which is exactly what
        ``fem._element_centroids`` computes -- and centroid membership is how the
        finite element engine decides which elements a zone overlay contains, so a
        rule about a zone has to ask the question the same way or it would be
        predicting a different run.
        """
        def _build():
            mesh = self.mesh
            if mesh is None:
                return []
            try:
                nodes = mesh["nodes"]
                elements = mesh["elements"]
                types = mesh["element_types"]
            except (KeyError, TypeError):
                return []
            out = []
            for i, elem in enumerate(elements):
                try:
                    n = int(types[i])
                    active = [nodes[int(k)] for k in list(elem)[:n]]
                    if not active:
                        continue
                    out.append((sum(float(p[0]) for p in active) / len(active),
                                sum(float(p[1]) for p in active) / len(active)))
                except (IndexError, TypeError, ValueError):
                    continue
            return out
        return self._c("centroids", _build)


# ---------------------------------------------------------------------------
# Entry points
# ---------------------------------------------------------------------------

def preflight(slope_data, analysis, selection=None, ids=None, skip=None,
              include_availability=False, remedies=None, fields=None):
    """Check a model against everything the named analysis needs.

    Parameters
    ----------
    slope_data : dict
        A model as returned by :func:`xslope.fileio.load_slope_data`, or built in
        memory. Nothing is mutated.
    analysis : str
        One of :data:`ANALYSES`. Composite types inherit their base analysis's
        rules (see :func:`expand_analysis`).
    selection : dict, optional
        What the run chose, where the model alone does not say: ``method`` (a LEM
        method name), ``surface`` (``"circular"`` / ``"noncircular"``),
        ``surface_supplied`` (bool -- the caller passed the surface in rather than
        reading it from the sheet), ``search`` (bool), ``base`` (the underlying
        analysis for a sensitivity or reliability run), ``seep_frame`` (a transient
        seepage frame this run will stage into ``seep_u`` before the solver starts;
        see :attr:`_Ctx.seep_frame`), ``ky`` (bool -- the run finds the seismic
        yield coefficient, so the model's own k is not used).
    ids : iterable of str, optional
        Evaluate only these rule ids -- for testing one rule in isolation.
    skip : iterable of str, optional
        Suppress these rule ids.
    include_availability : bool, optional
        Also evaluate the availability rules -- the ones asking whether the
        analysis can be started at all (is there a mesh?) rather than whether the
        model is right. They are off by default because the workflow satisfies them
        before the gate is reached: the mesh is an argument to the seepage entry
        point, not a property of the model dict. :func:`capabilities` always
        evaluates them, which is where an interface reads them from.
    remedies : iterable of str, optional
        Named remedies to apply before the model is checked -- opt-in, named one at
        a time, and never a blanket "fix everything". Each is applied to a
        **copy**, which comes back as ``report.model``; the finding it resolves is
        replaced by an INFO recording what changed, so a model that ran on a
        synthesised input says so wherever its answer is reported. A remedy that
        cannot fully succeed declines: it changes nothing, its finding stands, and
        the reason is reported beside it. See :mod:`xslope.remedies`.
    fields : iterable of str, optional
        Evaluate only the rules that read one of these sweepable fields (see
        :data:`SWEEPABLE_FIELDS`). This is the per-step gate a parametric sweep
        uses: a full check of the base model once, then only the rules the
        substituted value can have moved.

    Returns
    -------
    PreflightReport
        Findings in registry order. ``report.ok`` is True when nothing would refuse
        the run; ``report.raise_for_errors()`` turns an error into a
        :class:`PreflightError`.

    Examples
    --------
    >>> report = preflight(slope_data, "lem", {"method": "bishop"})  # doctest: +SKIP
    >>> if not report.ok:                                            # doctest: +SKIP
    ...     print(report.format())

    Ask for a fix explicitly, and run the model that comes back::

        report = preflight(sd, "lem", remedies=["add_ponded_water_load"])
        generate_slices(report.model, circle=circle)      # doctest: +SKIP
    """
    if remedies:
        return _preflight_with_remedies(slope_data, analysis, selection, ids, skip,
                                        include_availability, remedies, fields)
    ctx = _Ctx(slope_data, analysis, selection)
    only = set(ids) if ids else None
    want_fields = set(fields) if fields is not None else None
    drop = set(skip) if skip else set()
    findings = []
    for r in _REGISTRY:
        if only is not None and r.id not in only:
            continue
        if want_fields is not None and not r.reads(want_fields):
            continue
        if r.id in drop:
            continue
        if r.availability and not include_availability and only is None:
            continue
        if not r.applies_to(ctx.analyses):
            continue
        try:
            out = r.check(ctx)
        except Exception as exc:                       # pragma: no cover - defensive
            findings.append(Finding(
                r.id, INFO,
                f"the preflight check {r.id!r} could not be evaluated on this model "
                f"({type(exc).__name__}: {exc}). The run was not blocked by it."))
            continue
        findings.extend(_as_findings(r, out))
    return PreflightReport(analysis=analysis, findings=findings,
                           selection=dict(selection or {}), model=slope_data)


def _preflight_with_remedies(slope_data, analysis, selection, ids, skip,
                             include_availability, remedies, fields=None):
    """:func:`preflight` with named remedies applied to a copy first.

    The findings that come back describe the model that would actually run, not
    the file as saved, which is the only honest way to report a remedied model:
    the registry is re-evaluated *after* the change, so a remedy that resolved
    less than it promised leaves its finding visible. Each applied remedy adds the
    INFO that records it, and a remedy that declined adds an INFO saying so
    without touching anything.
    """
    from . import remedies as _rem

    model = slope_data
    infos, applied = [], []
    for name in remedies:
        target = None
        if ":" in str(name):
            name, target = str(name).split(":", 1)
        proposals = [p for p in _rem.remedy_proposals(model, [name])
                     if target is None or p.target == target]
        if not proposals:
            infos.append(Finding(
                f"remedy.{name}", INFO,
                f"The remedy '{name}' was requested, but this model has nothing for "
                f"it to act on. Nothing was changed."))
            continue
        for proposal in proposals:
            if not proposal.available:
                infos.append(Finding(
                    f"remedy.{proposal.remedy}", INFO,
                    f"The remedy '{proposal.remedy}' was requested for "
                    f"{proposal.label}, and declined: "
                    f"{proposal.reason.rstrip('. ')}. Nothing was changed.",
                    proposal.remedy))
                continue
            model, done = _rem.apply_remedy(model, proposal.remedy, proposal.target)
            infos.append(done)
            applied.append(proposal.key)

    report = preflight(model, analysis, selection, ids, skip, include_availability,
                       fields=fields)
    return PreflightReport(analysis=analysis,
                           findings=list(report.findings) + infos,
                           selection=dict(selection or {}), model=model,
                           applied=tuple(applied))


def _as_findings(r, out):
    """Normalize a check's return value into findings."""
    if out is None:
        return []
    if isinstance(out, str) or (isinstance(out, tuple) and len(out) == 2
                                and out[0] in (ERROR, WARNING, INFO)):
        out = [out]            # one message, or one (severity, message) pair
    made = []
    for item in out:
        if isinstance(item, Finding):
            made.append(item)
            continue
        if isinstance(item, tuple):
            severity, message = item
        else:
            severity, message = r.severity, item
        made.append(Finding(r.id, severity, str(message), r.remedy, r.remedies))
    return made


def capabilities(slope_data, selection=None):
    """Which options this model can run, and the reason for each that it cannot.

    The query an interface renders from. For every option in every group of
    :data:`CAPABILITY_GROUPS` it returns a :class:`Capability` carrying
    availability **and** a reason string, so a control is dimmed with an
    explanation rather than being live and rejecting the user afterwards. The
    reason is the rule's own message, so the tooltip and the refusal the run would
    have printed are the same sentence.

    Parameters
    ----------
    slope_data : dict
    selection : dict, optional
        Context the query should assume (e.g. ``{"surface": "noncircular"}`` while
        the user has that family chosen in the dialog).

    Returns
    -------
    dict
        ``{group: {option: Capability(available, reason)}}``.

    Examples
    --------
    Look up one option and read both halves of the answer::

        caps = capabilities(slope_data)
        oms = caps.get("lem_method").get("oms")
        oms.available   # False on a non-circular-only model
        oms.reason      # the sentence saying why, ready to use as a tooltip
    """
    base = dict(selection or {})
    out = {}
    for group, options in CAPABILITY_GROUPS.items():
        gated = [r for r in _REGISTRY if r.capability == group]
        out[group] = {}
        for option in options:
            sel = dict(base)
            analysis = base.get("analysis") or "lem"
            if group == "lem_method":
                sel["method"] = option
            elif group == "analysis":
                analysis = option
            ctx = _Ctx(slope_data, analysis, sel)
            reason = ""
            for r in gated:
                if not r.applies_to(ctx.analyses):
                    continue
                try:
                    found = _as_findings(r, r.check(ctx))
                except Exception:                      # pragma: no cover - defensive
                    continue
                blocking = [f for f in found if f.severity == ERROR]
                if blocking:
                    reason = blocking[0].message
                    break
            out[group][option] = Capability(not reason, reason)
    return out




def method_surface_reason(method, surface_family):
    """Why ``method`` cannot run on ``surface_family``, or ``""`` when it can.

    Exposed separately so ``solve_all`` can state *why* it skipped a method,
    in the same words the gate would have used, without re-deriving the rule.
    """
    m = str(method or "").strip().lower()
    if m in CIRCULAR_ONLY_METHODS and surface_family == "noncircular":
        return _circular_only_message(m, search=False)
    return ""


# ---------------------------------------------------------------------------
# Reliability refusal messages -- one definition, two consumers
#
# Each of these is BOTH the text of a preflight rule and the text
# :mod:`xslope.reliability` refuses with at run time. They live here, next to the
# rules, so the two can never drift: the sentence a user reads before pressing Run
# is character-for-character the sentence they would have read afterwards.
# ---------------------------------------------------------------------------

#: The standard-deviation columns the reliability engines actually read, in the
#: template's own vocabulary. ``s(d)`` and ``s(psi)`` are deliberately absent: they
#: are loaded and written but no engine reads them (see ``reliability.dead_sigma``).
SIGMA_COLUMNS = {"sigma_gamma": "s(g)", "sigma_c": "s(c)",
                 "sigma_phi": "s(f)", "sigma_cp": "s(c/p)"}


def no_sigmas_message():
    """Why a reliability run cannot start when nothing carries a sigma."""
    return ("Reliability analysis requires standard deviations for at least one "
            "material property. None were provided: s(g), s(c), s(f) and s(c/p) are "
            "blank or zero on every material (Materials table, Standard Deviations; "
            "mat sheet).")


def elastic_sigma_message(mat_name, stated):
    """Why an ``elastic`` material's own standard deviation cannot be honoured.

    ``stated`` is the list of sigma keys the material carries. An elastic material
    with NO sigma is perfectly legal in a probabilistic model (a deterministic
    bedrock layer is the ordinary case) and this message is not produced for it.
    """
    return (f"Reliability analysis cannot vary material '{mat_name}': it is "
            f"elastic (it cannot fail, and a slip surface cannot enter it), so the "
            f"standard deviation(s) {', '.join(stated)} set on it cannot reach the "
            f"factor of safety. Clear them, or give the material a real strength "
            f"model (Materials table; mat sheet).")


def unsupported_option_message(mat_name, option):
    """Why a strength model outside mc/cp has no reliability perturbation set."""
    return (f"Reliability analysis does not support the strength option "
            f"option='{option}' on material '{mat_name}'. Supported: mc, cp "
            f"(Materials table; mat sheet).")


def sigma_exceeds_mean_message(details):
    """Why the Taylor series declines a standard deviation larger than its mean."""
    return ("Reliability: the standard deviation exceeds the mean (COV > 100%) for "
            f"{details}. mean - sigma is negative, which is non-physical. Reduce the "
            "standard deviation(s) so mean - sigma >= 0 (Materials table; mat "
            "sheet).")


def _circular_only_message(method, search):
    name = _METHOD_NAMES.get(method, method)
    valid = ", ".join(_METHOD_NAMES[k].replace("the ", "")
                      for k in LEM_METHOD_OPTIONS
                      if k not in CIRCULAR_ONLY_METHODS)
    if search:
        return (f"A non-circular search cannot be run with {name}: it takes moments "
                f"about a circle center, which a non-circular surface does not have, "
                f"so every trial surface would be rejected. Methods valid for a "
                f"non-circular surface: {valid}.")
    return (f"{name} takes moments about a circle center, so it cannot be used with "
            f"a non-circular surface. Methods valid for a non-circular surface: "
            f"{valid}.")


# ===========================================================================
# RULES
#
# Grouped by family. Every message leads with the PARAMETER, in the words the
# interface labels it with, and ends with the locator saying where to change it --
# the Studio editor, then the sheet cell. Every ERROR carries either a probe or a
# corpus instance behind it.
# ===========================================================================

# ---------------------------------------------------------------------------
# Family: the model itself -- geometry and materials
#
# A file with no geometry, no materials, or a zone pointing at a material row
# that does not exist yet OPENS: the loader reads structure only, and a model is
# drawn before it is complete. These are the questions a run asks of it. They
# apply to every analysis, and they gate the Run choices, so an empty model dims
# every analysis with the reason rather than failing inside one.
# ---------------------------------------------------------------------------

@rule("geometry.none_defined", ERROR, ("*",), capability="analysis",
      summary="Every analysis needs the section's geometry: profile lines or "
              "material polygons.")
def _geometry_none(ctx):
    if ctx.sd.get("polygons"):
        return None
    return ("This model has no geometry yet. Draw the cross section as profile "
            "lines (Profile lines; profile sheet) or as material polygons "
            "(Polygons; polygon sheet).")


@rule("mat.none_defined", ERROR, ("*",), capability="analysis",
      summary="Every analysis needs at least one material.")
def _mat_none(ctx):
    if ctx.materials:
        return None
    return ("This model has no materials yet. Add a material for each zone of the "
            "cross section, then set each zone's Mat ID to its row "
            f"{_AT_MAT}.")


@rule("geometry.material_missing", ERROR, ("*",),
      "Every geometry zone must name a row of the Materials table.")
def _geometry_material_missing(ctx):
    polys = ctx.sd.get("polygons") or []
    if not polys or not ctx.materials:
        return None                      # mat.none_defined / geometry.none_defined
    n = len(ctx.materials)
    # A profile model's zones are built one per profile line, so the Mat ID the
    # user typed is on the line; a polygon model's is on the polygon.
    lines = ctx.sd.get("profile_lines") or []
    if lines:
        where, noun = _AT_PROFILE, "Profile line"
        items = [(k, ln) for k, ln in enumerate(lines) if isinstance(ln, dict)
                 and len(_coords(ln.get("coords"))) >= 2]
    else:
        where, noun = _AT_POLYGON, "Polygon"
        items = [(k, p) for k, p in enumerate(polys) if isinstance(p, dict)]
    for k, poly in items:
        mid = poly.get("mat_id")
        try:
            mid = None if mid is None else int(mid)
        except (TypeError, ValueError):
            mid = None
        if mid is not None and 0 <= mid < n:
            continue
        what = ("has no Mat ID" if mid is None else
                f"has Mat ID {mid + 1}, and the Materials table has "
                f"{n} row{'s' if n != 1 else ''}")
        yield (f"{noun} {k + 1} {what}, so the zone it bounds has no material. "
               f"Set its Mat ID to a row of the Materials table (1 to {n}) "
               f"{where}.")


@rule("geometry.bottom_elevation_missing", ERROR, ("*",),
      "Profile-line models require a numeric bottom elevation.")
def _bottom_elevation_missing(ctx):
    if ctx.sd.get("profile_lines") and not _finite(ctx.sd.get("max_depth")):
        return ("This profile-line model has no numeric bottom elevation. "
                "Enter the bottom elevation (Max depth) "
                "in Profile lines; profile sheet cell B2.")


@rule("geometry.profile_line_too_short", ERROR, ("*",),
      "A profile line needs at least two points to bound a zone.")
def _profile_line_short(ctx):
    for k, line in enumerate(ctx.sd.get("profile_lines") or []):
        pts = _coords(line.get("coords") if isinstance(line, dict) else line)
        if len(pts) >= 2:
            continue
        yield (f"Profile line {k + 1} has {len(pts)} point"
               f"{'' if len(pts) == 1 else 's'}, so it bounds no zone and the "
               f"section is built without it. Add at least one more point, or "
               f"delete the line {_AT_PROFILE}.")


@rule("geometry.profile_line_turns_back", ERROR, ("*",),
      "A profile line runs left to right; one whose x values turn back builds "
      "zones that are not the layers drawn.")
def _profile_line_turns_back(ctx):
    # Measured (profile_line_turn_back): a stray last point back at the left edge
    # gives LEM-3's section FS 1.007 instead of 1.245 with no other finding, and
    # leaves LEM-1's embankment with no trial surface that solves.
    for k, line in enumerate(ctx.sd.get("profile_lines") or []):
        pts = _coords(line.get("coords") if isinstance(line, dict) else line)
        i = profile_line_turn_back(pts)
        if i is None:
            continue
        (x0, y0), (x1, y1) = pts[i - 1], pts[i]
        yield (f"Profile line {k + 1} turns back: point {i + 1} ({_fmt(x1)}, "
               f"{_fmt(y1)}) lies to the left of point {i} ({_fmt(x0)}, {_fmt(y0)}). "
               f"A profile line is the top of a layer drawn left to right, each "
               f"point at or to the right of the one before, so the zones built "
               f"from this one are not the layers drawn. A stray row left at the "
               f"end of the table, often (0, 0), is the usual cause. Delete the "
               f"point or put the points in order {_AT_PROFILE}.")


@rule("geometry.zones_overlap", ERROR, ("*",),
      "Material zones must tile the section without overlapping.")
def _zones_overlap(ctx):
    # Measured: a high-conductivity zone drawn over a low-conductivity barrier
    # bridges it in the mesh and can inflate the seepage flowrate several-fold;
    # the slicer weighs the overlap twice. Touching along shared edges is the
    # normal case and has zero overlap area.
    polys = [p for p in (ctx.sd.get("polygons") or []) if isinstance(p, dict)
             and p.get("polygon") is not None]
    tol = 1e-6
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            try:
                area = polys[i]["polygon"].intersection(polys[j]["polygon"]).area
            except Exception:
                continue
            if area <= tol:
                continue
            yield (f"Polygon {i + 1} and polygon {j + 1} overlap by "
                   f"{area:.4g} square units. Material zones must tile the section: "
                   f"neighboring zones share an edge, and a zone inside another (a "
                   f"lens, a dam core) is cut out of the zone around it, which is "
                   f"then one polygon with a notch or a hole. Redraw them so they "
                   f"meet along a shared edge {_AT_POLYGON}.")


# ---------------------------------------------------------------------------
# Family: water and unit weight of water
# ---------------------------------------------------------------------------

@rule("water.gamma_water_missing", ERROR, ("lem", "seep", "fem"),
      "Unit weight of water (main!D10) must be present and positive.")
def _gamma_water_missing(ctx):
    g = ctx.sd.get("gamma_water")
    if _pos(g):
        return None
    # Only a model that actually uses water needs it -- a dry LEM deck does not.
    if "lem" in ctx.analyses and not (ctx.uses_piezo or ctx.uses_seep_u
                                      or ctx.sd.get("piezo_line")
                                      or ctx.sd.get("dloads")):
        return None
    return (f"Unit weight of water is {_fmt(g)}. Enter a positive value -- there is "
            f"deliberately no default, because substituting a canonical value of the "
            f"wrong system would rescale every pore pressure in the model "
            f"{_at_global('D10')}.")


@rule("piezo.line_missing", ERROR, ("lem",),
      "A material with u = piezo needs a piezometric line to read.",
      fields=("piezo",))
def _piezo_line_missing(ctx):
    if not ctx.uses_piezo:
        return None
    if len(ctx.piezo) >= 2:
        return None
    names = [ctx.mat_label(i) for i, m in ctx.pore_pressure_materials()
             if str(m.get("u", "")).strip().lower() == "piezo"]
    # The wording is the migrated guard's own (slice.py / fem.py), deliberately: the
    # phrase "no piezometric line" is the one users and the guard benchmark know.
    return (f"{names[0]} takes pore pressure from a piezometric line (u = piezo), "
            f"but this model defines no piezometric line -- Piezometric Line 1 "
            f"carries fewer than two points. Every slice base in that material would "
            f"read zero pore pressure -- an unsafe, non-conservative factor of "
            f"safety. Draw the piezometric line, or set u = none for a dry model "
            f"(or 'seep' / 'ru' for the other pore-pressure sources) {_AT_PIEZO}.")


@rule("piezo.extent_short", WARNING, ("lem",),
      "A piezometric line that stops short of the section refuses the slices past it.",
      fields=("piezo",))
def _piezo_extent_short(ctx):
    if not ctx.uses_piezo or len(ctx.piezo) < 2:
        return None
    pz = _extent(ctx.piezo)
    gs = ctx.ground_extent
    if pz is None or gs is None:
        return None
    tol = max(1e-9, 1e-6 * (gs[1] - gs[0]))
    gaps = []
    if pz[0] > gs[0] + tol:
        gaps.append(f"left of x = {pz[0]:.6g}")
    if pz[1] < gs[1] - tol:
        gaps.append(f"right of x = {pz[1]:.6g}")
    if not gaps:
        return None
    return (f"Piezometric Line 1 runs from x = {pz[0]:.6g} to {pz[1]:.6g}, which does "
            f"not cover the whole section (x = {gs[0]:.6g} to {gs[1]:.6g}): there is "
            f"no line {' or '.join(gaps)}. A failure surface that reaches there is "
            f"refused, because a material with u = piezo has no piezometric surface "
            f"to read. This is fine when every trial surface stays inside the line; "
            f"otherwise extend the line {_AT_PIEZO}.")


@rule("piezo.no_consumer", WARNING, ("lem",),
      "A piezometric line no material reads produces no pore pressure.",
      fields=("piezo",))
def _piezo_no_consumer(ctx):
    if len(ctx.piezo) < 2:
        return None
    if ctx.uses_piezo:
        return None
    if any(str(m.get("u", "")).strip().lower() in ("seep", "ru")
           for _, m in ctx.pore_pressure_materials()):
        return None
    if any(m.get("gamma_sat") is not None for _, m in ctx.strength_materials()):
        # The line is doing a second, legitimate job: it is the water table that
        # splits moist from saturated unit weight (the gamma_sat "sidecar" model),
        # which is independent of any material's pore-pressure option.
        return None
    if ctx.water_loads_mode == "auto":
        # A third legitimate job (v22): under Water loads = auto the line IS the
        # reservoir definition — the engine derives the ponded-water surface
        # loads from it at solve time. A submerged total-stress model carries
        # exactly this shape: u = none everywhere and the water arriving as
        # load, defined once by the line.
        return None
    return (f"Piezometric Line 1 is drawn, but no material uses u = piezo, so the "
            f"line produces no pore pressure anywhere and the model runs dry. Set "
            f"u = piezo on the materials below the water table {_AT_MAT}, or delete "
            f"the line if the analysis is deliberately total stress {_AT_PIEZO}.")


@rule("water.ponded_no_dload", WARNING, ("lem",),
      "Standing water above the ground surface needs a distributed load.",
      remedy="add_ponded_water_load",
      fields=("piezo",))
def _ponded_no_dload(ctx):
    if ctx.water_loads_mode != "manual":
        return None            # in auto mode the engine derives the load itself
    pz, gs = ctx.piezo, ctx.ground
    if len(pz) < 2 or len(gs) < 2:
        return None
    if _monotonic_x(gs) == "mixed" or _monotonic_x(pz) == "mixed":
        return None            # the ordering rules report this; measuring here would lie
    xs = sorted({p[0] for p in pz} | {p[0] for p in gs})
    wet = []
    depth = 0.0
    for x in xs:
        yp, yg = _y_at(pz, x), _y_at(gs, x)
        if yp is None or yg is None:
            continue
        if yp - yg > 1e-9:
            wet.append(x)
            depth = max(depth, yp - yg)
    if not wet:
        return None
    a, b = min(wet), max(wet)
    # Ignore a hairline overlap: a piezometric line that touches the ground within
    # drawing precision, or crosses it at a single vertex, is not standing water.
    # Measured against the model's own height so the threshold travels between
    # unit systems.
    height = max((p[1] for p in gs), default=0.0) - min((p[1] for p in gs), default=0.0)
    if b - a <= 0.0 or depth < max(1e-9, 1e-4 * height):
        return None
    covered = False
    for _, pts in ctx.dload_blocks(1):
        ext = _extent(pts)
        if ext and ext[0] <= b and ext[1] >= a:
            covered = True
            break
    if covered:
        return None
    return (f"Piezometric Line 1 rises up to {depth:.3g} above the ground surface "
            f"between x = {a:.6g} and x = {b:.6g}, but no distributed load covers "
            f"that reach. Standing water must be entered as a distributed load, or "
            f"its weight is missing from the analysis {_AT_DLOADS}.")


# ---------------------------------------------------------------------------
# Family: automatic water loads (main sheet, Water loads = auto)
#
# The mirror image of the manual-mode rules above. There, the risk is a water
# load nobody entered; here it is a water load entered twice, or a derivation
# that quietly produced nothing, or two water definitions that disagree about
# where the pool is. All three read the engine's own derivation rather than
# re-deriving anything, so a rule and the solve it gates cannot differ.
# ---------------------------------------------------------------------------

def _derived(ctx, stage):
    """The engine's derivation for one stage, computed once per context."""
    from .water import derive_water_loads
    key = f"_derived{stage}"
    if key not in ctx._cache:
        ctx._cache[key] = derive_water_loads(ctx.sd, stage=stage)
    return ctx._cache[key]


@rule("water.auto_dload_double_count", WARNING, ("lem", "rapid", "fem"),
      "In auto mode a user dload that IS the derived water counts the pool twice.",
      remedy="delete_duplicate_water_load")
def _auto_double_count(ctx):
    if ctx.water_loads_mode != "auto":
        return None
    from .water import match_water_blocks
    for stage, prefix in ((1, "Distributed load"), (2, "Stage-2 distributed load")):
        derived = _derived(ctx, stage)
        if not derived["blocks"]:
            continue
        blocks = ctx.sd.get("dloads" if stage == 1 else "dloads2") or []
        found = match_water_blocks(blocks, derived["blocks"])
        for i, _j, measures in found["pairs"]:
            yield (f"Water loads is set to auto, so the engine derives the standing "
                   f"water from {derived['source']} itself -- but {prefix} "
                   f"#{i + 1} is that same load, reproducing it to within "
                   f"{100 * measures['worst']:.2g}%. It will be counted twice. "
                   f"Delete the block {_at_dloads(stage)}, or set Water loads to "
                   f"manual if this file is meant to carry its water loads "
                   f"explicitly (the main sheet's Water loads row).")


@rule("water.pool_cut_short", WARNING, ("lem", "rapid"),
      "In auto mode, water that stops where its boundary ends, with lower ground "
      "beyond, is reported.")
def _pool_cut_short(ctx):
    if ctx.water_loads_mode != "auto":
        return None
    for stage in (1, 2):
        for note in _derived(ctx, stage)["cut"]:
            yield (f"Water loads is set to auto, and {note}. The inputs do not say "
                   f"whether the water goes on past that point: a sheetpile or a wall "
                   f"is not part of the ground line, and an impervious blanket under "
                   f"the pool carries no head boundary. If it does, set Water loads "
                   f"to manual and type the load in (the main sheet's Water loads "
                   f"row; Distributed loads, dloads sheet).")


@rule("water.auto_derivation_empty", WARNING, ("lem", "rapid"),
      "In auto mode, water standing above the ground must actually derive a load.")
def _auto_derivation_empty(ctx):
    if ctx.water_loads_mode != "auto":
        return None
    pz, gs = ctx.piezo, ctx.ground
    if len(pz) < 2 or len(gs) < 2:
        return None
    depth = 0.0
    for x in sorted({p[0] for p in pz} | {p[0] for p in gs}):
        yp, yg = _y_at(pz, x), _y_at(gs, x)
        if yp is not None and yg is not None:
            depth = max(depth, yp - yg)
    from .water import POOL_MIN_DEPTH_FRAC
    # The same fence the derivation uses, deliberately: a hairline the derivation
    # discards as coordinate round-off must not be reported here as a reservoir
    # gone missing. One number, both consumers.
    height = ctx.slope_height or 0.0
    if depth < max(1e-9, POOL_MIN_DEPTH_FRAC * height):
        return None            # no standing water to lose
    derived = _derived(ctx, 1)
    if derived["blocks"]:
        return None
    why = derived["reason"] or "the derivation produced nothing"
    return (f"Water loads is set to auto and Piezometric Line 1 stands up to "
            f"{depth:.3g} above the ground surface, but the engine derived no water "
            f"load at all: {why}. The reservoir's weight is missing from the "
            f"analysis (the main sheet's Water loads row).")


@rule("water.seep_pressure_on_free_surface", WARNING, ("lem", "fem"),
      "A staged seepage field must not carry pore pressure on a free ground surface.")
def _seep_pressure_on_free_surface(ctx):
    """Pore pressure on the ground surface, away from every specified head.

    A free surface drains at atmospheric pressure: a seepage face has u = 0 and a
    dry surface u <= 0, so the only ground-surface nodes that may carry pressure are
    the submerged ones on a specified-head line. A field that puts pressure anywhere
    else on the surface asks the stress analysis to hold effective TENSION equal to
    that pressure at a traction-free boundary -- a Mohr-Coulomb apex can carry a
    little of it, a tensile cutoff none, and a strength-reduction run with a cutoff
    then fails at every strength because no equilibrium exists there. Measured on
    the Johnson Reservoir dam before the exit-face fix in seep.py: 41 to 110 psf on
    the last 10 ft of the downstream face, and the SSRM fell from 1.23 to 0.70 with
    ``t_cut = 0``.

    Read on the staged field only (``seep_u`` on the mesh the run uses), so a model
    with no seepage, or one whose field has not been staged yet, says nothing. The
    threshold is a thousandth of the water column over the model height, so a
    round-off pressure on a seepage-face node is not reported.
    """
    if not ctx.uses_seep_u:
        return None
    sd = ctx.sd
    mesh = ctx.mesh
    u = sd.get("seep_u")
    if mesh is None or u is None:
        return None
    import numpy as np
    from .seep import _min_distance_to_polyline
    try:
        nodes = np.asarray(mesh["nodes"], dtype=float)
        u = np.asarray(u, dtype=float)
    except (KeyError, TypeError, ValueError):
        return None
    if nodes.ndim != 2 or nodes.shape[0] != u.shape[0] or nodes.shape[0] == 0:
        return None
    gs = ctx.ground
    if len(gs) < 2:
        return None
    gw = _num(sd.get("gamma_water"))
    ys = nodes[:, 1]
    height = float(np.max(ys) - np.min(ys))
    width = float(np.max(nodes[:, 0]) - np.min(nodes[:, 0]))
    if not gw or gw <= 0.0 or height <= 0.0 or width <= 0.0:
        return None
    tol = 1e-6 * max(width, height)
    on_ground = _min_distance_to_polyline(nodes, np.asarray(gs, dtype=float)) <= tol
    if not np.any(on_ground):
        return None
    # The submerged reach: every node on a specified-head polyline of the staged
    # set is allowed its pressure (a head below the node reads u <= 0 anyway).
    bc = sd.get("seepage_bc") or {}
    allowed = np.zeros(len(nodes), dtype=bool)
    for h in bc.get("specified_heads", []) or []:
        pts = _coords(h.get("coords"))
        if pts:   # one point (a head held at a single node) allows that node
            allowed |= _min_distance_to_polyline(nodes, np.asarray(pts, dtype=float)) <= tol
    floor = 1e-3 * gw * height
    bad = on_ground & ~allowed & (u > floor)
    if not np.any(bad):
        return None
    k = int(np.argmax(np.where(bad, u, -np.inf)))
    n_bad = int(np.count_nonzero(bad))
    return (f"The seepage field carries pore pressure on {n_bad} ground-surface "
            f"node{'s' if n_bad != 1 else ''} away from any specified head -- up to "
            f"{u[k]:.3g} (a piezometric level {u[k] / gw:.3g} above the surface) at "
            f"x = {nodes[k, 0]:.6g}, y = {nodes[k, 1]:.6g}. A free surface drains at "
            f"atmospheric pressure, and a stress analysis has to hold this pressure as "
            f"effective tension at a traction-free boundary: with a tensile cutoff no "
            f"equilibrium exists there and a strength reduction fails at every "
            f"strength. Check the seepage exit face over that reach.")


@rule("water.sources_disagree", WARNING, ("lem", "rapid"),
      "Seepage head boundaries and a piezometric line must describe the same pool.")
def _water_sources_disagree(ctx):
    """Both sheets say where the water stands, and they do not agree.

    The seepage boundary conditions win where a seepage analysis is defined, so a
    disagreement is not ambiguous -- it is a stale line, and the run will use the
    one the user is less likely to be looking at.
    """
    from .water import seep_bc_water_line
    pz = ctx.piezo
    if len(pz) < 2 or len(ctx.ground) < 2:
        return None
    bc = ctx.sd.get("seepage_bc") or {}
    if not bc.get("specified_heads"):
        return None
    if _monotonic_x(ctx.ground) == "mixed" or _monotonic_x(pz) == "mixed":
        return None
    try:
        line = seep_bc_water_line(ctx.sd.get("ground_surface"), bc, ctx.sd, 0.0)
    except Exception:
        return None
    if len(line) < 2:
        return None
    worst, where = 0.0, None
    for x, y in line:
        yp = _y_at(pz, x)
        yg = _y_at(ctx.ground, x)
        if yp is None or yg is None:
            continue
        if y <= yg + 1e-9 and yp <= yg + 1e-9:
            continue          # dry ground under both readings: nothing to compare
        if abs(y - yp) > worst:
            worst, where = abs(y - yp), x
    height = ctx.slope_height or 1.0
    if where is None or worst <= max(1e-6, 0.01 * height):
        return None
    return (f"The seepage head boundaries and Piezometric Line 1 describe "
            f"different pools: they differ by {worst:.3g} near x = {where:.6g}. "
            f"They should say the same thing, so one of them is stale. The boundary "
            f"conditions are what the run uses wherever a seepage analysis is "
            f"defined, including for the automatic water load (Seep BC, seep bc "
            f"sheet; Piezometric lines, piezo sheet).")


# ---------------------------------------------------------------------------
# Family: material vocabulary and strength
# ---------------------------------------------------------------------------

@rule("mat.u_vocabulary", ERROR, ("*",),
      "The pore-pressure option u must be one of none / piezo / seep / ru.")
def _mat_u_vocabulary(ctx):
    ok = ("none", "piezo", "seep", "ru")
    for i, m in enumerate(ctx.materials):
        u = m.get("u")
        if u is None or (isinstance(u, str) and not u.strip()):
            continue
        if str(u).strip().lower() not in ok:
            yield (f"{ctx.mat_label(i)} sets u = {u!r}, which is not a "
                   f"pore-pressure option. Expected one of: none, piezo, seep, ru. "
                   f"An unrecognized value used to fall through to zero pore "
                   f"pressure, silently inflating the factor of safety {_AT_MAT}.")


@rule("mat.unsat_vocabulary", ERROR, ("seep",),
      "The unsaturated model unsat must be one of lf / vg / gard.")
def _mat_unsat_vocabulary(ctx):
    # Seepage only: the stability engines never read unsat. The loader keeps a
    # word outside the three as entered (a blank is lf), so this is where it is
    # caught -- the seepage engine would run it as the linear front.
    from .fileio import UNSAT_MODELS
    for i, m in ctx.seepage_materials():
        v = m.get("unsat")
        if v is None or (isinstance(v, str) and not v.strip()):
            continue
        if str(v).strip().lower() not in UNSAT_MODELS:
            yield (f"{ctx.mat_label(i)} sets unsat = {v!r}, which is not an "
                   f"unsaturated conductivity model. Expected one of: lf (linear "
                   f"front), vg (van Genuchten), gard (Gardner), or blank for lf. "
                   f"The seepage engine would run it as the linear front, which "
                   f"may not be the model you asked for {_AT_MAT}.")


@rule("mat.option_vocabulary", ERROR, ("lem", "fem"),
      "The strength model option must be one of mc / cp / ratio / pow / hb / elastic.")
def _mat_option_vocabulary(ctx):
    from .fileio import STRENGTH_OPTIONS
    for i, m in ctx.strength_materials():
        o = m.get("option")
        if o is None or (isinstance(o, str) and not o.strip()):
            continue
        if str(o).strip().lower() not in STRENGTH_OPTIONS:
            yield (f"{ctx.mat_label(i)} sets option = {o!r}, which is not a "
                   f"strength model. Expected one of: {', '.join(STRENGTH_OPTIONS)} "
                   f"{_AT_MAT}.")


@rule("mat.option_missing", ERROR, ("lem", "fem"),
      "A material a failure surface can cross, or a mesh element takes, needs a "
      "strength model.")
def _mat_option_missing(ctx):
    # Both engines refuse a blank option on a row they read for strength: the LEM
    # on a material a failure surface can cross, the FEM on one a mesh element
    # takes (it once ran a blank option as mc, reading c and phi off a row whose
    # strength columns the sheet leaves live). A row nothing reaches -- a
    # seepage-only material -- may stay blank.
    from .fileio import strength_options_text
    fem = "lem" not in ctx.analyses
    rows = ctx.seepage_materials() if fem else ctx.strength_materials()
    for i, m in rows:
        o = m.get("option")
        if o is None or (isinstance(o, str) and not str(o).strip()):
            where = ("and the finite element mesh gives elements this material, "
                     "so the engine has no strength law for them" if fem else
                     "and the material is inside the geometry, so a failure "
                     "surface can pass through it")
            yield (f"{ctx.mat_label(i)} has no strength model: option is blank, "
                   f"{where}. Choose a strength model "
                   f"({strength_options_text()}) {_AT_MAT}.")


#: Every field a material row carries when it comes off the mat sheet. A key
#: outside this set on an in-memory material (an assistant snippet, a script) is
#: one nothing reads -- the value it holds silently does not exist to the run.
MATERIAL_FIELDS = frozenset((
    "name", "gamma", "gamma_sat", "option", "c", "phi", "cp", "r_elev", "d",
    "psi", "t_cut", "phi_b", "s_cap", "Ss", "Sy", "pow_a", "pow_b", "pow_c",
    "pow_d", "hb_sci", "hb_gsi", "hb_mi", "hb_d", "u", "ru", "sigma_gamma",
    "sigma_c", "sigma_phi", "sigma_cp", "sigma_d", "sigma_psi", "k1", "k2",
    "alpha", "kr0", "h0", "unsat", "vg_a", "vg_n", "vg_l", "E", "nu",
))


def _nearest_material_field(key):
    """The real field a stray key most likely meant. An abbreviation is the
    common case (gsat for gamma_sat, sigc for sigma_c), so a field that contains
    the key's letters in order wins, shortest first; failing that, the closest
    spelling by edit similarity."""
    import difflib
    k = key.lower()

    def _subseq(short, long):
        it = iter(long.lower())
        return all(ch in it for ch in short)

    ordered = sorted((f for f in MATERIAL_FIELDS if len(f) > len(k) and _subseq(k, f)),
                     key=len)
    if ordered:
        return ordered[0]
    near = difflib.get_close_matches(key, MATERIAL_FIELDS, n=1, cutoff=0.6)
    return near[0] if near else None


@rule("mat.gamma_sat_without_water", INFO, ("lem", "fem"),
      "A saturated unit weight is set but the model has no water table, so it "
      "never applies.", fields=("gamma_sat",))
def _mat_gamma_sat_without_water(ctx):
    sd = ctx.sd
    def _present(v):
        if v is None:
            return False
        try:
            return len(v) > 0
        except TypeError:
            return True
    has_water = any(_present(sd.get(k)) for k in
                    ("piezo_line", "piezo_line2", "seep_u", "seep_u2")) or \
        any(str(m.get("u") or "").strip().lower() in ("seep", "piezo")
            for _, m in ctx.pore_pressure_materials() if isinstance(m, dict))
    if has_water:
        return None
    rows = [ctx.mat_label(i) for i, m in enumerate(ctx.materials)
            if isinstance(m, dict) and _num(m.get("gamma_sat")) is not None]
    if not rows:
        return None
    yield (f"{', '.join(rows)} carr{'ies' if len(rows) == 1 else 'y'} a saturated "
           f"unit weight, but the model has no water table (no piezometric line "
           f"and no seepage solution), so gamma_sat never applies and gamma is "
           f"used throughout. Add the water, or leave gamma_sat blank {_AT_MAT}.")


@rule("mat.unknown_field", WARNING, ("lem", "fem", "seep"),
      "A material carries a field the model does not read; the value it holds "
      "is silently ignored.")
def _mat_unknown_field(ctx):
    # Measured case: an assistant asked for saturated unit weights wrote
    # m['gsat'] = 135 -- valid Python, no error anywhere, and the saved workbook
    # carried gamma_sat = None, so two answers came back 7% high with nothing in
    # the session noticing. The right name is one edit away; say it.
    import difflib
    for i, m in enumerate(ctx.materials):
        if not isinstance(m, dict):
            continue
        for key in m:
            if not isinstance(key, str) or key.startswith("_") or key in MATERIAL_FIELDS:
                continue
            near = _nearest_material_field(key)
            hint = f" Did you mean '{near}'?" if near else ""
            yield (f"{ctx.mat_label(i)} carries a field named '{key}'.{hint} No "
                   f"analysis reads it, so whatever it holds ({m[key]!r}) is not "
                   f"part of the model. The material fields are those of the mat "
                   f"sheet: {', '.join(sorted(MATERIAL_FIELDS))}.")


@rule("mat.gamma_nonpositive", ERROR, ("lem", "fem"),
      "A material a stability run weighs needs a positive unit weight.",
      fields=("gamma", "gamma_sat"))
def _mat_gamma_nonpositive(ctx):
    # This is the ONLY place a missing unit weight is caught: the loader reads the
    # workbook whatever the mat sheet says, so that a model still being built opens.
    # Every stability analysis reaches here -- lem, rapid (inherits lem), fem, ssrm
    # (inherits fem), and a sweep or reliability run on either base. A seepage-only
    # run never weighs anything, so the rule is silent there.
    #
    # WHICH rows: the finite element engine demands gamma of every material table
    # row and refuses the run on the first bad one (fem.py:1304-1317), so a finite
    # element run is checked row by row, elastic rows included. A limit equilibrium
    # run only weighs what a failure surface can cross, which is the rows carrying a
    # strength model.
    fem = "fem" in ctx.analyses
    for i, m in (ctx.fem_materials() if fem else enumerate(ctx.materials)):
        opt = str(m.get("option") or "").strip().lower()
        if not fem and opt not in ("mc", "cp", "ratio", "pow", "hb"):
            continue
        if _pos(m.get("gamma")):
            continue
        why = (f"the finite element engine weighs every material it meshes"
               if fem else
               f"the row carries a strength model (option = {opt}), so it is a "
               f"slope-stability material")
        yield (f"{ctx.mat_label(i)} has no unit weight: g is "
               f"{_fmt(m.get('gamma'))}. Enter one -- {why}, and a gamma of zero "
               f"produces zero weights and a meaningless factor of safety "
               f"{_AT_MAT}.")


@rule("mat.no_shear_strength", WARNING, ("lem",),
      "option = mc with c = 0 and phi = 0 is a material with no shear strength.",
      fields=("c", "phi"))
def _mat_no_shear_strength(ctx):
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "mc":
            continue
        c, phi = _num(m.get("c")) or 0.0, _num(m.get("phi")) or 0.0
        if c == 0.0 and phi == 0.0:
            yield (f"{ctx.mat_label(i)} has no shear strength at all: option = mc "
                   f"with c = 0 and φ = 0. If it is cohesionless, enter its friction "
                   f"angle -- nothing can tell 'cohesionless' from 'no data' "
                   f"{_AT_MAT}.")


#: Where a material's pore pressure comes from, by its u option, for the message.
_U_SOURCE = {"piezo": "the piezometric line", "seep": "the seepage solution",
             "ru": "a pore pressure ratio"}


@rule("mat.u_on_phi_zero", WARNING, ("lem",),
      "A phi = 0 (undrained, total stress) material should take u = none: pore "
      "pressure has no effect on its strength.",
      fields=("c", "phi"))
def _mat_u_on_phi_zero(ctx):
    # Measured case (Norm, 2026-11-04): asked to build a slope of phi = 0 clay under
    # 10 ft of water, the assistant set u = piezo on the clay so the piezometric line
    # would carry the submergence. The factor of safety came out right, since c alone
    # resists on every base, but the solution drew pore pressure on every slice. The
    # line does its job with u = none: the water table, the saturated unit weights
    # and the automatic water loads are read from it whatever any material's u says
    # (water.water_line_for_stage; the gamma_sat split in slice.py).
    #
    # Silent where pore pressure can still reach the strength: suction strength
    # (phi_b) reads negative pore pressure, and a rapid drawdown material's R
    # envelope (d, psi) is entered at the effective consolidation stress.
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "mc":
            continue
        u = str(m.get("u") or "").strip().lower()
        if u not in _U_SOURCE:
            continue
        c, phi = _num(m.get("c")) or 0.0, _num(m.get("phi")) or 0.0
        if phi != 0.0 or c <= 0.0:
            continue
        if any((_num(m.get(k)) or 0.0) > 0.0 for k in ("phi_b", "d", "psi")):
            continue
        yield (f"{ctx.mat_label(i)} has φ = 0, an undrained (total stress) "
               f"strength, but takes pore pressure from {_U_SOURCE[u]} (u = {u}). "
               f"Pore pressure has no effect on a φ = 0 strength, so the factor of "
               f"safety is the same either way, but the solution would show pore "
               f"pressures on the slice bases that play no part in the answer. Set "
               f"u = none for this material. The water stays in the model: the "
               f"water table, saturated unit weights, and automatic water loads do "
               f"not depend on u {_AT_MAT}.")


@rule("mat.cp_zero_strength", ERROR, ("lem",),
      "option = cp with both c and c/p zero gives zero undrained strength.",
      fields=("c", "cp"))
def _mat_cp_zero(ctx):
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "cp":
            continue
        c, cp = _num(m.get("c")) or 0.0, _num(m.get("cp")) or 0.0
        if c == 0.0 and cp == 0.0:
            yield (f"{ctx.mat_label(i)} carries no strength: option = cp but both "
                   f"c and c/p are zero, so the undrained strength Su is zero "
                   f"everywhere in this material {_AT_MAT}.")


@rule("mat.ratio_zero_strength", ERROR, ("lem", "fem"),
      "option = ratio with both c and c/p zero gives zero undrained strength.",
      fields=("c", "cp"))
def _mat_ratio_zero(ctx):
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "ratio":
            continue
        c, r = _num(m.get("c")) or 0.0, _num(m.get("cp")) or 0.0
        if c == 0.0 and r == 0.0:
            yield (f"{ctx.mat_label(i)} carries no strength: option = ratio but both "
                   f"c and c/p are zero, so the undrained strength is zero everywhere "
                   f"in this material. Under option = ratio, c/p is the strength ratio "
                   f"s_u/sigma'_v and c the minimum strength {_AT_MAT}.")


@rule("mat.ratio_above_one", WARNING, ("lem", "fem"),
      "A strength ratio above 1 is far outside the range soils show.",
      fields=("cp",))
def _mat_ratio_above_one(ctx):
    # Measured ratios run from about 0.05 (liquefied sands; Olson and Stark 2002) to
    # about 0.3 (normally consolidated clays). Above 1 the likeliest cause is a c/p
    # entered for option = cp, a strength GAIN per unit depth in stress units, left in
    # place when the option was switched to ratio.
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "ratio":
            continue
        r = _num(m.get("cp"))
        if r is not None and r > 1.0:
            yield (f"{ctx.mat_label(i)} has option = ratio with c/p = {r:g}. Under "
                   f"option = ratio, c/p is the strength ratio s_u/sigma'_v, which runs "
                   f"from about 0.05 to 0.3 in soils. A value above 1 is usually a c/p "
                   f"entered for option = cp (a strength gain per unit depth) and left "
                   f"in place after the option changed {_AT_MAT}.")


@rule("mat.ru_zero", ERROR, ("lem",),
      "u = ru with a blank or zero ratio generates no pore pressure.",
      fields=("ru",))
def _mat_ru_zero(ctx):
    for i, m in ctx.pore_pressure_materials():
        if str(m.get("u") or "").strip().lower() != "ru":
            continue
        if not _pos(m.get("ru")):
            yield (f"{ctx.mat_label(i)} selects u = ru, but the pore pressure "
                   f"ratio ru is {_fmt(m.get('ru'))}. No pore pressure would be "
                   f"generated, which is identical to a dry model and "
                   f"non-conservative. Enter a positive pore pressure ratio, or set "
                   f"u = none {_AT_MAT}.")


@rule("mat.hb_method_convergence", WARNING, ("lem",),
      "Corps of Engineers and Lowe & Karafiath may not converge on a Hoek-Brown "
      "material.")
def _mat_hb_method_convergence(ctx):
    m = ctx.method
    if m not in FIXED_INCLINATION_METHODS:
        return None
    for i, mat in ctx.strength_materials():
        if str(mat.get("option") or "").strip().lower() != "hb":
            continue
        yield (f"{ctx.mat_label(i)} uses the Hoek-Brown strength model "
               f"(option = hb), and this run selects {_METHOD_NAMES[m]}. That "
               f"method fixes the interslice force inclination from the geometry "
               f"instead of solving for it, and stops converging above about 55 "
               f"degrees of friction -- which the instantaneous tangent of a "
               f"Hoek-Brown envelope reaches at the low normal stresses on a "
               f"shallow slice near the crest. Run Spencer's Method or the "
               f"Morgenstern-Price Method, which solve for the inclination "
               f"(Materials table, mat sheet; Run LEM, main "
               f"{_main_cell(ctx, 'lem_method')}).")


# ---------------------------------------------------------------------------
# Family: main-sheet scalars
# ---------------------------------------------------------------------------

@rule("main.seismic_missing", ERROR, ("lem",),
      "Horizontal seismic coefficient k_h (main!D13) must be a number.",
      fields=("k_seismic",))
def _seismic_missing(ctx):
    if _finite(ctx.sd.get("k_seismic")):
        return None
    return (f"Horizontal seismic coefficient k_h is blank or not a number -- enter 0 for a "
            f"static analysis. Left blank it reaches every slice as NaN, and the "
            f"Ordinary Method of Slices then reports success with a factor of safety "
            f"of NaN {_at_global('D13')}.")


@rule("main.seismic_magnitude", WARNING, ("lem", "fem"),
      "A horizontal seismic coefficient k_h outside the usual 0.05-0.3 range is probably a "
      "percent/fraction slip.",
      fields=("k_seismic",))
def _seismic_magnitude(ctx):
    k = _num(ctx.sd.get("k_seismic"))
    if k is None or k == 0.0:
        return None
    a = abs(k)
    if a > 1.0:
        return (f"Horizontal seismic coefficient k_h = {k:g}. k_h is a fraction of gravity, "
                f"typically 0.05-0.3 -- enter 0.15 for 15%g. At this magnitude some "
                f"methods return a negative factor of safety through the success "
                f"path and others fail without naming k_h {_at_global('D13')}.")
    if a > 0.5:
        return (INFO, f"Horizontal seismic coefficient k_h = {k:g}, which is high for a "
                      f"pseudo-static analysis (typically 0.05-0.3) "
                      f"{_at_global('D13')}.")
    return None


@rule("main.seismic_vertical_invalid", ERROR, ("lem", "fem"),
      "The vertical seismic coefficient k_v must be a number above -1.")
def _seismic_vertical_invalid(ctx):
    raw = ctx.sd.get("k_vertical")
    if raw is None:
        return None                # a file older than v28 has none: 0
    if not _finite(raw):
        return (f"Vertical seismic coefficient k_v is not a number. Enter 0 for "
                f"none {_at_global(_main_cell(ctx, 'k_vertical'))}.")
    kv = float(raw)
    if kv > -1.0:
        return None
    return (f"Vertical seismic coefficient k_v = {kv:g}. k_v is signed, positive "
            f"downward, and scales the soil's weight by 1 + k_v: at {kv:g} the "
            f"weight is {1.0 + kv:g} times itself, so the soil is lifted off the "
            f"ground. Enter a fraction of gravity, typically half of k_h or less "
            f"{_at_global(_main_cell(ctx, 'k_vertical'))}.")


@rule("main.seismic_vertical_magnitude", WARNING, ("lem", "fem"),
      "A vertical seismic coefficient k_v above 0.5 in magnitude is probably a "
      "percent/fraction slip.")
def _seismic_vertical_magnitude(ctx):
    kv = _num(ctx.sd.get("k_vertical"))
    if kv is None or abs(kv) <= 0.5 or kv <= -1.0:
        return None
    return (f"Vertical seismic coefficient k_v = {kv:g}. k_v is a fraction of "
            f"gravity, usually a half or a third of k_h (Eurocode 8) -- enter 0.05 "
            f"for 5%g {_at_global(_main_cell(ctx, 'k_vertical'))}.")


@rule("main.crack_water_deeper_than_crack", ERROR, ("lem",),
      "Water in crack (main!D12) cannot exceed Tension crack depth (main!D11).",
      fields=("tcrack_depth", "tcrack_water"))
def _crack_water(ctx):
    w = _num(ctx.sd.get("tcrack_water")) or 0.0
    d = _num(ctx.sd.get("tcrack_depth")) or 0.0
    if w <= 0:
        return None
    if d <= 0:
        return (f"Water in crack = {w:g}, but Tension crack depth is "
                f"{_fmt(ctx.sd.get('tcrack_depth'))}. There is no crack for the "
                f"water to stand in, so its thrust would not be applied "
                f"{_at_global('D11-D12')}.")
    if w > d + 1e-12:
        return (f"Water in crack = {w:g} exceeds Tension crack depth = {d:g}. The "
                f"water cannot be deeper than the crack that holds it "
                f"{_at_global('D11-D12')}.")
    return None


@rule("main.lem_method_unknown", ERROR, ("lem",),
      "The named LEM method must be one the package implements.")
def _lem_method_unknown(ctx):
    m = ctx.method
    if not m or m == "all":
        return None
    if m in LEM_METHOD_OPTIONS:
        return None
    return (f"LEM method is {m!r}, which is not a method this package implements. "
            f"Choose one of: {', '.join(LEM_METHOD_OPTIONS)}, or 'all' "
            f"(Run LEM; main {_main_cell(ctx, 'lem_method')}).")


# ---------------------------------------------------------------------------
# Family: surface family and method compatibility
# ---------------------------------------------------------------------------

@rule("surface.none_defined", ERROR, ("lem",), capability="analysis",
      summary="A limit-equilibrium run needs a circular or non-circular surface.",
      # Two repairs, because an empty surface sheet has two right answers and the
      # model picks between them: circles where the slope's own geometry controls
      # the mechanism, a surface tracked along the weak zone where a seam does --
      # a shape no circle can take. The second stands down unless the generator
      # picks a zone on its own; see remedies._propose_noncirc.
      remedy=("generate_starting_circles", "generate_noncircular_surface"))
def _surface_none(ctx):
    if ctx.has_circles or ctx.has_non_circ:
        return None
    if ctx.surface_supplied:
        # The run brought its own surface (see _Ctx.surface_supplied). An empty
        # sheet is then not an absence -- it is simply not where this surface came
        # from -- and refusing here would block the caller that needs the sheet
        # least.
        return None
    return ("This model has no failure surface. Enter a circle on the circles "
            "sheet or a surface on the non-circ sheet.")


@rule("surface.method_requires_circle", ERROR, ("lem",), capability="lem_method",
      summary="OMS and Bishop take moments about a circle center (circular family only).")
def _method_requires_circle(ctx):
    m = ctx.method
    if m not in CIRCULAR_ONLY_METHODS:
        return None
    family = ctx.effective_surface_family
    if family != "noncircular":
        return None
    return _circular_only_message(m, search=ctx.is_search)


@rule("surface.family_ambiguous", WARNING, ("lem",),
      "A deck carrying both surface families needs the run to say which one.")
def _family_ambiguous(ctx):
    if not (ctx.has_circles and ctx.has_non_circ):
        return None
    if ctx.surface_family is not None:
        return None
    return ("This model defines both a circular and a non-circular surface, and "
            "the run did not state which to analyse. The circular surface will be "
            "used; the non-circular surface will be ignored -- set Surface family "
            "to say which (Circles, circles sheet; Non-circular surface, non-circ "
            "sheet; the main sheet's Surface family row).")


# ---------------------------------------------------------------------------
# Family: the model domain, and the surfaces that have to fit inside it
#
# The domain is the one piece of geometry no analysis can do without, and it is
# DERIVED -- nobody types it -- so a defect in it is invisible on the sheet the
# user is looking at. xslope_reliability.xlsx shipped for weeks with a domain ring
# that retraced its own first edge, because Max Depth had been left at the
# elevation of the toe: the base of the domain ran back along the ground surface,
# leaving zero depth left of the toe. Nothing said so until generate_slices failed
# on a shapely error naming no field.
# ---------------------------------------------------------------------------

@rule("domain.degenerate_ring", ERROR, ("*",), capability="analysis",
      summary="The model domain must be a simple polygon: no retraced edges, "
              "no zero-area lobes.")
def _domain_degenerate(ctx):
    # The test is on the DOMAIN, not on the zones one at a time. A single zone
    # touching itself at a point is ordinary and correct -- a layer that wedges out
    # is drawn as a zone pinched to zero thickness where two profile lines meet,
    # which shapely calls a ring self-intersection on that zone and which dozens of
    # locked-green corpus files carry. What none of them carries is a defect that
    # SURVIVES the union: unary_union of sound zones is always a sound polygon, so
    # a domain that is not is the one condition that leaves the model unusable.
    defect = _ring_defect(ctx.domain) if ctx.domain is not None else None
    if defect is None:
        return None
    kind, pt = defect
    if kind == "zero_area":
        what = "encloses no area at all: its boundary has no inside"
    else:
        where = f" at ({_fmt(pt[0])}, {_fmt(pt[1])})" if pt else ""
        what = f"crosses or retraces itself{where}"
    if ctx.sd.get("profile_lines"):
        fix = ("This is what ground running AT the Max depth elevation produces -- "
               "the base of the model runs back along the ground surface itself, "
               "leaving no depth beneath it. Two cures, and which is right depends "
               "on the problem: where soil genuinely continues below, lower Max "
               "depth below the section (Profile lines; profile sheet B2); where "
               "the base is a stated rigid foundation at the toe elevation, keep "
               "Max depth there and END the ground surface at the toe instead -- "
               "soil of zero thickness beyond the toe is not modeled, and lowering "
               "the base would invent depth the problem does not describe.")
    else:
        fix = ("Redraw the zones' base so it stays below the ground it supports, and "
               "so no zone boundary retraces another (Polygons; polygon sheet).")
    return (f"The model domain -- the union of the material zones -- {what}, so it "
            f"is not a simple polygon. Nothing downstream can use it: slice "
            f"generation, meshing and the search all fail on it with a geometry "
            f"error naming no field. {fix}")


@rule("surface.circle_below_domain_floor", WARNING, ("lem",),
      summary="A circle whose Depth is below the domain floor must still cut a "
              "surface inside it; where that circle IS the run's surface, it is "
              "an error.")
def _circle_below_domain_floor(ctx):
    # `Depth` is the elevation of the circle's LOWEST POINT -- its nadir at x = Xo
    # -- and a nadir below the domain floor is NOT by itself an error: a skimming
    # circle has a very large radius whose arc runs nearly parallel to the face, so
    # its nadir can sit far below the model while the surface it cuts stays
    # entirely inside (search.py, since the depth clamp was removed). What decides
    # the matter is whether the circle slices, so that is what is asked -- plain,
    # and truncated at the floor as a composite surface. Only a circle that can do
    # neither is reported, and that one used to be silently clamped up to the floor
    # and solved as a different circle.
    #
    # SEVERITY is decided per finding, because what the same defect COSTS depends
    # on which run consumes the circle, and the two answers are far apart. The
    # question was settled by measurement rather than by reading:
    #
    #   A SEARCH survives it. The circles sheet is a set of SEEDS, and the
    #   refinement moves the center and the tangent depth away from them -- so a
    #   deck whose every circle is 200 below the floor still converges on the same
    #   critical surface as the sound deck (xslope_dam.xlsx, bishop: 1.8276 sound,
    #   1.8277 seeded 200 below). Refusing that run would refuse a run that works,
    #   so a search keeps the WARNING: the seed is lost, the answer is not.
    #
    #   A SINGLE-SURFACE run does not survive it. That path takes circles[0] and
    #   nothing else (search.run_lem_analysis), so a dead first circle is the whole
    #   analysis. Today it arrives as a slicing failure naming no field, several
    #   layers below the sheet the user would fix -- which is precisely what this
    #   gate exists to pre-empt, so that one is an ERROR.
    #
    # WHAT AN ERROR REACHES, precisely: the gates whose surface comes from the
    # SHEET -- the Run dialogs, and Studio's post-edit input checks. A caller that
    # hands generate_slices its own circle sets surface_supplied and is not asked
    # at all (first line below), so run_lem_analysis's single-surface branch still
    # reaches slicing on its own. Gating that path is a separate change; the
    # severity here does not claim to have made it.
    #
    # This is the edit-cascade made visible: Max depth is raised or the base
    # redrawn, the circle that was tangent to the old base now sits under the new
    # one, and nothing about that edit says so on its own.
    if ctx.surface_supplied:
        return None
    if ctx.effective_surface_family == "noncircular":
        return None
    floor = ctx.domain_floor
    if floor is None:
        return None
    deeper = ("lower Max depth (Profile lines; profile sheet B2)"
              if ctx.sd.get("profile_lines") else
              "lower the base of the zones (Polygons; polygon sheet)")
    out = []
    for i, c in enumerate(ctx.sd.get("circles") or []):
        depth = _num(c.get("Depth")) if isinstance(c, dict) else None
        if depth is None or depth >= floor:
            continue
        if ctx.circle_slices(c):
            continue
        # circles[0] IS the surface of a single-surface run; any other circle, and
        # every circle of a search, is one candidate among several. Which is also
        # why a single-surface run must not be told its "other circles" are fine:
        # it reads none of them, so the honest thing to say about circle 2 there is
        # that this run never looks at it and a search would.
        fatal = (i == 0 and not ctx.is_search)
        if fatal:
            cost = (" This run analyses that circle and no other, so it has no "
                    "failure surface to work on.")
        elif ctx.is_search:
            cost = " The search's other circles are unaffected; this one is lost."
        else:
            cost = (f" This run analyses {ctx.circle_label(0)} only and does not "
                    f"read this one, so it does not affect the answer -- but a "
                    f"search seeded from this sheet would lose it.")
        out.append((
            ERROR if fatal else WARNING,
            f"{ctx.circle_label(i)} has Depth = {_fmt(depth)}, below the bottom of "
            f"the model domain at y = {_fmt(floor)}, and the circle it defines cuts "
            f"no failure surface that stays inside the domain -- no slices can be "
            f"generated from it, either as a circle or truncated along the base, so "
            f"this circle contributes nothing to the run.{cost} Raise Depth to at or "
            f"above y = {_fmt(floor)} {_AT_CIRCLES}, or deepen the model so the "
            f"circle fits inside it -- {deeper}."))
    return out


@rule("surface.circle_daylights_above_center", WARNING, ("lem",),
      summary="A circle that meets the ground above its own center cannot be "
              "built as a failure surface; where that circle IS the run's "
              "surface, it is an error.")
def _circle_daylights_above_center(ctx):
    # The second way a circle drawn on the section can be dead, and the one that
    # looks least like a fault: the circle plainly cuts the slope, and the slicer
    # still reports that it does not reach the ground.
    #
    # A failure surface is built as the BOTTOM semicircle (slice.generate_failure_
    # surface), so the two daylight points have to bound an arc no longer than half
    # the circle -- both of them at or below the center. A crossing ABOVE the center
    # bounds a major arc, whose end slices would overhang: a base steeper than
    # vertical, which no limit-equilibrium formulation here can carry. So
    # circle_polyline_intersections discards that crossing rather than splicing a
    # vertical face down to the arc, which would invent a tension crack of arbitrary
    # depth and lower FS by the depth of the invention.
    #
    # The SEVERITY split is the sibling rule's, for the same reason and measured the
    # same way: a search refines off its seeds and reaches the critical surface
    # anyway, so a dead seed costs the seed and not the answer (WARNING); a
    # single-surface run analyses circles[0] and nothing else, so a dead first
    # circle is the whole analysis (ERROR).
    #
    # A tension crack is the one sanctioned escape (slice._recover_ends_via_tcrack:
    # the arc exits at the crack on the uphill side and on the true ground at the
    # toe), so a model that states one is not reported -- vp030a/b carry exactly
    # this geometry and solve.
    if ctx.surface_supplied:
        return None
    if ctx.effective_surface_family == "noncircular":
        return None
    if (_num(ctx.sd.get("tcrack_depth")) or 0.0) > 0:
        return None
    ground = ctx.sd.get("ground_surface")
    if ground is None:
        return None
    from .slice import crossings_above_center
    out = []
    for i, c in enumerate(ctx.sd.get("circles") or []):
        if not isinstance(c, dict):
            continue
        Xo, Yo, R = _num(c.get("Xo")), _num(c.get("Yo")), _num(c.get("R"))
        if None in (Xo, Yo, R):
            continue
        try:
            above = crossings_above_center(Xo, Yo, R, ground)
        except Exception:
            continue
        if not above:
            continue
        # Asked of the slicer itself, exactly as the sibling rule asks it: a circle
        # with a third crossing above the center and two sound ones below it still
        # slices, and a rule that fires on a model that runs is miscalibrated.
        if ctx.circle_slices(c):
            continue
        p = max(above, key=lambda q: q.y)
        fatal = (i == 0 and not ctx.is_search)
        if fatal:
            cost = (" This run analyses that circle and no other, so it has no "
                    "failure surface to work on.")
        elif ctx.is_search:
            cost = (" The search's other circles are unaffected; this one is lost, "
                    "and the answer comes from the grid around it rather than from "
                    "the circle drawn.")
        else:
            cost = (f" This run analyses {ctx.circle_label(0)} only and does not "
                    f"read this one, so it does not affect the answer -- but a "
                    f"search seeded from this sheet would lose it.")
        out.append((
            ERROR if fatal else WARNING,
            f"{ctx.circle_label(i)} (Xo = {_fmt(Xo)}, Yo = {_fmt(Yo)}, R = "
            f"{_fmt(R)}) meets the ground surface at ({_fmt(p.x)}, {_fmt(p.y)}), "
            f"above its own center at y = {_fmt(Yo)}. The arc would rise above its "
            f"center on that side -- an arc longer than a semicircle, whose end "
            f"slices would overhang -- which the slicer cannot build, so no slices "
            f"can be generated from this circle.{cost} Lower the center or enlarge "
            f"the radius so both crossings sit below it {_AT_CIRCLES}."))
    return out


#: The standing repair for a first circle that cannot be sliced, in one sentence.
#: Named once because three severities share it and they must not drift apart.
_CIRCLE_RULE = ("A workable circle enters near the crest, runs tangent near the "
                "base of the zone that governs, and daylights near the toe")


def _circle_has_no_size(c):
    """True when a circles-sheet row states no size: its R or Depth is undefined,
    because Option is blank or not Depth / Radius / Intercept, or because the cell
    the Option names is blank."""
    return isinstance(c, dict) and (_num(c.get("R")) is None
                                    or _num(c.get("Depth")) is None)


@rule("surface.circle_size_missing", ERROR, ("lem",),
      "A circle's Option names how its size is given, and that cell holds it.")
def _circle_size_missing(ctx):
    # The loader keeps such a circle (a file saved mid-edit must reopen) with its
    # radius and depth undefined; it once refused the whole file over a blank
    # Option. Every run that reads the circles sheet is refused over it: a
    # single-surface run analyses circles[0], and a search launches a grid from
    # every circle on the sheet, which a circle with no size cannot place.
    if ctx.surface_supplied or ctx.effective_surface_family != "circular":
        return None
    for i, c in enumerate(ctx.sd.get("circles") or []):
        if not _circle_has_no_size(c):
            continue
        opt = c.get("Option", "Depth")
        opt = "" if _num(opt) is None and not isinstance(opt, str) else str(opt).strip()
        if opt.lower() not in ("depth", "radius", "intercept"):
            why = ("its Option is blank" if not opt
                   else f"its Option is {opt!r}, which is not one of the three")
            yield (f"{ctx.circle_label(i)} states no size: {why}. Option says how "
                   f"the circle's size is given -- Depth (the elevation of its "
                   f"lowest point), Radius, or Intercept (a point Xi, Yi it passes "
                   f"through). Choose one and fill in the cell it names "
                   f"{_AT_CIRCLES}.")
        else:
            yield (f"{ctx.circle_label(i)} states no size: the cell its Option "
                   f"names (Depth, R, or Xi and Yi) is blank, so its radius is "
                   f"undefined. Fill it in {_AT_CIRCLES}.")


@rule("surface.circle_cannot_be_sliced", WARNING, ("*",),
      summary="The first circle must produce slices; where that circle IS the "
              "run's surface, one that cannot is an error.",
      remedy="generate_starting_circles")
def _circle_cannot_be_sliced(ctx):
    # The catch-all beneath the two rules above. Those name the two causes that can
    # be diagnosed by INSPECTION -- a tangent depth below the domain floor, and a
    # crossing above the circle's own center -- and each names the field to change.
    # Every OTHER way a circle can be dead reaches the user as a slicing failure
    # naming no field, several layers below the sheet they would fix: a section too
    # narrow for the arc to daylight twice, so it leaves through a vertical edge; an
    # arc that misses the ground entirely; a surface that wanders outside the domain
    # polygon. From the run's point of view those are one condition -- there is no
    # failure surface -- so they are reported as one, quoting the slicer's own
    # reason rather than paraphrasing it into something too general to act on.
    #
    # WHY circles[0] ONLY. That is the circle a single-surface run analyses, and the
    # one a shipped file is judged on. A search reads the whole sheet and refines
    # off the survivors, so a dead seed costs the seed and not the answer (measured
    # in the sibling rule above); reporting every dead circle in a large starting
    # set would bury the one that decides whether the run has a surface at all.
    #
    # THE SEVERITY LADDER, and what each step costs:
    #   single-surface LEM -- ERROR. run_lem_analysis takes circles[0] and nothing
    #     else, so a dead first circle is the whole analysis.
    #   seeded search -- WARNING. The grid moves off the seeds, so the run still
    #     reaches a critical surface; what is lost is the circle the user drew.
    #   no stability analysis selected -- INFO. A seepage, transient or
    #     finite-element run never reads the circles sheet, so nothing about this
    #     run is wrong. It is still worth saying: the file carries a circle no
    #     limit-equilibrium run could use, and the moment someone selects one it
    #     becomes the error above.
    if ctx.surface_supplied:
        return None
    if ctx.effective_surface_family == "noncircular":
        return None
    circles = ctx.sd.get("circles") or []
    if not circles or not isinstance(circles[0], dict):
        return None
    c = circles[0]
    if _circle_has_no_size(c):
        return None            # surface.circle_size_missing names the cell

    # Defer where a specific rule already explains THIS circle. Both of those fire
    # on circles[0] under the same conditions this rule would, and each names the
    # single field to change; saying the same thing twice, the second time in less
    # detail, is worse than saying it once.
    floor = ctx.domain_floor
    depth = _num(c.get("Depth"))
    if floor is not None and depth is not None and depth < floor:
        return None
    if (_num(ctx.sd.get("tcrack_depth")) or 0.0) <= 0:
        ground = ctx.sd.get("ground_surface")
        Xo, Yo, R = _num(c.get("Xo")), _num(c.get("Yo")), _num(c.get("R"))
        if ground is not None and None not in (Xo, Yo, R):
            from .slice import crossings_above_center
            try:
                if crossings_above_center(Xo, Yo, R, ground):
                    return None
            except Exception:
                pass

    reason = ctx.circle_slice_failure(c)
    if reason is None:
        return None

    Xo, Yo, R = _num(c.get("Xo")), _num(c.get("Yo")), _num(c.get("R"))
    where = ""
    if None not in (Xo, Yo, R):
        where = f" (Xo = {_fmt(Xo)}, Yo = {_fmt(Yo)}, R = {_fmt(R)})"

    if "lem" not in ctx.analyses:
        severity = INFO
        cost = (f" This run does not read the circles sheet, so its own answer is "
                f"unaffected -- but the file carries a starting circle that no "
                f"limit-equilibrium run could use.")
    elif ctx.is_search:
        severity = WARNING
        cost = (" The search's other circles are unaffected; this one is lost, and "
                "the answer comes from the grid around it rather than from the "
                "circle drawn.")
    else:
        severity = ERROR
        cost = (" This run analyses that circle and no other, so it has no failure "
                "surface to work on.")

    return [(severity,
             f"{ctx.circle_label(0)}{where} produces no failure surface. The "
             f"slicer's own reason: {reason}{cost} {_CIRCLE_RULE} -- replace the "
             f"circle with one placed that way {_AT_CIRCLES}, or generate a "
             f"starting set from the model's geometry.")]


# ---------------------------------------------------------------------------
# Family: polyline ordering (the remedy path depends on it)
# ---------------------------------------------------------------------------

@rule("order.piezo_reversed", WARNING, ("lem",),
      "A piezometric line entered right-to-left is sorted before use.",
      remedy="reverse_polyline",
      fields=("piezo",))
def _piezo_reversed(ctx):
    out = []
    for label, pts in (("Piezometric Line 1", ctx.piezo),
                       ("Piezometric Line 2", ctx.piezo2)):
        if len(pts) >= 2 and _monotonic_x(pts) == "descending":
            out.append(f"{label}: the points run right to left. The slicer sorts "
                       f"them before use, so the analysis is unaffected, but check "
                       f"the line is what you intended {_AT_PIEZO}.")
    return out


@rule("order.piezo_nonmonotonic", ERROR, ("lem",),
      "A piezometric line whose x values rise then fall is not a surface.",
      fields=("piezo",))
def _piezo_nonmonotonic(ctx):
    out = []
    for label, pts in (("Piezometric Line 1", ctx.piezo),
                       ("Piezometric Line 2", ctx.piezo2)):
        if len(pts) >= 2 and _monotonic_x(pts) == "mixed":
            out.append(f"{label}: the X values are not in order (they rise, then "
                       f"fall). Sorting them would produce a different line from the "
                       f"one drawn -- enter the points along the water surface in "
                       f"one direction {_AT_PIEZO}.")
    return out


@rule("order.dload_reversed", WARNING, ("lem", "fem"),
      "A distributed-load block entered right-to-left is repaired silently at load.",
      remedy="reverse_polyline")
def _dload_reversed(ctx):
    out = []
    for stage in (1, 2):
        for label, pts in ctx.dload_blocks(stage):
            if len(pts) >= 2 and _monotonic_x(pts) == "descending":
                out.append(f"{label}: the points run right to left. They are "
                           f"sorted before use, but check the block is what you "
                           f"intended {_at_dloads(stage)}.")
    return out


@rule("order.dload_nonmonotonic", ERROR, ("lem", "fem"),
      "A distributed-load block whose x values rise then fall cannot be interpolated.")
def _dload_nonmonotonic(ctx):
    out = []
    for stage in (1, 2):
        for label, pts in ctx.dload_blocks(stage):
            if len(pts) >= 2 and _monotonic_x(pts) == "mixed":
                out.append(f"{label}: the X values are not in order (they rise, "
                           f"then fall). Enter the points along the loaded surface "
                           f"in one direction {_at_dloads(stage)}.")
    return out


# ---------------------------------------------------------------------------
# Family: unit-system plausibility (migrated from units.units_check)
# ---------------------------------------------------------------------------

def _declared_system(ctx):
    from .units import normalize_unit_system
    return normalize_unit_system(ctx.sd.get("unit_system"))


@rule("units.gamma_water_off_band", WARNING, ("*",),
      "The unit weight of water is the one quantity physics pins to a system.")
def _units_gamma_water(ctx):
    from .units import GAMMA_W, _GAMMA_W_DIVERGENCE
    system = _declared_system(ctx)
    if system is None:
        return None
    gw = _num(ctx.sd.get("gamma_water"))
    if gw is None:
        return None
    canonical = GAMMA_W[system]
    if abs(gw - canonical) / canonical <= _GAMMA_W_DIVERGENCE:
        return None
    return (f"Units declares {system!r}, whose unit weight of water is "
            f"{canonical:g}, but Unit weight of water carries {gw:g} "
            f"({abs(gw - canonical) / canonical * 100:.1f}% off). If that is a "
            f"deliberate seawater or brine value this is fine; otherwise check the "
            f"unit system -- xslope never converts, so a mislabelled system means "
            f"every number is read in the wrong one (Global parameters; main D8 and "
            f"D10).")


@rule("units.material_gamma_off_band", WARNING, ("*",),
      "Soil unit weights sit in far-apart bands in the two systems.",
      fields=("gamma", "gamma_sat"))
def _units_material_gamma(ctx):
    from .units import infer_unit_system
    system = _declared_system(ctx)
    if system is None:
        return None
    inferred = infer_unit_system(ctx.materials)
    if inferred is None or inferred == system:
        return None
    return (f"Units declares {system!r}, but the material unit weights look "
            f"{inferred!r} (SI soils are about 15-25 kN/m3, Imperial soils about "
            f"90-160 pcf). xslope does not convert, so a mislabelled system means "
            f"the numbers are being read in the wrong one (Global parameters, main "
            f"D8; Materials table, mat sheet).")


@rule("units.signals_disagree", WARNING, ("*",),
      "On an undeclared model, the water and soil unit weights should agree.")
def _units_signals_disagree(ctx):
    from .units import infer_unit_system, infer_system_from_gamma_water
    if _declared_system(ctx) is not None:
        return None            # the two rules above cover a declared model
    from_water = infer_system_from_gamma_water(ctx.sd.get("gamma_water"))
    from_soil = infer_unit_system(ctx.materials)
    if from_water is None or from_soil is None or from_water == from_soil:
        return None
    return (f"Units is blank, so this model declares no unit system. The unit "
            f"weight of water ({_fmt(ctx.sd.get('gamma_water'))}) looks "
            f"{from_water!r} while the material unit weights look {from_soil!r}. Two "
            f"independent signals disagree, so one set of numbers is in the wrong "
            f"system -- xslope never converts (Global parameters, main D8; Materials "
            f"table, mat sheet).")


#: The time units the input template offers: its Time selector's validation list,
#: main!D54:D58. The unit is a label -- nothing converts by it -- so a word outside
#: the list is a warning, not an error.
TIME_UNITS = ("sec", "min", "hr", "day", "yr")


@rule("units.time_unit_unknown", WARNING, ("*",),
      "A declared time unit is one of the template's: sec, min, hr, day, yr.")
def _units_time_unit_unknown(ctx):
    unit = ctx.sd.get("time_unit")
    if unit is None or not str(unit).strip():
        return None            # undeclared: tseep.time_unit_missing's question
    word = str(unit).strip()
    if word.lower() in TIME_UNITS:
        return None
    return (f"Time is {word!r}, which is not one of the time units the template "
            f"accepts: {', '.join(TIME_UNITS)}. The unit is a label -- nothing is "
            f"converted by it -- so no number changes, but conductivities and "
            f"transient times would be read in a unit the model does not name "
            f"(Global parameters; main D9).")


# The Young's-modulus MAGNITUDE signal is deliberately absent from this family.
#
# ``units._E_BOUNDS`` cannot fire for the case it was written for: its SI and
# Imperial bands overlap on [20 000, 15 000 000], which is the whole plausible range
# of both, so the classic wrong-system E draws no warning under either declaration.
# The obvious repair -- make the bands disjoint -- does not survive contact with real
# models: a rock modulus of 5e6 kPa is legitimate SI and sits inside any Imperial
# band wide enough to hold a soft soil at 5e4 psf. The two systems' plausible moduli
# genuinely overlap, so no pair of disjoint bands exists that does not flag correct
# models. The signal is therefore dropped rather than repaired, and the unit-system
# question is carried by the two signals that DO separate: the unit weight of water
# (near-decisive) and the soil unit weights (strong).
#
# What survives is the other half of the defect: ``units_check`` skips ``E <= 0``
# entirely, so a blank modulus passes silently. That is a real fault, but it is a
# finite-element input fault rather than a unit-system one, and it gets its own rule.


@rule("mat.E_unusable", ERROR, ("fem",),
      "A blank or non-positive Young's modulus reaches the solver as a singular matrix.")
def _mat_E_unusable(ctx):
    # Every row, not just the referenced ones: build_fem_data demands E of the whole
    # material table (fem.py:772-784) and refuses the run on the first bad one.
    for i, m in ctx.fem_materials():
        raw = m.get("E")
        if raw is None or (isinstance(raw, str) and not str(raw).strip()):
            yield (f"{ctx.mat_label(i)} has no Young's modulus: E is blank. The "
                   f"finite element engine needs a positive modulus for every "
                   f"material it meshes {_AT_MAT}.")
            continue
        E = _num(raw)
        if E is None or E <= 0:
            yield (f"{ctx.mat_label(i)} has an unusable Young's modulus: E is "
                   f"{_fmt(raw)}. The finite element engine needs a positive modulus "
                   f"for every material it meshes; a zero or non-finite E reaches "
                   f"the solver as 'Factor is exactly singular' {_AT_MAT}.")


# ---------------------------------------------------------------------------
# Family: mesh and stored seepage fields
# ---------------------------------------------------------------------------

@rule("mesh.missing", ERROR, ("seep", "fem"), capability="analysis",
      availability=True,
      summary="A seepage or finite element run needs a mesh.")
def _mesh_missing(ctx):
    if ctx.mesh is not None:
        return None
    return ("This model carries no finite element mesh, and a seepage or finite "
            "element run has nothing to solve on without it. Build the mesh first "
            "-- Studio's Build mesh dialog, or a '{base}_mesh.json' file beside the "
            ".xlsx (Build mesh).")


@rule("mesh.element_type_unsupported", ERROR, ("seep",),
      "The seepage solver supports element type codes 3, 4, 6, 8 and 9.")
def _mesh_element_type(ctx):
    mesh = ctx.mesh
    if mesh is None:
        return None
    try:
        codes = sorted({int(v) for v in mesh.get("element_types", [])})
    except (TypeError, ValueError, AttributeError):
        return None
    bad = [c for c in codes if c not in (3, 4, 6, 8, 9)]
    if not bad:
        return None
    return (f"The mesh contains element type code(s) {', '.join(map(str, bad))}, "
            f"which the seepage solver does not support (supported: 3, 4, 6, 8, 9). "
            f"Rebuild the mesh with a supported element type {_AT_MESH}.")


@rule("mesh.element_type_linear", WARNING, ("fem",),
      "The stress solvers must run on quadratic elements; linear ones lock.")
def _mesh_element_type_linear(ctx):
    """Warn a finite element or strength-reduction run off a linear mesh.

    A warning rather than an error on purpose. Solving a linear mesh is how the
    locking is demonstrated -- the element-type comparison on the FEM overview page
    is exactly that run -- and a warning says so without blocking it.

    Two ways to see a linear mesh: one is attached, or none is yet but the model
    declares its element type on ``main!D18``. Both are checked, so the warning
    reaches Studio's run gate before a mesh has been built as well as after.
    """
    mesh = ctx.mesh
    if mesh is not None:
        # An attached mesh is what the run solves, so it decides -- whatever the
        # sheet declares. A mixed mesh (quad-dominant meshes carry stray triangles)
        # is named by every linear type in it.
        try:
            codes = {int(v) for v in mesh.get("element_types", [])}
        except (TypeError, ValueError, AttributeError):
            return None
        linear = sorted(codes & {3, 4})
        if not linear:
            return None
        names = " and ".join({3: "tri3", 4: "quad4"}[c] for c in linear)
        where = f"The mesh is built from linear {names} elements"
    else:
        declared = str(ctx.sd.get("element_type") or "").strip().lower()
        if declared not in ("tri3", "quad4"):
            return None
        where = (f"Element type is {declared}, so the mesh this run builds will "
                 f"be linear")
    return (f"{where}. Linear elements lock volumetrically under the nearly "
            f"incompressible plastic flow of a Mohr-Coulomb collapse: they resist "
            f"the failure mechanism more than the soil does, so the factor of "
            f"safety comes back too high, in the unconservative direction -- +21% "
            f"(tri3) and +11% (quad4) on a homogeneous 2:1 slope with φ′ = 20° "
            f"and c′/γH = 0.05 (Griffiths & Lane 1999), whose factor of safety "
            f"is about 1.4. Use tri6, quad8 or quad9 for a finite element or "
            f"strength-reduction run; tri3 is for seepage, where the field is scalar "
            f"and nothing can lock (Build mesh; main "
            f"{_main_cell(ctx, 'element_type')}).")


@rule("mesh.material_id_out_of_range", ERROR, ("seep", "fem"),
      "A mesh element cannot reference a material the Materials table does not "
      "define.")
def _mesh_material_range(ctx):
    mesh = ctx.mesh
    if mesh is None or not ctx.materials:
        return None
    try:
        ids = {int(v) for v in mesh.get("element_materials", [])}
    except (TypeError, ValueError, AttributeError):
        return None
    n = len(ctx.materials)
    bad = sorted(i for i in ids if i < 1 or i > n)
    if not bad:
        return None
    return (f"The mesh references material ID(s) {', '.join(map(str, bad))}, but "
            f"the Materials table defines {n} material(s). The mesh was built "
            f"against a different material table -- rebuild it after editing the "
            f"materials {_AT_MESH}.")


@rule("seep_field.node_count_mismatch", ERROR, ("lem", "fem"),
      "A stored pore-pressure field must have been computed on this mesh.")
def _seep_field_node_count(ctx):
    mesh = ctx.mesh
    if mesh is None:
        return None
    try:
        n_nodes = len(mesh.get("nodes"))
    except (TypeError, AttributeError):
        return None
    out = []
    for key, sheet in (("seep_u", "*_seep.csv"),
                       ("seep_u2", "*_seep2.csv")):
        u = ctx.sd.get(key)
        if u is None:
            continue
        try:
            n_u = len(u)
        except TypeError:
            continue
        if n_u != n_nodes:
            out.append(
                f"The stored pore-pressure field (the '{sheet}' companion "
                f"file) carries {n_u} node "
                f"value(s) but the mesh has {n_nodes} node(s), so it was computed on "
                f"a different mesh. Re-run the seepage analysis on this mesh.")
    return out


@rule("seep_field.no_consumer", WARNING, ("lem", "fem"),
      "A solved seepage field no material reads produces no pore pressure.")
def _seep_field_no_consumer(ctx):
    # The twin of piezo.no_consumer: the field exists -- solved, or loaded from
    # its sidecar -- and no material has u = seep, so the run computes with
    # whatever the materials do say (none, piezo, ru) and the seepage solve is
    # never read. Silent on a model with no field to read.
    if ctx.sd.get("seep_u") is None or ctx.uses_seep_u:
        return None
    return ("This model carries a solved seepage field, but no material takes its "
            "pore pressure from it: every material's u option is none, piezo or "
            "ru, so the run never reads the seepage solution. Set u = seep on the "
            "materials that should read it, or leave them as they are if the "
            "seepage run was not meant to feed this analysis.")


@rule("seep_field.mixed_with_piezo", WARNING, ("lem", "fem"),
      "Some materials read the piezometric line while others read the seepage "
      "solution.")
def _seep_field_mixed_with_piezo(ctx):
    # A model built with a piezometric line keeps it when a seepage solution is
    # added, so a material whose u is not switched from piezo to seep goes on reading
    # the line. piezo.line_missing speaks once the line is deleted and
    # seep_field.no_consumer once no material reads the solution; this is the case
    # between them. A WARNING, since a mix can be meant.
    if len(ctx.piezo) < 2:
        return None
    on = {"piezo": [], "seep": []}
    for i, m in ctx.pore_pressure_materials():
        u = str(m.get("u", "")).strip().lower()
        if u in on:
            on[u].append(str(m.get("name") or "").strip() or f"Material {i + 1}")
    line, seep = on["piezo"], on["seep"]
    if not (line and seep):
        return None

    def _names(names):
        if len(names) <= 2:
            return " and ".join(names)
        return ", ".join(names[:-1]) + ", and " + names[-1]

    one = len(line) == 1
    return (f"{_names(line)} {'takes its' if one else 'take their'} pore pressure "
            f"from the piezometric line (u = piezo), while {_names(seep)} "
            f"{'takes its' if len(seep) == 1 else 'take theirs'} from the seepage "
            f"solution (u = seep). If the seepage solution should apply to "
            f"{_names(line)} too, set {'its' if one else 'their'} u to seep {_AT_MAT}.")


@rule("seep_field.missing", ERROR, ("lem", "fem"),
      "A material with u = seep needs a solved pore-pressure field.")
def _seep_field_missing(ctx):
    if not ctx.uses_seep_u:
        return None
    # A stored field satisfies this; so does a transient march with one of its frames
    # about to be staged into ``seep_u`` (see :attr:`_Ctx.seep_frame`) -- that field
    # is not missing, it is one step away, and refusing it would refuse precisely the
    # run the transient controls exist to start. ``seep_field.transient_frame`` then
    # says which instant, as an INFO. Neither substitutes for the MESH the field is
    # read onto: without one, nothing can supply pore pressures at all.
    has_field = (ctx.sd.get("seep_u") is not None or ctx.seep_frame is not None)
    names = [ctx.mat_label(i) for i, m in ctx.pore_pressure_materials()
             if str(m.get("u", "")).strip().lower() == "seep"]
    if "lem" not in ctx.analyses:
        # A finite element run reads the field at the mesh's nodes, each element
        # through its own material's u. Without it the engine warns and goes on
        # with zero pore pressure in those elements (measured: SEEP-2's dam with
        # its field cleared builds every node at u = 0), a drier and stronger
        # section than the one modeled. The mesh is the run's own (Studio's
        # Build mesh, or the mesh a script hands the run), so a model checked
        # before it has one is not judged here; the node count of a field that
        # is there is seep_field.node_count_mismatch's question.
        if ctx.mesh is None or has_field:
            return None
        return (f"{names[0]} takes pore pressure from a seepage solution (u = seep), "
                f"but this model carries no pore-pressure field on its mesh. Run the "
                f"seepage analysis on this mesh first, or choose a different "
                f"pore-pressure option -- every element of that material would "
                f"otherwise carry zero pore pressure, which over-predicts the "
                f"factor of safety.")
    if ctx.mesh is not None and has_field:
        return None
    missing = "mesh" if ctx.mesh is None else "pore-pressure field"
    return (f"{names[0]} takes pore pressure from a seepage solution (u = seep), but "
            f"this model carries no {missing}. Run the seepage analysis first, or "
            f"choose a different pore-pressure option -- every slice base in that "
            f"material would otherwise read zero pore pressure.")


@rule("seep_field.transient_frame", INFO, ("lem", "fem"),
      "u = seep against a transient seepage analysis reads one named instant of it.")
def _seep_field_transient_frame(ctx):
    """Name the instant the run will read out of the attached transient solution.

    The counterpart of the clause above: where a stored field says nothing about
    WHEN, a transient one carries a whole sequence, and a factor of safety belongs to
    exactly one of them. Stated as an INFO because it is a choice being reported, not
    a defect -- and stated at all because a run whose pore pressures came from an
    unnamed instant is a number nobody can reproduce.
    """
    if not ctx.uses_seep_u or ctx.seep_frame is None:
        return None
    times = ctx.seep_frame_times
    if not times:
        return None             # a frame is coming; which one is not readable yet
    unit = str(ctx.sd.get("time_unit") or "").strip()
    unit = f" {unit}" if unit else ""
    if len(times) >= 2:
        return (f"Pore pressures come from the transient seepage solution: the "
                f"rapid-drawdown stages read t = {_fmt(times[0])}{unit} and "
                f"t = {_fmt(times[1])}{unit}. Those two frames are read into the "
                f"model when the run starts, in place of any stored field.")
    return (f"Pore pressures come from the transient seepage solution, at "
            f"t = {_fmt(times[0])}{unit}. That frame is read into the model when the "
            f"run starts, in place of any stored field.")


# ---------------------------------------------------------------------------
# Family: steady seepage -- material properties
# ---------------------------------------------------------------------------

@rule("seep.k1_nonpositive", ERROR, ("seep",),
      "The major hydraulic conductivity k1 must be greater than zero.",
      fields=("k1",))
def _seep_k1(ctx):
    for i, m in ctx.seepage_materials():
        if _pos(m.get("k1")):
            continue
        yield (f"{ctx.mat_label(i)} has no hydraulic conductivity: k1 is "
               f"{_fmt(m.get('k1'))} and must be greater than zero. Model an "
               f"impermeable zone with a small conductivity (for example 1e-6 times "
               f"the largest k), never with zero -- a zero makes the conductivity "
               f"matrix singular and destroys the flow net while the head field "
               f"still looks plausible {_AT_MAT}.")


@rule("seep.k2_nonpositive", ERROR, ("seep",),
      "The minor hydraulic conductivity k2 must be greater than zero.",
      fields=("k2",))
def _seep_k2(ctx):
    for i, m in ctx.seepage_materials():
        if _pos(m.get("k2")):
            continue
        yield (f"{ctx.mat_label(i)} has no minor hydraulic conductivity: k2 is "
               f"{_fmt(m.get('k2'))} and must be greater than zero. For an isotropic "
               f"material set k2 = k1 {_AT_MAT}.")


@rule("seep.k2_greater_than_k1", WARNING, ("seep",),
      "k1 is the MAJOR principal conductivity; k2 > k1 rotates the ellipse 90 degrees.",
      fields=("k1", "k2"))
def _seep_k2_gt_k1(ctx):
    for i, m in ctx.seepage_materials():
        k1, k2 = _num(m.get("k1")), _num(m.get("k2"))
        if k1 is None or k2 is None or k1 <= 0 or k2 <= 0:
            continue
        if k2 > k1:
            yield (f"{ctx.mat_label(i)} has k2 = {k2:g}, which is greater than "
                   f"k1 = {k1:g}. k1 is the MAJOR principal conductivity, so this "
                   f"silently rotates the conductivity ellipse by 90 degrees -- swap "
                   f"the two values, or set alpha = 90 {_AT_MAT}.")


@rule("seep.anisotropy_angle_unset", INFO, ("seep",),
      "An anisotropic material with alpha blank puts k1 along +x.",
      fields=("alpha", "k1", "k2"))
def _seep_alpha(ctx):
    for i, m in ctx.seepage_materials():
        k1, k2 = _num(m.get("k1")), _num(m.get("k2"))
        if k1 is None or k2 is None or k1 <= 0 or k2 <= 0 or k1 == k2:
            continue
        if (_num(m.get("alpha")) or 0.0) == 0.0:
            yield (f"{ctx.mat_label(i)} is anisotropic (k1 = {k1:g}, k2 = {k2:g}) "
                   f"with alpha blank, so the major conductivity is taken along +x "
                   f"{_AT_MAT}.")


@rule("seep.unsat_params_missing", ERROR, ("seep",),
      "A material's unsaturated law must be complete: every material needs one "
      "where an exit face is drawn, and elsewhere a law begun must be finished.",
      fields=("kr0", "h0"))
def _seep_unsat_params(ctx):
    """Every seepage model is solved saturated-unsaturated. Where an exit face is
    drawn, every material needs a complete unsaturated law. Where none is, a
    material whose unsaturated cells are all blank is held saturated (kr = 1 at any
    pressure), and only a law begun but left incomplete is refused: a blank cell
    beside an entered one is a missing value, not a choice."""
    from .seep import unsat_law_state
    _, _, n_exit = ctx.bc_counts(1)
    _, _, n_exit2 = ctx.bc_counts(2)
    has_exit = bool(n_exit or n_exit2)
    out = []
    for i, m in ctx.seepage_materials():
        state = unsat_law_state(m.get("unsat"), m.get("kr0"), m.get("h0"),
                                m.get("vg_a"), m.get("vg_n"))
        if state == "law" or (state == "blank" and not has_exit):
            continue
        model = str(m.get("unsat") or "lf").strip().lower()
        where = ("on a model with an exit face" if has_exit else
                 "and its unsaturated cells are not all blank (leave them all "
                 "blank to hold the material saturated)")
        if model == "lf":
            out.append(
                f"{ctx.mat_label(i)} uses unsat = lf {where}, so it needs kr0 > 0 "
                f"and h0 < 0; it carries kr0 = {_fmt(m.get('kr0'))}, "
                f"h0 = {_fmt(m.get('h0'))} {_AT_MAT}.")
        elif model in ("vg", "gard"):
            need = "n > 1" if model == "vg" else "n > 0"
            out.append(
                f"{ctx.mat_label(i)} uses unsat = {model} {where}, so it needs "
                f"a > 0 and {need}; it carries a = {_fmt(m.get('vg_a'))}, "
                f"n = {_fmt(m.get('vg_n'))} {_AT_MAT}.")
    return out


@rule("seep.vg_l_unusual", WARNING, ("seep",),
      "A van Genuchten material's Mualem exponent is a fitted number near 1/2.")
def _seep_vg_l(ctx):
    """The pore-connectivity exponent l of the Mualem conductivity curve.

    Mualem derived 1/2 and that is the blank-cell value. A curve fitted to
    measured conductivity carries its own, and the published fits run negative as
    often as not (HYDRUS's soil catalog spans about -6 to 3), so there is no
    positivity floor to enforce here. Outside -2 to 3 the exponent is far enough
    from any fitted soil to be worth a second look -- most often a value typed
    into the wrong column."""
    out = []
    for i, m in ctx.seepage_materials():
        if str(m.get("unsat") or "lf").strip().lower() != "vg":
            continue
        l = _num(m.get("vg_l"))
        if l is None:
            out.append(
                f"{ctx.mat_label(i)} uses unsat = vg but its Mualem exponent is "
                f"not a number: l = {_fmt(m.get('vg_l'))} {_AT_MAT}. Leave the "
                f"cell blank for Mualem's l = 0.5.")
        elif not (-2.0 <= l <= 3.0):
            out.append(
                f"{ctx.mat_label(i)} uses unsat = vg with a Mualem exponent of "
                f"l = {l:g} {_AT_MAT}, outside the -2 to 3 that fitted soils "
                f"span. Mualem's own value is 0.5, which is what a blank cell "
                f"means.")
    return out


@rule("seep.unsat_blank_held_saturated", INFO, ("seep",),
      "With no exit face, a material with no unsaturated law is held saturated.")
def _seep_unsat_blank_held(ctx):
    """On a model with no exit face, a material whose unsaturated cells are all
    blank keeps its saturated conductivity at any pressure. Said only where the
    model gives an unsaturated law to another material, because there the blank
    one reads as an oversight rather than a choice; a model with no law anywhere is
    solved fully saturated, which is what its inputs say."""
    from .seep import unsat_law_state
    _, _, n_exit = ctx.bc_counts(1)
    _, _, n_exit2 = ctx.bc_counts(2)
    if n_exit or n_exit2:
        return None
    states = [(i, unsat_law_state(m.get("unsat"), m.get("kr0"), m.get("h0"),
                                  m.get("vg_a"), m.get("vg_n")))
              for i, m in ctx.seepage_materials()]
    if not any(s == "law" for _, s in states):
        return None
    blank = [ctx.mat_label(i) for i, s in states if s == "blank"]
    if not blank:
        return None
    return (f"{blank[0]} has no unsaturated law (unsat, kr0, h0, a and n all blank) "
            f"while another material has one, so the seepage solve holds it "
            f"saturated: it keeps its saturated conductivity wherever the water "
            f"table leaves it in suction {_AT_MAT}.")


# ---------------------------------------------------------------------------
# Family: steady seepage -- boundary conditions
# ---------------------------------------------------------------------------

@rule("seep.no_boundary_conditions", ERROR, ("seep",), capability="analysis",
      summary="A seepage run needs at least one specified head or an exit face.")
def _seep_no_bcs(ctx):
    n_head, n_flux, n_exit = ctx.bc_counts(1)
    if n_head or n_flux or n_exit:
        return None
    return ("This model defines no seepage boundary conditions at all. A seepage "
            "analysis needs at least one specified head, or an exit face. With none "
            "the solve converges to zero head everywhere and reports success, which "
            "reaches a stability run as zero pore pressure (Seep BC; seep bc "
            "sheet).")


@rule("seep.no_dirichlet", ERROR, ("seep",),
      "A flux-only model defines head only up to an additive constant.")
def _seep_no_dirichlet(ctx):
    n_head, n_flux, n_exit = ctx.bc_counts(1)
    if n_head or n_exit or not n_flux:
        return None
    return ("This model defines specified-flux boundary conditions but no "
            "specified head and no exit face. The head is then defined only up to an "
            "additive constant and the system is singular -- add a specified head, "
            "or an exit face (Seep BC; seep bc sheet).")


@rule("seep.exit_face_without_head", ERROR, ("seep",),
      "An exit face alone has nothing driving flow through it.")
def _seep_exit_only(ctx):
    n_head, n_flux, n_exit = ctx.bc_counts(1)
    if not n_exit or n_head or n_flux:
        return None
    return ("This model defines an exit face but no specified head and no flux. "
            "Once the exit face deactivates there is no boundary left to fix the "
            "head, and the solve becomes singular. Add the reservoir or tailwater "
            "head that drives the flow (Seep BC; seep bc sheet).")


@rule("seep.no_gradient", ERROR, ("seep",),
      "Two heads of the same value, or one head alone, drive no flow.")
def _seep_no_gradient(ctx):
    # An ERROR, not a warning (Norm 2026-08-26): a set of boundary conditions
    # that is nothing but specified heads at one value poses no flow problem —
    # there is no gradient and no solution, and the unconfined sweep runs to its
    # limit looking for one. An exit face does not rescue it: it is a place
    # water may leave, not a head that drives any.
    bc = ctx.seep_bc
    heads = bc.get("specified_heads") or []
    n_flux = len(bc.get("specified_fluxes") or [])
    if n_flux or not heads:
        return None
    # An exit face IS an outlet where it lies below the water the heads set:
    # there the pressure is zero and the head equals the elevation, which is a
    # gradient (the corpus's dam-with-a-seepage-face cases). An exit face that
    # reaches down just to the level of the heads is a still water table (Norm
    # 869a, 2026-12-02): a slope fully drained to a pool, such as RS2's #067_05
    # and _06 1500 h after drawdown, where every head and the foot of the seepage
    # face sit at el 7.3. The answer is that flat water table, and it is a
    # physical state to analyze. An exit face that sits entirely above every
    # specified head drains nothing and rescues nothing. Every exit face of the
    # set counts: the lowest point of any of them is the one compared.
    from .seep import exit_faces
    exit_face = [pt for piece in exit_faces(bc) for pt in piece]
    finite_heads = [float(b.get("head")) for b in heads if _finite(b.get("head"))]
    if exit_face and finite_heads:
        try:
            lowest_exit = min(float(pt[1]) for pt in exit_face)
        except (TypeError, ValueError, IndexError):
            lowest_exit = None
        top = max(finite_heads)
        if lowest_exit is not None and lowest_exit <= top + 1e-9 * max(1.0, abs(top)):
            return None
    if ctx.sd.get("tseep") is not None:
        return None            # a transient run drives the heads from its series
    if any(isinstance(b.get("head"), str) for b in heads):
        return None            # bound to a tseep series, so the value varies in time
    values = {round(float(b.get("head")), 12) for b in heads
              if _finite(b.get("head"))}
    if len(values) >= 2:
        return None
    return ("The specified heads all carry the same value, so this model has no "
            "gradient and no flow: the problem has no solution to find. Give the "
            "boundary set at least two distinct head values, or a flux boundary "
            "(Seep BC; seep bc sheet).")


@rule("seep.bc_polyline_too_short", ERROR, ("seep",),
      "A flux line needs two points; a head or an exit face given as one "
      "point needs a node there.")
def _seep_bc_short(ctx):
    """A specified HEAD may be a single point: the mesher puts a node there
    (``mesh.add_seep_bc_points_to_polygons``) and the solver holds that one node.
    So may a piece of the EXIT FACE: a seepage face one node long, which the solver
    opens and closes by the node's own seepage test (``seep._exit_face_topology``).
    Either is refused only where it would hold nothing: outside the model, or, with
    the mesh this run will use, where that mesh has no node at the point (a mesh
    built before the point was entered). A FLUX line of one point has no length to
    carry a flux. Points closer together than the distance at which the solver
    binds a node to a line (:func:`xslope.seep.bc_node_tolerance`) count as one, as
    the mesher and the solver both read them."""
    tol = _bc_node_tolerance(ctx)

    def few(coords):
        """Why ``coords`` makes fewer than two points ("" when it does not)."""
        pts = _coords(coords)
        if len(pts) < 2:
            return "has fewer than two points"
        x0, y0 = pts[0]
        if tol is not None and all(math.hypot(x - x0, y - y0) <= tol
                                   for x, y in pts[1:]):
            return (f"has fewer than two points once points within {tol:.3g} of "
                    f"each other count as one")
        return ""

    def holds_nothing(coords, name, where):
        """A head given as one point that would hold no node, or None."""
        pts = _coords(coords)
        if not pts:
            return f"{name} has no points, so it holds no node {where}."
        if few(pts) == "" or tol is None:
            return None
        from shapely.geometry import Point
        x, y = pts[0]
        at = f"a single point at ({x:.6g}, {y:.6g})"
        dom = ctx.domain
        try:
            outside = dom is not None and dom.distance(Point(x, y)) > tol
        except Exception:
            outside = False
        if outside:
            return f"{name} is {at}, outside the model, so it holds no node {where}."
        mesh = ctx.mesh
        nodes = mesh.get("nodes") if isinstance(mesh, dict) else None
        if nodes is None:
            return None
        import numpy as np
        try:
            nodes = np.asarray(nodes, dtype=float)
            gap = float(np.min(np.hypot(nodes[:, 0] - x, nodes[:, 1] - y)))
        except (TypeError, ValueError, IndexError):
            return None
        if gap <= tol:
            return None
        return (f"{name} is {at}, and the mesh has no node there (the nearest is "
                f"{gap:.3g} away), so it holds nothing. Rebuild the mesh: the mesher "
                f"puts a node at a boundary given as one point {where}.")

    out = []
    for where, bc, set_name in ((_AT_SEEPBC, ctx.seep_bc, ""),
                                (_AT_SEEPBC2, ctx.sd.get("seepage_bc2") or {},
                                 " of boundary set 2")):
        for n, b in enumerate(bc.get("specified_heads") or []):
            msg = holds_nothing(b.get("coords"), f"Specified head #{n + 1}{set_name}",
                                where)
            if msg:
                out.append(msg)
        for n, b in enumerate(bc.get("specified_fluxes") or []):
            why = few(b.get("coords"))
            if why:
                out.append(f"Specified flux #{n + 1}{set_name} {why}, so it has no "
                           f"length to carry a flux {where}.")
        from .seep import exit_faces
        pieces = exit_faces(bc)
        for n, piece in enumerate(pieces):
            name = ("The exit face" if len(pieces) == 1
                    else f"Exit face #{n + 1}") + set_name
            msg = holds_nothing(piece, name, where)
            if msg:
                out.append(msg)
    return out


@rule("seep.bc_value_missing", ERROR, ("lem", "fem", "seep"),
      "A boundary block with points needs its head or flux value.")
def _seep_bc_value_missing(ctx):
    """A seep bc block drawn with points but its Value cell left blank.

    The loader keeps such a block (with the value ``None``) rather than ending the
    sheet there, which once dropped it and every block after it without a word.
    It is refused for each run that reads it: a seepage run reads both boundary
    sets (set 2 is the steady drawn-down state; a transient run reads set 1), and
    a stability run reads the head boundaries only for the automatic water load --
    set 1, and set 2 for a rapid drawdown on the two-steady route -- where a block
    with no level is skipped and the pool it stands for goes missing.
    """
    def _blank(v):
        return v is None or (isinstance(v, float) and math.isnan(v))

    def _touches_ground(b):
        # The automatic water load measures a pool only from a block with a
        # vertex on the ground surface (water._bc_pools, same tolerance); a block
        # on a model side or base would be skipped whatever its value.
        from shapely.geometry import LineString, Point
        from .water import _ON_GROUND_FRAC
        gs = ctx.ground
        if len(gs) < 2:
            return False
        xs = [p[0] for p in gs]
        tol = max(1e-12, _ON_GROUND_FRAC * (max(xs) - min(xs)))
        line = LineString(gs)
        return any(line.distance(Point(float(c[0]), float(c[1]))) <= tol
                   for c in _coords(b.get("coords")))

    stability = "seep" not in ctx.analyses
    if "seep" in ctx.analyses:
        reads = [(1, ("specified_heads", "specified_fluxes"))]
        if "tseep" not in ctx.analyses:
            reads.append((2, ("specified_heads", "specified_fluxes")))
        why = ("A seepage solve cannot hold a boundary at a value it was not given")
    elif ctx.water_loads_mode == "auto":
        reads = [(1, ("specified_heads",))]
        if "rapid" in ctx.analyses and not ctx.staged_drawdown:
            reads.append((2, ("specified_heads",)))
        why = ("Water loads is auto, so the run takes the pool from the head "
               "boundaries, and a block with no level is skipped: the water it "
               "stands for would be left out of the load without a word")
    else:
        return
    for which, kinds in reads:
        bc = ctx.sd.get("seepage_bc" if which == 1 else "seepage_bc2") or {}
        where = _AT_SEEPBC if which == 1 else _AT_SEEPBC2
        of_set = "" if which == 1 else " of boundary set 2"
        for kind in kinds:
            key, noun = (("head", "Specified head") if kind == "specified_heads"
                         else ("flux", "Specified flux"))
            for n, b in enumerate(bc.get(kind) or []):
                if not _blank(b.get(key)):
                    continue
                if stability and not _touches_ground(b):
                    continue
                enter = (f"Enter the {key}, or the name of a tseep time series"
                         if which == 1 else f"Enter the {key}")
                yield (f"{noun} #{n + 1}{of_set} has points but no {key}: its "
                       f"Value cell is blank. {why}. {enter} {where}.")


# ---------------------------------------------------------------------------
# Family: finite element elastic properties and the tensile cap
#
# The asymmetry these rules exist to close: a blank E is caught at assembly with
# a clear message, a blank nu is NOT -- it reads as 0.0 and passes the [0, 0.5)
# range check, describing a material with no lateral coupling at all. And a blank
# t_cut is silent in both engines while leaving a cohesive material the tension
# its own envelope admits, c/tan(phi), which strength reduction never reduces --
# the transcription defect the RS2 campaign traced a 2x factor to.
# ---------------------------------------------------------------------------


def has_reducible_tensile_cap(material):
    """True where this material declares a tensile cutoff the trial factor can
    actually reduce -- a cutoff that is present, a number, and above zero.

    The three states of ``t_cut`` are not two. A BLANK cell states no cap and
    leaves the material the tension its own envelope admits -- on Mohr-Coulomb the
    apex c/tan(phi), which strength reduction never moves because (c/F)/(tan(phi)/F)
    is c/tan(phi) -- so there is nothing here for the Tension SRF setting to divide.
    That is what ``mat.tensile_cap_missing`` is about. A cutoff of ``0`` is a
    no-tension material, a real modelling statement -- but ``0 / F`` is ``0`` at
    every trial factor, so the setting cannot move it either way. Only a POSITIVE
    cutoff is something a strength reduction reduces.

    Every reader of "does this model have a cap to reduce" asks through this
    function -- the ``main.tension_srf_unset`` note below and Studio's Run FEM
    dialog, which dims its Tension SRF checkbox on exactly the models this
    returns False for -- so the silent note and the dimmed control cannot come
    apart. ``xslope.fem`` needs no such test: dividing a zero cap is already the
    no-op this predicate describes.
    """
    opt = str(material.get("option") or "").strip().lower()
    if opt in ("", "elastic"):
        return False              # no strength model, so no tensile cutoff either
    v = _num(material.get("t_cut"))
    return v is not None and v > 0.0


@rule("mat.nu_unusable", ERROR, ("fem",),
      "Poisson's ratio nu must be in (0, 0.5); a blank one reads as 0.0.")
def _mat_nu_unusable(ctx):
    for i, m in ctx.fem_materials():
        nu = _num(m.get("nu"))
        if nu is not None and 0.0 < nu < 0.5:
            continue
        if nu is None:
            what = ("is blank or not a number. The finite element engine needs a "
                    "Poisson's ratio for every material it meshes")
        elif nu == 0.0:
            what = ("is 0 -- which is what a BLANK cell reads as. A Poisson's "
                    "ratio of 0 couples no lateral strain to vertical load, so the "
                    "gravity turn-on gives level ground no horizontal stress at all "
                    "(K0 = nu/(1 - nu) = 0), which describes no soil or rock")
        else:
            what = (f"is {nu:g}, outside the admissible range [0, 0.5). The finite "
                    f"element engine refuses it at assembly")
        yield (f"{ctx.mat_label(i)} has an unusable Poisson's ratio: nu {what}. "
               f"Enter a value -- typically 0.2-0.45 for soil, 0.15-0.3 for rock "
               f"{_AT_MAT}.")


@rule("mat.tensile_cap_missing", WARNING, ("fem",),
      "A blank tensile strength t_cut leaves the material the tension its own "
      "envelope admits, which on a cohesive soil is c/tan(phi).")
def _mat_tensile_cap_missing(ctx):
    """A blank ``t_cut`` hands the material's tensile strength to its own envelope.

    The engine enforces what that envelope says: every Mohr-Coulomb element runs a
    Rankine cap at its apex c/tan(phi) whether or not the model states a cutoff
    (see ``xslope.fem._mc_apex_tension_cap``). So the question this rule asks is
    not "can the solver hold the tension back" -- it can -- but "is the tension the
    envelope admits tension the user meant to grant". Which is a question only
    where the envelope admits some:

    * **c = 0, phi > 0** -- the apex sits at the origin, so blank and ``0`` are the
      same entry and the material carries no tension either way. Nothing to warn
      about, and asking for a value that changes no number would be noise.
    * **phi <= 0** (``cp``, or ``mc`` at phi = 0) -- no apex, nothing bounds the
      tension, and only a stated cutoff can. Warned.
    * **c > 0, phi > 0** -- a real tensile strength, invariant under strength
      reduction, and usually far above what the soil has. Warned, with the number.

    ``pow`` and ``hb`` are left alone: their tensile strength comes from their own
    envelope (the ``pow_d`` intercept, the Hoek-Brown tensile limit), not from the
    c/phi columns, so a Mohr-Coulomb apex says nothing about them.
    """
    for i, m in ctx.fem_materials():
        opt = str(m.get("option") or "").strip().lower()
        if opt in ("", "elastic", "pow", "hb"):
            continue                  # t_cut meaningless, or a different envelope
        raw = m.get("t_cut")
        if raw is not None and _num(raw) is not None:
            continue
        phi = _num(m.get("phi")) or 0.0
        c = _num(m.get("c")) or 0.0
        if phi > 0 and c <= 0:
            continue                  # apex at the origin: blank IS a no-tension soil
        if phi <= 0:
            what = ("without limit -- with φ = 0 the Mohr-Coulomb cone has no apex, "
                    "so nothing bounds the tensile stress the material can carry")
        else:
            apex = c / math.tan(math.radians(phi)) if phi < 90 else 0.0
            what = (f"up to the Mohr-Coulomb cone apex, c/tan(φ) = {apex:.4g}, which "
                    f"may be far above the material's real tensile strength")
        yield (f"{ctx.mat_label(i)} has no tensile cutoff: a blank t_cut allows "
               f"tension {what}. Enter t_cut, or 0 for a no-tension soil. A "
               f"dropped cap is not visible in any result: it raises the "
               f"strength-reduction factor of safety silently {_AT_MAT}.")


@rule("main.tension_srf_unset", INFO, ("fem",),
      "A blank Tension SRF (main sheet) means the tensile cap IS reduced by the "
      "trial factor.")
def _tension_srf_unset(ctx):
    if ctx.tension_srf is not None:
        return None
    # Only a POSITIVE cutoff is something the setting decides. On a model whose
    # every t_cut is blank there is no cap, and on one whose every t_cut is 0
    # there is nothing to divide -- 0/F is 0 at every trial factor -- so the note
    # would be telling the reader about a control that changes no number.
    capped = [ctx.mat_label(i) for i, m in ctx.fem_materials()
              if has_reducible_tensile_cap(m)]
    # A joints-sheet line's t_cut follows the same setting as a material's.
    joints = [ctx.joint_label(i) for i, j in enumerate(ctx.joints)
              if (_num(j.get("t_cut")) or 0.0) > 0.0]
    if not capped and not joints:
        return None
    what = " and ".join(
        part for part in (
            f"{len(capped)} material(s)" if capped else "",
            f"{len(joints)} joint line(s)" if joints else "") if part)
    return (f"Tension SRF (FEM) is not set, so the engine default applies: the "
            f"tensile cap is divided by the trial strength-reduction factor "
            f"alongside c and tan(φ). {what} carry a tensile "
            f"cutoff above zero. Turn it off to hold the cap at its entered "
            f"value instead {_at_run_fem(_main_cell(ctx, 'tension_srf'))}.")


# ---------------------------------------------------------------------------
# Family: finite element initial stress and strength-reduction zones
# ---------------------------------------------------------------------------

@rule("fem.k0_without_zone_geometry", ERROR, ("fem",),
      "K0 initialization integrates the overburden through the material zones.")
def _k0_without_zones(ctx):
    if ctx.k0 is None:
        return None
    from .mesh import get_material_polygons
    try:
        zones = get_material_polygons(ctx.sd)
    except Exception:
        zones = []
    if zones:
        return None
    return ("K0 initial stress (FEM) is set, but this model carries no "
            "material-zone geometry for the engine to integrate the overburden "
            "through, so the initial stress state cannot be built. Supply the "
            "profile lines or polygons, or leave K0 blank for the gravity turn-on "
            f"initialization {_at_run_fem(_main_cell(ctx, 'k0'))}.")


@rule("fem.k0_pre_equilibration", INFO, ("fem",),
      "A K0 run on non-level ground adds a full-strength pre-equilibration solve.")
def _k0_pre_equilibration(ctx):
    k0 = ctx.k0
    if k0 is None:
        return None
    h = ctx.slope_height
    if h is None or h <= 1e-9:
        return None            # level ground: the K0 field is already in equilibrium
    return (f"K0 initial stress (FEM) = {k0:g} on ground that is not level "
            f"(relief {h:.4g}). The K0 stress field does not equilibrate itself "
            f"there, so the engine runs one extra full-strength solve first and "
            f"hands the settled state to every trial. The factor of safety moves "
            f"with K0 without any further notice {_at_run_fem(_main_cell(ctx, 'k0'))}.")


@rule("ssr.zone_contains_no_elements", ERROR, ("fem",),
      "An SSR zone that catches no mesh element constrains nothing it claims to.")
def _ssr_zone_no_elements(ctx):
    zones = ctx.sd.get("ssr_zones") or []
    if not zones:
        return None
    cen = ctx.element_centroids()
    if not cen:
        return None                    # no mesh yet: mesh.missing reports that
    from shapely.geometry import Polygon, Point
    labels = {"reduce": "SSR reduce", "hold": "SSR hold",
              "hold_elastic": "SSR elastic"}
    out = []
    for n, z in enumerate(zones):
        try:
            poly = Polygon([(float(x), float(y)) for x, y in z.get("polygon") or []])
        except (TypeError, ValueError):
            continue
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.is_empty:
            continue
        inside = sum(1 for x, y in cen if poly.contains(Point(x, y)))
        kind = str(z.get("kind") or "")
        name = z.get("label") or labels.get(kind, kind)
        where = f"{name} zone #{n + 1}"
        if inside == 0:
            if kind == "reduce":
                out.append(
                    f"{where} contains no mesh elements, so strength reduction would "
                    f"apply nowhere: every element stays at full strength, the model "
                    f"never fails, and the run blames F_max instead. Move the zone "
                    f"onto the mesh, or delete it to reduce the whole domain "
                    f"{_AT_POLYGON}.")
            else:
                out.append((WARNING,
                            f"{where} contains no mesh elements, so it excludes "
                            f"nothing. The constraint it was drawn for is not in "
                            f"the run {_AT_POLYGON}."))
        elif kind == "reduce" and inside == len(cen):
            out.append((INFO,
                        f"{where} contains every element in the mesh, so it is "
                        f"equivalent to no reduce zone at all {_AT_POLYGON}."))
    return out


@rule("mesh.zone_size_not_finer", WARNING, ("fem", "seep"),
      "A zone element size at or above the global target refines nothing.")
def _zone_size_not_finer(ctx):
    target = _num(ctx.sd.get("target_size"))
    if target is None or target <= 0:
        return None
    out = []
    for n, z in enumerate(ctx.sd.get("refine_zones") or []):
        s = _num(z.get("size"))
        if s is not None and s >= target:
            out.append(f"Refine zone #{n + 1} declares Size = {s:g}, which is "
                       f"not finer than the global target element size ({target:g}). "
                       f"The zone is inert -- a refine polygon's only effect is a "
                       f"SMALLER local element size (Polygons, polygon sheet; Build "
                       f"mesh, main {_main_cell(ctx, 'target_size')}).")
    # A zone's Size is typed on its profile line, or on its polygon.
    lines = ctx.sd.get("profile_lines") or []
    noun, at = (("Profile line ", "Profile lines, profile sheet") if lines else
                ("Polygon #", "Polygons, polygon sheet"))
    for n, p in enumerate(lines or ctx.sd.get("polygons") or []):
        s = _num(p.get("size") if isinstance(p, dict) else None)
        if s is not None and s >= target:
            out.append(f"{noun}{n + 1} declares Size = {s:g}, which is not "
                       f"finer than the global target element size ({target:g}), so "
                       f"it changes nothing ({at}; Build mesh, "
                       f"main {_main_cell(ctx, 'target_size')}).")
    # A strength-reduction zone's or a joint region's Size reaches the mesher the
    # same way a refine polygon's does, so the same test applies to it.
    for kind, label in (("ssr_zones", "SSR zone"), ("joint_zones", "Joint region")):
        for n, z in enumerate(ctx.sd.get(kind) or []):
            s = _num(z.get("size") if isinstance(z, dict) else None)
            if s is not None and s >= target:
                out.append(f"{label} #{n + 1} declares Size = {s:g}, which is not "
                           f"finer than the global target element size "
                           f"({target:g}), so it changes nothing (Polygons, polygon "
                           f"sheet; Build mesh, main "
                           f"{_main_cell(ctx, 'target_size')}).")
    return out


#: Element rows a material zone needs across its local width before a shear band can
#: form through it. Three is the mesher's own definition of a resolved thin zone
#: (``mesh._REFINE_THIN_MIN_ELEMS``), so the advisory and the mesher agree on what
#: "too thin" means.
_THIN_ZONE_MIN_ROWS = 3.0
#: Rows the two repairs deliver, and so the number the suggested Size is derived
#: from -- one more than the minimum, which is what the Build-mesh dialog's toggle
#: asks for (``studio.runners.THIN_ZONE_ELEMS``).
_THIN_ZONE_WANT_ROWS = 4.0


def _element_sizes(ctx):
    """One length per mesh element -- the square root of its area, which is the same
    length scale the mesher's target size names -- aligned with
    :meth:`_Ctx.element_centroids`. ``[]`` when there is no usable mesh.

    Corner nodes only: a quadratic element's mid-side nodes lie on the same edges
    and would not change the area.
    """
    def _build():
        mesh = ctx.mesh
        if mesh is None:
            return []
        try:
            nodes = mesh["nodes"]
            elements = mesh["elements"]
            types = mesh["element_types"]
        except (KeyError, TypeError):
            return []
        out = []
        for i, elem in enumerate(elements):
            try:
                t = int(types[i])
                corners = [nodes[int(k)]
                           for k in list(elem)[:(3 if t in (3, 6) else 4)]]
            except (IndexError, TypeError, ValueError):
                out.append(0.0)
                continue
            n = len(corners)
            if n < 3:
                out.append(0.0)
                continue
            try:
                area = 0.5 * abs(sum(
                    float(corners[j][0]) * float(corners[(j + 1) % n][1])
                    - float(corners[(j + 1) % n][0]) * float(corners[j][1])
                    for j in range(n)))
            except (TypeError, ValueError):
                area = 0.0
            out.append(area ** 0.5 if area > 0 else 0.0)
        return out
    return ctx._c("element_sizes", _build)


def _median(values):
    s = sorted(v for v in values if v > 0)
    return s[len(s) // 2] if s else None


def _thin_zone_geometry(ctx):
    """``[(index, label, width, declared_size, ring), ...]`` for every material zone
    that is thin EVERYWHERE, at the element size this model is meshed at.

    That size is main!D19 where the file states one, and otherwise the median element
    size of the attached mesh -- the size the mesh was in fact built at, which is the
    honest stand-in for a blank cell and is what makes the rule live on a model whose
    mesh came from the Build-mesh dialog rather than from D19.

    Restricted to whole-thin zones -- a band, a seam, a liner -- because those are
    the ones whose local width IS the zone. A local pinch inside an otherwise thick
    polygon is a corner of the geometry rather than a layer the mechanism has to run
    through, and warning about every acute corner in a section would bury the case
    this rule exists for.

    A zone whose material is ``option = elastic`` is left out entirely. The whole
    premise is that a zone too coarse to mesh cannot develop a shear band through
    it -- and an elastic material cannot yield at ANY element size, so there is no
    band to lose and no factor of safety the mesh could inflate. Only elasticity
    earns this: a thin zone that is merely STRONG still fails somewhere in the end,
    which is exactly the case the rule exists to catch.
    """
    def _build():
        target = _num(ctx.sd.get("target_size"))
        if target is None or target <= 0:
            target = _median(_element_sizes(ctx))
        if target is None or target <= 0:
            return []
        from .mesh import detect_thin_zones, get_material_polygons
        try:
            zones = get_material_polygons(ctx.sd)
        except Exception:
            return []
        rings, declared, mat_ids = [], [], []
        for z in zones:
            rings.append(list(z.get("coords") or []) if isinstance(z, dict) else list(z))
            declared.append(_num(z.get("size")) if isinstance(z, dict) else None)
            mat_ids.append(z.get("mat_id") if isinstance(z, dict) else None)
        # Measured on the MATERIAL, not on each polygon: a layer the section geometry
        # splits into pieces (a bench, a step in the ground surface) is not thin just
        # because its pieces are, and warning that it is would send the reader looking
        # for a band that is not there. Same grouping the mesher's refinement uses, so
        # the warning and the refinement always agree about which zones are thin.
        group_ids = ([m if m is not None else ("_", i) for i, m in enumerate(mat_ids)]
                     if any(m is not None for m in mat_ids) else None)
        try:
            detected = detect_thin_zones(rings, target, group_ids=group_ids)
        except Exception:
            return []
        on_sheet = bool(ctx.sd.get("polygons")) and not ctx.sd.get("profile_lines")
        out = []
        for d in detected:
            if d.get("kind") != "whole":
                continue
            i = d.get("poly_index")
            if not isinstance(i, int) or not (0 <= i < len(rings)):
                continue
            mat = None
            try:
                mat = ctx.materials[int(mat_ids[i])]
            except (IndexError, TypeError, ValueError):
                pass
            if not isinstance(mat, dict):
                mat = {}
            if str(mat.get("option") or "").strip().lower() == "elastic":
                continue
            name = mat.get("name")
            where = (f"Polygon #{i + 1}" if on_sheet
                     else f"Material zone #{i + 1}")
            label = f"{where} ('{name}')" if name else where
            # A layer stored as several polygons is reported, measured and mitigated
            # as the one zone it is: the merged ring is where the mesh's element rows
            # are counted, and a Size on ANY member is the user having sized it.
            members = d.get("poly_indices") or [i]
            ring = list(d.get("ring") or rings[i])
            decl = next((declared[j] for j in members
                         if 0 <= j < len(declared) and declared[j] is not None), None)
            out.append((i, label, float(d["width"]), decl, ring))
        return out
    return ctx._c("thin_zones", _build)


def _mesh_rows_across(ctx, ring, width):
    """Element rows the ATTACHED mesh puts across a zone -- the zone's width over the
    median size of the elements whose centroid falls inside it, or None when there is
    no mesh or it places no element there.

    Measured rather than inferred, because the two things that would otherwise have
    to be inferred -- an adequate Size, a mesh built with thin-zone refinement -- both
    show up here as elements that are small enough, and a mesh that resolves the zone
    by any route at all must not be warned about.
    """
    sizes = _element_sizes(ctx)
    centroids = ctx.element_centroids()
    if not sizes or len(sizes) != len(centroids):
        return None
    from shapely.geometry import Point, Polygon
    from shapely.prepared import prep
    try:
        poly = Polygon([(float(x), float(y)) for x, y in ring])
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.is_empty or poly.area <= 0:
            return None
    except (TypeError, ValueError):
        return None
    xmin, ymin, xmax, ymax = poly.bounds
    inside = prep(poly)
    local = [sizes[i] for i, (x, y) in enumerate(centroids)
             if xmin <= x <= xmax and ymin <= y <= ymax
             and inside.contains(Point(x, y))]
    median = _median(local)
    if median is None:
        return None
    return float(width) / float(median)


@rule("mesh.thin_zone_unresolved", WARNING, ("fem",),
      "A material zone too thin to mesh cannot carry a shear band through it.")
def _thin_zone_unresolved(ctx):
    thin = _thin_zone_geometry(ctx)
    if not thin:
        return None
    target = _num(ctx.sd.get("target_size"))
    out = []
    for _i, label, width, declared, ring in thin:
        want = width / _THIN_ZONE_WANT_ROWS
        at = _AT_PROFILE if ctx.sd.get("profile_lines") else _AT_POLYGON
        fix = (f"Enter Size = {want:.3g} for the zone {at}, "
               f"or rebuild with the Build mesh dialog's 'Refine thin zones' checked "
               f"-- either one meshes it at about {_THIN_ZONE_WANT_ROWS:g} element "
               f"rows.")
        rows = _mesh_rows_across(ctx, ring, width)
        if rows is not None:
            # A mesh is attached: what it actually did settles the question, and
            # every mitigation there could be shows up in it.
            if rows >= _THIN_ZONE_MIN_ROWS:
                continue
            out.append(
                f"{label} is about {width:.3g} wide and the mesh puts {rows:.1f} "
                f"element rows across it. A zone this thin cannot develop a shear "
                f"band, so the run does not fail on it -- it returns a factor of "
                f"safety that is too high, with nothing in the result to say the "
                f"mesh was the reason. {fix}")
            continue
        # No mesh to measure: the declared inputs are all there is to go on, and the
        # width above is a proxy (twice the area over the perimeter), sharp enough
        # to find a zone nobody sized and not sharp enough to overrule a number
        # somebody entered. So a Size that actually refines the zone IS the
        # mitigation here, taken at its word; a Size at or above the global target
        # refines nothing and mesh.zone_size_not_finer already says so.
        if target is None or target <= 0:
            continue
        if declared is not None and 0 < declared < target:
            continue
        rows = width / target
        if rows >= _THIN_ZONE_MIN_ROWS:
            continue
        out.append(
            f"{label} is about {width:.3g} wide, which is {rows:.1f} element rows at "
            f"the global target element size ({target:g}, main "
            f"{_main_cell(ctx, 'target_size')}), and the zone "
            f"declares no Size of its own. A zone this thin cannot develop a "
            f"shear band, so the run does not fail on it -- it returns a factor of "
            f"safety that is too high, with nothing in the result to say the mesh "
            f"was the reason. {fix}")
    return out


# ---------------------------------------------------------------------------
# Family: transient seepage
#
# The storage rules are where the silence is worst: a blank Ss or Sy and an
# explicit ZERO both reach a transient run, and nothing but this rule refuses them.
# With Sy = 0 the phreatic surface tracks a falling pool instantly, which is the
# least conservative drawdown pore pressure the model can produce -- and nothing
# says a word.
# ---------------------------------------------------------------------------

@rule("tseep.time_unit_missing", ERROR, ("tseep",),
      "A transient run makes the time unit load-bearing, so it must be declared.")
def _tseep_time_unit(ctx):
    if ctx.tseep is None:
        return None
    unit = ctx.sd.get("time_unit")
    if unit is not None and str(unit).strip():
        return None
    return ("Time is blank, so this model declares no time unit, and a transient "
            "seepage run is defined. Conductivity is length/time, storage is "
            "1/length and every transient time is in that unit, so the run cannot be "
            "read without it. It is never guessed: a wrong time label is worse than "
            "none (Global parameters; main D9).")


@rule("tseep.storage_nonpositive", ERROR, ("tseep",),
      "Specific storage Ss (and specific yield Sy wherever the water table can move "
      "through the material) must be greater than zero.")
def _tseep_storage(ctx):
    # Sy is needed wherever the water table can move through a material: on every
    # material of a model with an exit face, and, on a model without one, on every
    # material carrying an unsaturated law, since the saturated-unsaturated solve
    # drains it too (Norm 873a, 2026-12-02). A blank material there is held
    # saturated and needs none.
    if ctx.tseep is None:
        return None
    from .seep import unsat_law_state
    unconfined = ctx.unconfined
    for i, m in ctx.seepage_materials():
        if not _pos(m.get("Ss")):
            yield (f"{ctx.mat_label(i)} has no specific storage: Ss is "
                   f"{_fmt(m.get('Ss'))} on a transient run. A zero removes the "
                   f"entire storage term where the material is saturated, and with "
                   f"Sy zero as well the residual storage floor collapses too and "
                   f"the time stepping no longer terminates {_AT_MAT}.")
        if _pos(m.get("Sy")):
            continue
        if unconfined:
            why = "this model is unconfined (an exit face is drawn)"
        elif unsat_law_state(m.get("unsat"), m.get("kr0"), m.get("h0"),
                             m.get("vg_a"), m.get("vg_n")) == "law":
            why = ("it carries an unsaturated law, so the water table can move "
                   "through it")
        else:
            continue
        yield (f"{ctx.mat_label(i)} has no specific yield: Sy is "
               f"{_fmt(m.get('Sy'))}, and {why}. With no drainable porosity the "
               f"water table follows the boundary INSTANTLY, so a falling pool "
               f"produces the least conservative pore pressures the model can "
               f"return -- silently {_AT_MAT}.")


@rule("tseep.retention_band_substituted", WARNING, ("tseep",),
      "h0 = 0 on a linear-front or Gardner material leaves no drainage band.")
def _tseep_retention_band(ctx):
    if ctx.tseep is None:
        return None
    for i, m in ctx.seepage_materials():
        model = str(m.get("unsat") or "lf").strip().lower()
        if model not in ("lf", "gard"):
            continue
        h0 = _num(m.get("h0"))
        if h0 is not None and h0 != 0.0:
            continue
        yield (f"{ctx.mat_label(i)} has h0 = {_fmt(m.get('h0'))} with "
               f"unsat = {model}. On a transient run the soil gives up its water "
               f"(Sy) over the pressure band h0 < psi < 0, and with h0 = 0 there is "
               f"no band: the soil gives up almost none of its water as the water "
               f"table falls, so the water table follows the boundary almost at "
               f"once. {_h0_advice(model)} {_AT_MAT}.")


def _h0_advice(model, kr_note=True):
    """What h0 means for the material's law, closing both h0 warnings.

    Gardner's conductivity takes a and n only, so on a Gardner material h0 sets the
    storage band alone; on a linear front it is also where kr reaches kr0.
    ``kr_note`` adds what h0 = 0 does to the linear-front conductivity."""
    if model == "gard":
        return ("Gardner's conductivity does not use h0; on a transient run h0 "
                "sets only this band. Enter h0 as the negative pressure head over "
                "which the material gives up its water")
    note = ("The conductivity also drops straight to kr0 at the water table. "
            if kr_note else "")
    return (f"{note}Enter h0 as the negative pressure head at which the material "
            f"reaches kr0")


@rule("tseep.retention_band_sign", WARNING, ("tseep",),
      "h0 entered positive on a linear-front or Gardner material leaves no "
      "drainage band at all.",
      fields=("h0",))
def _tseep_retention_band_sign(ctx):
    """h0 is a suction head, so it is negative; a positive one is a typed sign.

    The band the soil drains over is ``h0 < psi < 0``. Entered positive it is
    empty at every pressure, so the moisture capacity collapses to the residual
    floor everywhere above the phreatic surface and the material gives up its
    water as if it held almost none. Nothing else reports it: the exit-face
    parameter check asks a Gardner material for a and n only, and the steady rule
    that does ask a linear-front material for h0 < 0 runs only where an exit face
    is drawn, so a confined march reaches the stepper with the sign as typed.
    """
    if ctx.tseep is None:
        return None
    for i, m in ctx.seepage_materials():
        model = str(m.get("unsat") or "lf").strip().lower()
        if model not in ("lf", "gard"):
            continue
        h0 = _num(m.get("h0"))
        if h0 is None or h0 <= 0.0:
            continue
        extra = ("" if model == "gard" else
                 " The same sign carries into the conductivity curve, which drops "
                 "to kr0 at the phreatic surface and stays there.")
        yield (f"{ctx.mat_label(i)} has h0 = {h0:g} with unsat = {model}. h0 is a "
               f"suction head and belongs below zero: the band the soil drains "
               f"over is h0 < psi < 0, so a positive h0 leaves it empty and the "
               f"moisture capacity above the phreatic surface is the residual "
               f"floor alone -- a ten-thousandth of Sy/|h0| -- rather than "
               f"Sy/|h0| itself.{extra} {_h0_advice(model, kr_note=False)} "
               f"{_AT_MAT}.")


@rule("tseep.duration_invalid", ERROR, ("tseep",),
      "Duration must be present and greater than zero.")
def _tseep_duration(ctx):
    ts = ctx.tseep
    if ts is None:
        return None
    if _pos(ts.get("duration")):
        return None
    return (f"Duration is {_fmt(ts.get('duration'))}. A transient run needs a "
            f"positive duration -- it is the length of the run, and there is "
            f"deliberately no default {_AT_TSEEP}.")


@rule("tseep.save_interval", INFO, ("tseep",),
      "A blank Save interval defaults to duration/50; one above the duration "
      "saves nothing between.")
def _tseep_save_interval(ctx):
    ts = ctx.tseep
    if ts is None:
        return None
    dur = _num(ts.get("duration"))
    si = _num(ts.get("save_interval"))
    if si is None or si <= 0:
        if dur is None:
            return None
        return (f"Save interval is blank, so the run saves every {dur / 50:.6g} "
                f"(duration/50, 51 frames). This affects only which frames are "
                f"stored -- the time step is chosen adaptively and a coarse save "
                f"interval cannot coarsen the answer {_AT_TSEEP}.")
    if dur is not None and si > dur:
        return (WARNING,
                f"Save interval = {si:g} is longer than the Duration ({dur:g}), so "
                f"only the endpoint and the scheduled breakpoints are saved. A "
                f"stability run asking for an intermediate time would have to "
                f"re-run the analysis to reach it {_AT_TSEEP}.")
    return None


@rule("tseep.stage_times", ERROR, ("tseep", "rapid"),
      "Rapid-drawdown staging needs Stage 1 time and Stage 2 time, in that "
      "order.")
def _tseep_stage_times(ctx):
    ts = ctx.tseep
    if ts is None:
        # A steady rapid-drawdown model has no stage TIMES: its stage-2 state is the
        # second boundary set, read directly. Only a transient model interpolates.
        return None
    s1, s2 = _num(ts.get("stage_1")), _num(ts.get("stage_2"))
    rapid = "rapid" in ctx.analyses
    if s1 is None and s2 is None:
        if not rapid:
            return None            # a plain transient march needs no stage times
        return ("This is a rapid-drawdown run on a transient seepage model, so it "
                "needs Stage 1 time (the full pool) and Stage 2 time (the drawn-down "
                "state). Neither is set (Transient seepage; tseep sheet).")
    if s1 is None or s2 is None:
        missing = "Stage 1 time" if s1 is None else "Stage 2 time"
        return (f"{missing} is blank. Rapid-drawdown staging needs both stage times "
                f"-- one alone says nothing about which two states the drawdown runs "
                f"between {_AT_TSEEP}.")
    if s1 >= s2:
        return (f"Stage 1 time = {s1:g} is not earlier than Stage 2 time = {s2:g}. "
                f"The full-pool state must precede the drawn-down state. Today the "
                f"run completes and reports success; the ordering only "
                f"surfaces if the staging is invoked afterwards {_AT_TSEEP}.")
    dur = _num(ts.get("duration"))
    if dur is not None and s2 > dur:
        return (WARNING,
                f"Stage 2 time = {s2:g} is beyond the Duration ({dur:g}), so that "
                f"state is never reached and no frame is saved there {_AT_TSEEP}.")
    return None


@rule("tseep.save_times_beyond_duration", WARNING, ("tseep",),
      "A scheduled save time past the end of the run is never reached.")
def _tseep_save_times(ctx):
    ts = ctx.tseep
    if ts is None:
        return None
    dur = _num(ts.get("duration"))
    if dur is None:
        return None
    over = [t for t in (ts.get("save_times") or []) if _num(t) is not None
            and _num(t) > dur]
    if not over:
        return None
    return (f"{len(over)} extra save time(s) lie beyond the Duration ({dur:g}) -- "
            f"{', '.join(f'{_num(t):g}' for t in over[:4])}. The run stops at the "
            f"duration, so no frame is saved at those times {_AT_TSEEP}.")


@rule("tseep.initial_condition", INFO, ("tseep",),
      "The initial condition is a steady solve at the t = 0 boundary configuration.")
def _tseep_initial_condition(ctx):
    ts = ctx.tseep
    if ts is None:
        return None
    times = [t for t in (ts.get("times") or []) if _num(t) is not None]
    t0 = min(times) if times else None
    out = []
    for b in (ctx.seep_bc.get("specified_heads") or []) + \
             (ctx.seep_bc.get("specified_fluxes") or []):
        name = b.get("head", b.get("flux"))
        if not isinstance(name, str):
            continue
        if ctx.series_at_start(name) is None:
            out.append(
                f"Time series {name!r} has no value at the first time "
                f"({'t = %g' % t0 if t0 is not None else 'the start of the run'}), "
                f"so it holds flat at its first defined breakpoint until that point. "
                f"The initial condition is a steady solve at the t = 0 boundary "
                f"configuration, so give the driving series its t = 0 value to "
                f"control the state the transient run starts from {_AT_TSEEP}.")
    return out


@rule("seep.steady_reads_series_at_t0", INFO, ("seep",),
      "A steady run reads each series-bound boundary at its t = 0 value.")
def _steady_reads_series_at_t0(ctx):
    # Fires on the STEADY run only. A transient run inherits every seep rule
    # (analyses expansion), but there the series drive the march itself -- guard
    # on the exact analysis, not the expanded set.
    if ctx.analysis_name != "seep":
        return None
    bc = ctx.seep_bc
    names = [b.get("head") for b in bc.get("specified_heads") or []]
    names += [b.get("flux") for b in bc.get("specified_fluxes") or []]
    bound = list(dict.fromkeys(v for v in names if isinstance(v, str) and v.strip()))
    if not bound:
        return None
    parts = []
    for s in bound:
        v = ctx.series_at_start(s)
        parts.append(f"'{s}'" if v is None else f"'{s}' = {v:g}")
    listed = ", ".join(parts)
    return (f"Boundary values bound to a time series are read at their t = 0 "
            f"values for a steady run ({listed}) -- the initial-condition "
            f"snapshot, the same field a transient run starts from. The Log "
            f"states each reading {_AT_SEEPBC}.")


def _series_anchors(ctx, name):
    """A tseep series' own non-blank breakpoints as ``(times, values)``, the form
    :func:`xslope.seep._eval_series` reads, or ``None`` when it has none."""
    ts = ctx.tseep or {}
    vals = (ts.get("series") or {}).get(name)
    times = ts.get("times") or []
    if not vals:
        return None
    pairs = [(_num(t), _num(v)) for t, v in zip(times, vals)]
    pairs = [(t, v) for t, v in pairs if t is not None and v is not None]
    if not pairs:
        return None
    return [t for t, _v in pairs], [v for _t, v in pairs]


def _series_range_over_run(ctx, name):
    """``(lowest, highest)`` a tseep series reaches over the run, or ``None``.

    The series is piecewise linear on its anchors, so its extremes over [0, T] are
    among its values at t = 0 and t = T and its anchor values inside that span. T is
    the run's duration; without one, the last anchor time."""
    anchors = _series_anchors(ctx, name)
    if anchors is None:
        return None
    from .seep import _eval_series
    ta, va = anchors
    end = _num((ctx.tseep or {}).get("duration"))
    if end is None or end < 0.0:
        end = max(max(ta), 0.0)
    vals = [_eval_series(anchors, 0.0), _eval_series(anchors, end)]
    vals += [v for t, v in zip(ta, va) if 0.0 <= t <= end]
    return min(vals), max(vals)


def _head_level_range(ctx, block):
    """``(lowest, highest)`` level a specified-head block holds over the run: a
    constant as itself, a series over the run. ``None`` when it does not resolve."""
    head = block.get("head")
    if isinstance(head, str):
        return _series_range_over_run(ctx, head.strip())
    level = _num(head)
    return None if level is None else (level, level)


@rule("tseep.reservoir_face_above_level", INFO, ("seep",),
      "A reservoir face above its starting level is no-flow until the water "
      "reaches it.")
def _reservoir_above_level(ctx):
    out = []
    for n, b in enumerate(ctx.seep_bc.get("specified_heads") or []):
        if str(b.get("kind") or "").strip().lower() != "reservoir":
            continue
        pts = _coords(b.get("coords"))
        if not pts:
            continue
        top = max(p[1] for p in pts)
        head = b.get("head")
        level = _num(head)
        if level is None and isinstance(head, str):
            level = ctx.series_at_start(head)
            if level is None:
                continue
        if level is None or top <= level + 1e-9:
            continue
        if isinstance(head, str):
            out.append(f"Specified head #{n + 1} is a reservoir face rising to "
                       f"y = {top:g}, above its starting level ({level:g}). That is "
                       f"how a rising pool is modeled: the nodes above the water are "
                       f"no-flow until the water reaches them, are held at the level "
                       f"once it does, and become seepage-exit faces if the level "
                       f"later falls below them {_AT_SEEPBC}.")
        else:
            out.append(f"Specified head #{n + 1} is a reservoir face rising to "
                       f"y = {top:g}, above its level ({level:g}). A constant level "
                       f"never reaches the nodes above the water, so they are "
                       f"no-flow throughout the run: neither held at the level nor "
                       f"seepage-exit faces {_AT_SEEPBC}.")
    return out


@rule("tseep.reservoir_level_above_line", WARNING, ("seep",),
      "A reservoir level above the top of its line floods ground the line does "
      "not cover.")
def _reservoir_level_above_line(ctx):
    """The pool rises past the end of its boundary line onto open ground.

    A reservoir boundary holds only the nodes on its own polyline. Where the level
    over the run (the constant, or the series' maximum) climbs above the top of the
    line, the ground beyond the line is under water but carries no boundary
    condition, so it stays no-flow instead of being held at the reservoir level.
    Only ground reached from the line without climbing out of the water counts --
    ground beyond a crest above the level is not under this pool -- and ground on
    another head boundary of the set is governed by that boundary. A warning, not an
    error: a no-flow barrier on the upper slope (a liner, a berm, a wall) can be
    deliberate."""
    import math
    ground = _coords(ctx.sd.get("ground_surface"))
    if len(ground) < 2:
        return None
    heads = ctx.seep_bc.get("specified_heads") or []
    lines = [_coords(h.get("coords")) for h in heads]
    xs = [p[0] for p in ground]
    gys = [p[1] for p in ground]
    width = max(xs) - min(xs)
    tol = max(1e-12, 1e-6 * max(width, max(gys) - min(gys)))

    def _dist(pt, line):
        best = math.inf
        for (x1, y1), (x2, y2) in zip(line, line[1:]):
            dx, dy = x2 - x1, y2 - y1
            L2 = dx * dx + dy * dy
            u = 0.0 if L2 == 0.0 else max(0.0, min(1.0, ((pt[0] - x1) * dx
                                                        + (pt[1] - y1) * dy) / L2))
            best = min(best, math.hypot(pt[0] - x1 - u * dx, pt[1] - y1 - u * dy))
        return best

    # The ground sampled along its length, in order: every ground vertex, every
    # head-line vertex that lies on it, and points between, so a stretch the head
    # lines leave uncovered is seen however short its segment is, and is reported
    # from where a line ends. Built only once a reservoir level is found above its
    # line.
    cache = {}
    vertices = [v for ln in lines for v in ln]

    def _samples():
        if "pts" not in cache:
            pts_ = []
            for (x1, y1), (x2, y2) in zip(ground, ground[1:]):
                fs = {k / 40.0 for k in range(40)}
                seg = [(x1, y1), (x2, y2)]
                dx, dy = x2 - x1, y2 - y1
                L2 = dx * dx + dy * dy
                for v in vertices:
                    if L2 > 0.0 and _dist(v, seg) <= tol:
                        f = ((v[0] - x1) * dx + (v[1] - y1) * dy) / L2
                        if 0.0 <= f < 1.0:
                            fs.add(f)
                for f in sorted(fs):
                    pts_.append((x1 + f * dx, y1 + f * dy))
            pts_.append(ground[-1])
            cache["pts"] = pts_
            cache["on_head"] = [any(len(ln) >= 2 and _dist(p, ln) <= tol
                                    for ln in lines) for p in pts_]
        return cache["pts"], cache["on_head"]

    out = []
    for n, b in enumerate(heads):
        if str(b.get("kind") or "").strip().lower() != "reservoir":
            continue
        pts = lines[n]
        if len(pts) < 2:
            continue
        rng = _head_level_range(ctx, b)
        if rng is None:
            continue
        high = rng[1]
        top = max(p[1] for p in pts)
        fence = 1e-3 * max(max(gys) - min(gys), high - min(gys), 0.0)
        if high - top <= max(fence, 1e-9):
            continue
        samples, on_head = _samples()
        seeds = [i for i, p in enumerate(samples) if _dist(p, pts) <= tol]
        if not seeds:
            continue
        # Walk out from the line both ways while the ground stays under the water.
        flooded = set()
        for start, step in ((min(seeds), -1), (max(seeds), 1)):
            i = start
            while 0 <= i < len(samples) and samples[i][1] < high - fence:
                flooded.add(i)
                i += step
        bare = sorted(i for i in flooded if not on_head[i])
        if not bare:
            continue
        # The stretch runs from the last covered point before it to the first
        # covered (or dry) point after it.
        span = set(bare) | {j for i in bare for j in (i - 1, i + 1)
                            if 0 <= j < len(samples)}
        x_lo = min(samples[i][0] for i in span)
        x_hi = max(samples[i][0] for i in span)
        when = ("" if not isinstance(b.get("head"), str)
                else f" (the highest value of series '{b['head'].strip()}' over "
                     f"the run)")
        out.append(f"Specified head #{n + 1} is a reservoir whose level reaches "
                   f"{high:g}{when}, above the top of its line (y = {top:g}), and the "
                   f"ground surface from x = {x_lo:.6g} to x = {x_hi:.6g} lies below "
                   f"that level with no head boundary on it. That ground is under "
                   f"water but stays no-flow: it is not held at the reservoir level. "
                   f"Extend the reservoir line over it, unless a no-flow barrier "
                   f"there is intended {_AT_SEEPBC}.")
    return out


def _bc_node_tolerance(ctx):
    """The distance within which a mesh node belongs to a boundary polyline, as
    :func:`xslope.seep.build_seep_data` binds it, or ``None``.

    Read off the mesh this run will use when one is attached; without a mesh, the
    same fraction of the domain's larger dimension (the mesh spans the domain)."""
    import numpy as np
    from .seep import bc_node_tolerance
    mesh = ctx.mesh
    nodes = mesh.get("nodes") if isinstance(mesh, dict) else None
    if nodes is not None:
        try:
            nodes = np.asarray(nodes, dtype=float)
            if nodes.ndim == 2 and len(nodes) >= 3:
                return float(bc_node_tolerance(nodes))
        except (TypeError, ValueError):
            pass
    from .seep import BC_NODE_TOL_FRAC
    dom = ctx.domain
    try:
        x0, y0, x1, y1 = (float(v) for v in dom.bounds)
    except (AttributeError, TypeError, ValueError):
        return None
    if max(x1 - x0, y1 - y0) <= 0.0:
        return None
    return BC_NODE_TOL_FRAC * max(x1 - x0, y1 - y0)


def _zone_edges(ctx):
    """Every edge a mesh node can lie on: the outline of the section and the edges
    of each zone (a head line along the top of an internal drain zone lies on mesh
    nodes too). ``None`` where the model has no section yet."""
    from shapely.geometry import LineString
    from shapely.ops import unary_union
    dom = ctx.domain
    if dom is None:
        return None
    try:
        from .mesh import get_material_polygons
        rings = []
        for p in get_material_polygons(ctx.sd):
            c = list(p["coords"] if isinstance(p, dict) else p)
            rings.append(LineString(c + [tuple(c[0])]))
        return unary_union([dom.boundary] + rings)
    except Exception:
        return getattr(dom, "boundary", None)


def _worst_offset(edge, coords):
    """``(distance, point)`` for the point or segment midpoint of a line farthest
    from ``edge``."""
    from shapely.geometry import Point
    pts = list(coords) + [((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
                          for a, b in zip(coords, coords[1:])]
    return max((edge.distance(Point(p)), p) for p in pts)


def _seep_bc_lines(ctx):
    """``(set number, kind, index, name, points)`` for each boundary-condition line
    of both seepage sets: ``kind`` is ``head``, ``flux`` or ``exit``."""
    from .seep import exit_faces
    out = []
    for n_set, bc in ((1, ctx.seep_bc), (2, ctx.sd.get("seepage_bc2") or {})):
        for n, b in enumerate(bc.get("specified_heads") or []):
            out.append((n_set, "head", n,
                        f"Specified head #{n + 1} (head {b.get('head')})",
                        _coords(b.get("coords"))))
        for n, b in enumerate(bc.get("specified_fluxes") or []):
            out.append((n_set, "flux", n, f"Specified flux #{n + 1}",
                        _coords(b.get("coords"))))
        pieces = exit_faces(bc)
        for n, piece in enumerate(pieces):
            out.append((n_set, "exit", n,
                        "The exit face" if len(pieces) == 1 else f"Exit face #{n + 1}",
                        _coords(piece)))
    return out


def _seep_bc_lines_off_edges(ctx):
    """The lines of :func:`_seep_bc_lines` that leave the zone edges, each with its
    largest offset and where that is: ``(set number, kind, index, name, points,
    distance, (x, y))``. What the rule reports and what its remedy moves."""
    tol = _bc_node_tolerance(ctx)
    edge = _zone_edges(ctx)
    if edge is None or tol is None:
        return []
    out = []
    for n_set, kind, n, name, c in _seep_bc_lines(ctx):
        if not c or not all(math.isfinite(v) for q in c for v in q):
            continue   # not numbers: other rules report it
        if all(math.hypot(x - c[0][0], y - c[0][1]) <= tol for x, y in c):
            # One point, seep.bc_polyline_too_short's: a head given as one point
            # is held wherever it lies in the model, off the zone edges too.
            continue
        try:
            d, p = _worst_offset(edge, c)
        except Exception:
            continue
        if d > tol:
            out.append((n_set, kind, n, name, c, d, p))
    return out


@rule("seep.bc_line_off_boundary", WARNING, ("seep",),
      "A boundary-condition line that leaves the zone edges binds no nodes where "
      "it is off them.",
      remedy="move_seep_bc_to_edge")
def _seep_bc_off_boundary(ctx):
    """A head, exit-face, or flux line with a vertex or segment off the edges of the
    zones (the model boundary and the boundaries between zones). A mesh node takes a line's condition only where the line passes
    through it (to coordinate round-off), so the stretch off the boundary binds
    nothing: a head line ending at 138.3 where the face corner is 138.333 holds
    only the nodes at its foot. Reported with the largest offset and where it is."""
    return [f"{name} runs up to {d:.3g} off the zone edges, near "
            f"({p[0]:.6g}, {p[1]:.6g}). A node takes the condition only "
            f"where the line passes through it, so the nodes along that "
            f"stretch carry none. Put the line's points on the zone "
            f"vertices {_AT_SEEPBC if n_set == 1 else _AT_SEEPBC2}."
            for n_set, _kind, _n, name, _c, d, p in _seep_bc_lines_off_edges(ctx)]


@rule("seep.head_line_above_water", WARNING, ("seep",),
      "A plain head line along the ground that is partly dry holds the dry part "
      "in suction.")
def _head_line_above_water(ctx):
    """A plain ``head`` line on the ground surface that the water leaves partly dry.

    A ``head`` boundary holds every node of its line at the level, at all times.
    Where part of the line along the ground surface stands above the water, those
    nodes are held at the water level in suction, which draws water out of the
    slope. The rule reads only the part of each line that lies along the ground --
    within the distance at which build_seep_data binds a node to a line, and
    without the near-vertical segments at the two ends of the ground line, which
    are model sides -- so a model side running down through the soil, held at a
    uniform head as the still water condition, is left alone. It fires when that
    part is under water at some time in the run (a point below the highest level)
    and dry at some time (a point above the lowest level); "level" is the constant,
    or the series over the whole run. A line entirely above every level (a
    specified-suction boundary), a line entirely under water at every level (a
    reservoir floor), and a set solved fully saturated (a steady set with no exit
    face, no reservoir boundary and no material carrying an unsaturated law, so
    nothing desaturates and y need not be elevation) are not reported. Differences
    within 1e-3 of the model height are coordinate round-off -- the fence the water-load derivation applies to pool
    depths (``water.POOL_MIN_DEPTH_FRAC``) -- and are ignored."""
    from .water import POOL_MIN_DEPTH_FRAC
    ground = _coords(ctx.sd.get("ground_surface"))
    if len(ground) < 2:
        return None
    tol = _bc_node_tolerance(ctx)
    if tol is None:
        return None
    gys = [p[1] for p in ground]
    # A run of near-vertical segments at either END of the ground line is a model
    # side -- the soil continues beyond it -- folded into the ground line, so a
    # uniform head down it is still water, not a face. Near-vertical means steeper
    # than 1H:20V (|dx| <= 0.05 |dy|): a side drawn vertical, or off vertical by a
    # transcription offset such as 0.13 over 30.66, is left out, while any real
    # cut or embankment face (1H:1V, or even a 1H:10V rock cut) is read. The same
    # segments in the interior of the line are exposed faces and are read.
    def _steep(a, b):
        return abs(b[0] - a[0]) <= 0.05 * abs(b[1] - a[1])

    while len(ground) >= 2 and _steep(ground[0], ground[1]):
        ground = ground[1:]
    while len(ground) >= 2 and _steep(ground[-2], ground[-1]):
        ground = ground[:-1]
    if len(ground) < 2:
        return None
    dom = ctx.domain
    try:
        height = max(float(dom.bounds[3]) - float(dom.bounds[1]), max(gys) - min(gys))
    except (AttributeError, TypeError, ValueError, IndexError):
        height = max(gys) - min(gys)
    eps = POOL_MIN_DEPTH_FRAC * height if height > 0 else 0.0

    def _dist(pt):
        best = math.inf
        for (x1, y1), (x2, y2) in zip(ground, ground[1:]):
            dx, dy = x2 - x1, y2 - y1
            L2 = dx * dx + dy * dy
            u = 0.0 if L2 == 0.0 else max(0.0, min(1.0, ((pt[0] - x1) * dx
                                                        + (pt[1] - y1) * dy) / L2))
            best = min(best, math.hypot(pt[0] - x1 - u * dx, pt[1] - y1 - u * dy))
        return best

    def _on_ground(line, levels):
        """The points of a polyline that lie along the ground surface, in runs
        longer than a touch (a line that only meets the ground at a corner). The
        places the line crosses each of ``levels`` are among them, so the dry
        stretch is reported from where the water meets the line."""
        pts = []
        for (x1, y1), (x2, y2) in zip(line, line[1:]):
            fs = {k / 50.0 for k in range(50)}
            for lv in levels:
                if y1 != y2 and min(y1, y2) < lv < max(y1, y2):
                    fs.add((lv - y1) / (y2 - y1))
            for f in sorted(fs):
                pts.append((x1 + f * (x2 - x1), y1 + f * (y2 - y1)))
        pts.append(line[-1])
        near = [_dist(p) <= tol for p in pts]
        kept, run = [], []
        for p, on in zip(pts + [None], near + [False]):
            if on:
                run.append(p)
                continue
            if len(run) >= 2:
                length = sum(math.hypot(b[0] - a[0], b[1] - a[1])
                             for a, b in zip(run, run[1:]))
                if length > 2.0 * tol:
                    kept += run
            run = []
        return kept

    from .seep import unsat_law_state
    has_law = any(unsat_law_state(m.get("unsat"), m.get("kr0"), m.get("h0"),
                                  m.get("vg_a"), m.get("vg_n")) == "law"
                  for _i, m in ctx.seepage_materials())
    for which, at in ((1, _AT_SEEPBC), (2, _AT_SEEPBC2)):
        bc = ctx.sd.get("seepage_bc" if which == 1 else "seepage_bc2") or {}
        heads = bc.get("specified_heads") or []
        # A steady solve is saturated throughout only where nothing in it can
        # desaturate: no exit face, no reservoir (whose face can become one), and
        # no material carrying an unsaturated law (see seep_flow_regime). A
        # transient march (set 1 of a model with a tseep sheet) is variably
        # saturated always.
        from .seep import exit_faces
        unconfined = (bool(exit_faces(bc))
                      or any(str(h.get("kind") or "").strip().lower() == "reservoir"
                             for h in heads)
                      or has_law
                      or (which == 1 and ctx.tseep is not None))
        if not unconfined:
            continue
        for n, b in enumerate(heads):
            if str(b.get("kind") or "head").strip().lower() == "reservoir":
                continue
            line = _coords(b.get("coords"))
            if len(line) < 2:
                continue
            rng = _head_level_range(ctx, b)
            if rng is None:
                continue
            low, high = rng
            pts = _on_ground(line, (low, high))
            if not pts:
                continue
            ys = [p[1] for p in pts]
            if not (min(ys) < high - eps and max(ys) > low + eps):
                continue
            dry = [p for p in pts if p[1] >= low]
            x_lo, x_hi = min(p[0] for p in dry), max(p[0] for p in dry)
            head = b.get("head")
            if isinstance(head, str):
                level = (f"the lowest level of series '{head.strip()}' over the "
                         f"run ({low:g})")
            else:
                level = f"its level ({low:g})"
            label = (f"Specified head #{n + 1}" if which == 1
                     else f"Specified head #{n + 1} of set 2")
            yield (f"{label} is a plain head line on the ground surface, and from "
                   f"x = {x_lo:.6g} to x = {x_hi:.6g} it rises to y = {max(ys):g}, "
                   f"above {level}. A head boundary holds every node of its line "
                   f"at the level at all times, so that dry part is held at the "
                   f"water level, in suction, which draws water out of the slope. "
                   f"If the line is a reservoir or pool face, give it the "
                   f"reservoir type: the face above the water is then no-flow "
                   f"until the water has covered it, and an exit face once the "
                   f"water falls back below it. Otherwise end the line at the "
                   f"water level {at}.")


# ---------------------------------------------------------------------------
# Family: rapid drawdown
#
# Rapid drawdown inherits every limit-equilibrium rule and adds a second water
# state and a multi-stage strength envelope. Its characteristic failure is not a
# crash: a missing stage-2 water source reads as u2 = 0, which is a pore pressure
# that vanished at the moment of drawdown, and the factor of safety comes back
# HIGH. Every ERROR here is on that unconservative side.
# ---------------------------------------------------------------------------

@rule("rapid.stage2_water_missing", ERROR, ("rapid",),
      "Each pore-pressure option needs its own stage-2 source.")
def _rapid_stage2_water(ctx):
    out = []
    piezo_mats = [ctx.mat_label(i) for i, m in ctx.pore_pressure_materials()
                  if str(m.get("u") or "").strip().lower() == "piezo"]
    if piezo_mats and len(ctx.piezo2) < 2:
        out.append(
            f"{piezo_mats[0]} takes pore pressure from a piezometric line, so this "
            f"rapid-drawdown run needs Piezometric Line 2 for the drawn-down pool. "
            f"It carries fewer than two points, and the stage-2 pore pressure would "
            f"read zero everywhere -- a drawdown that removed the water AND its "
            f"pressure, and a factor of safety that is too high (Piezometric lines, "
            f"Line 2; piezo sheet).")
    seep_mats = [ctx.mat_label(i) for i, m in ctx.pore_pressure_materials()
                 if str(m.get("u") or "").strip().lower() == "seep"]
    # Two named instants of a transient march ARE the two staged fields: the run
    # writes the stage_1 and stage_2 frames into seep_u / seep_u2 before the solver
    # starts, which is the file pair's in-memory equivalent and the whole point of
    # coupling a drawdown to a march. One instant is not -- that supplies stage 1
    # only -- so the requirement stands unless both are named.
    staged_2 = len(ctx.seep_frame_times) >= 2
    if seep_mats and ctx.sd.get("seep_u2") is None and not staged_2:
        out.append(
            f"{seep_mats[0]} takes pore pressure from a seepage solution, so this "
            f"rapid-drawdown run needs the drawn-down field '{{base}}_seep2.csv' "
            f"beside the .xlsx. It is not loaded, and the stage-2 pore pressure "
            f"would read zero everywhere.")
    return out


@rule("rapid.stage2_bc_ignored", WARNING, ("rapid",),
      "On the transient-staged route boundary set 2 supplies nothing: both stages "
      "come from the transient run.")
def _rapid_stage2_bc_ignored(ctx):
    """Boundary set 2 left on a file whose drawdown is taking both stages from a march.

    The two routes disagree about what the drawn-down state IS, and only one of them
    can be right for a given run. On the transient-staged route the pool is a
    schedule and the drawn-down state is where that schedule has got to at the
    stage-2 time; boundary set 2 is a separate, constant-head statement of a
    drawn-down state that this run neither solves nor reads. Left on the file it is
    silent -- the run is correct without it -- but it is the obvious thing to edit
    when the answer is not what the modeller expected, and editing it changes
    nothing.
    """
    if not ctx.staged_drawdown:
        return None
    bc2 = ctx.sd.get("seepage_bc2") or {}
    if not (bc2.get("specified_heads") or bc2.get("specified_fluxes")):
        return None
    t2 = ctx.staged_stage2_time
    unit = str(ctx.sd.get("time_unit") or "").strip()
    when = ("the stage-2 time" if t2 is None
            else f"t = {_fmt(t2)}" + (f" {unit}" if unit else ""))
    n_h, n_f, _n_e = ctx.bc_counts(2)
    return (f"Boundary set 2 carries {n_h} specified head(s) and {n_f} specified "
            f"flux(es), but this rapid drawdown reads BOTH its stages from the "
            f"transient seepage analysis: the drawn-down pool and pore pressures come from the "
            f"pool schedule at {when}, on boundary set 1. Set 2 is ignored and "
            f"editing it changes nothing. Clear it, or run the two-steady route -- "
            f"clear the Stage 1 / Stage 2 times {_AT_TSEEP} and solve set 2 on its "
            f"own -- to make it the drawn-down state {_AT_SEEPBC2}.")


@rule("rapid.pool_static_between_stages", WARNING, ("rapid",),
      "On the transient-staged route the pool has to fall between the stage times, "
      "or both stages read the full pool.")
def _rapid_pool_static(ctx):
    """A staged drawdown whose boundary set 1 states the same pool at both instants.

    On the transient-staged route the drawdown IS the pool schedule: stage 1 is
    boundary set 1 as the schedule stands at the stage-1 time and stage 2 is the
    same boundary set at the stage-2 time. Nothing else lowers the water. So a
    reservoir head left as a fixed number, or bound to a series that is flat across
    the two instants, does not describe a drawdown at all -- the march runs, both
    frames come back, and the two stages are the same state. The answer is the
    full-pool factor of safety wearing a drawdown's name, which is the
    unconservative direction and reads as a perfectly ordinary result.

    Only boundary set 1 is measured, because on this route it is the only set read
    (see :func:`_rapid_stage2_bc_ignored`), and only blocks drawn ON the ground
    surface count as a pool -- the same reading ``water.bc_pool_levels`` gives the
    load derivation, so the rule and the water the run actually applies cannot
    disagree.
    """
    if not ctx.staged_drawdown:
        return None
    t1, t2 = ctx.staged_stage1_time, ctx.staged_stage2_time
    if t1 is None or t2 is None:
        return None
    from .water import bc_pool_levels           # local: water.py is a heavy import
    ground = ctx.sd.get("ground_surface")
    p1 = bc_pool_levels(ctx.seep_bc, ground, ctx.sd, t1)
    p2 = bc_pool_levels(ctx.seep_bc, ground, ctx.sd, t2)
    if not p1 or len(p1) != len(p2):
        return None            # nothing states a pool, or the two readings do not pair
    height = ctx.slope_height or 1.0
    tol = max(1e-9, 1e-4 * height)
    if any(a[0] - b[0] > tol for a, b in zip(p1, p2)):
        return None            # some pool falls -- this run has a drawdown in it
    top1, _anchors, label = max(p1, key=lambda e: e[0])
    top2 = max(e[0] for e in p2)
    unit = str(ctx.sd.get("time_unit") or "").strip()
    unit = f" {unit}" if unit else ""
    return (f"The pool stands at elevation {top1:g} at the stage-1 time "
            f"(t = {_fmt(t1)}{unit}) and at {top2:g} at the stage-2 time "
            f"(t = {_fmt(t2)}{unit}): it does not fall between them. This rapid "
            f"drawdown reads BOTH its stages from the transient seepage analysis, so nothing "
            f"else lowers the water -- the run never lowers the pool, and the "
            f"drawdown answer is the full-pool state read twice, which is too high. "
            f"Bind {label.split(' at elevation')[0]}'s Value to a time series "
            f"that falls across the two stage times {_AT_SEEPBC}, and give the "
            f"series the levels it holds at each of them {_AT_TSEEP}.")


@rule("rapid.ru_has_no_stage2", WARNING, ("rapid",),
      "u = ru has no post-drawdown variant: the pore pressure does not change.")
def _rapid_ru(ctx):
    named = [ctx.mat_label(i) for i, m in ctx.pore_pressure_materials()
             if str(m.get("u") or "").strip().lower() == "ru"]
    if not named:
        return None
    return (f"{named[0]} uses u = ru, which has no staged variant: the engine "
            f"carries the same pore pressure into stage 2, so drawdown does not "
            f"change the pore pressure in that material at all. Use u = piezo with "
            f"Piezometric Line 2, or u = seep with a drawn-down field {_AT_MAT}.")


@rule("rapid.dloads2_missing", ERROR, ("rapid",),
      "The stage-2 distributed loads carry the post-drawdown water load.")
def _rapid_dloads2(ctx):
    if ctx.sd.get("dloads2"):
        return None
    if ctx.water_loads_mode != "manual":
        return None            # in auto mode the engine derives the stage-2 load
    return ("The stage-2 distributed loads are empty, so the post-drawdown water "
            "load is zero. A rapid-drawdown run needs the stage-2 load: with the "
            "reservoir load simply absent the slope is analyzed as though the water "
            "vanished without ever having pressed on it. Enter zero loads "
            "deliberately if the pool drains completely (Distributed loads, Set 2; "
            "dloads (2) sheet).")


def _d_psi_materials(ctx):
    """``(index, material)`` for the rows whose d and psi an engine reads: the
    option = mc materials a failure surface can cross. The slicer gives every
    other option d = psi = 0 (an undrained cp or ratio row keeps its own
    strength, pow and hb are refused), and the template and Studio gray the two
    cells there, so a value left in them is read by nothing and must not decide
    a finding the user cannot clear."""
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() == "mc":
            yield i, m


@rule("rapid.d_psi_incomplete", ERROR, ("rapid",),
      "The Kc = 1 envelope needs BOTH d and psi.")
def _rapid_d_psi(ctx):
    for i, m in _d_psi_materials(ctx):
        d, psi = _num(m.get("d")), _num(m.get("psi"))
        d = 0.0 if d is None else d
        psi = 0.0 if psi is None else psi
        if (d != 0.0) == (psi != 0.0):
            continue
        have, missing = ("d", "psi") if d != 0.0 else ("psi", "d")
        yield (f"{ctx.mat_label(i)} carries {have} but not {missing}. The "
               f"Kc = 1 envelope (d, psi) needs both, and a material with "
               f"only one of them is silently treated as free-draining: it keeps "
               f"its drained c/f through stage 2, which in one test case was "
               f"worth +12.8% on the factor of safety. Fill both, or clear both to "
               f"declare the material free-draining {_AT_MAT}.")


@rule("rapid.no_low_k_material", ERROR, ("rapid",),
      "Rapid drawdown needs at least one material with a Kc = 1 envelope.")
def _rapid_no_low_k(ctx):
    if not list(ctx.strength_materials()):
        return None
    if any((_num(m.get("d")) or 0.0) != 0.0 or (_num(m.get("psi")) or 0.0) != 0.0
           for _, m in _d_psi_materials(ctx)):
        return None
    return ("No Mohr-Coulomb (option = mc) material carries the d / psi pair, so "
            "there is no low-permeability material for the three-stage procedure "
            "to work on and the run is refused. Enter d and psi for the mc "
            "materials that do not drain during drawdown (Materials table; mat "
            "sheet).")


@rule("rapid.free_draining_materials", WARNING, ("rapid",),
      "A material with no d/psi keeps its drained strength through stage 2.")
def _rapid_free_draining(ctx):
    # Counted over the mc rows only, which are the only ones the procedure gives
    # a stage-2 strength from d and psi: a cp or ratio row is undrained by its
    # own option and keeps that strength through every stage (rapid_drawdown
    # finds no d or psi on its slices), so it is neither free-draining nor a
    # low-permeability row here, whatever its grayed d and psi cells hold.
    mats = list(_d_psi_materials(ctx))
    if not mats:
        return None
    free = [ctx.mat_label(i) for i, m in mats
            if (_num(m.get("d")) or 0.0) == 0.0 and (_num(m.get("psi")) or 0.0) == 0.0]
    if not free or len(free) == len(mats):
        return None            # none, or all -- the all case is its own ERROR
    return (f"{len(free)} of {len(mats)} Mohr-Coulomb (option = mc) material(s) a "
            f"failure surface can cross carry no d / psi and are treated as "
            f"free-draining through the drawdown, keeping their drained strength: "
            f"{free[0]}"
            + (f" and {len(free) - 1} other(s)" if len(free) > 1 else "")
            + f" {_AT_MAT}.")


# INFO, not WARNING: d and psi on a cp or ratio row are an input nothing reads
# (the slicer zeroes them), and the template and Studio gray the two cells there,
# so a Studio user cannot clear them. A warning nobody can act on is noise.
@rule("rapid.cp_ignores_d_psi", INFO, ("rapid",),
      "An undrained (option = cp) material cannot also carry a Kc = 1 envelope.")
def _rapid_cp(ctx):
    for i, m in ctx.strength_materials():
        opt = str(m.get("option") or "").strip().lower()
        if opt not in ("cp", "ratio"):
            continue
        if (_num(m.get("d")) or 0.0) == 0.0 and (_num(m.get("psi")) or 0.0) == 0.0:
            continue
        yield (f"{ctx.mat_label(i)} uses option = {opt}, so its d / psi are set to "
               f"zero for the drawdown: an undrained material does not take its "
               f"stage-2 strength from d and psi, whatever the materials table "
               f"says. The stage-2 strength is its option's own "
               f"{_AT_MAT}.")


@rule("rapid.curved_envelope_unsupported", ERROR, ("rapid",),
      "option = pow and option = hb are not supported in rapid drawdown.")
def _rapid_curved(ctx):
    for i, m in ctx.strength_materials():
        opt = str(m.get("option") or "").strip().lower()
        if opt not in ("pow", "hb"):
            continue
        name = "power-curve" if opt == "pow" else "Hoek-Brown"
        yield (f"{ctx.mat_label(i)} uses option = {opt} ({name}), which rapid "
               f"drawdown does not support: the staged procedure overwrites each "
               f"slice's c and f, and the curved envelope computes them itself. "
               f"The two would clobber each other, so the run is refused "
               f"{_AT_MAT}.")


@rule("rapid.pool_rises", ERROR, ("rapid",),
      "The drawn-down pool cannot stand higher than the full pool.")
def _rapid_pool_rises(ctx):
    p1, p2 = ctx.piezo, ctx.piezo2
    if len(p1) < 2 or len(p2) < 2:
        return None
    if _monotonic_x(p1) == "mixed" or _monotonic_x(p2) == "mixed":
        return None            # the ordering rules report that; measuring would lie
    worst, where = 0.0, None
    for x in sorted({p[0] for p in p1} | {p[0] for p in p2}):
        y1, y2 = _y_at(p1, x), _y_at(p2, x)
        if y1 is None or y2 is None:
            continue
        if y2 - y1 > worst:
            worst, where = y2 - y1, x
    height = ctx.slope_height or 1.0
    if where is None or worst <= max(1e-9, 1e-4 * height):
        return None
    return (f"Piezometric Line 2 stands {worst:.4g} ABOVE Line 1 near "
            f"x = {where:.6g}. Line 2 is the drawn-down pool and Line 1 the full "
            f"pool, so the post-drawdown water cannot be higher. Check the two lines "
            f"have not been entered the wrong way round {_AT_PIEZO}.")


@rule("rapid.stage2_water_without_load", WARNING, ("rapid",),
      "Stage-2 water standing above the ground needs a stage-2 distributed load.",
      remedy="add_ponded_water_load")
def _rapid_stage2_ponded(ctx):
    if ctx.water_loads_mode != "manual":
        return None            # auto mode derives the stage-2 load from the pool
    pz, gs = ctx.piezo2, ctx.ground
    if len(pz) < 2 or len(gs) < 2:
        return None
    if _monotonic_x(gs) == "mixed" or _monotonic_x(pz) == "mixed":
        return None
    wet, depth = [], 0.0
    for x in sorted({p[0] for p in pz} | {p[0] for p in gs}):
        yp, yg = _y_at(pz, x), _y_at(gs, x)
        if yp is None or yg is None:
            continue
        if yp - yg > 1e-9:
            wet.append(x)
            depth = max(depth, yp - yg)
    if not wet:
        return None
    a, b = min(wet), max(wet)
    height = ctx.slope_height or 0.0
    if b - a <= 0.0 or depth < max(1e-9, 1e-4 * height):
        return None
    for _, pts in ctx.dload_blocks(2):
        ext = _extent(pts)
        if ext and ext[0] <= b and ext[1] >= a:
            return None
    return (f"Piezometric Line 2 rises up to {depth:.3g} above the ground surface "
            f"between x = {a:.6g} and x = {b:.6g}, but no stage-2 distributed load "
            f"covers that reach. The drawn-down pool still presses on the slope, and "
            f"stage 2 is missing its weight {_AT_DLOADS2}.")


@rule("rapid.stage2_load_repeats_stage1", WARNING, ("rapid",),
      "A stage-2 load equal to stage 1 while the pool dropped is the copied-set "
      "error.")
def _rapid_stage2_repeat(ctx):
    if ctx.water_loads_mode != "manual":
        return None
    p1, p2 = ctx.piezo, ctx.piezo2
    if len(p1) < 2 or len(p2) < 2:
        return None
    if not ctx.sd.get("dloads") or not ctx.sd.get("dloads2"):
        return None
    # How far the pool actually fell, measured where both lines are defined.
    drops = []
    for x in sorted({p[0] for p in p1} | {p[0] for p in p2}):
        y1, y2 = _y_at(p1, x), _y_at(p2, x)
        if y1 is not None and y2 is not None:
            drops.append(y1 - y2)
    if not drops:
        return None
    fall = max(drops)
    height = ctx.slope_height or 1.0
    if fall <= max(1e-9, 0.01 * height):
        return None            # the pool did not meaningfully move
    r1, r2 = ctx.dload_resultant(1), ctx.dload_resultant(2)
    if r1 <= 0:
        return None
    if abs(r2 - r1) > 0.02 * r1:
        return None
    return (f"The stage-2 distributed loads carry the same resultant as stage 1 "
            f"({r2:.6g} against {r1:.6g}) while Piezometric Line 2 sits up to "
            f"{fall:.4g} below Line 1. The reservoir that drained is still pressing "
            f"on the slope at full height -- the usual cause is a stage-2 set copied "
            f"from stage 1 and never re-drawn {_AT_DLOADS2}.")


# ---------------------------------------------------------------------------
# Family: two-stage seismic
#
# The two-stage pseudostatic analysis (advanced.seismic_two_stage; Duncan, Wright
# & Brandon 2014, Sec. 10.4.2) inherits every limit-equilibrium rule. Its stage 2
# gives every slice in a material with d and psi an undrained strength from the
# stage 1 stresses, so it needs the same Kc = 1 envelope rapid drawdown does and
# refuses the curved envelopes for the same reason; and it is a pseudostatic
# analysis, so a model with no seismic coefficient is worth a word.
# ---------------------------------------------------------------------------

def _has_d_psi(m):
    return (_num(m.get("d")) or 0.0) != 0.0 or (_num(m.get("psi")) or 0.0) != 0.0


@rule("seismic2.no_low_k_material", ERROR, ("seismic2",),
      "The two-stage seismic analysis needs at least one material with a Kc = 1 "
      "envelope.")
def _seismic2_no_low_k(ctx):
    # The pair counts on an mc row only (_d_psi_materials): a d or psi left in a
    # cp or ratio row's grayed cells is read by nothing and gives no slice a
    # stage 2 strength.
    mats = list(ctx.strength_materials())
    if not mats or any(_has_d_psi(m) for _, m in _d_psi_materials(ctx)):
        return None
    opts = [str(m.get("option") or "").strip().lower() for _, m in mats]
    undrained = sorted({o for o in opts if o in ("cp", "ratio")})
    n_mc = opts.count("mc")
    if not undrained:
        return ("No material carries the d / psi pair, so stage 2 has no undrained "
                "strength to give any slice, and the two-stage analysis would only "
                "repeat a single-stage pseudostatic analysis with drained strengths. "
                "Enter d and psi for the materials that do not drain during the "
                "earthquake, or clear Two-stage seismic to run the single-stage "
                f"analysis {_AT_MAT}.")
    # A cp or ratio material is undrained already: advanced.seismic_two_stage gives
    # it the same strength in both stages (times the stage 2 strength factor), and
    # its d / psi are never read (seismic2.cp_ignores_d_psi). Only an mc material
    # takes a stage 2 strength from d and psi.
    n_und = sum(o in undrained for o in opts)
    which = " or ".join(undrained)
    und = (f"The material with option = {which} is undrained already: its option "
           f"gives it" if n_und == 1 else
           f"The materials with option = {which} are undrained already: their option "
           f"gives them")
    mc = ("" if not n_mc else
          ", and the material with option = mc keeps its drained strength"
          if n_mc == 1 else
          ", and the materials with option = mc keep their drained strength")
    todo = ("Enter d and psi for the mc materials that do not drain during the "
            "earthquake, or clear Two-stage seismic to run the single-stage analysis"
            if n_mc else
            "Clear Two-stage seismic to run the single-stage analysis")
    return (f"No Mohr-Coulomb (option = mc) material carries the d / psi pair, so "
            f"stage 1 gives no slice an undrained strength to carry into stage 2. "
            f"{und} the same strength in "
            f"both stages{mc}. The two-stage analysis would therefore be a "
            f"single-stage pseudostatic analysis with these strengths, the undrained "
            f"ones multiplied by the stage 2 strength factor when it is below 1. "
            f"{todo} {_AT_MAT}.")


@rule("seismic2.d_psi_incomplete", ERROR, ("seismic2",),
      "The Kc = 1 envelope needs BOTH d and psi.")
def _seismic2_d_psi(ctx):
    for i, m in _d_psi_materials(ctx):
        d, psi = _num(m.get("d")) or 0.0, _num(m.get("psi")) or 0.0
        if (d != 0.0) == (psi != 0.0):
            continue
        have, missing = ("d", "psi") if d != 0.0 else ("psi", "d")
        yield (f"{ctx.mat_label(i)} carries {have} but not {missing}. Stage 2 of "
               f"the two-stage seismic analysis takes its undrained strength from "
               f"the Kc = 1 envelope, which needs both. Fill both, or clear both to "
               f"leave the material drained through the earthquake {_AT_MAT}.")


# INFO, not WARNING, for the reason given at rapid.cp_ignores_d_psi.
@rule("seismic2.cp_ignores_d_psi", INFO, ("seismic2",),
      "An undrained (option = cp) material cannot also carry a Kc = 1 envelope.")
def _seismic2_cp(ctx):
    for i, m in ctx.strength_materials():
        opt = str(m.get("option") or "").strip().lower()
        if opt not in ("cp", "ratio") or not _has_d_psi(m):
            continue
        yield (f"{ctx.mat_label(i)} uses option = {opt}, so its d / psi are not read: "
               f"its strength in both stages is the undrained strength its option "
               f"gives {_AT_MAT}.")


@rule("seismic2.curved_envelope_unsupported", ERROR, ("seismic2",),
      "option = pow and option = hb are not supported in the two-stage seismic "
      "analysis.")
def _seismic2_curved(ctx):
    for i, m in ctx.strength_materials():
        opt = str(m.get("option") or "").strip().lower()
        if opt not in ("pow", "hb"):
            continue
        name = "power-curve" if opt == "pow" else "Hoek-Brown"
        yield (f"{ctx.mat_label(i)} uses option = {opt} ({name}), which the "
               f"two-stage seismic analysis does not support: stage 2 overwrites "
               f"each slice's c and f, and the curved envelope computes them itself, "
               f"so the run is refused {_AT_MAT}.")


@rule("seismic2.no_seismic_coefficient", WARNING, ("seismic2",),
      "A two-stage seismic analysis with k_h = 0 is an undrained static analysis.",
      fields=("k_seismic",))
def _seismic2_k_zero(ctx):
    if ctx.selection.get("ky"):
        return None            # a yield coefficient run sets k itself
    k = _num(ctx.sd.get("k_seismic"))
    if k is None or k != 0.0:
        return None            # a blank k is the global rule's to report
    return ("The horizontal seismic coefficient k_h is 0, so stage 2 adds no seismic force and "
            "the result is the static factor of safety with undrained strengths. "
            f"Enter k_h {_at_global('D13')}.")


# ---------------------------------------------------------------------------
# Family: seismic direction
#
# The limit-equilibrium engine takes the MAGNITUDE of k_h and orients it itself
# (slice.py, kw = abs(k) * W), so the sign never changes its answer and a limit
# equilibrium run says nothing about it. The finite element engine reads the SIGN
# as the direction (a signed horizontal body force), and this INFO states it on
# every finite element run with a seismic force, which is the copy Run FEM shows.
# ---------------------------------------------------------------------------

@rule("main.seismic_direction_fem", INFO, ("fem",),
      "In the FEM the sign of k_h sets the direction of the body force.",
      fields=("k_seismic",))
def _seismic_direction_fem(ctx):
    k = _num(ctx.sd.get("k_seismic"))
    if k is None or k == 0.0:
        return None
    pushes = "+x" if k > 0 else "-x"
    return (f"Horizontal seismic coefficient k_h = {k:g} pushes in {pushes}. In the finite "
            f"element engine the sign IS the direction: both faces are analyzed at "
            f"once, so choose the direction that drives the face you are checking -- "
            f"the engine will not choose for you, and a pseudo-static factor of "
            f"safety can legitimately come out above the static one for the face the "
            f"shaking stabilizes. The limit-equilibrium engine reads the same value "
            f"as a magnitude and orients it itself {_at_global('D13')}.")


# ---------------------------------------------------------------------------
# Family: tension cracks
#
# The crack is a limit-equilibrium construction: fem.py contains no reference to
# tcrack of any kind, and the crack surface is written to its own slope_data key
# without touching ground_surface or the polygons, so a finite element result is
# provably independent of it. One file therefore poses two different problems the
# moment a crack depth is entered, and the cross-analysis rule says so.
# ---------------------------------------------------------------------------

def _theoretical_crack_depth(ctx):
    """``(depth, label)`` for the largest 2c/gamma among the surface materials."""
    best, label = None, None
    for i, m in ctx.strength_materials():
        c, g = _num(m.get("c")), _num(m.get("gamma"))
        if c is None or g is None or g <= 0:
            continue
        d = 2.0 * c / g
        if best is None or d > best:
            best, label = d, ctx.mat_label(i)
    return best, label


@rule("crack.deeper_than_slope", ERROR, ("lem",),
      "A crack at or below the base of the slope cannot form.",
      fields=("tcrack_depth",))
def _crack_deeper_than_slope(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    h = ctx.slope_height
    if d is None or d <= 0 or h is None or h <= 0:
        return None
    if d < h:
        return None
    return (f"Tension crack depth = {d:g} reaches at or below the base of a slope "
            f"{h:g} high. No crack can form, and the surface generator silently "
            f"falls back to the uncracked geometry {_at_global('D11')}.")


@rule("crack.under_water", ERROR, ("lem",),
      "No tension crack forms where the whole slope is under water.",
      fields=("tcrack_depth",))
def _crack_under_water(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    if d is None or d <= 0 or len(ctx.ground) < 2:
        return None
    from .tension_cutoff import under_water
    pools = [[(float(p["X"]), float(p["Normal"])) for p in block]
             for block in _derived(ctx, 1)["blocks"]]
    xs = [x for x, _y in ctx.ground] + [x for pool in pools for x, _p in pool]
    if not pools or not all(under_water(pools, x) for x in xs):
        return None
    when = " before drawdown" if "rapid" in ctx.analyses else ""
    return (f"Tension crack depth = {d:g}, but the whole slope is under water{when}. A "
            f"crack there fills with water, which has almost no effect on the factor of "
            f"safety. Set the crack depth to 0 {_at_global('D11')}.")


@rule("crack.water_with_tension_cutoff", ERROR, ("lem",),
      "A water-filled tension crack does not combine with the tension cutoff.",
      fields=("tcrack_depth", "tcrack_water"))
def _crack_water_with_cutoff(ctx):
    if not ctx.tension_cutoff:
        return None
    d = _num(ctx.sd.get("tcrack_depth")) or 0.0
    w = _num(ctx.sd.get("tcrack_water")) or 0.0
    if d <= 0 or w <= 0:
        return None
    return (f"The tension cutoff is on, and the model also has a tension crack "
            f"{d:g} deep holding {w:g} of water. The cutoff can deepen the crack, "
            f"and the slices it removes would take the water's thrust with them. "
            f"Turn the cutoff off to keep the water-filled crack "
            f"{_at_run_lem(_main_cell(ctx, 'tension_cutoff'))}, or set Water in "
            f"crack to 0 {_at_global('D12')}.")


@rule("lem.tension_cutoff_inert", INFO, ("lem",),
      "With every t_cut blank, the tension cutoff changes nothing.")
def _tension_cutoff_inert(ctx):
    if not ctx.tension_cutoff:
        return None
    if any(m.get("t_cut") is not None for m in (ctx.sd.get("materials") or [])):
        return None
    return ("The tension cutoff is on, but no material has a t_cut, so no slice "
            "base is capped and the cutoff changes nothing. Enter t_cut, 0 for a "
            f"soil that carries no tension, on the materials that crack {_AT_MAT}.")


@rule("crack.exceeds_theoretical_depth", INFO, ("lem",),
      "A crack far deeper than 2c/gamma is a geometric feature. It is not a Rankine estimate.",
      fields=("tcrack_depth", "c", "phi", "gamma"))
def _crack_theoretical(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    if d is None or d <= 0:
        return None
    theo, label = _theoretical_crack_depth(ctx)
    if theo is None or theo <= 0:
        return None
    if d <= 3.0 * theo:
        return None
    return (f"Tension crack depth = {d:g}, against a theoretical depth "
            f"2c/gamma = {theo:.4g} for {label} -- {d / theo:.1f} times it. That is "
            f"legitimate when the crack is a stated feature of the problem rather "
            f"than a Rankine estimate; check that the depth is the "
            f"one intended {_at_global('D11')}.")


@rule("crack.cohesionless_materials", INFO, ("lem",),
      "The theoretical crack depth is zero in a cohesionless material.",
      fields=("tcrack_depth", "c"))
def _crack_cohesionless(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    if d is None or d <= 0:
        return None
    mats = list(ctx.strength_materials())
    if not mats:
        return None
    if any((_num(m.get("c")) or 0.0) > 0 for _, m in mats):
        return None
    return (f"Tension crack depth = {d:g}, but every material a failure surface "
            f"can cross is cohesionless (c = 0), where the theoretical crack depth "
            f"2c/gamma is zero. The crack is a procedural device here rather than a "
            f"material property {_at_global('D11')}.")


@rule("crack.no_surface_intersection", WARNING, ("lem",),
      "A crack that misses every surface applies no crack, and no crack water.",
      fields=("tcrack_depth",))
def _crack_no_intersection(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    if d is None or d <= 0 or ctx.is_search:
        return None
    gs = ctx.ground
    if len(gs) < 2 or not ctx.surfaces:
        return None
    from shapely.geometry import LineString
    crack = LineString([(x, y - d) for x, y in gs])
    if any(crack.intersects(s) for s in ctx.surfaces):
        return None
    w = _num(ctx.sd.get("tcrack_water")) or 0.0
    where = _at_global("D11")
    if w <= 0:
        return (f"Tension crack depth = {d:g} produces a crack surface that "
                f"intersects none of the failure surfaces this file defines, so no "
                f"crack is applied to the analysis {where}.")
    return (f"Tension crack depth = {d:g} produces a crack surface that intersects "
            f"none of the failure surfaces this file defines, so no crack is applied "
            f"to the analysis, and neither is the thrust from Water in crack "
            f"({w:g} deep) {where}.")


@rule("crack.ignored_by_fem", WARNING, ("fem",),
      "A tension crack is a limit-equilibrium construction; the FEM does not model it.",
      fields=("tcrack_depth",))
def _crack_ignored_by_fem(ctx):
    d = _num(ctx.sd.get("tcrack_depth"))
    if d is None or d <= 0:
        return None
    return (f"Tension crack depth is {d:g}, but this run does not include the "
            f"crack: the finite element engine represents a crack CONSTITUTIVELY, "
            f"through tensile strength (t_cut on the Materials table), never "
            f"geometrically, so its result is independent of the depth. Comparing "
            f"this run against the limit-equilibrium answer for the same file "
            f"compares a cracked surface with an uncracked continuum "
            f"{_at_global('D11')}.")


# ---------------------------------------------------------------------------
# Family: piles
#
# S (pile spacing) converts between the per-pile capacities and the per-unit-width
# forces a plane-strain analysis needs, and it reaches four division sites in two
# files with four different failure modes -- including one that is silent and
# unconservative: a NEGATIVE S passes the capacity cap through unchanged
# (min(F*S, Vcap) / S == F when S < 0), so the structural capacity is disabled
# while the pile still contributes its full force.
# ---------------------------------------------------------------------------

def _pile_uses_spacing(ctx, p):
    """Why this pile row needs S, or ``None`` when nothing on this run divides by it."""
    if "fem" in ctx.analyses:
        return ("the finite element engine divides the pile's EA and EI by it for "
                "the per-unit-width beam stiffness")
    if _num(p.get("H")) is None:
        return ("H is blank, so the pile force is computed by the Ito & Matsui "
                "method, which needs the clear spacing between piles")
    if p.get("V_cap") is not None or p.get("M_cap") is not None:
        return ("the structural capacity cap (Vcap / Mcap) is per pile, and S "
                "converts it to the per-unit-width force the slices carry")
    return None


@rule("pile.spacing_invalid", ERROR, ("lem", "fem"),
      "Pile spacing S must be positive wherever the run divides by it.",
      fields=("S",))
def _pile_spacing_invalid(ctx):
    for i, p in enumerate(ctx.piles):
        s = _num(p.get("S"))
        need = _pile_uses_spacing(ctx, p)
        if s is not None and s > 0:
            continue
        if s is None:
            if need is None:
                yield (INFO, f"{ctx.pile_label(i)} has no spacing: S is blank. "
                             f"Nothing on this run divides by it, so it is inert "
                             f"here -- but a finite element run of the same file "
                             f"would need it {_AT_PILES}.")
                continue
            yield (f"{ctx.pile_label(i)} has no spacing: S is blank, and {need}. "
                   f"Enter the center-to-center spacing {_AT_PILES}.")
            continue
        if s == 0:
            yield (f"{ctx.pile_label(i)} has a spacing of 0. S is a divisor -- "
                   f"{need or 'the engines divide the per-pile quantities by it'} -- "
                   f"and the run stops with a bare division-by-zero that names "
                   f"neither the input nor the row {_AT_PILES}.")
            continue
        yield (f"{ctx.pile_label(i)} has a negative spacing: S = {s:g}. That is not "
               f"merely wrong, it is silently unconservative: the capacity cap is "
               f"applied as min(F*S, Vcap)/S, which returns F unchanged when S is "
               f"negative, so Vcap and Mcap stop limiting the pile force while the "
               f"pile keeps contributing it in full {_AT_PILES}.")


@rule("pile.capacity_nonpositive", ERROR, ("lem", "fem"),
      "A pile's H, Vcap and Mcap must be positive where they are given; a "
      "number you do not have is left blank, never 0.",
      fields=("H", "V_cap", "M_cap"))
def _pile_capacity_nonpositive(ctx):
    # H is the limit-equilibrium pile force and only the LEM reads it; Vcap and
    # Mcap cap the force in both engines.
    keys = (("H", "H"),) if "lem" in ctx.analyses else ()
    keys += (("V_cap", "Vcap"), ("M_cap", "Mcap"))
    for i, p in enumerate(ctx.piles):
        for key, name in keys:
            v = _num(p.get(key))
            if v is None or v > 0:
                continue
            yield (f"{ctx.pile_label(i)} has {name} = {v:g}. {name} is a capacity "
                   f"and must be positive; leave it blank if it is not known "
                   f"{_AT_PILES}.")


@rule("pile.no_force", ERROR, ("lem",),
      "A pile row with H and D both blank gets no force in the LEM.",
      fields=("H", "D"))
def _pile_no_force(ctx):
    for i, p in enumerate(ctx.piles):
        if _num(p.get("H")) is not None or _num(p.get("D_pile")) is not None:
            continue               # H given, or D for Ito & Matsui to compute it
        yield (f"{ctx.pile_label(i)} has no force: H and D are both blank, so the "
               f"limit equilibrium has no way to compute H by Ito & Matsui, and the "
               f"row contributes nothing -- the factor of safety is the slope's "
               f"without it. Enter H, or D and S for Ito & Matsui {_AT_PILES}.")


@rule("pile.spacing_not_greater_than_diameter", ERROR, ("lem",),
      "Ito & Matsui needs a clear gap between piles: S must exceed D.",
      fields=("S", "D"))
def _pile_spacing_vs_diameter(ctx):
    for i, p in enumerate(ctx.piles):
        if _num(p.get("H")) is not None:
            continue               # H given: the arching theory is never invoked
        s, d = _num(p.get("S")), _num(p.get("D_pile"))
        if s is None or d is None or s <= 0 or d <= 0 or s > d:
            continue
        yield (f"{ctx.pile_label(i)} has S = {s:g}, which is not greater than "
               f"D = {d:g}. With H blank the pile force comes from the Ito & Matsui "
               f"arching theory, which needs a clear gap between piles -- a "
               f"continuous wall (S <= D) has no soil arching and the theory does "
               f"not apply. Enter H directly for a wall, or increase the spacing "
               f"{_AT_PILES}.")


@rule("pile.sd_ratio_outside_band", WARNING, ("lem",),
      "Ito & Matsui is calibrated for S/D between about 2 and 8.",
      fields=("S", "D"))
def _pile_sd_ratio_band(ctx):
    for i, p in enumerate(ctx.piles):
        if _num(p.get("H")) is not None:
            continue               # H given: the arching theory is never invoked
        s, d = _num(p.get("S")), _num(p.get("D_pile"))
        if s is None or d is None or d <= 0 or s <= d:
            continue               # blank or wall-like: other rules carry those
        ratio = s / d
        if 2.0 <= ratio <= 8.0:
            continue
        if ratio < 2.0:
            yield (f"{ctx.pile_label(i)} has S/D = {ratio:g}, below the S/D of "
                   f"about 2 to 8 the Ito & Matsui theory is applicable for. "
                   f"This close, the row acts more like a continuous wall than "
                   f"a line of piles soil can flow between, and the computed "
                   f"force can be unrealistically large. Widen the spacing, or "
                   f"enter H directly for a wall {_AT_PILES}.")
        else:
            yield (f"{ctx.pile_label(i)} has S/D = {ratio:g}, above the S/D of "
                   f"about 2 to 8 the Ito & Matsui theory is applicable for. "
                   f"This far apart, the soil arching the theory is built on "
                   f"fades away and the computed force overestimates what the "
                   f"row can develop. Tighten the spacing, or enter a measured "
                   f"H directly {_AT_PILES}.")


@rule("pile.fem_incomplete", ERROR, ("fem",),
      "A pile the FEM cannot build is deleted from the model without a word.")
def _pile_fem_incomplete(ctx):
    for i, p in enumerate(ctx.piles):
        E = _num(p.get("E"))
        if E is None or E <= 0:
            yield (f"{ctx.pile_label(i)} has no modulus: E is blank, so the finite "
                   f"element engine drops every element of this pile from the model "
                   f"-- the pile is still drawn, and the run reports no problem. The "
                   f"FEM models a pile as a beam element and needs E with either D "
                   f"or an Area and I; the LEM does not, because it applies the pile "
                   f"force envelope directly, so this file can run in the LEM but "
                   f"not honestly in the FEM until E is filled in {_AT_PILES}.")
            continue
        if _num(p.get("D_pile")) is not None:
            continue               # Area and I are derived from the diameter
        area, I = _num(p.get("area")), _num(p.get("I"))
        if area is not None and area > 0 and I is not None and I > 0:
            continue
        if (area is None or area <= 0) and (I is None or I <= 0):
            yield (f"{ctx.pile_label(i)} has neither D nor an Area/I pair, so the "
                   f"pile's axial and bending stiffness are both zero and the finite "
                   f"element solve fails with 'Factor is exactly singular'. Enter "
                   f"the pile diameter, or the section properties {_AT_PILES}.")
        elif area is None or area <= 0:
            yield (f"{ctx.pile_label(i)} has I but neither D nor Area, so the axial "
                   f"stiffness EA is zero -- an axially free beam that solves cleanly "
                   f"and carries nothing. The result looks like a run without the "
                   f"pile at all {_AT_PILES}.")
        else:
            yield (f"{ctx.pile_label(i)} has Area but neither D nor I, so the pile "
                   f"has no bending stiffness. Enter the diameter, or the second "
                   f"moment of area {_AT_PILES}.")


# Limit equilibrium only: H, the per-unit-width force the note is about, is an
# LEM input.
@rule("pile.units_convention", INFO, ("lem",),
      "H is per unit width; D, S, Vcap, Mcap, E, I and Area are per pile.")
def _pile_units_convention(ctx):
    rows = [i for i, p in enumerate(ctx.piles)
            if _num(p.get("H")) is not None
            and (p.get("V_cap") is not None or p.get("M_cap") is not None)]
    if not rows:
        return None
    return (f"{ctx.pile_label(rows[0])} carries both H and a structural capacity. "
            f"They are in different conventions and the table cannot show it: H is a "
            f"force PER UNIT WIDTH of slope, while Vcap and Mcap are PER PILE and "
            f"are divided by S before they are compared with it {_AT_PILES}.")


@rule("pile.section_derived", INFO, ("fem",),
      "A pile with a diameter and no section gets Area and I from the circle.")
def _pile_section_derived(ctx):
    rows = []
    for i, p in enumerate(ctx.piles):
        d = _num(p.get("D_pile"))
        if d is None or d <= 0:
            continue
        if _num(p.get("area")) is None or _num(p.get("I")) is None:
            rows.append(i)
    if not rows:
        return None
    return (f"{len(rows)} pile row(s) carry a diameter with no Area or I, so the "
            f"engine derives the solid circular section: Area = pi*D^2/4 and "
            f"I = pi*D^4/64. Enter Area and I directly for any other section "
            f"{_AT_PILES}.")


# ---------------------------------------------------------------------------
# Family: reinforcement
#
# The reinforcement path already carries the best-worded input error in the
# package (fem.py:1145) -- the one that tells the user this file runs in the LEM
# but not the FEM. These rules bring that sentence forward to preflight, and add
# its mirror image: the same file, checked BEFORE a finite element run is asked
# for, so the gap is visible while the limit-equilibrium answer is being read.
# ---------------------------------------------------------------------------

def _reinf_line_length(r):
    try:
        return math.hypot(float(r["x2"]) - float(r["x1"]),
                          float(r["y2"]) - float(r["y1"]))
    except (KeyError, TypeError, ValueError):
        return None


def _vocab(value):
    """The word a vocabulary cell holds, or None when the cell is genuinely blank.

    Blank means None or an empty string, and nothing else. The obvious
    ``str(value or "")`` idiom reads every FALSY value as blank, so a number in a
    word column -- ``Dir = 0.0`` -- was let through as "the cell is empty, take
    the default" by the one rule whose whole job is to refuse words that are not
    in the vocabulary. ``Dir = 'sideways'`` was caught and ``Dir = 0.0`` was not.
    A number is not a word: it is checked like any other entry, and 0 is checked
    like any other number.
    """
    if value is None:
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    text = str(value).strip()
    return text.lower() if text else None


# Limit equilibrium only: Dir and Appl are read by the LEM alone, and Type only
# fills a blank Dir or Appl when the sheet is read. The FEM models every line as a
# bar along its own axis and a seepage run reads no reinforcement at all.
@rule("reinforce.dir_vocabulary", ERROR, ("lem",),
      "Type, Dir and Appl each speak a fixed vocabulary.")
def _reinf_vocabulary(ctx):
    types = ("geosynthetic", "nail", "tieback", "anchor")
    for i, r in enumerate(ctx.reinforcement):
        t = _vocab(r.get("type"))
        if t is not None and t not in types:
            yield (f"{ctx.reinf_label(i)} sets Type = {r.get('type')!r}, which is "
                   f"not a support type. Expected one of: geosynthetic, nail, "
                   f"tieback, anchor (or blank for a generic tensile line) "
                   f"{_AT_REINF}.")
        d = _vocab(r.get("dir"))
        if d is not None and d not in ("tangent", "axial"):
            yield (f"{ctx.reinf_label(i)} sets Dir = {r.get('dir')!r}, which is "
                   f"not a direction. Expected: tangent (along the failure surface) "
                   f"or axial (along the bar) {_AT_REINF}.")
        a = _vocab(r.get("appl"))
        if a is not None and a not in ("active", "passive"):
            yield (f"{ctx.reinf_label(i)} sets Appl = {r.get('appl')!r}, which is "
                   f"not an application. Expected: active (allowable force) or "
                   f"passive (ultimate capacity, divided by the factor of safety) "
                   f"{_AT_REINF}.")


@rule("reinforce.tmax_nonpositive", ERROR, ("lem", "fem"),
      "Tmax is the capacity the whole pullout envelope is built from.",
      fields=("t_max",))
def _reinf_tmax(ctx):
    for i, r in enumerate(ctx.reinforcement):
        t = _num(r.get("t_max"))
        if t is not None and t > 0:
            continue
        yield (f"{ctx.reinf_label(i)} has no tensile capacity: Tmax is "
               f"{_fmt(r.get('t_max'))}. The pullout envelope is built by scaling "
               f"the anchorage ramps against Tmax, so a zero divides by zero while "
               f"the line is being built -- a bare ZeroDivisionError naming no sheet "
               f"and no row -- and a line with no capacity reinforces nothing in any "
               f"case {_AT_REINF}.")


@rule("reinforce.fem_incomplete", ERROR, ("fem",),
      "The FEM models reinforcement as a bar element and needs E and Area.")
def _reinf_fem_incomplete(ctx):
    for i, r in enumerate(ctx.reinforcement):
        E, area = _num(r.get("E")), _num(r.get("area"))
        if E is not None and E > 0 and area is not None and area > 0:
            continue
        yield (f"{ctx.reinf_label(i)} has no usable axial stiffness "
               f"(E = {_fmt(r.get('E'))}, Area = {_fmt(r.get('area'))}). The finite "
               f"element engine models reinforcement as a bar element, so it needs "
               f"both. The limit-equilibrium engine does not -- it applies the "
               f"tensile capacity envelope (Tmax/Lp) directly -- so this file runs "
               f"in the LEM but not in the FEM until E and Area are filled in "
               f"{_AT_REINF}.")


# INFO, not WARNING: on an LEM run this model is complete — a missing FEM-only
# input is not a defect of the analysis being run (owner ruling 2026-08-14).
# The FEM's own preflight refuses the file with the full explanation.
@rule("reinforce.fem_incomplete_on_lem", INFO, ("lem",),
      "Reinforcement complete for the LEM can still be incomplete for the FEM.")
def _reinf_incomplete_cross(ctx):
    bad = []
    for i, r in enumerate(ctx.reinforcement):
        E, area = _num(r.get("E")), _num(r.get("area"))
        if E is None or E <= 0 or area is None or area <= 0:
            bad.append(i)
    if not bad:
        return None
    return (f"{ctx.reinf_label(bad[0])}"
            + (f" and {len(bad) - 1} other line(s)" if len(bad) > 1 else "")
            + f" carr{'y' if len(bad) > 1 else 'ies'} a tensile capacity but no "
              f"axial stiffness (E and Area). That is complete for this "
              f"limit-equilibrium run, which applies the Tmax/Lp envelope directly, "
              f"and incomplete for a finite element run of the same file, which "
              f"models each line as a bar element and would refuse. The two "
              f"analyses are not approximating the same reinforcement "
              f"{_AT_REINF}.")


# Limit equilibrium only: the direction and application a blank Type defaults
# to are LEM inputs, and the FEM's bar acts along its own axis whatever Type says.
@rule("reinforce.type_blank", WARNING, ("lem",),
      "A blank Type defaults to tangent/active; a nail or tieback acts axially.")
def _reinf_type_blank(ctx):
    rows = [i for i, r in enumerate(ctx.reinforcement)
            if _vocab(r.get("type")) is None]
    if not rows:
        return None
    return (f"{len(rows)} reinforcement line(s) leave Type blank, starting at "
            f"{ctx.reinf_label(rows[0])}, so they default to Dir = tangent, "
            f"Appl = active. That is right for a generic tensile line, and wrong in "
            f"direction for a nail, a tieback or an anchor, which act along their "
            f"own axis. Set Type, or set Dir and Appl explicitly {_AT_REINF}.")


def _reinf_reads_lp(ctx, r):
    """True when this run reads line ``r``'s development lengths Lp1/Lp2.

    Neither engine does on a line carrying both Adhesion and Delta: the
    overburden-dependent law replaces them. Otherwise the LEM always does -- it
    ignores Joint -- and the FEM does on a bonded line only, since a jointed
    line's pullout is its interface (``joint.bond_inputs_ignored``).
    """
    if _num(r.get("adhesion")) is not None and _num(r.get("delta")) is not None:
        return False
    if "lem" in ctx.analyses:
        return True
    from .mesh import line_is_jointed
    return not line_is_jointed(r)


@rule("reinforce.pullout_negative", ERROR, ("lem", "fem"),
      "A negative pullout length is read as fully anchored -- the opposite of the intent.",
      fields=("lp1", "lp2", "tend1", "tend2"))
def _reinf_pullout_negative(ctx):
    for i, r in enumerate(ctx.reinforcement):
        if not _reinf_reads_lp(ctx, r):
            continue
        for key, col in (("lp1", "Lp1"), ("lp2", "Lp2")):
            v = _num(r.get(key))
            if v is not None and v < 0:
                yield (f"{ctx.reinf_label(i)} has {col} = {v:g}. A non-positive "
                       f"pullout length is read as FULLY ANCHORED, so a sign typo "
                       f"turns the weakest pullout case into the strongest and "
                       f"raises the factor of safety. Enter the anchorage length, "
                       f"or 0 for a fully anchored end {_AT_REINF}.")


@rule("reinforce.pullout_law_incomplete", ERROR, ("lem", "fem"),
      "Adhesion and Delta describe one pullout law: both, or neither.",
      fields=("adhesion", "delta"))
def _reinf_pullout_law_incomplete(ctx):
    for i, r in enumerate(ctx.reinforcement):
        a, d = _num(r.get("adhesion")), _num(r.get("delta"))
        if (a is None) == (d is None):
            continue
        have, missing = ("Adhesion", "Delta") if a is not None else ("Delta", "Adhesion")
        yield (f"{ctx.reinf_label(i)} fills {have} but leaves {missing} blank. The "
               f"two are one law -- pullout resistance 2*(Adhesion + sigma'v*tan "
               f"Delta) per unit length -- and half of it is not a law: the missing "
               f"half would have to be read as zero, which is either no interface "
               f"friction at all or no adhesion at all, neither of them what a "
               f"half-filled row means. Fill both to use the overburden-dependent "
               f"law, or clear both to use the development lengths Lp1/Lp2 "
               f"{_AT_REINF}.")


@rule("reinforce.pullout_delta_range", ERROR, ("lem", "fem"),
      "The interface friction angle is an angle between 0 and 90 degrees.",
      fields=("delta",))
def _reinf_pullout_delta_range(ctx):
    for i, r in enumerate(ctx.reinforcement):
        d = _num(r.get("delta"))
        if d is None or 0.0 < d < 90.0:
            continue
        yield (f"{ctx.reinf_label(i)} has Delta = {d:g} degrees. The interface "
               f"friction angle must lie strictly between 0 and 90: at 0 the "
               f"overburden contributes nothing and the law reduces to adhesion "
               f"alone (leave Delta blank and use Lp instead if that is the "
               f"intent), and at 90 tan Delta is infinite. A value entered as a "
               f"tangent or a percentage rather than degrees lands here "
               f"{_AT_REINF}.")


@rule("reinforce.pullout_lp_ignored", INFO, ("lem", "fem"),
      "Lp1/Lp2 play no part on a line that uses the overburden-dependent law.",
      fields=("adhesion", "delta", "lp1", "lp2"))
def _reinf_pullout_lp_ignored(ctx):
    rows = []
    for i, r in enumerate(ctx.reinforcement):
        a, d = _num(r.get("adhesion")), _num(r.get("delta"))
        if a is None or d is None:
            continue
        if _num(r.get("lp1")) or _num(r.get("lp2")):
            rows.append(i)
    if not rows:
        return []
    return [f"{len(rows)} reinforcement line(s) carry both a development length "
            f"and the overburden-dependent pullout law, starting at "
            f"{ctx.reinf_label(rows[0])}. Adhesion and Delta govern there: the "
            f"capacity is the interface resistance integrated from each end, and "
            f"Lp1/Lp2 are not read. Clear Adhesion and Delta to go back to the "
            f"development lengths {_AT_REINF}."]


#: Below this fraction of Tmax, the most a line's development-length envelope lets
#: it carry anywhere along its length is negligible. A peak BELOW Tmax is not a
#: fault: an Lp longer than the line is how a pullout-governed member is entered
#: (vp047's nails, Lp = 7.87 on a 4.9 m nail, reach 62% of Tmax at the facing).
#: A misplaced decimal or a length in the wrong unit lands an order of magnitude
#: below a member like that: the same nails with Lp entered as 78.7 reach 6.2%.
_ENVELOPE_NEGLIGIBLE = 0.10


def _reinf_envelope_peak(r, L):
    """``(peak, s)``: the most tension the development-length envelope lets line
    ``r`` carry anywhere along its length ``L``, and where -- the distance from
    end 1. The value is :func:`xslope.fileio.reinforce_available_tension`, the
    envelope both engines apply, so this cannot drift from what runs. None when
    the line has no usable Tmax or a blank Lp (other rules own those).

    The capacity rises from end 1 and falls toward end 2, so it peaks where the
    two ramps cross, or at an end when they never do. An Lp of 0 (or less) holds
    Tmax from that end, which puts the peak at it.
    """
    from .fileio import reinforce_available_tension
    tmax = _num(r.get("t_max"))
    lp1, lp2 = _num(r.get("lp1")), _num(r.get("lp2"))
    if tmax is None or tmax <= 0 or lp1 is None or lp2 is None:
        return None
    te1, te2 = _num(r.get("tend1")) or 0.0, _num(r.get("tend2")) or 0.0
    if lp1 <= 0:
        s = 0.0
    elif lp2 <= 0:
        s = L
    else:
        k1, k2 = tmax / lp1, tmax / lp2
        s = min(L, max(0.0, (te2 + k2 * L - te1) / (k1 + k2)))
    return reinforce_available_tension(s, L - s, tmax, lp1, lp2, te1, te2), s


def _reinf_tres_above_tmax(r):
    """``(Tres, Tmax)`` as entered on the sheet when Tres exceeds Tmax, else None.
    The engines read per unit width and the sheet takes per element, so both are
    multiplied back by the Spacing divisor."""
    from .fileio import reinforce_spacing_divisor
    tmax, tres = _num(r.get("t_max")), _num(r.get("t_res"))
    if tmax is None or tres is None or tres <= tmax:
        return None
    div = reinforce_spacing_divisor(r.get("spacing"))
    return tres * div, tmax * div


@rule("reinforce.envelope_inconsistent", WARNING, ("lem", "fem"),
      "Tres above Tmax on a finite element run, or development lengths that hold "
      "the line under a tenth of Tmax along its whole length.",
      fields=("t_max", "t_res", "lp1", "lp2", "tend1", "tend2"))
def _reinf_envelope(ctx):
    from .fileio import reinforce_spacing_divisor
    from .mesh import line_is_jointed
    out = []
    for i, r in enumerate(ctx.reinforcement):
        # Reported as entered: the engines read per unit width, the sheet takes
        # per element.
        div = reinforce_spacing_divisor(r.get("spacing"))
        tmax = _num(r.get("t_max"))
        # Tres is a finite element input. On a limit-equilibrium run the same
        # entry is reinforce.tres_above_tmax_on_lem, an INFO (owner ruling
        # 2026-08-14: a FEM-only input is not a defect of the LEM run).
        bad = _reinf_tres_above_tmax(r) if "fem" in ctx.analyses else None
        if bad is not None:
            tres_e, tmax_e = bad
            out.append(f"{ctx.reinf_label(i)} has Tres = {tres_e:g}, above "
                       f"Tmax = {tmax_e:g}. Tres is what the bar keeps after it "
                       f"ruptures, so it cannot exceed the capacity it ruptures at: "
                       f"the finite element solve never softens this line, exactly "
                       f"as with Tres blank {_AT_REINF}.")
        if _num(r.get("adhesion")) is not None and _num(r.get("delta")) is not None:
            continue          # the overburden law does not read Lp1/Lp2
        if "lem" not in ctx.analyses and line_is_jointed(r):
            continue          # the interface carries a jointed line, not the Lp ramps
        L = _reinf_line_length(r)
        if L is None or L <= 0:
            continue
        got = _reinf_envelope_peak(r, L)
        if got is None or got[0] >= _ENVELOPE_NEGLIGIBLE * tmax:
            continue
        peak, s = got
        tol = 1e-9 * L
        where = ("at end 1" if s <= tol else "at end 2" if s >= L - tol
                 else f"{s:.3g} from end 1")
        builds = ("starts at each end's Tend and builds up"
                  if (_num(r.get("tend1")) or _num(r.get("tend2")))
                  else "builds up from each end")
        out.append(
            f"{ctx.reinf_label(i)} can carry at most {peak * div:.3g} anywhere "
            f"along its length, {100.0 * peak / tmax:.2g}% of its Tmax = "
            f"{tmax * div:g}, and reaches that {where}. Its capacity {builds} "
            f"at Tmax/Lp per unit length, and with Lp1 = "
            f"{_num(r.get('lp1')):g} and Lp2 = {_num(r.get('lp2')):g} on a line "
            f"{L:.4g} long it never builds further. A development length longer "
            f"than the line is how a pullout-governed member is entered, but at "
            f"this level the line adds almost nothing to the run: check Lp1 and "
            f"Lp2 for a misplaced decimal or a length in the wrong unit "
            f"{_AT_REINF}.")
    return out


# INFO, not WARNING: Tres is a finite element input, and on an LEM run a FEM-only
# input is not a defect of the analysis being run (owner ruling 2026-08-14, the
# same split as reinforce.fem_incomplete / reinforce.fem_incomplete_on_lem). A
# finite element run of the file reports it as reinforce.envelope_inconsistent.
@rule("reinforce.tres_above_tmax_on_lem", INFO, ("lem",),
      "Tres above Tmax: the LEM does not read Tres, and the FEM never softens the line.",
      fields=("t_max", "t_res"))
def _reinf_tres_above_tmax_lem(ctx):
    bad = [(i, got) for i, r in enumerate(ctx.reinforcement)
           for got in (_reinf_tres_above_tmax(r),) if got is not None]
    if not bad:
        return None
    i, (tres_e, tmax_e) = bad[0]
    more = (f", and {len(bad) - 1} other line(s) the same way" if len(bad) > 1
            else "")
    return (f"{ctx.reinf_label(i)} has Tres = {tres_e:g}, above Tmax = "
            f"{tmax_e:g}{more}. This limit-equilibrium run does not read Tres, so "
            f"its answer is unaffected. A finite element run of the same file "
            f"never softens the line, exactly as with Tres blank: Tres is what the "
            f"bar keeps after it ruptures, so it cannot exceed the capacity it "
            f"ruptures at {_AT_REINF}.")


@rule("reinforce.no_surface_engagement", WARNING, ("lem",),
      "Reinforcement that crosses no failure surface contributes nothing.")
def _reinf_no_engagement(ctx):
    if ctx.is_search:
        return None            # the deck's circles are seeds, not the trial set
    lines = ctx.reinforcement
    if not lines or not ctx.surfaces:
        return None
    missed = [i for i, r in enumerate(lines)
              if ctx.segment_engages_surface(r.get("x1"), r.get("y1"),
                                             r.get("x2"), r.get("y2")) is False]
    if len(missed) < len(lines):
        return None            # at least one line is engaged: the model is doing work
    return (f"None of the {len(lines)} reinforcement line(s) crosses any failure "
            f"surface this file defines, so the reinforcement contributes nothing to "
            f"this run -- the answer is the same as with no reinforcement at all. "
            f"Check the line positions against the surface {_AT_REINF}.")


@rule("pile.no_surface_engagement", WARNING, ("lem",),
      "A pile that crosses no failure surface contributes nothing.")
def _pile_no_engagement(ctx):
    if ctx.is_search:
        return None
    piles = ctx.piles
    if not piles or not ctx.surfaces:
        return None
    missed = [i for i, p in enumerate(piles)
              if ctx.segment_engages_surface(p.get("x1"), p.get("y1"),
                                             p.get("x2"), p.get("y2")) is False]
    if len(missed) < len(piles):
        return None
    return (f"None of the {len(piles)} pile line(s) crosses any failure surface "
            f"this file defines, so no pile force enters this run. A pile that stops "
            f"above the surface, or sits outside its x-range, is silently inert "
            f"{_AT_PILES}.")




# ---------------------------------------------------------------------------
# Family: interface (joint) elements
#
# `Joint = Yes` on a reinforcement line makes that line a SLIP SURFACE: the
# finite element mesh splits along it and a pair of interface elements carries
# the sheet's grip on the soil, in place of the bond cap a bonded bar carries.
# Three groups of rules live here.
#
# The ERRORS are the phase-1 geometry the mesher refuses, brought forward so the
# line is named before the mesh build raises, plus the one input the interface
# law cannot do without.
#
# The WARNINGS are the other half: a line left BONDED whose geometry or strength
# says the slip surface is likely to run ALONG it rather than across it. None of
# them is a defect -- a bonded bar is the right model wherever the surface cuts
# the layer -- so each names the line and says a joint is the likelier model.
# They are asked only of a line the finite element engine can model at all: a
# line with no E and no Area is refused outright by reinforce.fem_incomplete,
# and a second opinion about how to represent it would be noise.
#
# The INFO says which bonded-bar inputs a jointed line stops reading.
# ---------------------------------------------------------------------------

#: How much of a sheet has to lie on a material boundary before the boundary is
#: read as the thing it is lying on. The base-geotextile case puts the whole
#: sheet on the contact; a sheet that merely CROSSES one touches a few percent.
_JOINT_BOUNDARY_FRAC = 0.5

#: How flat a sheet has to be, and how much of its host zone it has to span,
#: for the "long flat sheet under the mass" reading. The corpus's widest bonded
#: sheet spans 0.60 of its zone, so the span threshold is above every bonded
#: model in it and below a base sheet that runs the width of the fill.
_JOINT_FLAT_DEG = 5.0
_JOINT_SPAN_FRAC = 0.75

#: Delta below this fraction of the surrounding soil's phi is a smooth
#: interface -- a geomembrane or a liner -- rather than an ordinary
#: soil-geosynthetic contact.
_JOINT_SMOOTH_FRAC = 0.6

#: The wall pattern: at least this many near-horizontal sheets, at a median
#: vertical spacing at or under _JOINT_WALL_SPACING (meters; scaled by
#: units.LENGTH_PER_METRE for an imperial file), behind a face at least this
#: steep, with their front ends inside a facing column no wider than
#: _JOINT_WALL_FACING_FRAC of the sheet length.
_JOINT_WALL_MIN_SHEETS = 4
_JOINT_WALL_SPACING = 1.0
_JOINT_WALL_FACE_DEG = 70.0
_JOINT_WALL_FACING_FRAC = 0.2
_JOINT_NEAR_HORIZONTAL_DEG = 10.0


def _joint_meter(ctx):
    """One meter in the file's own length unit."""
    from .units import normalize_unit_system
    return 3.28084 if normalize_unit_system(
        ctx.sd.get("unit_system")) == "imperial" else 1.0


def _joint_seg(r):
    """A reinforcement line's two endpoints, or ``None`` when they are unusable."""
    try:
        p1 = (float(r["x1"]), float(r["y1"]))
        p2 = (float(r["x2"]), float(r["y2"]))
    except (KeyError, TypeError, ValueError):
        return None
    if p1 == p2:
        return None
    return p1, p2


def _joint_inclination(seg):
    """A segment's inclination from horizontal, in degrees, 0 to 90."""
    (x1, y1), (x2, y2) = seg
    a = abs(math.degrees(math.atan2(y2 - y1, x2 - x1)))
    return min(a, 180.0 - a)


def _joint_zone_rings(ctx):
    """The model's material zones as shapely polygons, with their material ids."""
    def _build():
        out = []
        for p in (ctx.sd.get("polygons") or []):
            poly = p.get("polygon") if isinstance(p, dict) else None
            if poly is None or poly.is_empty:
                continue
            out.append((poly, p.get("mat_id")))
        return out
    return ctx._c("joint_zone_rings", _build)


def _joint_shared_boundaries(ctx):
    """The union of the model's MATERIAL boundaries, or ``None``.

    A contact between two zones, not the outside of the domain: it is built from
    the pairwise intersections of the zone boundaries, so a sheet lying on the
    ground surface or on the domain floor does not read as lying on one.
    """
    def _build():
        from shapely.ops import unary_union
        rings = [poly for poly, _ in _joint_zone_rings(ctx)]
        parts = []
        for i in range(len(rings)):
            for j in range(i + 1, len(rings)):
                try:
                    inter = rings[i].boundary.intersection(rings[j].boundary)
                except Exception:
                    continue
                if not inter.is_empty:
                    parts.append(inter)
        if not parts:
            return None
        try:
            return unary_union(parts)
        except Exception:
            return None
    return ctx._c("joint_shared_bnd", _build)


def _joint_zone_at(ctx, x, y):
    """``(polygon, mat_id)`` of the zone holding a point, or ``(None, None)``."""
    from shapely.geometry import Point
    pt = Point(x, y)
    for poly, mid in _joint_zone_rings(ctx):
        try:
            if poly.buffer(1e-9).contains(pt):
                return poly, mid
        except Exception:
            continue
    return None, None


def _joint_boundary_fraction(ctx, seg):
    """How much of a sheet's length lies on a material boundary, 0 to 1."""
    from shapely.geometry import LineString
    shared = _joint_shared_boundaries(ctx)
    if shared is None:
        return 0.0
    line = LineString(list(seg))
    L = line.length
    if L <= 0:
        return 0.0
    try:
        return float(line.intersection(shared.buffer(max(1e-9, 1e-3 * L))).length) / L
    except Exception:
        return 0.0


def _joint_candidate_lines(ctx):
    """``(index, line, segment)`` for every BONDED reinforcement line the finite
    element engine can model.

    A line already flagged ``Joint`` is not a candidate -- the reading has been
    made -- and neither is one with no axial stiffness, which no finite element
    run reaches.
    """
    from .mesh import line_is_jointed
    out = []
    for i, r in enumerate(ctx.reinforcement):
        if line_is_jointed(r):
            continue
        E, area = _num(r.get("E")), _num(r.get("area"))
        if E is None or E <= 0 or area is None or area <= 0:
            continue
        seg = _joint_seg(r)
        if seg is None:
            continue
        out.append((i, r, seg))
    return out


def _joint_lines(ctx):
    """``(index, line, segment)`` for every reinforcement line flagged
    ``Joint = Yes`` — the lines that carry a bar between their two faces."""
    from .mesh import line_is_jointed
    out = []
    for i, r in enumerate(ctx.reinforcement):
        if not line_is_jointed(r):
            continue
        seg = _joint_seg(r)
        if seg is not None:
            out.append((i, r, seg))
    return out


def _all_joint_lines(ctx):
    """``(label, line, segment)`` for every line the mesh will split along.

    Both sources in one list, in the order the mesher numbers them: the
    reinforcement lines whose ``Joint`` column reads yes, then the ``joints``
    sheet's own lines. Every rule about what a split can represent asks this,
    because the split does not care which sheet the line came from.
    """
    out = [(ctx.reinf_label(i), r, seg) for i, r, seg in _joint_lines(ctx)]
    for i, j in enumerate(ctx.joints):
        seg = _joint_seg(j)
        if seg is not None:
            out.append((ctx.joint_label(i), j, seg))
    return out


_AT_JOINTS = "(joints sheet)"


# ---- the errors: what phase 1 cannot mesh, and what it cannot solve ---------

@rule("joint.no_interface_strength", ERROR, ("fem",),
      "A jointed line's interface strength is its Adhesion and Delta.",
      fields=("adhesion", "delta"))
def _joint_no_strength(ctx):
    for i, r, _seg in _joint_lines(ctx):
        a, d = _num(r.get("adhesion")), _num(r.get("delta"))
        if a is not None and d is not None:
            continue
        missing = " and ".join(
            [n for n, v in (("Adhesion", a), ("Delta", d)) if v is None])
        yield (f"{ctx.reinf_label(i)} sets Joint = Yes and leaves {missing} "
               f"blank. The interface elements the mesh split puts on either "
               f"side of the sheet take their Mohr-Coulomb strength from those "
               f"two columns and from nowhere else, so a blank one is a "
               f"frictionless, cohesionless interface: the sheet would slide "
               f"free of the soil under any load at all. Fill both, or clear "
               f"Joint to model the line as a bonded bar {_AT_REINF}.")


@rule("joint.phi_missing", ERROR, ("fem",),
      "A joint line's friction angle has no default.",
      fields=("phi",))
def _joint_phi_missing(ctx):
    for i, j in enumerate(ctx.joints):
        phi = _num(j.get("phi"))
        if phi is not None:
            continue
        yield (f"{ctx.joint_label(i)} leaves phi blank. The interface elements "
               f"the mesh split puts between the two faces take their "
               f"Mohr-Coulomb strength from c and phi, and c alone defaults to "
               f"zero, so a blank phi is a frictionless interface the two sides "
               f"slide along under any load at all. Enter the joint's friction "
               f"angle in degrees {_AT_JOINTS}.")


@rule("joint.no_strength", ERROR, ("fem",),
      "A joint with neither cohesion nor friction has no strength at all.",
      fields=("c", "phi"))
def _joint_no_strength_sheet(ctx):
    for i, j in enumerate(ctx.joints):
        c = _num(j.get("c")) or 0.0
        phi = _num(j.get("phi"))
        if phi is None:
            continue                     # the phi rule names it
        if c > 0.0 or phi > 0.0:
            continue
        yield (f"{ctx.joint_label(i)} states c = 0 and phi = 0. The mesh splits "
               f"along the line and the two faces meet on that strength and on "
               f"nothing else, so this interface carries no shear at all and the "
               f"material on either side of it is free to slide. Enter the "
               f"joint's cohesion, its friction angle, or both {_AT_JOINTS}.")


@rule("joint.residual_above_peak", ERROR, ("fem",),
      "A joint's residual strength cannot exceed its peak strength.")
def _joint_residual_above_peak(ctx):
    for i, j in enumerate(ctx.joints):
        c = _num(j.get("c")) or 0.0
        phi = _num(j.get("phi"))
        c_res = _num(j.get("c_res"))
        phi_res = _num(j.get("phi_res"))
        bad = []
        if c_res is not None and c_res > c:
            bad.append(f"c_res = {c_res:g} against c = {c:g}")
        if phi_res is not None and phi is not None and phi_res > phi:
            bad.append(f"phi_res = {phi_res:g} against phi = {phi:g}")
        if not bad:
            continue
        yield (f"{ctx.joint_label(i)} states {' and '.join(bad)}. The residual "
               f"branch is what the joint keeps AFTER it has slipped, and a "
               f"surface that has sheared through its asperities does not come "
               f"back stronger: the strength drops to the residual the first "
               f"time the pair reaches its limit, so a residual above the peak "
               f"would make the joint stronger for having failed. Lower the "
               f"residual, or leave it blank to keep the peak {_AT_JOINTS}.")


@rule("joint.residual_negative", ERROR, ("fem",),
      "A joint's residual strength cannot be negative.")
def _joint_residual_negative(ctx):
    for i, j in enumerate(ctx.joints):
        for key, what in (("c_res", "cohesion"), ("phi_res", "friction angle")):
            v = _num(j.get(key))
            if v is None or v >= 0.0:
                continue
            yield (f"{ctx.joint_label(i)} states {key} = {v:g}. A residual "
                   f"{what} is a strength, so it is zero or more; a negative one "
                   f"would have the interface pull its two faces along rather "
                   f"than resist them. Enter zero for a joint that keeps no "
                   f"{what} once it has slipped {_AT_JOINTS}.")


@rule("joint.dilation_out_of_range", ERROR, ("fem",),
      "A joint's dilation angle is an angle between 0 and 90 degrees.")
def _joint_dilation_out_of_range(ctx):
    for i, j in enumerate(ctx.joints):
        dil = _num(j.get("dil"))
        if dil is None or 0.0 <= dil < 90.0:
            continue
        yield (f"{ctx.joint_label(i)} states dil = {dil:g} degrees. Dilation is "
               f"the angle the two faces ride apart at as they slide, so a slip "
               f"of one unit opens the joint by tan(dil): it is zero on a smooth "
               f"interface and below 90 degrees on any real one, where tan(dil) "
               f"is unbounded. Enter an angle in [0, 90), or leave it blank for "
               f"a joint that does not dilate {_AT_JOINTS}.")


@rule("joint.strength_out_of_range", ERROR, ("fem",),
      "A joint's c and t_cut are zero or more, and its phi an angle in [0, 90).",
      fields=("c", "phi"))
def _joint_strength_out_of_range(ctx):
    for i, j in enumerate(ctx.joints):
        c, phi, tc = _num(j.get("c")), _num(j.get("phi")), _num(j.get("t_cut"))
        if c is not None and c < 0.0:
            yield (f"{ctx.joint_label(i)} states c = {c:g}. Cohesion is a "
                   f"strength, so it is zero or more; a negative one would have "
                   f"the interface pull its two faces along rather than resist "
                   f"them. Enter zero for a joint with no cohesion {_AT_JOINTS}.")
        if phi is not None and not 0.0 <= phi < 90.0:
            yield (f"{ctx.joint_label(i)} states phi = {phi:g} degrees. The "
                   f"friction angle is an angle in [0, 90): below zero friction "
                   f"would drive the slip it should resist, and at 90 tan(phi) is "
                   f"unbounded. A value entered as a tangent or a percentage "
                   f"rather than degrees lands here {_AT_JOINTS}.")
        if tc is not None and tc < 0.0:
            yield (f"{ctx.joint_label(i)} states t_cut = {tc:g}. The tension "
                   f"cutoff is the normal tension the joint carries before it "
                   f"opens, so it is zero or more; leave it blank (or 0) for a "
                   f"contact that holds no tension {_AT_JOINTS}.")


def _yes_no(value):
    """``'yes'``, ``'no'``, ``None`` for a blank cell, or the entry itself when it
    is neither word (the Joint and Jred columns, read in any case)."""
    w = _vocab(value)
    if w is None or w in ("yes", "no"):
        return w
    return value


@rule("joint.yes_no_vocabulary", ERROR, ("fem",),
      "Joint and Jred each read Yes or No.")
def _joint_yes_no(ctx):
    # Joint is read by the finite element engine alone (the LEM applies every
    # line as a force across the slip surface), and Jred by the strength
    # reduction alone, on a jointed reinforcement line or a joints-sheet row.
    # The engines test for one word -- a line is a joint only on "yes", a joint
    # is reduced unless "no" -- so any other entry silently means the other one.
    from .mesh import line_is_jointed
    ssrm = "ssrm" in ctx.analyses
    for i, r in enumerate(ctx.reinforcement):
        w = _yes_no(r.get("joint"))
        if w not in (None, "yes", "no"):
            yield (f"{ctx.reinf_label(i)} sets Joint = {r.get('joint')!r}, which "
                   f"is neither Yes nor No. A line is a joint only where Joint "
                   f"reads Yes, so this one would be modeled as a bonded bar "
                   f"without a word. Enter Yes or No, or leave it blank for No "
                   f"{_AT_REINF}.")
        elif ssrm and line_is_jointed(r):
            w = _yes_no(r.get("jred"))
            if w not in (None, "yes", "no"):
                yield (f"{ctx.reinf_label(i)} sets Jred = {r.get('jred')!r}, "
                       f"which is neither Yes nor No. The strength reduction "
                       f"reduces a joint's strength unless Jred reads No, so this "
                       f"one would be reduced. Enter Yes or No, or leave it blank "
                       f"for Yes {_AT_REINF}.")
    if not ssrm:
        return
    for i, j in enumerate(ctx.joints):
        w = _yes_no(j.get("jred"))
        if w not in (None, "yes", "no"):
            yield (f"{ctx.joint_label(i)} sets Jred = {j.get('jred')!r}, which is "
                   f"neither Yes nor No. The strength reduction reduces a joint's "
                   f"strength unless Jred reads No, so this one would be reduced. "
                   f"Enter Yes or No, or leave it blank for Yes {_AT_JOINTS}.")


@rule("joint.stiffness_nonpositive", ERROR, ("fem",),
      "A joint's kn and ks are greater than zero where they are given.")
def _joint_stiffness_nonpositive(ctx):
    # The interface element takes a stated kn or ks only when it is above zero,
    # and puts the stiffness derived from the adjacent soil in place of any other
    # (joint.build_joint_data) -- so a 0 or a sign typo would silently become a
    # different number. Blank is the way to ask for the derived one.
    from .mesh import line_is_jointed
    rows = [(ctx.reinf_label(i), r, _AT_REINF)
            for i, r in enumerate(ctx.reinforcement) if line_is_jointed(r)]
    rows += [(ctx.joint_label(i), j, _AT_JOINTS) for i, j in enumerate(ctx.joints)]
    for label, row, where in rows:
        for key in ("kn", "ks"):
            v = _num(row.get(key))
            if v is None or v > 0.0:
                continue
            yield (f"{label} has {key} = {v:g}. An interface stiffness is greater "
                   f"than zero, and the engine would put the stiffness derived "
                   f"from the adjacent soil in its place without a word. Enter a "
                   f"positive {key}, or leave it blank to derive it from the "
                   f"adjacent soil {where}.")


@rule("joint.outside_domain", ERROR, ("fem",),
      "A joint line has to lie in the section it splits.")
def _joint_outside_domain(ctx):
    from shapely.geometry import LineString
    from shapely.ops import unary_union
    rings = [poly for poly, _ in _joint_zone_rings(ctx)]
    if not rings:
        return
    try:
        body = unary_union(rings)
    except Exception:
        return
    for i, j in enumerate(ctx.joints):
        seg = _joint_seg(j)
        if seg is None or not all(math.isfinite(v) for p in seg for v in p):
            continue   # a missing endpoint is joint.endpoints_incomplete's to report
        g = LineString(list(seg))
        if g.length <= 0:
            yield (f"{ctx.joint_label(i)} has the same point at both ends. A "
                   f"joint is a surface between two bodies and needs two "
                   f"distinct endpoints {_AT_JOINTS}.")
            continue
        tol = max(1e-9, 1e-6 * g.length)
        inside = g.intersection(body.buffer(tol)).length
        if inside >= (1.0 - 1e-6) * g.length:
            continue
        outside = g.length - inside
        yield (f"{ctx.joint_label(i)} runs from ({seg[0][0]:g}, {seg[0][1]:g}) "
               f"to ({seg[1][0]:g}, {seg[1][1]:g}), and {outside:.4g} of its "
               f"{g.length:.4g} length lies outside the material zones. The mesh "
               f"can only split where there is material to split, so the part "
               f"outside is a line the mesher has nothing to recover. Move the "
               f"endpoints onto the section {_AT_JOINTS}.")


@rule("joint.on_domain_boundary", ERROR, ("fem",),
      "A joint needs material on both sides; the outside of the section has one.")
def _joint_on_domain_boundary(ctx):
    from shapely.geometry import LineString
    from shapely.ops import unary_union
    rings = [poly for poly, _ in _joint_zone_rings(ctx)]
    if not rings:
        return
    try:
        edge = unary_union(rings).boundary
    except Exception:
        return
    span = 1.0
    try:
        xs = unary_union(rings).bounds
        span = max(xs[2] - xs[0], xs[3] - xs[1], 1.0)
    except Exception:
        pass
    tol = 1e-6 * span
    for label, _row, seg in _all_joint_lines(ctx):
        g = LineString(list(seg))
        if g.length <= 0:
            continue
        try:
            shared = g.intersection(edge.buffer(tol)).length
        except Exception:
            continue
        # An END on the outside is normal — a sheet reaching the face, a course
        # joint stopping on it — and each such touch picks up about one buffer
        # width. What is refused is a STRETCH of the line running along the
        # outside, which is a line with material on one side only.
        if shared <= max(0.02 * g.length, 4.0 * tol):
            continue
        yield (f"{label} lies on the outside of the section over "
               f"{shared:.4g} of its {g.length:.4g} length. A joint is an "
               f"interface between two bodies and the split needs a mesh edge "
               f"with an element on each side of it; on the outer boundary "
               f"there is material on one side only, and nothing for the other "
               f"face of the joint to be. Move the line inside the section, or "
               f"— if what is wanted is a free face — model it as a boundary "
               f"rather than as a joint.")


@rule("joint.iteration_budget_low", WARNING, ("fem",),
      "A jointed model needs tens of thousands of sweeps to reach equilibrium.")
def _joint_budget_low(ctx):
    from .joint import JOINT_DECIDED_BUDGET
    lines = _all_joint_lines(ctx)
    if not lines:
        return
    budget = ctx.fem_iteration_budget
    if budget is None or budget >= JOINT_DECIDED_BUDGET:
        return
    n_reinf = sum(1 for _l, _r, _s in _joint_lines(ctx))
    what = (f"{len(lines)} lines are modeled as joints"
            if len(lines) > 1 else "one line is modeled as a joint")
    if n_reinf and n_reinf < len(lines):
        what += (f" ({n_reinf} on the reinforce sheet, "
                 f"{len(lines) - n_reinf} on the joints sheet)")
    yield (f"{what[0].upper()}{what[1:]}, and this run allows {budget:,} "
           f"viscoplastic sweeps. A joint reaches equilibrium by growing slip, a "
           f"little per sweep, so a jointed model settles over tens of thousands "
           f"of sweeps where a bonded one settles over hundreds. A strength "
           f"reduction trial that runs out of sweeps is recorded as undecided, "
           f"the bracket reads that as not standing, and the factor of safety "
           f"comes out low — a reading of the budget rather than of the slope. "
           f"Allow at least {JOINT_DECIDED_BUDGET:,}: it costs almost nothing, "
           f"because a trial that decides stops.")


@rule("joint.lines_meet", ERROR, ("fem",),
      "Two jointed lines cannot lie on one another: one edge, one interface law.")
def _joint_lines_meet(ctx):
    from shapely.geometry import LineString
    lines = _all_joint_lines(ctx)
    for a in range(len(lines)):
        la, _ra, sa = lines[a]
        ga = LineString(list(sa))
        for b in range(a + 1, len(lines)):
            lb, _rb, sb = lines[b]
            gb = LineString(list(sb))
            if not ga.intersects(gb):
                continue
            shared = ga.intersection(gb)
            tol = max(1e-9, 1e-6 * max(ga.length, gb.length))
            if shared.geom_type == 'Point' or shared.length <= tol:
                continue          # a junction: the mesh split builds it
            yield (f"{la} and {lb} are both joints and lie on one another over "
                   f"{shared.length:.4g} of their length. Two jointed lines may "
                   f"MEET — where they do, the mesh split copies the shared node "
                   f"once per wedge of material around it — but they cannot "
                   f"share a stretch: the mesh has one edge chain there and it "
                   f"carries one interface law. Make the overlapping stretch one "
                   f"line.")


@rule("joint.crosses_constraint_line", ERROR, ("fem",),
      "A bonded reinforcement or pile line cannot end on or cross a jointed line.")
def _joint_crosses(ctx):
    from shapely.geometry import LineString, Point
    from .mesh import _joint_line_tol, line_is_jointed

    # The jointed lines, each with the name the message gives it.
    jointed = []
    for i, r in enumerate(ctx.reinforcement):
        seg = _joint_seg(r)
        if seg is None or not line_is_jointed(r):
            continue
        name = r.get("label")
        jointed.append((f"'{name}'" if name else None,
                        f"reinforcement line {i + 1}", seg))
    for i, j in enumerate(ctx.joints):
        seg = _joint_seg(j)
        if seg is None:
            continue
        name = j.get("label")
        jointed.append((f"'{name}'" if name else None,
                        f"line {i + 1} on the joints sheet", seg))
    if not jointed:
        return

    # The bonded members: reinforcement left bonded, and every pile.
    bonded = []
    for i, r in enumerate(ctx.reinforcement):
        seg = _joint_seg(r)
        if seg is not None and not line_is_jointed(r):
            bonded.append((ctx.reinf_label(i), seg, "reinforcement"))
    for i, p in enumerate(ctx.piles):
        seg = _joint_seg(p)
        if seg is not None:
            name = p.get("label") if isinstance(p, dict) else None
            base = f"Pile line {i + 1}"
            bonded.append((f"{base} ('{name}')" if name else base, seg, "pile"))
    if not bonded:
        return

    # The mesher's own tolerance over the same geometry: a member it would
    # refuse as touching a jointed line is one this rule reports.
    lines = [list(s) for _n, _f, s in jointed] + [list(s) for _l, s, _k in bonded]
    polys = []
    for p in (ctx.sd.get("polygons") or []):
        poly = p.get("polygon") if isinstance(p, dict) else None
        if poly is not None and not poly.is_empty:
            polys.append([tuple(c) for c in poly.exterior.coords])
    tol = _joint_line_tol(lines, polys)

    def _names(hits):
        # "jointed line 'back face'", "jointed lines 'a' and 'b'", or, for a
        # line with no label, "jointed line 3 on the joints sheet".
        if all(n is not None for n, _f in hits):
            head = "jointed line " if len(hits) == 1 else "jointed lines "
            return head + _join_names([n for n, _f in hits])
        return _join_names([f"jointed line {n}" if n is not None
                            else f"jointed {f}" for n, f in hits])

    for label, seg, kind in bonded:
        g = LineString(list(seg))
        ends, crosses = [], []
        for name, fallback, sj in jointed:
            gj = LineString(list(sj))
            if g.distance(gj) > tol:
                continue
            if any(gj.distance(Point(q)) <= tol for q in seg):
                ends.append((name, fallback))
            else:
                crosses.append((name, fallback))
        if not ends and not crosses:
            continue
        what = "bar" if kind == "reinforcement" else "pile"
        parts = []
        if ends:
            parts.append(f"ends on {_names(ends)}")
        if crosses:
            parts.append(f"crosses {_names(crosses)}")
        verb = " or ".join(v for v, on in (("end on", ends), ("cross", crosses))
                           if on)
        if kind == "reinforcement":
            fix = ("set Joint = Yes on the reinforcement line, or end it short "
                   "of the joint." if not crosses else
                   "set Joint = Yes on it or move it clear.")
        else:
            fix = ("end it short of the joint." if not crosses else
                   "move it clear.")
        yield (f"{label} {' and '.join(parts)}. A {what} bonded to the soil "
               f"cannot {verb} a surface the soil is allowed to slide along; "
               f"{fix}")


def _join_names(names):
    """``'a'``, ``'a' and 'b'``, ``'a', 'b' and 'c'``."""
    if len(names) <= 1:
        return "".join(names)
    return ", ".join(names[:-1]) + " and " + names[-1]


@rule("joint.line_load_on_line", ERROR, ("fem",),
      "A line load cannot be applied on a jointed line: the node is copied.")
def _joint_line_load(ctx):
    from shapely.geometry import LineString, Point
    jointed = _all_joint_lines(ctx)
    if not jointed:
        return
    for lj, _rj, sj in jointed:
        g = LineString(list(sj))
        tol = max(1e-9, 1e-6 * g.length)
        for k, ll in enumerate(ctx.sd.get("line_loads") or []):
            try:
                pt = Point(float(ll["x"]), float(ll["y"]))
            except (KeyError, TypeError, ValueError):
                continue
            if g.distance(pt) > tol:
                continue
            yield (f"Line load {k + 1} is applied at "
                   f"({pt.x:g}, {pt.y:g}), which lies on {lj} — a joint. The "
                   f"mesh splits there, so that point becomes several nodes and "
                   f"there is no single node for the load to act on. Move the "
                   f"load clear of the line (dloads sheet, line loads).")


# ---- the warnings: a bonded line the mechanism may run along ----------------

@rule("joint.likely_on_material_boundary", WARNING, ("fem",),
      "A sheet lying on a material boundary is where a slip surface goes.")
def _joint_signal_boundary(ctx):
    for i, _r, seg in _joint_candidate_lines(ctx):
        frac = _joint_boundary_fraction(ctx, seg)
        if frac < _JOINT_BOUNDARY_FRAC:
            continue
        yield (f"{ctx.reinf_label(i)} lies on a material boundary over "
               f"{frac * 100:.0f}% of its length and is modeled as a bonded "
               f"bar, so the soil above it and the soil below it move together "
               f"and the only way the sheet can be passed is for the bar to "
               f"reach its capacity. A sheet on a contact is where the surface "
               f"goes: the base geotextile of a reinforced embankment slides on "
               f"its own interface. Joint = Yes splits the mesh along the line "
               f"and lets the two sides move on the Adhesion/Delta interface "
               f"instead {_AT_REINF}.")


@rule("joint.likely_flat_sheet", WARNING, ("fem",),
      "A long, flat sheet under the mass is a sliding plane.")
def _joint_signal_flat(ctx):
    for i, _r, seg in _joint_candidate_lines(ctx):
        if _joint_inclination(seg) > _JOINT_FLAT_DEG:
            continue
        (x1, y1), (x2, y2) = seg
        poly, _mid = _joint_zone_at(ctx, (x1 + x2) / 2.0,
                                    (y1 + y2) / 2.0 + 1e-6)
        if poly is None:
            continue
        xmin, _ymin, xmax, _ymax = poly.bounds
        width = xmax - xmin
        if width <= 0:
            continue
        span = abs(x2 - x1) / width
        if span < _JOINT_SPAN_FRAC:
            continue
        yield (f"{ctx.reinf_label(i)} is within {_JOINT_FLAT_DEG:g} degrees of "
               f"horizontal and spans {span * 100:.0f}% of the width of the "
               f"zone above it, and is modeled as a bonded bar. A sheet that "
               f"long and that flat under a mass is a plane the mass can slide "
               f"ON, and a bonded bar cannot represent that: it reports the "
               f"bars at their capacity while the mesh decides the answer. "
               f"Joint = Yes makes the sheet a slip surface with the "
               f"Adhesion/Delta interface strength {_AT_REINF}.")


@rule("joint.likely_smooth_interface", WARNING, ("fem",),
      "Delta well below the soil's phi is a liner.",
      fields=("delta",))
def _joint_signal_smooth(ctx):
    for i, r, seg in _joint_candidate_lines(ctx):
        d = _num(r.get("delta"))
        if d is None or d <= 0:
            continue
        (x1, y1), (x2, y2) = seg
        _poly, mid = _joint_zone_at(ctx, (x1 + x2) / 2.0, (y1 + y2) / 2.0)
        if mid is None or not (0 <= mid < len(ctx.materials)):
            continue
        phi = _num(ctx.materials[mid].get("phi"))
        if phi is None or phi <= 0:
            continue
        if d >= _JOINT_SMOOTH_FRAC * phi:
            continue
        yield (f"{ctx.reinf_label(i)} has Delta = {d:g} degrees against the "
               f"{phi:g} degrees of {ctx.mat_label(mid)} around it — under "
               f"{_JOINT_SMOOTH_FRAC:g} of the soil's own friction angle, which "
               f"is a smooth interface: a geomembrane or a liner rather than a "
               f"soil-geosynthetic contact. The interface is then weaker than "
               f"the soil, so the surface prefers to run along the sheet, and a "
               f"bonded bar cannot let it. Joint = Yes puts that interface "
               f"strength on a slip surface {_AT_REINF}.")


@rule("joint.likely_wall", WARNING, ("fem",),
      "Closely spaced sheets behind a steep face are a wall.")
def _joint_signal_wall(ctx):
    cands = [(i, r, seg) for i, r, seg in _joint_candidate_lines(ctx)
             if _joint_inclination(seg) <= _JOINT_NEAR_HORIZONTAL_DEG]
    if len(cands) < _JOINT_WALL_MIN_SHEETS:
        return None
    ys = sorted((seg[0][1] + seg[1][1]) / 2.0 for _i, _r, seg in cands)
    gaps = [b - a for a, b in zip(ys, ys[1:]) if b - a > 1e-9]
    if not gaps:
        return None
    gaps.sort()
    median = gaps[len(gaps) // 2]
    if median > _JOINT_WALL_SPACING * _joint_meter(ctx):
        return None
    # A face at least _JOINT_WALL_FACE_DEG steep, somewhere over the elevations
    # the sheets occupy.
    steep = False
    coords = ctx.ground
    for (ax, ay), (bx, by) in zip(coords, coords[1:]):
        if max(ay, by) < ys[0] or min(ay, by) > ys[-1]:
            continue
        if abs(bx - ax) < 1e-12:
            steep = True
            break
        if abs(math.degrees(math.atan2(by - ay, bx - ax))) >= _JOINT_WALL_FACE_DEG:
            steep = True
            break
    if not steep:
        return None
    # ... and the sheets' front ends buried in a thin facing column.
    faced = 0
    for _i, _r, seg in cands:
        L = math.hypot(seg[1][0] - seg[0][0], seg[1][1] - seg[0][1])
        for (px, py) in seg:
            poly, _mid = _joint_zone_at(ctx, px, py)
            if poly is None:
                continue
            xmin, _ymin, xmax, _ymax = poly.bounds
            if (xmax - xmin) <= _JOINT_WALL_FACING_FRAC * L:
                faced += 1
                break
    if faced * 2 < len(cands):
        return None
    return (f"{len(cands)} reinforcement lines run within "
            f"{_JOINT_NEAR_HORIZONTAL_DEG:g} degrees of horizontal at a median "
            f"vertical spacing of {median:g}, behind a face at least "
            f"{_JOINT_WALL_FACE_DEG:g} degrees steep, with their front ends "
            f"inside a facing column — a reinforced wall, and every one of them "
            f"is modeled as a bonded bar. The fill between the sheets then "
            f"cannot move relative to them and the facing is held up by the "
            f"bars' grip on the block, which refines as the bar elements refine "
            f"instead of converging. Joint = Yes on each sheet splits the mesh "
            f"along it, so the fill slides on the sheet at its Adhesion/Delta "
            f"interface and the facing is loaded through the anchored sheet "
            f"{_AT_REINF}.")


# ---- the info: what a jointed line stops reading ---------------------------

@rule("joint.bond_inputs_ignored", INFO, ("fem",),
      "A jointed line's pullout comes from the interface. Lp1 and Lp2 are not read.",
      fields=("lp1", "lp2"))
def _joint_bond_inputs(ctx):
    rows = []
    for i, r, _seg in _joint_lines(ctx):
        cols = []
        if _num(r.get("lp1")):
            cols.append("Lp1")
        if _num(r.get("lp2")):
            cols.append("Lp2")
        if cols:
            rows.append((i, cols))
    for i, cols in rows:
        yield (f"{ctx.reinf_label(i)} sets Joint = Yes and fills "
               f"{' and '.join(cols)}, which the finite element engine does not "
               f"read on a jointed line. The sheet's grip on the soil is the "
               f"traction the interface elements integrate along it, so the "
               f"bond-slip cap the development lengths build is not applied — "
               f"it would count the same grip twice. The bar keeps its own "
               f"limits: it yields at its rupture strength Tmax and, where Tres "
               f"is stated, softens to it. The limit-equilibrium engine ignores "
               f"Joint entirely and reads {' and '.join(cols)} on this line as "
               f"on any other {_AT_REINF}.")


# ---- the joint-network regions (polygon sheet, Type 'joints') ---------------
#
# A joint region is an authoring input: it says where a generated set exists,
# and its Size refines the mesh inside it the way a refine polygon's does
# (mesh.zone_size_not_finer reports one that is not finer than the target). The
# rule below is about a cell that was filled in expecting it to do something it
# cannot. A region no set names is NOT one of them -- a region drawn for a set the
# user has yet to build is an ordinary thing to find in a file, and saying so
# every run would be noise.

def _joint_region_name(n, zone):
    label = str((zone or {}).get("label") or "").strip()
    return f"Joint region {n + 1} ({label!r})" if label else f"Joint region {n + 1}"


@rule("joint_region.material_assigned", WARNING, ("*",),
      "A joint-network region carries no material, so a Mat ID on it does nothing.")
def _joint_region_material(ctx):
    for n, z in enumerate(ctx.sd.get("joint_zones") or []):
        mid = z.get("mat_id")
        if mid is None:
            continue
        yield (f"{_joint_region_name(n, z)} declares Type 'joints' and Mat ID "
               f"{mid}. A joint region is not a soil zone: it carries no "
               f"material, is never meshed and never generates slices -- it only "
               f"says where a joint set exists. The Mat ID does nothing, and if "
               f"this polygon was meant to BE that soil zone, its Type is the "
               f"cell to change {_AT_POLYGON}.")


# ---------------------------------------------------------------------------
# Family: magnitude plausibility -- the sniff tests
#
# These ask a different question from the unit-system rules above. Those ask "is
# this value in the system the file declares?"; these ask "given that system, is
# this value in the engineering band for its own field type?" -- unit-CONDITIONAL
# rather than unit-DISCRIMINATING, which is the distinction that makes them
# answerable at all.
#
# The bands are calibrated against the verification corpus and are deliberately
# loose. A material's modulus legitimately ranges over two orders of magnitude
# around its soil type's expectation (the corpus spans 0.12x to 12.5x), so a
# tighter band would refuse locked, reproduced models. And a value that MATCHES a
# classifier default is never evidence of anything: (100 000, 0.3) is both this
# package's fallback pair and a perfectly ordinary thing for a vendor to specify.
# These rules flag implausible magnitudes. They never claim a value is unset.
# ---------------------------------------------------------------------------

#: How far one material's Young's modulus may sit from its soil type's expectation
#: before it is reported. The corpus's own legitimate spread is [0.12x, 12.5x]
#: (excluding Hoek-Brown rows, where the classifier has no strength to read), so
#: this band is ~4x looser than the widest correct model in it.
_E_BAND_FACTOR = 50.0

#: The same test applied to the whole material table at once. Every material off
#: in the SAME direction is the wrong-stress-unit signature, and it survives a much
#: tighter threshold: the corpus's widest whole-model divergence is 6.25x.
_E_BAND_MODEL_FACTOR = 15.0


def _e_expectations(ctx):
    """``(index, material, soil, E_expected, E)`` per material with a usable E."""
    from .units import classify_elastic
    out = []
    for i, m in ctx.fem_materials():
        E = _num(m.get("E"))
        if E is None or E <= 0:
            continue
        if str(m.get("option") or "").strip().lower() in ("hb", "elastic"):
            # Hoek-Brown carries no c/phi for the classifier to read, so its
            # expectation is the generic rock midpoint and means nothing; an
            # elastic zone is not a soil at all.
            continue
        soil, E_exp, _nu_exp = classify_elastic(
            m, declared_system=ctx.sd.get("unit_system"))
        if E_exp and E_exp > 0:
            out.append((i, m, soil, E_exp, E))
    return out


@rule("mat.E_off_soil_type_band", WARNING, ("fem",),
      "A modulus far from its own soil type's band, in the declared unit system.")
def _mat_E_band(ctx):
    rows = _e_expectations(ctx)
    if not rows:
        return None
    system = ctx.sd.get("unit_system") or "undeclared"
    out = []
    for i, m, soil, E_exp, E in rows:
        ratio = E / E_exp
        if 1.0 / _E_BAND_FACTOR <= ratio <= _E_BAND_FACTOR:
            continue
        out.append(f"{ctx.mat_label(i)} has E = {E:g}. Its strength reads as "
                   f"{soil.lower()}, whose modulus is around {E_exp:g} in this "
                   f"model's units ({system}) -- the entered value is "
                   f"{ratio:.3g} times that. Check the stress unit E was entered "
                   f"in; xslope never converts {_AT_MAT}.")
    if out:
        return out
    if len(rows) < 2:
        return None
    logs = [math.log(E / E_exp) for _i, _m, _s, E_exp, E in rows]
    g = math.exp(sum(logs) / len(logs))
    if 1.0 / _E_BAND_MODEL_FACTOR <= g <= _E_BAND_MODEL_FACTOR:
        return None
    if not all(x > 0 for x in logs) and not all(x < 0 for x in logs):
        return None            # not a coherent shift: individual values differ
    return (f"Every material's Young's modulus sits {g:.3g} times its soil type's "
            f"expectation, in the same direction. One unusual modulus is ordinary; a "
            f"whole table shifted by one factor is the signature of E entered in the "
            f"wrong stress unit -- the declared system is {system}, and xslope never "
            f"converts {_AT_MAT}.")


@rule("mat.nu_implausible", WARNING, ("fem",),
      "A Poisson's ratio below 0.1 is outside the range of any soil or rock; one "
      "above 0.45 is near the incompressible limit and conditions the stiffness "
      "matrix badly.")
def _mat_nu_band(ctx):
    for i, m in ctx.fem_materials():
        nu = _num(m.get("nu"))
        if nu is None or nu <= 0 or nu >= 0.5:
            continue           # blank / out of range is the ERROR above
        if nu > 0.45:
            yield (f"{ctx.mat_label(i)} has nu = {nu:g}, close to the incompressible "
                   f"limit of 0.5. The plane-strain stiffness scales with "
                   f"1 / (1 - 2 nu), so the element matrices are poorly conditioned "
                   f"and the strength reduction converges slowly or not at all. Use "
                   f"0.45 or less; an undrained clay is modeled at 0.45 "
                   f"{_AT_MAT}.")
            continue
        if nu >= 0.1:
            continue
        yield (f"{ctx.mat_label(i)} has nu = {nu:g}. Soils sit at 0.2-0.45 and "
               f"rock at 0.15-0.3; below 0.1 the material has almost no lateral "
               f"coupling, which changes the stress field the strength reduction "
               f"acts on {_AT_MAT}.")


#: Floor below which a Hoek-Brown σci is weaker in unconfined compression than any
#: intact rock -- expressed in kPa and converted for an Imperial model, the same way
#: the structural modulus band below is. The magnitude is the diagnostic: σci is
#: quoted in MPa everywhere in the rock-mechanics literature and entered here in the
#: model's own stress unit, so a number typed straight off a lab report lands three
#: orders of magnitude low. The corpus's own rock is Hammah's 30 MPa weak mass at
#: 30,000 kPa, well clear of this; what sits below it is the Li normalized family
#: (0.598-4.37 kPa), which is reported deliberately -- a normalized model is
#: indistinguishable from a mis-keyed one by magnitude alone, which is exactly why
#: this is a warning and not a refusal.
_HB_SCI_MIN_KPA = 1.0e3


def _hb_sci_floor(ctx):
    from .units import KPA_TO_PSF, normalize_unit_system
    if normalize_unit_system(ctx.sd.get("unit_system")) == "imperial":
        return round(_HB_SCI_MIN_KPA * KPA_TO_PSF, -2), "psf"
    return _HB_SCI_MIN_KPA, "kPa"


@rule("mat.hb_sci_units", WARNING, ("lem", "fem"),
      "A Hoek-Brown σci too small, in the declared unit system, to be intact rock.",
      fields=("hb_sci",))
def _mat_hb_sci_units(ctx):
    lo, unit = _hb_sci_floor(ctx)
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "hb":
            continue
        sci = _num(m.get("hb_sci"))
        if sci is None or sci <= 0 or sci >= lo:
            continue
        yield (f"{ctx.mat_label(i)} has σci = {sci:g}, below {lo:g} {unit} -- "
               f"weaker in unconfined compression than any intact rock. σci is "
               f"entered in this model's own stress units and xslope never "
               f"converts: 30 MPa is 30,000 kPa or 626,000 psf, so a σci carried "
               f"straight over in MPa describes a rock mass a thousand times "
               f"weaker than the one intended. A normalized model, which holds "
               f"σci/γH at a critical ratio, is the one case where a value this "
               f"small is meant {_AT_MAT}.")


#: Plausible Young's-modulus band for a structural element -- a geosynthetic sheet
#: at the bottom, steel at the top -- expressed in kPa and converted for an
#: Imperial model. The corpus's own structural moduli span 2e4 to 2.5e7 kPa, so
#: this band clears the softest by 20x and the stiffest by 400x: it catches a
#: capacity typed into a stiffness cell or a modulus off by orders of magnitude,
#: and nothing else.
_STRUCT_E_BAND_KPA = (1.0e3, 1.0e10)


def _struct_e_band(ctx):
    from .units import KPA_TO_PSF, normalize_unit_system
    lo, hi = _STRUCT_E_BAND_KPA
    if normalize_unit_system(ctx.sd.get("unit_system")) == "imperial":
        return lo * KPA_TO_PSF, hi * KPA_TO_PSF, "psf"
    return lo, hi, "kPa"


# Finite element only: the limit equilibrium engine reads no reinforcement or
# pile modulus (owner ruling 2026-08-14: a FEM-only input is not a defect of the
# LEM run).
@rule("structural.modulus_off_band", WARNING, ("fem",),
      "A reinforcement or pile modulus outside the band of any structural material.")
def _structural_modulus_band(ctx):
    lo, hi, unit = _struct_e_band(ctx)
    out = []
    for i, r in enumerate(ctx.reinforcement):
        E = _num(r.get("E"))
        if E is None or E <= 0 or lo <= E <= hi:
            continue
        out.append(f"{ctx.reinf_label(i)} has E = {E:g}. A structural modulus in "
                   f"this model's units runs from about {lo:g} (a geosynthetic) to "
                   f"{hi:g} ({unit}, steel); this value is outside that range "
                   f"altogether. Check it is a modulus and not a capacity "
                   f"{_AT_REINF}.")
    for i, p in enumerate(ctx.piles):
        E = _num(p.get("E"))
        if E is None or E <= 0 or lo <= E <= hi:
            continue
        out.append(f"{ctx.pile_label(i)} has E = {E:g}, outside the plausible "
                   f"structural range of about {lo:g} to {hi:g} {unit} for this "
                   f"model's declared units {_AT_PILES}.")
    return out


@rule("structural.members_cross", INFO, ("fem",),
      "Two bonded members that cross share a mesh node there, so the FEM joins them.")
def _structural_members_cross(ctx):
    """A bonded reinforcement line or pile CROSSING another one.

    The mesher gives two bonded lines that meet one node at the meeting point
    (mesh._insert_bonded_junction_points), so in the finite element model the two
    members are joined there. Where one only ENDS on the other — a tieback
    finishing at the wall, a T — that is what the drawing means. Where they cross,
    it may not be: a tieback passing between soldier piles is not fixed to them.
    Jointed lines are not members here: one meeting a bonded line is refused by
    joint.crosses_constraint_line.
    """
    from shapely.geometry import LineString, Point
    from .mesh import _joint_line_tol, line_is_jointed

    members = []
    for i, r in enumerate(ctx.reinforcement):
        seg = _joint_seg(r)
        if seg is not None and not line_is_jointed(r):
            members.append((ctx.reinf_label(i), seg, _AT_REINF))
    for i, p in enumerate(ctx.piles):
        seg = _joint_seg(p) if isinstance(p, dict) else None
        if seg is not None:
            members.append((ctx.pile_label(i), seg, _AT_PILES))
    if len(members) < 2:
        return

    # The mesher's own tolerance over the same geometry, so a crossing this rule
    # reports is one the mesher joins.
    polys = []
    for p in (ctx.sd.get("polygons") or []):
        poly = p.get("polygon") if isinstance(p, dict) else None
        if poly is not None and not poly.is_empty:
            polys.append([tuple(c) for c in poly.exterior.coords])
    tol = _joint_line_tol([list(s) for _l, s, _a in members], polys)

    for a in range(len(members)):
        la, sa, at_a = members[a]
        ga = LineString(list(sa))
        for b in range(a + 1, len(members)):
            lb, sb, _at_b = members[b]
            gb = LineString(list(sb))
            if ga.distance(gb) > tol:
                continue
            # An end standing on the other line is a T or a corner, not a crossing.
            if (any(gb.distance(Point(q)) <= tol for q in sa)
                    or any(ga.distance(Point(q)) <= tol for q in sb)):
                continue
            shared = ga.intersection(gb)
            if shared.geom_type != "Point":
                continue
            yield (f"{la} crosses {lb} at ({shared.x:.4g}, {shared.y:.4g}). The "
                   f"finite element mesh gives the two lines one node there, so "
                   f"the two members are joined at the crossing and move together "
                   f"at that point. If they pass each other without a connection, "
                   f"end one short of the other or move it clear {at_a}.")


# ===========================================================================
# Family: material field ranges
#
# These are the rules a SUBSTITUTED value trips. A sweep or a Taylor perturbation
# writes one field and then runs the engine; without a range check the engine
# accepts the value and answers anyway. Every message below carries the probe that
# measured the wrong answer, because a range rule with no measurement behind it is
# an opinion about what a model should look like.
# ===========================================================================

@rule("mat.strength_negative", ERROR, ("lem", "fem"),
      "A negative cohesion or friction angle is not a strength.",
      fields=("c", "phi"))
def _mat_strength_negative(ctx):
    # c/p is deliberately NOT checked. It is a GRADIENT -- the rate at which the
    # undrained strength changes with depth below r_elev -- and a negative one is a
    # real soil profile, not a mistake: vp030's Middle Clay carries c/p = -4.71 for
    # the construction-consolidated top metre of Borges & Cardoso's case, where su
    # falls from 8.49 to 4.73 with depth. Only the strengths themselves are signed
    # quantities here.
    for i, m in ctx.strength_materials():
        opt = str(m.get("option") or "").strip().lower()
        # Under option = ratio, c/p is a strength RATIO, not a strength, and its
        # own rule says what a negative one does (mat.ratio_negative).
        cols = {"mc": (("c", "c"), ("phi", "f")),
                "cp": (("c", "c"),),
                "ratio": (("c", "c"),)}.get(opt, ())
        for key, col in cols:
            v = _num(m.get(key))
            if v is None or v >= 0:
                continue
            yield (f"{ctx.mat_label(i)} has {col} = {v:g}. A strength cannot be "
                   f"negative. The solvers do not refuse it -- they return a "
                   f"negative factor of safety through the success path (a sweep "
                   f"stepping c to -500 reports FS = -1.279, and phi to -30 reports "
                   f"FS = -0.493), so nothing downstream can tell the answer is "
                   f"meaningless {_AT_MAT}.")


@rule("mat.ratio_negative", ERROR, ("lem", "fem"),
      "A strength ratio below zero is no soil's, and it never governs the strength.",
      fields=("cp",))
def _mat_ratio_negative(ctx):
    # Under option = ratio the strength is max(c, c/p * sigma'_v), with sigma'_v
    # floored at zero in the slicer and the finite element engine alike. A negative
    # ratio makes the second term zero or less, so it never governs: the strength is
    # c everywhere, the strength the ratio was entered to give is silently dropped,
    # and with c = 0 the material carries no strength at all -- a case
    # mat.ratio_zero_strength, which reads c/p = 0, does not see. Nothing goes
    # negative, so this is not a strength_negative case; it is refused because no
    # soil has a negative S_u/sigma'_v, and a run would answer for a different
    # material from the one entered.
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "ratio":
            continue
        r = _num(m.get("cp"))
        if r is None or r >= 0:
            continue
        c = _num(m.get("c")) or 0.0
        then = (f"the strength is c = {c:g} everywhere in this material"
                if c > 0 else
                "with c = 0 the material carries no strength at all")
        yield (f"{ctx.mat_label(i)} has option = ratio with c/p = {r:g}. Under "
               f"option = ratio, c/p is the strength ratio s_u/sigma'_v, which is "
               f"never negative in a soil. A negative ratio never governs the "
               f"strength max(c, c/p * sigma'_v), so {then}, and the ratio entered "
               f"has no effect. Enter the ratio as a positive number {_AT_MAT}.")


@rule("mat.phi_out_of_range", ERROR, ("lem", "fem"),
      "A friction angle of 90 degrees or more has no finite tangent.",
      fields=("phi",))
def _mat_phi_range(ctx):
    for i, m in ctx.strength_materials():
        if str(m.get("option") or "").strip().lower() != "mc":
            continue
        v = _num(m.get("phi"))
        if v is None or v < 90.0:
            continue
        yield (f"{ctx.mat_label(i)} has f (friction angle) = {v:g} degrees. The "
               f"Mohr-Coulomb strength is c + σ′·tan(φ), which has no finite value "
               f"at 90 degrees and changes sign above it. Enter an angle below 90 "
               f"{_AT_MAT}.")


# ===========================================================================
# Family: values the file carries as typed
#
# Each rule here was a refusal at file load until 2026-09-27. A value a run
# cannot use is a question about the run, so the file opens with the value in
# it -- exactly as typed, so the fix is made where it was entered -- and the
# rule names it when an analysis that reads it is checked.
# ===========================================================================

def _stability_rows(ctx):
    """The material rows a stability run reads: every row for a finite element
    run (the engine builds each one), the rows a failure surface can cross for a
    limit-equilibrium run."""
    if "fem" in ctx.analyses:
        return ctx.fem_materials()
    return list(ctx.strength_materials())


@rule("mat.gamma_sat_below_gamma", ERROR, ("lem", "fem"),
      "The saturated unit weight cannot be less than the moist unit weight.",
      fields=("gamma", "gamma_sat"))
def _mat_gamma_sat_below(ctx):
    for i, m in _stability_rows(ctx):
        g, gs = _num(m.get("gamma")), _num(m.get("gamma_sat"))
        if g is None or gs is None or gs >= g:
            continue
        yield (f"{ctx.mat_label(i)} has gsat = {gs:g}, less than g = {g:g}. Soil "
               f"below the water table is at least as heavy as the same soil above "
               f"it. Enter the saturated unit weight, or leave gsat blank to use g "
               f"throughout {_AT_MAT}.")


@rule("mat.pow_params_nonpositive", ERROR, ("lem", "fem"),
      "The power-curve envelope needs positive pow_a and pow_b.",
      fields=("pow_a", "pow_b"))
def _mat_pow_params(ctx):
    for i, m in _stability_rows(ctx):
        if str(m.get("option") or "").strip().lower() != "pow":
            continue
        bad = [f"{col} = {_fmt(m.get(key))}" for key, col in
               (("pow_a", "pow_a"), ("pow_b", "pow_b")) if not _pos(m.get(key))]
        if not bad:
            continue
        yield (f"{ctx.mat_label(i)} uses the power-curve strength model (option = "
               f"pow) with {' and '.join(bad)}. The envelope is "
               f"τ = pow_a·(σn + pow_d)^pow_b + pow_c, so pow_a and pow_b must both "
               f"be greater than zero. Enter them {_AT_MAT}.")


@rule("mat.hb_params_invalid", ERROR, ("lem", "fem"),
      "Hoek-Brown needs a positive σci and mi, a GSI from 0 to 100 and a D from 0 to 1.",
      fields=("hb_sci", "hb_gsi", "hb_mi", "hb_d"))
def _mat_hb_params(ctx):
    for i, m in _stability_rows(ctx):
        if str(m.get("option") or "").strip().lower() != "hb":
            continue
        lab = ctx.mat_label(i)
        for key, col, what in (("hb_sci", "hb_sci", "the intact rock strength σci"),
                               ("hb_mi", "hb_mi", "the intact rock constant mi")):
            if not _pos(m.get(key)):
                yield (f"{lab} uses the Hoek-Brown strength model with {col} = "
                       f"{_fmt(m.get(key))}. Enter {what}; it must be greater than "
                       f"zero {_AT_MAT}.")
        gsi = _num(m.get("hb_gsi"))
        if gsi is None or not (0.0 < gsi <= 100.0):
            yield (f"{lab} uses the Hoek-Brown strength model with hb_gsi = "
                   f"{_fmt(m.get('hb_gsi'))}. Enter the Geological Strength Index, "
                   f"greater than 0 and at most 100 {_AT_MAT}.")
        d = _num(m.get("hb_d"))
        if d is None or not (0.0 <= d <= 1.0):
            yield (f"{lab} uses the Hoek-Brown strength model with hb_d = "
                   f"{_fmt(m.get('hb_d'))}. Enter the disturbance factor, from 0 "
                   f"(undisturbed) to 1 (heavily blast-damaged) {_AT_MAT}.")


@rule("piezo.line_too_short", ERROR, ("lem", "fem"),
      "A piezometric line needs at least two points.")
def _piezo_line_short(ctx):
    for key, name in (("piezo_line", "Piezometric line 1"),
                      ("piezo_line2", "Piezometric line 2")):
        n = len(_coords(ctx.sd.get(key)))
        if n == 1:
            yield (f"{name} has one point. A water table is a line across the "
                   f"section; add at least one more point, or delete the line "
                   f"{_AT_PIEZO}.")


@rule("dload.line_too_short", ERROR, ("lem", "fem"),
      "A distributed load needs at least two points.")
def _dload_line_short(ctx):
    for stage in (1, 2):
        for label, pts in ctx.dload_blocks(stage):
            if len(pts) == 1:
                yield (f"{label} has one point. A distributed load acts along a "
                       f"stretch of the ground surface; add at least one more point, "
                       f"or delete the load {_at_dloads(stage)}.")


def _dload_offsets(ctx, stage, tol):
    """``(label, distance, (x, y))`` for each distributed-load block of ``stage``
    with a point or a segment's midpoint farther than ``tol`` from the ground
    surface: the largest such distance and where it is."""
    from shapely.geometry import Point
    gs = ctx.sd.get("ground_surface")
    if gs is None or gs.is_empty:
        return []
    out = []
    for label, pts in ctx.dload_blocks(stage):
        pts = [q for q in pts if all(math.isfinite(v) for v in q)]
        if len(pts) < 2:
            continue                     # dload.line_too_short / not numbers
        probes = pts + [((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
                        for a, b in zip(pts, pts[1:])]
        d, p = max((gs.distance(Point(q)), q) for q in probes)
        if d > tol:
            out.append((label, d, p))
    return out


# A distributed load whose points are off the ground surface (Norm 1073a): left
# behind when the geometry is redrawn, for one. The two solutions treat it
# differently, so the two rules: the limit equilibrium slicer reads the load by x
# and lays it on the ground there, so it still acts, at the ground (a WARNING);
# the finite element solution applies it only at the nodes near its line, so off
# the ground the load is lost (an ERROR).
@rule("dload.off_ground_surface", WARNING, ("lem",),
      "A distributed load should lie on the ground surface.",
      remedy="move_load_to_ground")
def _dload_off_ground(ctx):
    from .fileio import line_load_ground_tolerance
    tol = line_load_ground_tolerance(ctx.sd.get("ground_surface"))
    if tol is None:
        return
    for stage in (1, 2):
        for label, d, (x, y) in _dload_offsets(ctx, stage, tol):
            yield (f"{label} runs up to {d:.3g} off the ground surface, near "
                   f"({x:.6g}, {y:.6g}). The limit equilibrium solution reads a "
                   f"distributed load by its x values and lays it on the ground "
                   f"surface there, below or above where its points are drawn. "
                   f"Move its points onto the ground surface "
                   f"{_at_dloads(stage)}.")


@rule("dload.off_ground_surface_fem", ERROR, ("fem",),
      "A distributed load must lie on the ground surface to be applied.",
      remedy="move_load_to_ground")
def _dload_off_ground_fem(ctx):
    from .fem import DLOAD_NODE_TOLERANCE as tol
    for stage in (1, 2):
        for label, d, (x, y) in _dload_offsets(ctx, stage, tol):
            yield (f"{label} runs up to {d:.3g} off the ground surface, near "
                   f"({x:.6g}, {y:.6g}). The finite element solution applies a "
                   f"distributed load only at the mesh nodes within {tol:g} of its "
                   f"line, so the load along that stretch is not applied. Move its "
                   f"points onto the ground surface {_at_dloads(stage)}.")


@rule("main.num_slices_too_few", ERROR, ("lem",),
      "A limit-equilibrium run needs at least two slices.")
def _num_slices_few(ctx):
    n = _num(ctx.sd.get("num_slices"))
    if n is None or n >= 2:
        return None
    return (f"Number of slices is {_fmt(n)}. Enter at least 2 (30 to 50 is usual), "
            f"or leave it blank for the default (Run LEM; main "
            f"{_main_cell(ctx, 'num_slices')}).")


@rule("fem.k0_nonpositive", ERROR, ("fem",),
      "K0 initial stress must be greater than zero where it is given.")
def _k0_nonpositive(ctx):
    k0 = ctx.k0
    if k0 is None or k0 > 0:
        return None
    return (f"K0 initial stress (FEM) is {k0:g}. Enter a positive at-rest "
            f"coefficient (about 1 − sin φ′ for a normally consolidated soil, 1.0 to "
            f"reproduce an RS2 model), or leave it blank for the gravity turn-on "
            f"initialization {_at_run_fem(_main_cell(ctx, 'k0'))}.")


def _main_cell(ctx, key):
    """The main-sheet cell of run option ``key`` on this model's own template
    (:func:`xslope.fileio.main_sheet_cell`), or the current template's where the
    model's own has none."""
    from .fileio import main_sheet_cell
    try:
        cell = main_sheet_cell(key, ctx.sd.get("template_version"))
    except (TypeError, ValueError):
        cell = None
    return cell or main_sheet_cell(key)


@rule("mesh.size_nonpositive", ERROR, ("fem", "seep"),
      "Every element size the model states must be greater than zero.")
def _mesh_size_nonpositive(ctx):
    def _bad(v):
        f = _num(v)
        return f is not None and f <= 0
    sd = ctx.sd
    if _bad(sd.get("target_size")):
        yield (f"Target element size is {_fmt(sd.get('target_size'))}. Enter a "
               f"positive size, or leave it blank for the automatic size (Build "
               f"mesh; main {_main_cell(ctx, 'target_size')}).")
    if _bad(sd.get("element_size_1d")):
        yield (f"1D element size is {_fmt(sd.get('element_size_1d'))}. Enter a "
               f"positive size, or leave it blank to follow the target element size "
               f"(Build mesh; main {_main_cell(ctx, 'element_size_1d')}).")
    if sd.get("profile_lines"):
        for k, line in enumerate(sd.get("profile_lines") or []):
            if isinstance(line, dict) and _bad(line.get("size")):
                yield (f"Profile line {k + 1} has a Size of {_fmt(line.get('size'))}. "
                       f"Enter a positive element size for its zone, or leave Size "
                       f"blank to use the target element size {_AT_PROFILE}.")
    else:
        for k, poly in enumerate(sd.get("polygons") or []):
            if isinstance(poly, dict) and _bad(poly.get("size")):
                yield (f"Polygon {k + 1} has a Size of {_fmt(poly.get('size'))}. "
                       f"Enter a positive element size, or leave Size blank to use "
                       f"the target element size {_AT_POLYGON}.")
    for kind, label in (("ssr_zones", "SSR zone"), ("refine_zones", "Refine region"),
                        ("joint_zones", "Joint region")):
        for k, z in enumerate(sd.get(kind) or []):
            if isinstance(z, dict) and _bad(z.get("size")):
                yield (f"{label} {k + 1} has a Size of {_fmt(z.get('size'))}. Enter "
                       f"a positive element size, or leave Size blank "
                       f"{_AT_POLYGON}.")


@rule("mesh.refine_zone_no_size", WARNING, ("fem", "seep"),
      "A refine polygon does nothing without a Size.")
def _refine_zone_no_size(ctx):
    for k, z in enumerate(ctx.sd.get("refine_zones") or []):
        if isinstance(z, dict) and _num(z.get("size")) is None:
            yield (f"Refine region {k + 1} has no Size. A refine polygon carries no "
                   f"material; its only effect is the element size inside it, so "
                   f"without one the mesh ignores it. Enter a Size, or delete the "
                   f"polygon {_AT_POLYGON}.")


@rule("ssrm.bracket_reversed", ERROR, ("ssrm",),
      "The strength-reduction search range must run from a lower F min to a higher F max.")
def _ssrm_bracket(ctx):
    lo, hi = _num(ctx.sd.get("ssrm_f_min")), _num(ctx.sd.get("ssrm_f_max"))
    if lo is None or hi is None or lo < hi:
        return None
    return (f"F min (SSRM) is {lo:g} and F max (SSRM) is {hi:g}. The search for the "
            f"factor of safety runs from F min up to F max, so F min must be the "
            f"smaller. Enter them in that order, or leave both blank for the "
            f"defaults (Run FEM; main {_main_cell(ctx, 'ssrm_f_min')} and "
            f"{_main_cell(ctx, 'ssrm_f_max')}).")


@rule("surface.search_window_reversed", ERROR, ("lem",),
      "Each search window range must run from its lower to its higher end.")
def _search_window_reversed(ctx):
    if not ctx.is_search:
        return None                      # a single-surface run never reads it
    sw = ctx.sd.get("search_window") or {}
    for lo, hi, label in (("entry_x_min", "entry_x_max", "Entry x"),
                          ("exit_x_min", "exit_x_max", "Exit x"),
                          ("center_box_x_min", "center_box_x_max", "Center box x"),
                          ("center_box_y_min", "center_box_y_max", "Center box y")):
        a, b = _num(sw.get(lo)), _num(sw.get(hi))
        if a is None or b is None or a <= b:
            continue
        yield (f"The search window's {label} range runs from {a:g} to {b:g}, so no "
               f"value lies inside it and the search has nowhere to look. Enter the "
               f"smaller value first (Circles, Search window; circles sheet J8:K17).")


@rule("surface.movement_vocabulary", ERROR, ("lem",),
      "A non-circular point's Movement is Free, Horiz or Fixed, or blank.")
def _noncirc_movement_vocabulary(ctx):
    # Only the non-circular search reads Movement; a single-surface run never does.
    # The three words match in any case. A blank is Free (an end point slides
    # along the ground surface), and any other entry is refused by the search itself
    # (search.noncirc_point_movements) -- it was once read as Fixed, which froze
    # an interior point typed as lowercase "free".
    if not ctx.is_search or ctx.effective_surface_family != "noncircular":
        return None
    from .fileio import NONCIRC_MOVEMENTS, noncirc_movement
    for k, p in enumerate(ctx.sd.get("non_circ") or []):
        raw = p.get("Movement") if isinstance(p, dict) else None
        word = noncirc_movement(raw)
        if word is None or word in NONCIRC_MOVEMENTS:
            continue
        yield (f"Point {k + 1} of the non-circular surface has Movement "
               f"{str(raw).strip()!r}, which is not a movement. The search moves a "
               f"point only as Free (across the surface), Horiz (along x) or Fixed "
               f"(not at all), and an end point slides along the ground surface "
               f"unless it is Fixed. Enter one of the three, or leave the cell "
               f"blank for Free {_AT_NONCIRC}.")


@rule("reinforce.pullout_length_missing", ERROR, ("lem", "fem"),
      "A line on the development-length law needs Lp1 and Lp2.",
      fields=("lp1", "lp2"))
def _reinf_lp_missing(ctx):
    for i, r in enumerate(ctx.reinforcement):
        if not _reinf_reads_lp(ctx, r):
            continue                     # the overburden law, or a jointed line's
                                         # interface on a finite element run
        blank = [col for key, col in (("lp1", "Lp1"), ("lp2", "Lp2"))
                 if _num(r.get(key)) is None]
        if not blank:
            continue
        yield (f"{ctx.reinf_label(i)} leaves {' and '.join(blank)} blank. The "
               f"development length at each end sets how the line's capacity builds "
               f"up from that end: enter it, or 0 for an end that is fully anchored "
               f"{_AT_REINF}.")


@rule("reinforce.spacing_nonpositive", ERROR, ("lem", "fem"),
      "A reinforcement Spacing must be greater than zero where it is given.",
      fields=("spacing",))
def _reinf_spacing(ctx):
    for i, r in enumerate(ctx.reinforcement):
        s = _num(r.get("spacing"))
        if s is None or s > 0:
            continue
        yield (f"{ctx.reinf_label(i)} has Spacing = {s:g}. Spacing is the distance "
               f"between discrete supports along the slope, which converts the "
               f"per-support capacities to per unit width. Enter it, or leave it "
               f"blank (or 1) for a continuous sheet {_AT_REINF}.")


@rule("reinforce.end_capacity_negative", ERROR, ("lem", "fem"),
      "Tend1 and Tend2 are end anchorage capacities and cannot be negative.",
      fields=("tend1", "tend2"))
def _reinf_tend_negative(ctx):
    for i, r in enumerate(ctx.reinforcement):
        for key, col in (("tend1", "Tend1"), ("tend2", "Tend2")):
            v = _num(r.get(key))
            if v is None or v >= 0:
                continue
            yield (f"{ctx.reinf_label(i)} has {col} = {v:g}. {col} is the capacity "
                   f"of the anchorage at that end (a plate, a bearing block); enter "
                   f"it, or 0 for an end with none {_AT_REINF}.")


@rule("joint.endpoints_incomplete", ERROR, ("fem",),
      "A joint line needs both endpoints: x1, y1, x2 and y2.")
def _joint_endpoints(ctx):
    for i, j in enumerate(ctx.joints):
        blank = [k for k in ("x1", "y1", "x2", "y2") if _num(j.get(k)) is None]
        if not blank:
            continue
        yield (f"{ctx.joint_label(i)} leaves {', '.join(blank)} blank. Enter both "
               f"endpoints of the line (Joints; joints sheet).")


_AT_LLOADS = "(Line loads; lloads sheet)"


def _lload_label(ll, n):
    name = ll.get("label") if isinstance(ll, dict) else None
    base = f"Line load {n + 1}"
    return f"{base} ('{name}')" if name and name != f"Load {n + 1}" else base


@rule("lload.incomplete", ERROR, ("lem", "fem"),
      "A line load needs x, y and P.")
def _lload_incomplete(ctx):
    for n, ll in enumerate(ctx.sd.get("line_loads") or []):
        blank = [col for key, col in (("x", "x"), ("y", "y"), ("P", "P"))
                 if _num(ll.get(key)) is None]
        if blank:
            yield (f"{_lload_label(ll, n)} leaves {' and '.join(blank)} blank. Enter "
                   f"the point on the ground surface where the load acts and its "
                   f"magnitude P {_AT_LLOADS}.")


@rule("lload.magnitude_nonpositive", ERROR, ("lem", "fem"),
      "A line load's magnitude P must be greater than zero.", fields=())
def _lload_magnitude(ctx):
    for n, ll in enumerate(ctx.sd.get("line_loads") or []):
        p = _num(ll.get("P"))
        if p is None or p > 0:
            continue
        yield (f"{_lload_label(ll, n)} has P = {p:g}. Enter the magnitude as a "
               f"positive number and give the direction with Angle (−90 is straight "
               f"down) {_AT_LLOADS}.")


@rule("lload.off_ground_surface", ERROR, ("lem", "fem"),
      "A line load must act on the ground surface.",
      remedy="move_load_to_ground")
def _lload_off_ground(ctx):
    from shapely.geometry import Point
    from .fileio import line_load_ground_tolerance
    gs = ctx.sd.get("ground_surface")
    tol = line_load_ground_tolerance(gs)
    if tol is None:
        return None
    for n, ll in enumerate(ctx.sd.get("line_loads") or []):
        x, y = _num(ll.get("x")), _num(ll.get("y"))
        if x is None or y is None:
            continue                     # lload.incomplete
        d = gs.distance(Point(x, y))
        if d <= tol:
            continue
        yield (f"{_lload_label(ll, n)} at ({x:g}, {y:g}) is {d:.3g} from the ground "
               f"surface. A line load acts on the ground surface: move the point "
               f"onto it (within {tol:.3g}) {_AT_LLOADS}.")


@rule("seep.set2_reservoir", ERROR, ("seep", "rapid"),
      "Boundary set 2 is a steady state and cannot hold a reservoir boundary.")
def _seep_set2_reservoir(ctx):
    bc2 = ctx.sd.get("seepage_bc2") or {}
    for n, b in enumerate(bc2.get("specified_heads") or []):
        if str(b.get("kind", "head")).strip().lower() == "reservoir":
            yield (f"Specified head #{n + 1} of boundary set 2 has Type reservoir. "
                   f"Set 2 is the steady drawn-down state of a rapid drawdown, and a "
                   f"reservoir boundary follows a pool level through time. Set its "
                   f"Type to head with the drawn-down level, and put reservoir "
                   f"boundaries on boundary set 1 {_AT_SEEPBC2}.")


@rule("seep.set2_time_series", ERROR, ("seep", "rapid"),
      "Boundary set 2 is a steady state and its values must be numbers.")
def _seep_set2_series(ctx):
    bc2 = ctx.sd.get("seepage_bc2") or {}
    for kind, vk, noun in (("specified_heads", "head", "Specified head"),
                           ("specified_fluxes", "flux", "Specified flux")):
        for n, b in enumerate(bc2.get(kind) or []):
            v = b.get(vk)
            if isinstance(v, str):
                yield (f"{noun} #{n + 1} of boundary set 2 names the time series "
                       f"{v!r}. Set 2 is the steady drawn-down state of a rapid "
                       f"drawdown, so its {vk} is one number: enter it. Time-varying "
                       f"boundaries belong on boundary set 1 {_AT_SEEPBC2}.")


@rule("seep.series_undefined", ERROR, ("seep",),
      "A boundary value that names a time series must name one on the tseep sheet.")
def _seep_series_undefined(ctx):
    tseep = ctx.tseep
    names = set((tseep or {}).get("series") or {})
    bc = ctx.sd.get("seepage_bc") or {}
    for kind, vk, noun in (("specified_heads", "head", "Specified head"),
                           ("specified_fluxes", "flux", "Specified flux")):
        for n, b in enumerate(bc.get(kind) or []):
            v = b.get(vk)
            if not isinstance(v, str) or v in names:
                continue
            if not names:
                have = ("This model defines no time series, so the value has "
                        "nothing to follow.")
            else:
                have = f"The series defined are: {', '.join(sorted(names))}."
            yield (f"{noun} #{n + 1} names the time series {v!r}, which is not "
                   f"defined. {have} Enter a number for a steady boundary (Seep BC; "
                   f"seep bc sheet), or add a series with that name (Transient "
                   f"seepage; tseep sheet).")


# ===========================================================================
# Family: parametric sweeps (sensitivity, design, back-analysis, tornado)
#
# A sweep's inputs live on the RUN, not in the template, so every rule here reads
# the selection: which parameter is swept, over what values, in which engine mode.
# The three ERRORs below are silent no-ops -- probed bit-identical answers at every
# swept value -- which is the worst failure mode a study can have, because the
# resulting flat line reads as "this parameter does not matter".
# ===========================================================================

@rule("sensitivity.ru_without_consumer", ERROR, ("sensitivity",), capability="analysis",
      summary="Sweeping ru on a material whose u option does not read it is a no-op.")
def _sens_ru_no_consumer(ctx):
    if ctx.swept_field != "ru":
        return None
    i, m = ctx.swept_material
    if m is None:
        return None
    u = str(m.get("u") or "").strip().lower()
    if u == "ru":
        return None
    return (f"The sweep varies ru on {ctx.mat_label(i)}, but that material's u is "
            f"'{u or 'blank'}', so ru is never read and the factor of safety does "
            f"not move: probed at ru = 0.0, 0.3, 0.9 and 5.0 the answer is "
            f"bit-identical. Set u = ru on the material, or sweep something it reads "
            f"{_AT_MAT}.")


@rule("sensitivity.rapid_only_field", ERROR, ("sensitivity",), capability="analysis",
      summary="d and psi only act in the rapid drawdown and two-stage seismic analyses, "
              "which a sweep cannot run.")
def _sens_rapid_only(ctx):
    field = ctx.swept_field
    if field not in ("d", "psi"):
        return None
    i, _m = ctx.swept_material
    where = ctx.mat_label(i) if i is not None else "the materials table"
    label = "d" if field == "d" else "psi"
    return (f"The sweep varies {label} on {where}. That parameter is read only by "
            f"the rapid drawdown analysis and the two-stage seismic analysis, and a "
            f"parametric study evaluates the "
            f"single-stage model -- probed at d = 0, 10 and 100 (and psi = 0, 10 "
            f"and 40) the factor of safety is identical at every value {_AT_MAT}.")


@rule("sensitivity.range_crosses_zero", WARNING, ("sensitivity",),
      capability="analysis",
      summary="A swept range that crosses zero takes a positive-only field negative.")
def _sens_range_sign(ctx):
    field = ctx.swept_field
    positive_only = {"gamma": "unit weight", "gamma_sat": "saturated unit weight",
                     "k1": "hydraulic conductivity", "k2": "hydraulic conductivity",
                     "t_max": "tensile capacity", "S": "pile spacing",
                     "D": "pile diameter"}
    if field not in positive_only:
        return None
    vals = ctx.swept_values
    if not vals or min(vals) > 0:
        return None
    lo, hi = min(vals), max(vals)
    doomed = sum(1 for v in vals if v <= 0)
    tail = (f"{field} must stay positive: at zero the engine returns its "
            f"no-solution sentinel and records it as a success, and below zero it "
            f"returns a signed answer. Sweep a strictly positive range.")
    if hi <= 0:
        # Nothing in this range is analysable, so there is no sweep to run and no
        # partial result to preserve -- the only honest answer is to refuse it.
        return (ERROR, f"The sweep of {field} ({positive_only[field]}) runs from "
                       f"{lo:g} to {hi:g}, so every value in it is zero or "
                       f"negative. {tail}")
    return (f"The sweep of {field} ({positive_only[field]}) runs from {lo:g} to "
            f"{hi:g}, which reaches zero or below. {doomed} of {len(vals)} points "
            f"will be skipped. {tail}")


@rule("sensitivity.seismic_sign_discarded", WARNING, ("sensitivity",),
      "The LEM ignores the sign of k, so a range spanning zero is folded in half.")
def _sens_seismic_sign(ctx):
    if ctx.swept_field != "k_seismic" or ctx.sweep_mode != "lem":
        return None
    vals = ctx.swept_values
    if not vals or min(vals) >= 0:
        return None
    return (f"The sweep of k_seismic runs from {min(vals):g} to {max(vals):g}. The "
            f"limit-equilibrium engine applies the magnitude in the failure-driving "
            f"direction and discards the sign, so the negative half of this range "
            f"repeats the positive half: -0.5 and +0.5 return the same factor of "
            f"safety. Sweep magnitudes from 0 upward. (The finite element engine "
            f"does read the sign as a direction.)")


# ===========================================================================
# Family: reliability
#
# The reliability engines refuse several of these at run time already -- but they
# refuse AFTER the critical-surface search, which on a real model is minutes of
# compute thrown away, and one of them raises instead of returning the
# ``(success, result)`` pair its callers handle. Every message here is the one the
# engine itself uses (the builders above), so checking early changes when the user
# is told, never what they are told.
# ===========================================================================

@rule("reliability.no_standard_deviations", ERROR, ("reliability",),
      capability="analysis",
      summary="A reliability run needs at least one non-zero standard deviation.")
def _rel_no_sigmas(ctx):
    for _i, m in enumerate(ctx.materials):
        for key in SIGMA_COLUMNS:
            if _pos(m.get(key)):
                return None
        if _rel_reads_d_psi(ctx, m) and any(_pos(m.get(k)) for k in D_PSI_SIGMAS):
            return None
    return no_sigmas_message()


@rule("reliability.elastic_carries_sigma", ERROR, ("reliability",),
      capability="analysis",
      summary="An elastic material has no strength for a standard deviation to move.")
def _rel_elastic_sigma(ctx):
    for i, m in enumerate(ctx.materials):
        if str(m.get("option") or "").strip().lower() != "elastic":
            continue
        stated = sorted(k for k in SIGMA_COLUMNS if _pos(m.get(k)))
        if stated:
            yield elastic_sigma_message(
                m.get("name", f"Material_{i + 1}"), stated)


@rule("reliability.option_unsupported", ERROR, ("reliability",),
      capability="analysis",
      summary="Only mc and cp carry a reliability perturbation set.")
def _rel_option_unsupported(ctx):
    for i, m in enumerate(ctx.materials):
        opt = str(m.get("option") or "").strip()
        if opt.lower() in ("", "mc", "cp", "ratio", "elastic"):
            continue
        yield unsupported_option_message(m.get("name", f"Material_{i + 1}"), opt)


@rule("reliability.sigma_ignored_by_option", WARNING, ("reliability",),
      "A standard deviation the material's strength model does not read.")
def _rel_sigma_ignored(ctx):
    used = {"mc": ("sigma_gamma", "sigma_c", "sigma_phi"),
            "cp": ("sigma_gamma", "sigma_c", "sigma_cp"),
            "ratio": ("sigma_gamma", "sigma_c", "sigma_cp")}
    for i, m in enumerate(ctx.materials):
        opt = str(m.get("option") or "").strip().lower()
        if opt not in used:
            continue
        for key in SIGMA_COLUMNS:
            if key in used[opt] or not _pos(m.get(key)):
                continue
            yield (f"{ctx.mat_label(i)} has {SIGMA_COLUMNS[key]} = "
                   f"{_fmt(m.get(key))}, but its strength model is option = {opt}, "
                   f"which does not read that parameter. The standard deviation is "
                   f"silently ignored and contributes nothing to the reliability "
                   f"index {_AT_MAT}.")


#: The two standard deviations of the Kc = 1 envelope, read only by a rapid
#: drawdown reliability run and only on an mc material (_rel_reads_d_psi).
D_PSI_SIGMAS = {"sigma_d": "s(d)", "sigma_psi": "s(psi)"}


def _rel_reads_d_psi(ctx, m):
    """True when this reliability run perturbs material ``m``'s d and psi: a rapid
    drawdown run, on an mc material (reliability._strength_param_mapping). The
    slicer gives every other option d = psi = 0, and outside a rapid drawdown
    nothing reads them."""
    return (bool(ctx.selection.get("rapid"))
            and str(m.get("option") or "").strip().lower() == "mc")


@rule("reliability.dead_sigma_columns", ERROR, ("reliability",),
      "s(d) and s(psi) are read only by a rapid drawdown reliability run, on an mc "
      "material.")
def _rel_dead_sigmas(ctx):
    # A rapid drawdown reliability run perturbs an mc material's d and psi by s(d)
    # and s(psi), as it does c and phi. Anywhere else the two are unread: on a
    # cp, ratio or elastic row in a rapid run (a WARNING, the same case as
    # reliability.sigma_ignored_by_option), and in a run without drawdown (an INFO:
    # the same model often runs both ways, and the drawdown run reads them). Where
    # they are the only standard deviations the run carries, it is refused, and
    # this says why rather than leaving "none were provided" to stand alone.
    rapid = bool(ctx.selection.get("rapid"))
    live = any(_pos(m.get(k)) for m in ctx.materials for k in SIGMA_COLUMNS) or any(
        _rel_reads_d_psi(ctx, m) and any(_pos(m.get(k)) for k in D_PSI_SIGMAS)
        for m in ctx.materials)
    for i, m in enumerate(ctx.materials):
        stated = [lbl for key, lbl in D_PSI_SIGMAS.items() if _pos(m.get(key))]
        if not stated or _rel_reads_d_psi(ctx, m):
            continue
        both = " and ".join(stated)
        if rapid:
            opt = str(m.get("option") or "").strip().lower() or "blank"
            text = (f"{ctx.mat_label(i)} carries {both}, but its strength model is "
                    f"option = {opt}, which takes no d or psi: rapid drawdown reads "
                    f"the Kc = 1 envelope on an mc material only.")
        else:
            text = (f"{ctx.mat_label(i)} carries {both}, which only a rapid drawdown "
                    f"reliability run reads, and this run is not one.")
        if not live:
            yield (text + " They are the only standard deviations this run would "
                          "read, so it is refused for carrying none at all. Enter the "
                          f"uncertainty where this run reads it {_AT_MAT}.")
        elif rapid:
            yield (WARNING, text + " The uncertainty is dropped from the reliability "
                                   f"index {_AT_MAT}.")
        else:
            yield (INFO, text + " It is left out of this reliability index; a "
                                f"rapid drawdown run of the model reads it {_AT_MAT}.")


@rule("reliability.sigma_exceeds_mean", ERROR, ("reliability",),
      capability="analysis",
      summary="The Taylor series cannot take a parameter below zero at MLV - sigma.")
def _rel_sigma_exceeds_mean(ctx):
    if ctx.reliability_samples_sigmas:
        # The sampling engines truncate every draw at its physical floor, which IS
        # how the published high-COV treatments handle the bound, so the same model
        # that the Taylor series must decline is admissible there.
        return None
    used = {"mc": (("gamma", "sigma_gamma"), ("c", "sigma_c"), ("phi", "sigma_phi")),
            "cp": (("gamma", "sigma_gamma"), ("c", "sigma_c"), ("cp", "sigma_cp")),
            "ratio": (("gamma", "sigma_gamma"), ("c", "sigma_c"), ("cp", "sigma_cp"))}
    bad = []
    for i, m in enumerate(ctx.materials):
        opt = str(m.get("option") or "").strip().lower()
        pairs = used.get(opt, ())
        if _rel_reads_d_psi(ctx, m):
            pairs = pairs + (("d", "sigma_d"), ("psi", "sigma_psi"))
        for param, key in pairs:
            std = _num(m.get(key))
            mlv = _num(m.get(param))
            if std is None or std <= 0 or mlv is None:
                continue
            if (mlv - std) < 0:
                bad.append(f"material {i + 1} {param} (mean={mlv:.3g}, "
                           f"sigma={std:.3g})")
    if bad:
        return sigma_exceeds_mean_message("; ".join(bad))
    return None


# (reliability.rapid_has_no_effect is retired: every reliability engine runs a
# rapid drawdown now -- the Taylor series on each search and on the fixed
# surface, Monte Carlo and the response surface on every realization of their
# fixed-surface campaign -- and each varies an mc material's d and psi.)


@rule("reliability.mc_samples_too_few", ERROR, ("reliability",),
      "Monte Carlo needs at least two realizations to have a standard deviation.")
def _rel_mc_samples(ctx):
    if ctx.reliability_engine != "mc":
        return None
    n = _num(ctx.selection.get("n_samples"))
    if n is None or n >= 2:
        return None
    return (f"Monte Carlo reliability needs at least 2 samples; this run asks for "
            f"{n:g}. Below two realizations there is no sample standard deviation, "
            f"and the run is refused with a message that blames the model rather "
            f"than the sample count.")


@rule("reliability.fem_mesh_generated", WARNING, ("reliability",),
      "A finite element reliability with no mesh builds one, and the mesh moves beta.")
def _rel_fem_mesh(ctx):
    if "fem" not in ctx.analyses:
        return None
    if ctx.mesh is not None:
        return None
    ext = ctx.ground_extent
    if not ext:
        return None
    size = (ext[1] - ext[0]) / 100.0
    return (f"This finite element reliability run carries no mesh, so one will be "
            f"generated automatically at a target element size of {size:g} (the "
            f"section width divided by 100). Every factor of safety in the "
            f"reliability index comes off that mesh, so the answer depends on a "
            f"discretization nobody chose. Build the mesh explicitly and pass it in "
            f"{_AT_MESH}.")
