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

"""Remedies -- the fixes preflight can offer for what it finds.

A preflight rule says what is wrong. Some of those faults have exactly one
sensible repair, and this module computes it. The governing principle is one
line, and everything else here follows from it:

> **A remedy is always offered and never applied silently.**

A fix nobody asked for is the silent-default disease wearing a helpful face. It
would be worse than the fault it repairs, because the model would then disagree
with the file the user typed and nothing would say so.

The contract
------------

**Two surfaces, both explicit.** In a script a remedy is named, one at a time::

    report = preflight(slope_data, "lem", remedies=["add_ponded_water_load"])
    report.applied            # what was applied, and to which target
    report.model              # the remedied model -- the ORIGINAL is untouched

In an interface it is a button beside the finding. There is no "fix everything"
switch in either place.

**The description is computed before the change.** :func:`propose` returns what a
remedy *would* do -- *"Add 1 distributed-load block, 262 peak, over
x = 346.7 to 594"* -- while the user is still deciding. Applying runs the same
computation, so the label on the button and the change that lands cannot drift
apart.

**Applying produces a finding, not silence.** The ERROR or WARNING is replaced by
an INFO recording what changed and which rule asked for it, and that INFO travels
with the report. A model that ran on a synthesised load says so wherever its
factor of safety is reported.

**Remedies are pure and total.** ``slope_data -> slope_data`` on a copy, no file
writes, and never a partial application. A remedy that cannot fully succeed
declines and leaves the finding standing.

**Preconditions are checked, not assumed.** A remedy that depends on another rule
already being satisfied says so and refuses. The water-load derivation is the
example: it measures along lines whose x values increase, so on a line entered
right to left it declines and names the reversal remedy rather than quietly
deriving nothing.

**A remedy is capability-gated, never clickable into an error.** Every proposal
carries ``available`` together with a ``reason``, so a button dims with a tooltip
naming what is missing rather than being live and failing when pressed -- the same
behaviour, and the same reason string, as the :func:`xslope.preflight.capabilities`
layer that dims an invalid analysis method. :func:`remedy_capabilities` returns
exactly that shape.

What is implemented
-------------------

``reverse_polyline``
    Reverse a piezometric line or a distributed-load block entered right to left.
    Declines on a line whose x values rise and then fall: that is not a reversed
    line, and reversing it would produce a different shape rather than the one
    drawn.
``add_ponded_water_load``
    Add the standing water as a distributed load, derived from the model's own
    water definition through :mod:`xslope.water` -- seepage boundary conditions
    where a seepage analysis is defined, otherwise the stage's piezometric line.
``switch_to_auto_water``
    Hand the water load to the engine: set **Water loads** to ``auto`` (main sheet)
    and remove the transcribed blocks the derivation reproduces, keeping every block
    that is not water. It is the better of the two water remedies wherever it applies, because
    writing blocks into a sheet records a snapshot that goes stale the moment the
    pool moves, while the mode is recomputed at every solve. It declines rather
    than removing a block the derivation does not reproduce: that mismatch is a
    finding about the file, and a remedy is not the place to settle it.
``generate_starting_circles``
    Fill an empty **Circles** table with a starting set derived from the slope
    geometry (:mod:`xslope.generators`).
``generate_noncircular_surface``
    Fill an empty **Non-circular surface** with a surface that tracks the model's
    weak zone. The second answer to an empty-surface model, and the right one where a
    weak layer -- not the slope's own geometry -- controls the mechanism, since no
    circle can follow a seam. Offered only where the generator picks a zone on its
    own: a model with two comparable candidates needs a question asked, and a
    remedy states its change and applies it, it does not open a dialog. Studio's
    zone picker is that path.
``delete_duplicate_water_load``
    Delete each distributed load that repeats the standing water, where **Water
    loads** is ``auto`` and the program already applies it. Every other load stays.
``move_load_to_ground``
    Move a distributed load or a line load straight up or down onto the ground
    surface, adding a point wherever the ground bends under a distributed load.
    Declines on a load that runs past the end of the ground surface, or that is
    drawn vertically, since neither has one place on the ground to go.
``move_seep_bc_to_edge``
    Move a seepage boundary line that just misses the zone edges onto them.
    Declines on a line farther off than 1% of the section height, which could
    belong to more than one edge.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional

from . import preflight as _pf
from .preflight import (_AT_CIRCLES, _AT_DLOADS, _AT_NONCIRC, _AT_PIEZO)


def _water_loads_at(sd):
    """Where a reader finds **Water loads** for this model: ``(main D24)`` on the
    current template, ``(main D23)`` on a v22-v24 file. A model whose own template
    has no such cell (older than v22, or none recorded) is named the current
    template's, which is the only one that can carry the mode."""
    from .fileio import main_sheet_cell
    try:
        cell = main_sheet_cell("water_loads", sd.get("template_version"))
    except (TypeError, ValueError):
        cell = None
    return f"(main {cell or main_sheet_cell('water_loads')})"


class RemedyDeclined(ValueError):
    """Raised when a remedy is asked for and cannot fully succeed.

    Carries the same sentence the proposal's ``reason`` does, so a script and a
    dimmed button explain a refusal identically.
    """


@dataclass(frozen=True)
class RemedyProposal:
    """What a remedy would do, computed before anything is changed.

    Attributes
    ----------
    remedy : str
        The remedy's name, a key of :data:`xslope.preflight.REMEDIES`.
    target : str
        Which object it would change (``"stage1"``, ``"piezo1"``,
        ``"dload:1:2"``). Empty for a remedy that changes the model as a whole.
    key : str
        ``"<remedy>:<target>"`` -- the stable handle a button binds to and a
        script passes back to :func:`apply_remedy`.
    label : str
        The target named the way the interface labels it
        (``"Piezometric Line 1"``), with its sheet carried in the description's
        trailing locator rather than at the front.
    available : bool
        False when the remedy cannot fully succeed on this model.
    reason : str
        Why it cannot -- user-facing copy, ready to use as a tooltip on the dimmed
        button. Empty when the remedy is available.
    description : str
        Exactly what applying would do, stated in the template's vocabulary.
    rule_ids : tuple of str
        The rules that offer this remedy, so a caller can tie a button back to the
        finding it belongs beside.
    """

    remedy: str
    target: str
    key: str
    label: str
    available: bool
    reason: str = ""
    description: str = ""
    rule_ids: tuple = ()
    _apply: Optional[Callable] = field(default=None, repr=False, compare=False)

    def __str__(self):
        head = self.description if self.available else f"unavailable: {self.reason}"
        return f"{self.key}: {head}"


def rule_ids_for(remedy):
    """The ids of every rule that offers ``remedy``.

    Read from the registry rather than restated here, so a rule that starts or
    stops offering a remedy cannot leave a stale list behind. A rule offering
    several answers to one fault is matched on all of them, not only on the primary
    the finding carries.
    """
    return tuple(r.id for r in _pf.rules() if remedy in r.remedies)


# ---------------------------------------------------------------------------
# Small shared helpers
# ---------------------------------------------------------------------------

def _coords(obj):
    from .water import _as_coords
    return _as_coords(obj)


def _order(pts):
    """``"ascending"``, ``"descending"`` or ``"mixed"`` for a polyline's x values.

    The same reading the ordering rules take, from the same helper, so a rule that
    fires and the remedy beside it can never disagree about which case this is.
    """
    return _pf._monotonic_x(pts)


def _shallow(slope_data):
    """A copy safe to write the touched sheets into.

    The model's other entries -- geometry, materials, a mesh -- are shared with the
    original by reference and are never mutated: a remedy replaces whole lists
    rather than editing them in place, so the caller's model comes back unchanged
    whatever happens.
    """
    return dict(slope_data or {})


# ---------------------------------------------------------------------------
# Remedy: reverse a backwards polyline
# ---------------------------------------------------------------------------

def _reverse_line_targets(sd):
    """Every piezometric line and load block whose points do not run left to right."""
    out = []
    for key, target, label, at in (
            ("piezo_line", "piezo1", "Piezometric Line 1", _AT_PIEZO),
            ("piezo_line2", "piezo2", "Piezometric Line 2", _AT_PIEZO)):
        pts = _coords(sd.get(key))
        if len(pts) >= 2 and _order(pts) != "ascending":
            out.append((target, label, at, pts, key, None))
    for stage, key, prefix in ((1, "dloads", "Distributed load"),
                               (2, "dloads2", "Stage-2 distributed load")):
        for n, blk in enumerate(sd.get(key) or []):
            pts = _coords(blk)
            if len(pts) >= 2 and _order(pts) != "ascending":
                out.append((f"dload:{stage}:{n + 1}", f"{prefix} #{n + 1}",
                            _pf._at_dloads(stage), pts, key, n))
    return out


def _propose_reverse(sd):
    proposals = []
    rules = rule_ids_for("reverse_polyline")
    for target, label, at, pts, key, index in _reverse_line_targets(sd):
        if _order(pts) == "mixed":
            proposals.append(RemedyProposal(
                remedy="reverse_polyline", target=target,
                key=f"reverse_polyline:{target}", label=label, available=False,
                reason=(f"{label} does not simply run backwards: its X values rise "
                        f"and then fall. Reversing it would produce a different line "
                        f"from the one drawn -- re-enter the points along the surface "
                        f"in one direction {at}."),
                rule_ids=rules))
            continue
        proposals.append(RemedyProposal(
            remedy="reverse_polyline", target=target,
            key=f"reverse_polyline:{target}", label=label, available=True,
            description=(f"Reverse the {len(pts)} points of {label}, so they run "
                         f"left to right from x = {pts[-1][0]:.6g} to "
                         f"x = {pts[0][0]:.6g} {at}."),
            rule_ids=rules,
            _apply=lambda model, key=key, index=index: _apply_reverse(model, key, index)))
    return proposals


def _apply_reverse(sd, key, index):
    """Reverse one line, keeping the shape the model stores it in.

    A piezometric line is a list of coordinate pairs on one model and a shapely
    line on another; handing back the other form would be a second, unannounced
    change to the model.
    """
    out = _shallow(sd)
    if index is None:
        obj = sd.get(key)
        if hasattr(obj, "coords"):
            from shapely.geometry import LineString
            out[key] = LineString(list(reversed(list(obj.coords))))
        else:
            out[key] = list(reversed(list(obj)))
    else:
        blocks = list(sd.get(key) or [])
        blocks[index] = list(reversed(blocks[index]))
        out[key] = blocks
    return out


# ---------------------------------------------------------------------------
# Remedy: add the ponded water as a distributed load
# ---------------------------------------------------------------------------

def _is_staged(sd):
    """True when the model carries a second stage -- a rapid-drawdown deck."""
    bc2 = sd.get("seepage_bc2") or {}
    return bool(_coords(sd.get("piezo_line2")) or sd.get("dloads2")
                or bc2.get("specified_heads") or bc2.get("specified_fluxes")
                or bc2.get("exit_face"))


def _stage_sheets(stage):
    """``(blocks key, directions key, the set's name in the editor)``."""
    if stage == 1:
        return "dloads", "dload_dirs", "Distributed loads"
    return "dloads2", "dload2_dirs", "Stage-2 distributed loads"


def _propose_ponded(sd):
    from .water import derive_water_loads
    rules = rule_ids_for("add_ponded_water_load")
    proposals = []
    mode = str(sd.get("water_loads") or "manual").strip().lower()
    for stage in (1, 2):
        key, _dirs_key, sheet = _stage_sheets(stage)
        if stage == 2 and not _is_staged(sd):
            # A model with no second stage at all has no stage-2 sheet to be missing
            # a load from; offering the button there would be answering a question
            # nobody asked.
            continue
        target = f"stage{stage}"
        at = _pf._at_dloads(stage)
        base = dict(remedy="add_ponded_water_load", target=target,
                    key=f"add_ponded_water_load:{target}",
                    label=sheet, rule_ids=rules)
        if mode == "auto":
            # Nothing to write into: the engine derives the load at solve time, and
            # a block written here would be counted a second time.
            proposals.append(RemedyProposal(
                available=False,
                reason=(f"Water loads is set to auto {_water_loads_at(sd)}, so the "
                        f"engine derives this load itself -- adding it here would "
                        f"count the water twice."), **base))
            continue
        derived = derive_water_loads(sd, stage=stage)
        if not derived["blocks"]:
            if not derived["reason"]:
                continue
            proposals.append(RemedyProposal(available=False, reason=derived["reason"],
                                            **base))
            continue
        a, b = derived["reach"]
        overlapping = _overlapping_blocks(sd.get(key) or [], a, b)
        if overlapping:
            proposals.append(RemedyProposal(
                available=False,
                reason=(f"{sheet} already carry "
                        f"{'a load' if len(overlapping) == 1 else 'loads'} over "
                        f"x = {a:.6g} to {b:.6g} (block "
                        f"{', '.join('#%d' % i for i in overlapping)}). Adding the "
                        f"derived water there would count the reservoir twice; check "
                        f"the existing block instead {at}."), **base))
            continue
        n = len(derived["blocks"])
        proposals.append(RemedyProposal(
            available=True,
            description=(f"Add {n} block{'' if n == 1 else 's'} to {sheet}, "
                         f"{derived['peak']:.6g} peak, over x = {a:.6g} to "
                         f"{b:.6g}, derived from {derived['source']} {at}."),
            _apply=lambda model, stage=stage: _apply_ponded(model, stage), **base))
    return proposals


def _overlapping_blocks(blocks, a, b):
    """1-based indices of existing blocks whose x-range overlaps ``[a, b]``."""
    hits = []
    for n, blk in enumerate(blocks):
        pts = _coords(blk)
        if not pts:
            continue
        lo, hi = min(p[0] for p in pts), max(p[0] for p in pts)
        if lo <= b and hi >= a:
            hits.append(n + 1)
    return hits


def _apply_ponded(sd, stage):
    from .water import derive_water_loads
    key, dirs_key, _sheet = _stage_sheets(stage)
    derived = derive_water_loads(sd, stage=stage)
    if not derived["blocks"]:
        raise RemedyDeclined(derived["reason"] or "no water load could be derived")
    out = _shallow(sd)
    out[key] = list(sd.get(key) or []) + [list(b) for b in derived["blocks"]]
    dirs = list(sd.get(dirs_key) or [])
    while len(dirs) < len(sd.get(key) or []):
        dirs.append("normal")
    out[dirs_key] = dirs + list(derived["dirs"])
    return out


# ---------------------------------------------------------------------------
# Remedy: switch a model to automatic water loads
# ---------------------------------------------------------------------------

def _water_change(sd):
    """What switching this model to auto would do, per stage, or why it cannot.

    Returns ``(changes, reason)``. ``changes`` is ``{stage: (keep, drop, derived,
    match)}`` -- the blocks that survive, the transcribed water blocks the
    derivation replaces, and the measured agreement between them.

    The whole judgement is one question asked per stage: does the derivation
    reproduce what was transcribed? Where it does, the transcribed block is the
    reservoir and the mode change is an exact substitution. Where it does not, the
    remedy declines rather than removing a block whose replacement would be a
    different load -- that mismatch is a finding about the file, and quietly
    resolving it in the direction of the derivation is precisely what a remedy
    must not do.
    """
    from .water import derive_water_loads, match_water_blocks
    changes = {}
    for stage in (1, 2):
        key, _dirs_key, sheet = _stage_sheets(stage)
        blocks = list(sd.get(key) or [])
        derived = derive_water_loads(sd, stage=stage)
        found = match_water_blocks(blocks, derived["blocks"])
        if derived["blocks"] and found["missing"]:
            # Water the engine would add that nothing in the sheet stands for. The
            # switch is still safe when the sheet is empty (there was nothing to
            # double-count), but not when it carries something over the same reach.
            over = [i for i in found["unmatched"]
                    if _overlapping_blocks([blocks[i]], *derived["reach"])]
            if over:
                return None, (
                    f"{sheet} carry a load over the pool's reach "
                    f"(x = {derived['reach'][0]:.6g} to {derived['reach'][1]:.6g}) "
                    f"that the derived water load does not reproduce. Switching to "
                    f"auto would either double it or replace it with a different "
                    f"load, so the difference has to be resolved first: check block "
                    f"#{over[0] + 1} against {derived['source']} "
                    f"{_pf._at_dloads(stage)}.")
        changes[stage] = ([b for i, b in enumerate(blocks) if i in found["unmatched"]],
                          [i for i, _j, _m in found["pairs"]], derived, found)
    if not any(c[1] for c in changes.values()):
        blocks1 = list(sd.get("dloads") or [])
        derived1 = changes[1][2]
        if blocks1 and not derived1["blocks"]:
            # The case that must not be waved through: the sheet carries loads and
            # the engine would derive nothing, so switching would leave the model
            # with whatever those blocks are and no water of its own. Name why the
            # derivation is empty -- that is the thing to fix, if anything is.
            why = derived1["reason"] or "the derivation produced nothing"
            return None, (
                f"Switching to auto would derive no water load at all for this "
                f"model: {why}. The {len(blocks1)} distributed load block(s) would "
                f"be left standing as ordinary loads, so the mode change would not "
                f"express what the file already says {_AT_DLOADS}.")
        return None, ("This model has no transcribed water load for the derivation "
                      "to take over: setting Water loads to auto would add the "
                      "standing water rather than replace anything, which is a "
                      "change to the analysis rather than a change of expression "
                      f"{_water_loads_at(sd)}.")
    return changes, ""


def _propose_switch_to_auto(sd):
    rules = rule_ids_for("switch_to_auto_water")
    base = dict(remedy="switch_to_auto_water", target="water_loads",
                key="switch_to_auto_water:water_loads",
                label=f"Water loads {_water_loads_at(sd)}", rule_ids=rules)
    if str(sd.get("water_loads") or "manual").strip().lower() == "auto":
        return []                       # already automatic: nothing to switch
    changes, reason = _water_change(sd)
    if changes is None:
        return [RemedyProposal(available=False, reason=reason, **base)]
    parts = []
    for stage, (keep, drop, derived, found) in sorted(changes.items()):
        if not drop:
            continue
        _key, _dirs, sheet = _stage_sheets(stage)
        worst = found["worst"]
        parts.append(
            f"remove {len(drop)} block{'' if len(drop) == 1 else 's'} from "
            f"{sheet} ("
            + ", ".join(f"#{i + 1}" for i in drop)
            + f"), which the derivation from {derived['source']} reproduces to "
              f"within {100 * worst:.2g}% "
              f"(resultant {derived['resultant']:.6g})"
            + (f", keeping {len(keep)} other block{'' if len(keep) == 1 else 's'}"
               if keep else ""))
    return [RemedyProposal(
        available=True,
        description=("Set Water loads to auto and " + "; and ".join(parts)
                     + ". The engine then derives the water load from the model's "
                       "water definition at every solve, so it can never go stale "
                       f"when the pool moves {_water_loads_at(sd)}."),
        _apply=_apply_switch_to_auto, **base)]


def _apply_switch_to_auto(sd):
    changes, reason = _water_change(sd)
    if changes is None:
        raise RemedyDeclined(reason)
    out = _shallow(sd)
    out["water_loads"] = "auto"
    for stage, (keep, drop, _derived, _found) in changes.items():
        key, dirs_key, _sheet = _stage_sheets(stage)
        blocks = list(sd.get(key) or [])
        dirs = list(sd.get(dirs_key) or [])
        while len(dirs) < len(blocks):
            dirs.append("normal")
        out[key] = keep
        out[dirs_key] = [d for i, d in enumerate(dirs) if i not in set(drop)]
    return out


# ---------------------------------------------------------------------------
# Remedy: generate a starting set of circles
# ---------------------------------------------------------------------------

def _propose_circles(sd):
    from .generators import generate_starting_circles
    rules = rule_ids_for("generate_starting_circles")
    base = dict(remedy="generate_starting_circles", target="circles",
                key="generate_starting_circles:circles", label="Circles",
                rule_ids=rules)
    if sd.get("circles"):
        return []                       # there is already a starting surface
    result = generate_starting_circles(sd, report=True)
    if not result["circles"]:
        return [RemedyProposal(available=False, reason=result["reason"], **base)]
    n = len(result["circles"])
    return [RemedyProposal(
        available=True,
        description=(f"Add {n} starting circle{'' if n == 1 else 's'}: "
                     f"{result['summary']} {_AT_CIRCLES}."),
        _apply=_apply_circles, **base)]


def _apply_circles(sd):
    from .generators import generate_starting_circles
    circles = generate_starting_circles(sd)
    if not circles:
        raise RemedyDeclined("no starting circle could be derived from the geometry")
    out = _shallow(sd)
    out["circles"] = list(sd.get("circles") or []) + circles
    out["circular"] = True
    return out


# ---------------------------------------------------------------------------
# Remedy: generate a non-circular surface along the weak zone
# ---------------------------------------------------------------------------

def _propose_noncirc(sd):
    """Offer the weak-zone surface, but only where the generator picked a zone itself.

    An empty-surface model has two repairs, not one, and which is right depends on
    what controls the mechanism. Where the slope's own geometry does, a starting set
    of circles is the answer; where a weak layer does, no circle can follow the seam
    and the tracked polyline is the only usable seed. Both are therefore offered on
    ``surface.none_defined``, and the model decides which is live.

    The gate is the generator's own confidence, not a second opinion computed here.
    :func:`~xslope.generators.generate_noncircular_surface` picks a zone without
    asking only when the weakest is at or under ``_SEPARATION`` times the next
    weakest; where two zones are comparable it returns the ranked candidates and no
    surface. That case is not offered AT ALL -- not offered-and-dimmed -- because
    nothing is wrong with the model and there is nothing for a button to say. The
    honest response to two comparable seams is to ask which one, and asking is a
    dialog: Studio's zone picker. A remedy states its exact change before applying
    it, so a remedy that had to raise a question first would be a different thing
    wearing this one's contract.

    The single-zone model is silent for the same reason: with one material the
    mechanism follows the slope's geometry, which is what the circles remedy beside
    this one produces.

    A zone that WAS picked and whose track could not be built is a different case,
    and that one dims with the generator's reason -- the model was understood and the
    geometry refused, which is worth saying.
    """
    from .generators import generate_noncircular_surface
    rules = rule_ids_for("generate_noncircular_surface")
    base = dict(remedy="generate_noncircular_surface", target="non_circ",
                key="generate_noncircular_surface:non_circ",
                label="Non-circular surface", rule_ids=rules)
    if sd.get("non_circ"):
        return []                       # there is already a non-circular surface
    result = generate_noncircular_surface(sd, report=True)
    if not result["surface"]:
        if result["zone"] is None:
            # No zone was chosen: no zones at all, one zone, or two comparable ones.
            # None of those is this remedy's business; see the note above.
            return []
        return [RemedyProposal(available=False, reason=result["reason"], **base)]
    n = len(result["surface"])
    return [RemedyProposal(
        available=True,
        description=(f"Add a {n}-point non-circular surface tracking the "
                     f"'{result['zone'].name}' zone: {result['summary']} "
                     f"{_AT_NONCIRC}."),
        _apply=_apply_noncirc, **base)]


def _apply_noncirc(sd):
    """The same call the proposal made, so the button's label and the change agree."""
    from .generators import generate_noncircular_surface
    result = generate_noncircular_surface(sd, report=True)
    if not result["surface"]:
        raise RemedyDeclined(result["reason"] or
                             "no weak-zone surface could be derived from the geometry")
    out = _shallow(sd)
    out["non_circ"] = list(sd.get("non_circ") or []) + list(result["surface"])
    out["circular"] = False
    return out


# ---------------------------------------------------------------------------
# Remedy: delete a distributed load that repeats the automatic water
# ---------------------------------------------------------------------------

def _duplicate_water(sd, stage):
    """``(derived, match)`` for one stage in automatic mode: the water the program
    applies and the distributed loads that repeat it. The double-count rule's own
    test, so the blocks deleted are exactly the ones it names."""
    from .water import derive_water_loads, match_water_blocks
    derived = derive_water_loads(sd, stage=stage)
    key, _dirs_key, _sheet = _stage_sheets(stage)
    return derived, match_water_blocks(sd.get(key) or [], derived["blocks"])


def _propose_delete_duplicate(sd):
    if str(sd.get("water_loads") or "manual").strip().lower() != "auto":
        return []
    rules = rule_ids_for("delete_duplicate_water_load")
    proposals = []
    for stage in (1, 2):
        key, _dirs_key, sheet = _stage_sheets(stage)
        blocks = sd.get(key) or []
        if not blocks:
            continue
        derived, found = _duplicate_water(sd, stage)
        drop = [i for i, _j, _m in found["pairs"]]
        if not drop:
            continue
        one = len(drop) == 1
        kept = len(blocks) - len(drop)
        prefix = "distributed load" if stage == 1 else "stage-2 distributed load"
        proposals.append(RemedyProposal(
            remedy="delete_duplicate_water_load", target=f"stage{stage}",
            key=f"delete_duplicate_water_load:stage{stage}", label=sheet,
            available=True,
            description=(
                f"Delete {prefix}{'' if one else 's'} "
                f"{', '.join(f'#{i + 1}' for i in drop)}, which "
                f"{'repeats' if one else 'repeat'} the standing water that is "
                f"already applied automatically from {derived['source']}"
                + (f", to within {100 * found['worst']:.2g}%"
                   if found["worst"] > 5e-4 else "")
                + (f". The other {'load stays' if kept == 1 else f'{kept} loads stay'}"
                   if kept else "")
                + f" {_pf._at_dloads(stage)}."),
            rule_ids=rules,
            _apply=lambda model, stage=stage: _apply_delete_duplicate(model, stage)))
    return proposals


def _apply_delete_duplicate(sd, stage):
    key, dirs_key, _sheet = _stage_sheets(stage)
    _derived, found = _duplicate_water(sd, stage)
    drop = {i for i, _j, _m in found["pairs"]}
    blocks = list(sd.get(key) or [])
    dirs = list(sd.get(dirs_key) or [])
    dirs += ["normal"] * (len(blocks) - len(dirs))
    out = _shallow(sd)
    out[key] = [b for i, b in enumerate(blocks) if i not in drop]
    out[dirs_key] = [d for i, d in enumerate(dirs) if i not in drop]
    return out


# ---------------------------------------------------------------------------
# Remedy: move a load onto the ground surface
# ---------------------------------------------------------------------------

def _ground_y(ground, x, y, tol):
    """The ground elevation at ``x`` nearest ``y``, or ``None`` past either end.

    Nearest, because a vertical face has a range of elevations at one ``x``."""
    lo, hi = min(p[0] for p in ground), max(p[0] for p in ground)
    if x < lo - tol or x > hi + tol:
        return None
    x = min(max(x, lo), hi)
    found = []
    for (xa, ya), (xb, yb) in zip(ground, ground[1:]):
        if not min(xa, xb) <= x <= max(xa, xb):
            continue
        if xa == xb:
            found.append(min(max(y, min(ya, yb)), max(ya, yb)))
        else:
            found.append(ya + (x - xa) / (xb - xa) * (yb - ya))
    return min(found, key=lambda g: abs(g - y)) if found else None


def _block_on_ground(block, line, tol):
    """A distributed-load block moved onto the ground: ``(points, reason)``, with
    one of the two ``None``.

    Each point moves straight up or down. The limit equilibrium solution reads a
    load by its x values and lays it on the ground there, so a vertical move leaves
    that answer as it was. A ground vertex between two points is added with the
    pressure interpolated in x, since the load has to follow the ground between
    them for the finite element solution to find it."""
    ground = list(line.coords)
    moved = []
    for q in block:
        x, y = float(q["X"]), float(q["Y"])
        g = _ground_y(ground, x, y, tol)
        if g is None:
            return None, "runs past the end of the ground surface"
        moved.append(dict(q, Y=g))
    for a, b, ma, mb in zip(block, block[1:], moved, moved[1:]):
        if (abs(a["X"] - b["X"]) <= tol and abs(a["Y"] - b["Y"]) > tol
                and abs(ma["Y"] - mb["Y"]) <= tol):
            return None, ("has a vertical stretch beside the ground surface, and there "
                          "is no one place on the ground for it")
    from shapely.geometry import Point
    bends = [(line.project(Point(v)), v) for v in line.simplify(0.0).coords]
    out = [moved[0]]
    for a, b in zip(moved, moved[1:]):
        sa, sb = (line.project(Point(q["X"], q["Y"])) for q in (a, b))
        between = [(s, v) for s, v in bends
                   if min(sa, sb) + tol < s < max(sa, sb) - tol]
        for _s, (x, y) in (between if sa <= sb else reversed(between)):
            span = b["X"] - a["X"]
            t = (x - a["X"]) / span if abs(span) > tol else 0.0
            t = min(max(t, 0.0), 1.0)
            out.append({"X": float(x), "Y": float(y),
                        "Normal": a["Normal"] + t * (b["Normal"] - a["Normal"])})
        out.append(b)
    return out, None


def _propose_move_load(sd):
    from .fem import DLOAD_NODE_TOLERANCE
    from .fileio import line_load_ground_tolerance
    line = sd.get("ground_surface")
    lem_tol = line_load_ground_tolerance(line)
    if lem_tol is None:
        return []
    tol = 1e-9 * max(1.0, line.length)
    ctx = _pf._Ctx(sd, "lem", None)
    off = {}                  # (stage, label) -> [distance, rules that report it]
    for rule_id, limit in (("dload.off_ground_surface", lem_tol),
                           ("dload.off_ground_surface_fem", DLOAD_NODE_TOLERANCE)):
        for stage in (1, 2):
            for label, d, _p in _pf._dload_offsets(ctx, stage, limit):
                off.setdefault((stage, label), [d, []])[1].append(rule_id)
    proposals = []
    for stage in (1, 2):
        key, _dirs_key, _sheet = _stage_sheets(stage)
        at = _pf._at_dloads(stage)
        for n, (label, _pts) in enumerate(ctx.dload_blocks(stage)):
            if (stage, label) not in off:
                continue
            d, rules = off[(stage, label)]
            base = dict(remedy="move_load_to_ground", target=f"dload:{stage}:{n + 1}",
                        key=f"move_load_to_ground:dload:{stage}:{n + 1}", label=label,
                        rule_ids=tuple(rules))
            points, reason = _block_on_ground(sd[key][n], line, tol)
            if points is None:
                proposals.append(RemedyProposal(
                    available=False, reason=f"{label} {reason}. Edit its points {at}.",
                    **base))
                continue
            added = len(points) - len(sd[key][n])
            proposals.append(RemedyProposal(
                available=True,
                description=(f"Move the points of {label} straight up or down onto "
                             f"the ground surface, {d:.3g} at most"
                             + (f", and add {added} point{'' if added == 1 else 's'} "
                                f"where the ground bends" if added else "")
                             + f". The pressures stay as entered {at}."),
                _apply=lambda model, key=key, n=n, points=points:
                    _replace_item(model, key, n, points), **base))
    from shapely.geometry import Point
    for n, ll in enumerate(sd.get("line_loads") or []):
        x, y = _pf._num(ll.get("x")), _pf._num(ll.get("y"))
        if x is None or y is None or line.distance(Point(x, y)) <= lem_tol:
            continue
        label = _pf._lload_label(ll, n)
        base = dict(remedy="move_load_to_ground", target=f"lload:{n + 1}",
                    key=f"move_load_to_ground:lload:{n + 1}", label=label,
                    rule_ids=("lload.off_ground_surface",))
        g = _ground_y(list(line.coords), x, y, tol)
        if g is None:
            proposals.append(RemedyProposal(
                available=False,
                reason=(f"{label} is past the end of the ground surface. Edit its "
                        f"point {_pf._AT_LLOADS}."), **base))
            continue
        proposals.append(RemedyProposal(
            available=True,
            description=(f"Move {label} straight {'down' if g < y else 'up'} from "
                         f"({x:.6g}, {y:.6g}) to the ground surface at "
                         f"({x:.6g}, {g:.6g}). Its size and direction stay as entered "
                         f"{_pf._AT_LLOADS}."),
            _apply=lambda model, n=n, moved=dict(ll, y=g):
                _replace_item(model, "line_loads", n, moved), **base))
    return proposals


def _replace_item(sd, key, n, value):
    """A copy of the model with item ``n`` of one list replaced."""
    out = _shallow(sd)
    items = list(sd.get(key) or [])
    items[n] = value
    out[key] = items
    return out


# ---------------------------------------------------------------------------
# Remedy: move a seepage boundary line onto the zone edges
# ---------------------------------------------------------------------------

#: A boundary line may be this far off the zone edges, as a fraction of the section
#: height, and still be read as meant for the nearest one.
SEEP_BC_MOVE_FRAC = 0.01


def _line_on_edges(coords, edge, limit, tol, level=None):
    """A boundary line moved onto the zone edges, or ``None`` where part of it is
    farther than ``limit`` from them.

    A point already on an edge stays. One at the water ``level`` keeps its elevation
    and moves in x, since it is where the water meets the face and the rounded number
    is its x. One beside a corner (about as close to it as to the nearest edge) goes
    to the corner. Any other keeps one coordinate as entered and takes the shorter
    move in the other. Where a segment still leaves the edges, the corners beside it
    are added to it."""
    from shapely.geometry import LineString, Point
    from shapely.ops import nearest_points
    corners = sorted({tuple(v) for g in getattr(edge, "geoms", [edge])
                      for v in g.coords})

    x0, y0, x1, y1 = edge.bounds

    def along(q, path, d):
        """Where ``path`` through ``q`` meets the nearest edge: (distance, point)."""
        hit = edge.intersection(LineString(path))
        if hit.is_empty:
            return None
        on = nearest_points(hit, Point(q))[0]
        dist = on.distance(Point(q))
        return (dist, on) if dist <= 10.0 * d else None

    def to_edge(q):
        d = edge.distance(Point(q))
        if d <= tol:
            return tuple(q)
        if d > limit:
            return None
        across = along(q, [(x0 - 1.0, q[1]), (x1 + 1.0, q[1])], d)
        if across and level is not None and abs(q[1] - level) <= tol:
            return (across[1].x, q[1])
        dist, corner = min((Point(q).distance(Point(v)), v) for v in corners)
        if dist <= min(limit, 4.0 * d):
            return corner
        up = along(q, [(q[0], y0 - 1.0), (q[0], y1 + 1.0)], d)
        if across and (not up or across[0] <= up[0]):
            return (across[1].x, q[1])
        if up:
            return (q[0], up[1].y)
        on = nearest_points(edge, Point(q))[0]
        return (on.x, on.y)

    moved = [to_edge(q) for q in coords]
    if any(q is None for q in moved):
        return None
    out = [moved[0]]
    for a, b in zip(moved, moved[1:]):
        if a == b:
            continue
        seg = LineString([a, b])
        if _pf._worst_offset(edge, [a, b])[0] > tol:
            beside = sorted((seg.project(Point(v)), v) for v in corners
                            if v not in (a, b) and seg.distance(Point(v)) <= limit)
            out += [v for s, v in beside if 0.0 < s < seg.length]
        out.append(b)
    if len(out) < 2 or _pf._worst_offset(edge, out)[0] > tol:
        return None
    return out


def _propose_move_seep_bc(sd):
    ctx = _pf._Ctx(sd, "seep", None)
    off = _pf._seep_bc_lines_off_edges(ctx)
    if not off:
        return []
    edge, tol = _pf._zone_edges(ctx), _pf._bc_node_tolerance(ctx)
    _x0, y0, _x1, y1 = ctx.domain.bounds
    limit = SEEP_BC_MOVE_FRAC * (y1 - y0)
    rules = rule_ids_for("move_seep_bc_to_edge")
    proposals = []
    for n_set, kind, n, name, coords, d, _p in off:
        at = _pf._AT_SEEPBC if n_set == 1 else _pf._AT_SEEPBC2
        target = f"{kind}:{n_set}:{n + 1}"
        base = dict(remedy="move_seep_bc_to_edge", target=target,
                    key=f"move_seep_bc_to_edge:{target}", label=name, rule_ids=rules)
        level = None
        if kind == "head":
            bc = sd.get("seepage_bc" if n_set == 1 else "seepage_bc2") or {}
            level = _pf._num(bc["specified_heads"][n].get("head"))
        points = _line_on_edges(coords, edge, limit, tol, level)
        if points is None:
            proposals.append(RemedyProposal(
                available=False,
                reason=(f"{name} is up to {d:.3g} off the zone edges, too far to tell "
                        f"which edge it is meant for. Edit its points {at}."), **base))
            continue
        moves = [f"({a[0]:.6g}, {a[1]:.6g}) to ({b[0]:.6g}, {b[1]:.6g})"
                 for a, b in _moved_points(coords, points, edge, tol)]
        added = len(points) - len(coords)
        does = []
        if moves:
            does.append(f"Move {name[0].lower() + name[1:]} onto the zone edges: "
                        + "; ".join(moves))
        if added > 0:
            does.append(f"{'Add' if not moves else 'add'} {added} "
                        f"point{'' if added == 1 else 's'} "
                        + (f"to {name[0].lower() + name[1:]} " if not moves else "")
                        + "at the corners it passes")
        proposals.append(RemedyProposal(
            available=True, description=", and ".join(does) + f" {at}.",
            _apply=lambda model, n_set=n_set, kind=kind, n=n, points=points:
                _apply_move_seep_bc(model, n_set, kind, n, points), **base))
    return proposals


def _moved_points(before, after, edge, tol):
    """``(from, to)`` for each point of ``before`` that was off the edges."""
    from shapely.geometry import Point
    return [(q, min(after, key=lambda v: Point(v).distance(Point(q))))
            for q in before if edge.distance(Point(q)) > tol]


def _apply_move_seep_bc(sd, n_set, kind, n, points):
    from .seep import exit_face_value, exit_faces
    key = "seepage_bc" if n_set == 1 else "seepage_bc2"
    out = _shallow(sd)
    bc = dict(sd.get(key) or {})
    if kind == "exit":
        faces = exit_faces(bc)
        faces[n] = list(points)
        bc["exit_face"] = exit_face_value(faces)
    else:
        name = "specified_heads" if kind == "head" else "specified_fluxes"
        rows = list(bc.get(name) or [])
        rows[n] = dict(rows[n], coords=list(points))
        bc[name] = rows
    out[key] = bc
    return out


# ---------------------------------------------------------------------------
# The registry, and the three entry points
# ---------------------------------------------------------------------------

#: ``name -> proposal builder``, one for every name in
#: :data:`xslope.preflight.REMEDIES`.
REMEDY_BUILDERS = {
    "reverse_polyline": _propose_reverse,
    "add_ponded_water_load": _propose_ponded,
    "switch_to_auto_water": _propose_switch_to_auto,
    "generate_starting_circles": _propose_circles,
    "generate_noncircular_surface": _propose_noncirc,
    "delete_duplicate_water_load": _propose_delete_duplicate,
    "move_load_to_ground": _propose_move_load,
    "move_seep_bc_to_edge": _propose_move_seep_bc,
}


def implemented():
    """The names of the remedies that have a transformation behind them."""
    return tuple(sorted(REMEDY_BUILDERS))


def remedy_proposals(slope_data, remedies=None):
    """Every remedy this model could be offered, available or dimmed with a reason.

    One proposal per *target*: the ponded-water remedy is evaluated per stage and
    the reversal remedy per line, because a button is offered per object and an
    availability answer that averaged over several would be wrong for each of them.

    Parameters
    ----------
    slope_data : dict
        Nothing is mutated.
    remedies : iterable of str, optional
        Restrict to these remedy names. Unknown names raise.

    Returns
    -------
    list of RemedyProposal
    """
    names = list(remedies) if remedies is not None else list(REMEDY_BUILDERS)
    out = []
    for name in names:
        if name not in _pf.REMEDIES:
            raise ValueError(f"unknown remedy {name!r}; known remedies: "
                             f"{', '.join(sorted(_pf.REMEDIES))}")
        out.extend(REMEDY_BUILDERS[name](slope_data or {}))
    return out


def propose(slope_data, remedy, target=None):
    """One remedy's proposal for one target, computed without changing anything.

    ``target`` may be omitted when the remedy has exactly one target on this model.
    Raises :class:`RemedyDeclined` when there is nothing for the remedy to act on,
    since a proposal that described no change would be indistinguishable from one
    that had already been applied.
    """
    found = [p for p in remedy_proposals(slope_data, [remedy])
             if target is None or p.target == target or p.key == target]
    if not found:
        raise RemedyDeclined(
            f"the remedy {remedy!r} has nothing to act on in this model"
            + (f" (target {target!r})" if target else ""))
    if len(found) > 1:
        raise RemedyDeclined(
            f"the remedy {remedy!r} has {len(found)} targets on this model "
            f"({', '.join(p.target for p in found)}); name the one you mean")
    return found[0]


def remedy_capabilities(slope_data, remedies=None):
    """``{key: Capability}`` for every remedy this model could be offered.

    The interface query for remedy buttons, in the same shape and with the same
    reason strings as :func:`xslope.preflight.capabilities`: a button binds to a
    proposal's ``key``, shows it dimmed when ``available`` is False, and puts
    ``reason`` in the tooltip.
    """
    return {p.key: _pf.Capability(p.available, p.reason)
            for p in remedy_proposals(slope_data, remedies)}


def apply_remedy(slope_data, remedy, target=None):
    """Apply one remedy and report what it did.

    Returns ``(model, finding)``: a copy of the model with the change applied, and
    the INFO finding that records it. The input model is not touched.

    Raises :class:`RemedyDeclined`, carrying the proposal's own reason, when the
    remedy cannot fully succeed. Nothing is half-applied: either the whole change
    lands or the model comes back unchanged and the original finding stands.
    """
    proposal = propose(slope_data, remedy, target)
    if not proposal.available:
        raise RemedyDeclined(proposal.reason)
    model = proposal._apply(slope_data)
    return model, applied_finding(proposal)


def applied_finding(proposal):
    """The INFO that records an applied remedy, for the report it travels with."""
    rules = ", ".join(proposal.rule_ids)
    return _pf.Finding(
        rule_id=f"remedy.{proposal.remedy}",
        severity=_pf.INFO,
        message=(f"Remedy applied to this model, on request: {proposal.description} "
                 f"This was offered by "
                 f"{'the rule ' + rules if rules else 'preflight'}, and the model that "
                 f"ran is not the file as saved."),
        remedy=proposal.remedy)
