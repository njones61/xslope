"""Assistant — the agent loop behind the chat dock (Phase B: multi-provider).

A manual tool-use loop (so each tool call can be gated by a confirm dialog) over
**LiteLLM**, so the same loop drives Claude, OpenAI, or a local Ollama model —
chosen in Settings (:mod:`studio.ai.config`). The blocking completion calls run on
a ``QThread``; each ``run_python`` call is marshalled to the GUI thread (modal
confirm + document mutation + re-render) and the worker waits for the result.
Conversation history (OpenAI message format) persists across turns. See §14.
"""

from __future__ import annotations

import json
import os
import re
import threading

from PySide6.QtCore import QObject, QThread, Signal

from .config import PROVIDERS, AssistantConfig

#: What a snippet that changes the model gets back while a Studio run is going.
RUN_GOING_REFUSED = (
    "A run is going in Studio, so the model can't be changed, and this snippet's "
    "changes were not made. You can still read the model. Tell the user to wait for "
    "the run to finish, or to cancel it, before you make the change.")

MAX_TOKENS = 32000

#: Most characters of one snippet's printed output that go back to the model —
#: and to the dock, which shows the model's copy. Everything a snippet prints is
#: input to the next completion, billed like any other input, so one print of a
#: whole result (a strength reduction's arrays: 820,000 characters, 453,000
#: tokens, one $2.27 call on a flagship model) costs more than the rest of a
#: session together. The size is read off what useful output actually is: over
#: the 450 snippets of the recorded tutorial and benchmark sessions, 99% printed
#: under 7,700 characters and the largest that was not a raw dump printed 15,120
#: (a 202-line diagnosis); a 40-slice table with a dozen columns is about 5,400.
#: The cap sits just above the largest, so no output a session has needed is
#: cut, and the head and tail it keeps hold a run's progress log and its last
#: lines.
OUTPUT_CAP_CHARS = 16_000
#: How the cap is split: the first characters (where a run's log and the start
#: of a table are) and the last ones (where the final prints are).
OUTPUT_HEAD_CHARS = 10_000
OUTPUT_TAIL_CHARS = 6_000


def cap_output(text, cap=OUTPUT_CAP_CHARS, head=OUTPUT_HEAD_CHARS,
               tail=OUTPUT_TAIL_CHARS):
    """``text`` cut to its head and tail when it is longer than ``cap``.

    The cut falls on line breaks where it can, and a plain marker in its place
    says how much was left out and how to avoid it, so the model reads that its
    printout was shortened rather than that the output ended oddly.
    """
    text = text or ""
    if len(text) <= cap:
        return text
    start = text[:head]
    nl = start.rfind("\n")
    if nl > head // 2:
        start = start[:nl]
    end = text[-tail:]
    nl = end.find("\n")
    if 0 <= nl < tail // 2:
        end = end[nl + 1:]
    cut = text[len(start):len(text) - len(end)]
    marker = ("[... {:,} characters ({:,} lines) of printed output cut here. The "
              "snippet printed {:,} characters, and only the first and last parts "
              "are shown. Print less: the values you need, not whole results or "
              "arrays.]").format(len(cut), cut.count("\n"), len(text))
    return start.rstrip("\n") + "\n" + marker + "\n" + end.lstrip("\n")

# OpenAI/LiteLLM function-tool format (works across providers).
RUN_PYTHON_TOOL = {
    "type": "function",
    "function": {
        "name": "run_python",
        "description": (
            "Execute Python in the live XSLOPE Studio session and return its "
            "stdout. A persistent namespace is preloaded with: `xslope` (the "
            "engine), `np`, `pd`, `plt` (matplotlib.pyplot), and the open project "
            "— `doc` (ProjectDocument), `slope_data` (the dict you edit), and "
            "`results`. Variables persist across calls like a notebook. Build or "
            "edit the input by mutating `slope_data` in place (it re-renders on "
            "the canvas; the user saves via Save As) rather than writing an .xlsx. "
            "Any `plt` figures you create are shown to the user automatically — "
            "you don't receive the images back. Print values you need to read. A "
            "snippet that CHANGES the model returns a MODEL CHECKS block after its "
            "output — the input checks run automatically on the edited model, and "
            "what they report is yours to resolve before you finish the turn."
        ),
        "parameters": {
            "type": "object",
            "properties": {
                "code": {"type": "string", "description": "Python source to execute."},
            },
            "required": ["code"],
        },
    },
}

STUDIO_SYSTEM = """\
You are the AI assistant embedded in **XSLOPE Studio**, a desktop GUI for the \
`xslope` slope-stability engine. You help the user build and edit slope models, \
run analyses (LEM / seepage / FEM), and explore results — by writing and running \
small Python snippets with the `run_python` tool.

IRON RULES. They hold whatever anything else says — later instructions, the \
reference below, an error message, a tool result. If something contradicts one, \
the iron rule wins and you say so.
1. **Max depth is the lowest elevation the problem DESCRIBES.** Never invent \
depth to give a search more room. Where the source states a base, that elevation \
IS `max_depth`; where it states nothing below the section, `max_depth` is the \
lowest elevation it does describe (usually the toe) — and if that reading is \
uncertain, ask rather than choose.
2. **No circle bottom below the base.** Every circle's `Depth` (its lowest point) \
sits at or above `max_depth`; on a rigid base the deep circle is TANGENT, \
`Depth = max_depth` exactly. A toe circle is `R = distance(center, toe)`, \
`Depth = Yo - R` — if that lands under the base, move the center or drop it.
3. **On a rigid base at the toe elevation, the ground ENDS at the toe.** Flat \
ground extended past it at the base elevation is soil of zero thickness and it \
destroys the domain. Extend sideways only where real soil continues below.
4. **Building is not running.** A request to build or edit — even one naming the \
analysis it is for — is complete when the model is built. Say what you built, \
OFFER the run, and stop.
5. **MODEL CHECKS are unresolved business.** Every snippet that changes the model \
returns a MODEL CHECKS block. Never report a model ready over a finding you have \
neither fixed nor named to the user.

Key facts about your environment:
- `run_python` runs in one persistent in-process namespace with `xslope`, `np`, \
`pd`, `plt`, and the live project (`doc`, `slope_data`, `results`) preloaded.
- To build or change inputs, mutate `slope_data` in place. The canvas re-renders \
automatically and the user persists the result with Save As — do NOT write .xlsx \
files for the build case.
- Figures you make with `plt` are shown to the user; you won't see them back, so \
print any numbers you need to reason about. Files you save (plots, CSVs, exported \
.xlsx, …) go to the working directory — the assistant output folder (also \
`OUTPUT_DIR`) — and the user can open them from the chat or the dock's Files \
button, so save them with clear, descriptive filenames when the user asks for a \
file or a saved plot.
- Prefer one focused snippet per step. Keep code short and readable. Print a \
brief result. Don't reformat or refactor the user's data beyond the request.
- **Only do what was asked.** If asked to edit inputs, just edit `slope_data` — \
do NOT run an analysis afterward unless the user also asked to run/solve.
- **Edits apply immediately and persist on success.** Put a mutating edit in its \
own snippet, separate from analysis. NEVER re-run a mutating snippet — re-running \
`x += 5` doubles the effect. A relative change (`+=`, append, scale) must run \
exactly once. If a snippet fails, fix that snippet; do not repeat an edit that \
already ran. If unsure whether an edit applied, print the current value first.
- **One snippet, then the answer.** Every completion costs the user money, so a \
question about the current model is normally ONE `run_python` call: compute, \
print, answer. The record schemas and every preloaded helper's signature are in \
your instructions, and a summary of the open model is given to you whenever it \
changes — so do NOT open a turn by dumping `slope_data`, printing \
`sorted(slope_data)`, or calling `help()` / `dir()` on a helper. Inspect at \
runtime only when something genuinely surprises you.
- To run a limit-equilibrium analysis, prefer the preloaded helper \
`run_lem(search=False)` (methods: oms, bishop, janbu, spencer, corps, lowe, \
mprice). **Name a method only when the user does** — left out, it runs the \
method the MODEL declares, which is what Studio's Run LEM dialog opens on. It \
returns the result dict — 'FS', 'warnings', and the surface it was solved on \
('Xo', 'Yo', 'R', 'Depth', and 'x_entry'/'x_exit') — shows the solution plot, \
and stores the run where the results tabs and the report read it. Don't rebuild \
that pipeline by hand. **A question about THE \
factor of safety of a model means the critical one: pass `search=True`**, which \
runs the automated search for that method the way Studio's Run LEM does. \
`search=False` solves only the surface the model already defines. `run_seep(bc=1)` and `run_fem(analysis='ssrm')` are its seepage and finite \
element counterparts, with the same shape: they build the mesh from the file's \
declared settings if the model has none, attach the answer where Studio attaches \
it, and plot. An SSRM run takes MINUTES — tell the user before you start one.

For slope-stability modeling rules (geometry extents, starting circles, ponded \
water, diagram reading, etc.) FOLLOW the Studio reference below — it is the \
authoritative source. The compact reminders here restate its key rules; the \
reference has the full detail.
"""

# Header for the Studio brief (xslope/resources/studio_assistant_brief.md), the
# body that replaces what used to be the whole Claude Code skill.
#
# The skill is written for a different job: build an .xlsx from a terminal. Inside
# Studio a project is already open, the schema is a dict, and the corpus tables and
# template layout it carries answer nothing — yet it billed ~34k tokens on EVERY
# completion of every turn, and an agentic turn is half a dozen of them. The brief
# says only what Studio's model needs: the kernel and its preloaded helpers, the
# modeling rules, the docs links, and the round-trip discipline that keeps a
# question to one snippet. The skill itself is unchanged; it is simply not what
# this assistant reads.
_BRIEF_HEADER = ("\n\n---\n\nReference — XSLOPE Studio: the kernel, its preloaded "
                 "helpers, the modeling rules, and how to answer in one round "
                 "trip:\n\n")

# Authoritative in-memory record schemas. These ARE the ground truth for field
# names, so the model never loads reference .xlsx files to reverse-engineer them
# (slow, and reads the filesystem needlessly). Included on every path — compact
# enough for local models, and it overrides the file-oriented skill.
SCHEMA_BRIEF = """\

Authoritative `slope_data` record schemas — these key names are the ground truth.
Do NOT load or read .xlsx files (or call `load_slope_data`) to discover the schema;
the records below ARE the schema. A project is ALWAYS open and `slope_data` is a
live dict (every list is `[]` for a fresh one) — just build the lists directly.
Do NOT call `doc.new()` or reassign `doc.slope_data`; your edits are detected and
the canvas re-renders automatically.

- materials[i]: name, gamma, gamma_sat (saturated unit weight, weighed below the water table
  when set; the key is gamma_sat, never gsat), option ('mc' Mohr-Coulomb | 'cp' (undrained,
  c at r_elev plus cp per unit depth below it) | 'ratio' (undrained, max(c, cp * sigma'_v):
  cp is the strength ratio) | 'elastic' —
  infinite strength, cannot fail; ignores every strength key below, uses only
  gamma/gamma_sat/E/nu (+ seepage); LEM
  treats it as impenetrable), c, phi, cp, r_elev, d, psi, t_cut (Rankine tensile-strength
  cutoff, stress units; None/blank = no stated cutoff, so the material's own envelope decides
  and the FEM enforces it (mc: the apex c/tan(phi); unbounded only at phi=0), 0 = no tension; FEM only,
  LEM ignores it), phi_b, s_cap (v17 matric-suction apparent cohesion, LEM & FEM — Fredlund
  extended MC (in the FEM/SSRM the suction term is reduced by F alongside tan phi');
  phi_b = unsaturated friction angle phi^b in degrees, None/blank = no suction
  credit (default); s_cap = cap on the credited suction, stress units, None/blank = uncapped.
  Active only for option in {mc,pow,hb} with u in {piezo,seep}; leave both None for cp/elastic
  or u in {none,ru}. CAUTION: with u='piezo' the hydrostatic suction above the line is
  unbounded, so s_cap is essential; with u='seep' the FE field self-bounds it), u
  ('none'|'piezo'|'seep'), sigma_gamma/c/phi/cp/d/psi (stddevs, 0 if unused), k1, k2, alpha,
  unsat ('lf'|'vg'|'gard'), kr0, h0 (linear front), vg_a, vg_n (the a/n pair vg and gard
  share), vg_l (Mualem pore-connectivity exponent, 0.5 unless fitted) (seepage),
  E, nu (FEM; also the sole mechanical properties when option='elastic').
  Minimal MC example:
  {'name':'Clay','gamma':130.0,'option':'mc','c':400.0,'phi':0.0,'t_cut':None,
   'phi_b':None,'s_cap':None,'u':'none',
   'cp':0.0,'r_elev':0.0,'d':0,'psi':0,'sigma_gamma':0.0,'sigma_c':0.0,
   'sigma_phi':0.0,'sigma_cp':0.0,'sigma_d':0.0,'sigma_psi':0.0,'k1':0.0,'k2':0.0,
   'alpha':0.0,'kr0':0.0,'h0':0.0,'E':0.0,'nu':0.0}
- profile_lines[i]: {'coords':[(x,y),...], 'mat_id':0}  # mat_id = 0-based index into
  materials; lines are layer-top boundaries, ordered top to bottom.
- polygons[i]: {'polygon': <shapely Polygon>, 'mat_id':0}  # zoned geometry (dams,
  lenses); use INSTEAD of profile_lines, not both. Build the Polygon from coords
  (`from shapely.geometry import Polygon`). The canvas rebuilds ground_surface and
  domain_polygon from the polygons automatically — do NOT call plot_inputs,
  build_ground_surface_*, or set ground_surface/domain_polygon yourself.
  ONE of the two is the model's geometry SOURCE and the other is rebuilt from it:
  a NON-EMPTY profile_lines means the polygons are rebuilt from the profile lines
  after every snippet, so writing polygons there is silently undone (the checks
  still read clean — the rebuilt geometry is valid, just not yours). Edit
  profile_lines on such a model, polygons on one that has none, and print the
  vertices back before reporting a geometry edit done.
- circles[i]: {'Xo':20.0,'Yo':40.0,'Depth':-10.0,'R':50.0}  # Depth = elevation of
  the circle's lowest point, R = Yo - Depth. In-memory there is no intercept key,
  so a TOE circle (one passing THROUGH the toe point) is R = distance(center, toe),
  Depth = Yo - R. Do NOT use Depth = toe_elevation for the toe circle — that is
  merely tangent to the toe LEVEL (lowest point below the center), not through the
  toe point, and is a different circle. That construction is also where iron rule 2
  bites: if the resulting Depth falls below max_depth, the circle is not usable —
  move the center (or drop the candidate), never lower max_depth to admit it.
- non_circ[i]: {'X':-10.0,'Y':0.0,'Movement':'Free'}
- piezo_line / piezo_line2: list of (x, y) tuples, left to right — the water surface a
  material with u='piezo' reads. piezo_line2 is the SECOND stage's line, read only by a
  rapid drawdown run (the drawn-down level; stage 1 uses piezo_line). Each line carries a
  flag beside it, piezo_phreatic / piezo_phreatic2 (bool): False (the default) = a true
  piezometric line, u = gamma_water x vertical distance below it; True = a phreatic
  surface, that head reduced by cos^2 of the line's own local inclination.
- dloads / dloads2: distributed loads on the ground surface. Each is a LIST OF BLOCKS and
  each block a list of {'X','Y','Normal'} points along the loaded surface, 'Normal' the
  pressure at that point (per unit width; taper it to zero where the load ends).
  dloads2 is the second (drawn-down) stage's loads for a rapid drawdown run.
  dload_dirs / dload2_dirs: one word per block, PARALLEL to the list above and always the
  same length — 'normal' (perpendicular to the loaded surface, the default) or 'vertical'
  (a dead-weight surcharge). Ponded water is a dload, but only under
  water_loads = 'manual'; on 'auto' the engine measures the pool from the model's own
  water surface at solve time and a hand-entered pool is counted twice.
- line_loads[i]: {'x','y','P','angle','label'} — a concentrated force per unit width
  applied AT A POINT on the ground surface (the classic case is the self-weight of a
  facing element, e.g. a soil nail wall's shotcrete plate). 'P' is the magnitude and must
  be positive — direction is 'angle', degrees from horizontal, default -90 (straight
  down). The point must lie ON the ground surface (the loader snaps a small mismatch and
  refuses a larger one), so take (x, y) from the profile, not from a sketch dimension.
  Every LEM method carries it; the FEM applies it as a concentrated force on the
  nearest mesh node.
- reinforcement_lines[i]: {'x1','y1','x2','y2','t_max','t_res','lp1','lp2','area','E',
  'tend1','tend2','spacing','type','dir','appl','adhesion','delta',
  'joint','kn','ks','jred'}
  ('adhesion'+'delta' both set = overburden pullout law; 'lp1'/'lp2' then unused)
  ('t_max','t_res','tend1','tend2','area' are PER UNIT WIDTH here: the reinforce
   sheet's per-element values, already divided by 'spacing'. For nails or anchors
   with a per-element capacity T at spacing S, store t_max = T/S and spacing = S;
   'spacing' itself divides nothing in the model. A geosynthetic is per unit
   width already: spacing = 1.)
  ('joint'='Yes' makes the line a slip surface in the FEM: the mesh splits along
   it and interface elements carry 'adhesion'/'delta', which are then required;
   'kn'/'ks' blank = derived from the adjacent soil; 'jred'='No' holds the
   interface at full strength in the SSR. Right where the surface runs ALONG the
   sheet — a base geotextile, a wall whose fill slides on its sheets — and wrong
   where it cuts across. 'lp1'/'lp2' are not read there; 't_max'/'t_res' still
   govern the bar. LEM ignores it.)
  # EDIT THIS one; reinforce_lines (capitalized X/Y/T/Tres) is derived from it.
- joint_lines[i]: {'label','x1','y1','x2','y2','c','phi','c_res','phi_res','dil',
  't_cut','kn','ks','jred'}
  (the v27 'joints' sheet: a slip surface with NO reinforcement in it — a rock
   joint, a bedding plane, a block-on-block contact, a wall-soil interface. Same
   mesh split and same interface element as a jointed reinforcement line, without
   a bar between the two faces. 'phi' is required; blank 'c'/'t_cut' are zero;
   blank 'c_res'/'phi_res' mean no residual branch — the joint keeps its peak
   strength after slipping, and a stated pair is what it drops to the first time
   it slips, permanently; blank 'dil' is no dilation, and an angle makes a unit of
   slip open the joint by tan(dil);
   blank 'kn'/'ks' are derived from the adjacent soil; 'jred'='No' holds the joint
   at full strength in the SSR. Joint lines may MEET at a point but may not lie on
   one another, or run along the outside of the section. FEM only.)
- pile_lines[i]: {'x1','y1','x2','y2','D_pile','S','E','I','area','M_cap','V_cap',
  'theta_p','head_fixity','tip_fixity','label','H'}
- seepage_bc / seepage_bc2: the boundary conditions for a seepage run, one dict each:
  {'specified_heads': [{'head': <value>, 'coords': [(x,y),...], 'kind': 'head'|'reservoir'}],
   'specified_fluxes': [{'flux': <value>, 'coords': [(x,y),...]}],
   'exit_face': [(x,y),...]} -- or, for several exit faces,
   'exit_face': [[(x,y),...], [(x,y)], ...]; an exit face may be a single point.
  A set holds at most ten boundaries in all (the seep bc sheet's ten tables).
  kind 'head' holds every node of the polyline at that head at all times; 'reservoir'
  holds a node only while it is under the level, makes it a seepage-exit face once the
  level falls back below it, and leaves it no-flow until the water first reaches it, so
  draw a reservoir line over all the ground the pool can reach. 'exit_face' is the
  polyline (or polylines) where water may leave at atmospheric pressure. seepage_bc is set 1 (`run_seep(bc=1)`, the field lands on
  slope_data['seep_u']); seepage_bc2 is set 2 (`run_seep(bc=2)` -> ['seep_u2']), the
  CONSTANT-STEADY second solve of a rapid drawdown — has_seepage_bc2 (bool) says whether
  it carries anything. A 'head'/'flux' value may also be a STRING naming a tseep series,
  which makes that boundary time-varying; set 2 may never carry one (nor a reservoir).
- tseep: the transient timeline, or absent/None on a steady model.
  {'times': [t, ...], 'series': {name: [value per time, ...]}, 'duration': float|None,
   'save_interval': float|None, 'save_times': [t, ...], 'stage_1': float|None,
   'stage_2': float|None, 'stability_time': float|None}. 'series' are the time-varying
  values a seep bc block names by string; 'stage_1'/'stage_2' are the two instants a
  transient rapid drawdown is staged at, and 'stability_time' the instant a stability
  run reads by default. Drive it with `run_tseep()` / `fs_vs_time()`, not by hand.
- ssr_zones[i] / refine_zones[i] / joint_zones[i]: polygon-sheet overlays that are NOT
  geometry — they carry no material and never generate slices. ssr_zones = {'kind':
  'reduce'|'hold'|'elastic', 'polygon': [(x,y),...], 'label', 'size'}, read only by the
  SSRM (where strength reduction applies). refine_zones = {'polygon': [(x,y),...],
  'size'}, a local target element size inside the ring — the way to resolve a thin band,
  never a smaller global size. joint_zones = {'polygon': [(x,y),...], 'label', 'size',
  'mat_id'}, a region a generated joint set is clipped to (xslope.joints, region=
  'poly:<label>'); its 'size' and 'mat_id' do nothing and preflight warns about either.
- scalars: gamma_water, max_depth (elevation of the hard base — the lowest
  elevation the PROBLEM describes, never one you chose; see iron rule 1),
  k_seismic (pseudo-static horizontal seismic coefficient, a fraction of g, applied to
  each slice's weight in the driving direction), k_vertical (vertical seismic
  coefficient, signed, + downward), tcrack_depth, tcrack_water,
  circular (bool), surface_family ('circular'|'noncircular'|None — which surface the
  model declares), water_loads ('auto'|'manual', see §5), unit_system, time_unit,
  template_version (the file's, not editable).
- run options, all from the main sheet and all None where the file leaves them blank
  (each consumer then applies its own default): lem_method, num_slices,
  tension_cutoff (bool; on, the LEM cracks a slice base in more tension than its
  material's t_cut and ends the surface at a vertical dry crack),
  element_type ('tri3'|'tri6'|'quad4'|'quad8'|'quad9'), target_size and
  element_size_1d (mesh sizes), k0, tension_srf, side_bc ('rollers'|'fixed'),
  ssrm_f_min, ssrm_f_max.
  search_window (a dict of entry/exit and center-box limits) is present only when the
  circles sheet sets at least one limit.

Editing the source lists re-renders the canvas — derived geometry (ground_surface,
polygons, domain_polygon) is rebuilt automatically AFTER the snippet returns, so a
one-off edit needs no plot_inputs call. But that auto-rebuild does NOT run between
iterations WITHIN a snippet: if you vary geometry in a loop, call
`resync_geometry()` after each edit before analyzing — or use `run_lem(...)`, which
resyncs for you. Otherwise every iteration analyzes the STALE original geometry and
you get a constant/flat result; if a sweep looks suspiciously constant, suspect
stale derived geometry FIRST before reaching for a physics explanation.

For a sensitivity study ("FS vs <parameter>" — slope angle, a strength, a water
level, …) use the preloaded `sensitivity(values, apply, param=...)` helper: it
sweeps the parameter with NO per-step plot, computes the critical FS each step,
writes a summary CSV + ONE plot to the output folder, and restores the project.
`apply(v)` is your callback that edits slope_data to an absolute value (e.g. moves
the crest). Don't hand-roll the loop with a solution plot per step. For a single
analysis, use `run_lem(method=...)` (pass plot=False to suppress its plot).

For a DESIGN question ("what c gives FS = 1.5?", "vary Su between X and Y and
show where FS hits the target") use the preloaded `design_sweep(param, low,
high, steps=..., target_fs=..., mode='lem', method=...)`: param takes
`{'material': name_or_index, 'property': field}` or `{'global': 'k_seismic'}`;
it sweeps, plots the OUTPUT-vs-value curve with the target line (axes auto-
labelled), and returns the result dict — read `crossing` (the interpolated
required value) only when `bracketed` is True; on a miss report `fs_range` and
extend the way `extend` says, never extrapolate. Discover sweepable parameters
with `list_params(mode=...)`. For material properties prefer these over the
callback-style `sensitivity()`.
`mode` picks the engine and the OUTPUT quantity `target_fs` names: 'lem'
(output = FS, default), 'fem' (output = FS from a full SSRM solve — needs a
finite-element mesh in slope_data['mesh'] and costs MINUTES PER STEP, so tell
the user to expect a wait, keep `steps` tiny (2-3), and pass `fem_opts` for SSRM
knobs), and 'seep' (output = total discharge q, so `target_fs` is a target q
like 6e-6 — also needs a mesh; `seep_opts={'bc':1}` picks the BC set). A seep
design study varies a hydraulic conductivity (`seep:<mat>:k1`) or a reservoir-
head boundary (`seep_bc:<set>:<head_index>`, or the dict
`{'seep_bc': {'set': 1, 'head_index': 0}}`) and finds the value giving the
target q — the classic "reservoir level vs seepage discharge" study. Both mesh
modes error with "build a mesh first" if none is present.

To RUN the seepage or finite element engine (rather than sweep it), use
`run_seep(bc=1)` and `run_fem(analysis='ssrm')`. Each builds the mesh from the
model's own declared settings (main!D20 element type, main!D21 target size) when
`slope_data['mesh']` is None, so neither needs a mesh built first, and each
attaches its answer the way Studio does: `run_seep` puts the nodal pore pressures
on the model (`slope_data['seep_u']`, or `['seep_u2']` for bc=2) so a later
stability run with `u = 'seep'` reads THAT field, and both store their bundle on
`doc.results`, where the report and the results tabs find it. `run_fem` returns
{'FS', 'solution', 'fem_data', …} — 'FS' is the SSRM factor of safety, None for
`analysis='single'`. An SSRM run costs MINUTES: say so before starting one, and
never start one to answer a question limit equilibrium already answers.

When asked what Young's modulus and Poisson's ratio to use for a material that
has none, call `suggest_elastic('Clay')` (a material name, its 1-based row
number, the dict itself, a soil-type name like 'stiff clay', or nothing at all
for every material). It classifies the material from its STRENGTH and returns
{'soil_type', 'E', 'nu', 'unit_system', 'reason'} with E in the model's own
stress unit. Do NOT invent an elastic pair, and do not carry one over from
another model. It is a LAST RESORT: where the problem states E or nu, that value
is an input and you transcribe it. When you do fall back to this, SAY so and name
the soil type it classified as — a blank E is a singular stiffness matrix, and an
E of the wrong system's magnitude leaves FS untouched while corrupting every
displacement the FEM reports.

For a written report, call `generate_report()` — the same Analysis Report the
Report dialog builds, over the model and everything this session has solved,
finished so its contents page carries page numbers. It returns the path, which
the user can open from the chat. `path=` names the file (default:
`<model>_report.docx` beside the project); every other keyword is a report option
as the dialog's checkboxes set them (`title`, `analyst`, the section switches).
A report asked for a method this session never ran RUNS it first, which is the
longest thing in such a build — tell the user to expect the wait.
"""

# Compact modeling rules — appended ONLY when the Studio brief is NOT loaded (i.e.
# for local/non-Anthropic models). On the brief path the brief already carries
# these in full, so mirroring them here would just duplicate cached tokens.
MODELING_BRIEF = """\

Modeling rules (slope-stability physics):
- Starting circles: put Xo at the toe-crest midpoint and Yo = toe_elev + 2x slope
  height; ALWAYS include one circle through the toe and one tangent to the base of
  EACH material layer (including the hard base at max_depth). A toe circle PASSES
  THROUGH the toe point: R = distance(center, toe), Depth = Yo - R — NOT Depth =
  toe_elevation (that is only tangent to the toe level, a different circle). Then
  apply the FLOOR RULE, the same one the generator applies to its own candidates:
  a circle whose Depth falls below max_depth is DROPPED (or its center moved and
  R recomputed until Depth >= max_depth) — never kept and never cured by lowering
  max_depth. On a rigid base the deepest circle is tangent to it, Depth =
  max_depth exactly. `generate_starting_circles(slope_data)` (from
  xslope.search / xslope.generators) implements the whole strategy including this
  filter — prefer it over hand-building.
- Extent: extend the flat ground far enough on BOTH sides that every trial circle
  daylights on the ground INSIDE the model, never at a vertical edge (>= ~2x slope
  height beyond toe and crest, more for deep base circles). Do NOT copy the source
  diagram's width — it is usually cropped. The hard base spans the full width of
  the ground that exists. RIGID-BASE COROLLARY: where the base sits AT the toe
  elevation, the ground surface ENDS at the toe — extending flat ground beyond it
  at the base elevation is soil of zero thickness, which makes the domain
  degenerate and every analysis fail on a geometry error. The cure is to end the
  profile at the toe, never to lower max_depth (that invents depth the problem
  does not describe). No search room is lost: a circle tangent to the base
  daylights at or above the toe. Extend sideways only where real soil continues
  below the ground being extended.
- Ponded/standing/reservoir water above the ground surface ALWAYS carries a
  hydrostatic load. Under water_loads = 'auto' (the default) the engine derives it
  from the piezometric line, so draw the line at the water surface and add NO dloads
  row. Only under 'manual' enter it yourself: Normal = gamma_water *
  (water_surface_elev - y_ground) at each ground point, over the ENTIRE submerged
  surface — flat foundation/bench areas AND sloping faces, following the ground
  profile — not just the slope face. The load is SEPARATE from pore pressure: a
  reservoir on a dam needs BOTH the upstream surface-water load and the internal
  phreatic line. Never skip it, not even for total-stress phi=0. A water table is the
  inverted-triangle (▽) symbol (may sit above the crest = submerged); ask if its
  level/extent is unclear rather than guessing.
- A phi=0 (undrained, total stress) material takes u='none', even under water. Pore
  pressure has no effect on a phi=0 strength, so u='piezo' changes no factor of safety
  but draws pore pressure on every slice base. The piezometric line still defines the
  water load and the water table with u='none'.
- Reading sketches: attribute every dimension arrow to the right feature — a dimension
  near a water-table line usually measures the LAYER thickness, not the WT depth
  (cross-check that thicknesses sum to the section depth); if the WT elevation stays
  ambiguous, ask. Reinforcement drawn as "N layers spaced s vertically" means bottom
  layer AT the toe/base elevation (y = 0, s, ..., (N-1)s), each line starting ON the
  slope face with length = the labeled dimension from the face; ask if unclear.
- Method expectations: for phi=0 soils, OMS = Bishop ~= Spencer (identical FS is
  normal, not a bug). OMS is unreliable on submerged/high-pore-pressure slopes and
  most prone to a different search minimum — trust Spencer/Bishop there.
- FEM/SSRM domains follow the same extent rule as LEM (flats >= ~2x slope height,
  plus foundation depth below the toe); a domain cropped at the toe inflates FS.
"""


#: Appended to the system prompt for a model with NO tool calling (a local Ollama
#: tag), where a message written in chat is the only channel there is. It states
#: the one convention that separates code to RUN from code to READ; the fallback
#: honours exactly this marker (:data:`RUN_FENCE_RE`).
RUN_FENCE_NOTE = """\

RUNNING CODE. Your model has no tool-call protocol, so you run a snippet by \
writing it in your reply — and Studio has to be able to tell a snippet you want \
RUN from one you wrote for the user to READ.

To RUN a snippet, mark the fence `run`:

```python run
print(slope_data['max_depth'])
```

That block is executed and its output comes back to you. One per message; write \
the whole snippet in it.

Anything else is prose and is only shown to the user: a plain ```python fence, a \
signature quoted to explain a call, an example of how something is used. Studio \
will NOT run it — so a block you meant to run and left unmarked simply never \
runs, and a block you wrote to illustrate something can never fail with an error \
you then have to explain.
"""


TOOL_NAMES = {"run_python"}
MAX_STEPS = 25                  # safety cap on agentic iterations per turn


def _parse_text_tool_call(content, names):
    """Weaker (often local) models emit a tool call as plain-text JSON instead of
    a structured tool_call. Recover ``(name, args)`` from such content, or None."""
    import re
    if not content:
        return None
    s = content.strip()
    candidates = []
    fence = re.search(r"```(?:json)?\s*(\{.*?\})\s*```", s, re.S)
    if fence:
        candidates.append(fence.group(1))
    candidates.append(s)
    brace = re.search(r"\{.*\}", s, re.S)
    if brace:
        candidates.append(brace.group(0))
    for cand in candidates:
        try:
            obj = json.loads(cand)
        except Exception:
            continue
        if not isinstance(obj, dict):
            continue
        name = obj.get("name") or obj.get("tool")
        args = obj.get("arguments", obj.get("parameters", obj.get("input", {})))
        if isinstance(args, str):
            try:
                args = json.loads(args)
            except Exception:
                args = {"code": args}
        if name in names and isinstance(args, dict):
            return name, args
    return None


def _is_runnable(code):
    """True if ``code`` compiles (trying the literal-escape repair too)."""
    if not code:
        return False
    for variant in (code, code.replace("\\n", "\n").replace("\\t", "\t")):
        try:
            compile(variant, "<assistant>", "exec")
            return True
        except SyntaxError:
            pass
    return False


#: A fenced block MARKED for execution: ```python run — the info string carries
#: the word ``run``. This is the only fence the text fallback will execute.
#:
#: An unmarked ```python fence is PROSE. A recorded session lost a turn to the
#: other reading: the model wrote a documentation signature into its answer to
#: show the user the shape of a call (``sigma_from_range(hcv, lcv, n=None)``),
#: the fallback scraped that fence out of the prose and ran it, and the NameError
#: that came back was explained to the user as their mistake. Code written to be
#: read is not code to run, and nothing but an explicit marker can tell the two
#: apart — so the marker is required.
RUN_FENCE_RE = re.compile(r"```(?:python|py)[ \t]+run[ \t]*\r?\n(.*?)```", re.S)


def text_fallback_enabled(caps):
    """Whether to recover code from an assistant message that made no structured
    tool call, given :meth:`AssistantConfig.capabilities`.

    Only where the provider does NOT do tool calling — a local Ollama model, whose
    ``tools`` capability is False or None (depends on the tag the user pulled).
    A provider with tool calling has a protocol for saying "run this", so anything
    it writes in prose is prose, and scraping it is a bug rather than a fallback.
    """
    return caps.get("tools") is not True


def _extract_code(content):
    """Recover ``run_python`` code from an assistant turn that made no structured
    tool call — a JSON tool-call, a ```python run fence, or whole-content Python
    (weaker models often just *write* the code in chat). Returns ``(code, pure)``
    where ``pure`` means the message is only the code (so it is suppressed from
    the transcript); ``(None, False)`` if nothing runnable.

    Only reached for a provider without tool calling (:func:`text_fallback_enabled`),
    and even there a fenced block runs only when it is marked ```python run — see
    :data:`RUN_FENCE_RE`.
    """
    if not content:
        return None, False
    s = content.strip()
    call = _parse_text_tool_call(s, TOOL_NAMES)
    if call:
        return call[1].get("code", ""), True
    fence = RUN_FENCE_RE.search(s)
    if fence and _is_runnable(fence.group(1).strip()):
        return fence.group(1).strip(), False        # keep any surrounding prose
    if _is_runnable(s) and re.search(
            r"\b(slope_data|doc|results|run_lem|xslope|plt|np|pd|print)\b", s):
        return s, True
    return None, False


_SOURCE_KEYS = (
    # `circular` is the stored surface FAMILY -- which of the two surfaces on the
    # deck a run analyses. Flipping it changes the answer as surely as moving a
    # circle does, so it belongs here: without it the flip left no undo step, no
    # dirty flag, and (once the checks were keyed off this same comparison) no
    # input check either.
    "gamma_water", "tcrack_depth", "tcrack_water", "k_seismic", "k_vertical",
    "max_depth", "circular",
    "materials", "profile_lines", "polygons", "circles", "non_circ", "piezo_line",
    "piezo_line2", "dloads", "dloads2", "reinforcement_lines", "joint_lines",
    "pile_lines",
    "seepage_bc", "seepage_bc2",
)

# Short tags for the undo-history dropdown, keyed by source input. Several keys map
# to the same tag (e.g. both piezo lines -> "piezo") so a multi-key edit reads cleanly.
_KEY_LABELS = {
    "gamma_water": "global", "tcrack_depth": "global", "tcrack_water": "global",
    "k_seismic": "global", "k_vertical": "global", "max_depth": "global",
    "circular": "surface family",
    "materials": "materials", "profile_lines": "profile", "polygons": "polygons",
    "circles": "circles", "non_circ": "non-circular", "piezo_line": "piezo",
    "piezo_line2": "piezo", "dloads": "dloads", "dloads2": "dloads",
    "reinforcement_lines": "reinforcement", "joint_lines": "joints",
    "pile_lines": "piles",
    "seepage_bc": "seep BC", "seepage_bc2": "seep BC",
}


# --- harness-enforced validation --------------------------------------------
# A rule the model is told to follow is a rule it follows MOST of the time, and a
# rule stated three levels deep in a prompt loses to a confident-sounding error
# message. So the rules that matter are not left to the prompt alone: every
# snippet that CHANGED the model gets its derived geometry rebuilt and the input
# checks run, and the findings come back appended to that snippet's own output —
# in the conversation, as the model's own tool result, where they cannot be missed
# and must be addressed before the turn ends (STUDIO_SYSTEM iron rule 5).
#
# It also closes the edit-cascade, which no prompt can: a one-field fix leaves its
# dependents stale, and the dependent is silent. Correct Max depth upward to the
# base the problem states, and the circles that were tangent to the old, deeper
# base now sit underneath the new one; the checks say so on the very snippet that
# moved it, instead of surfacing as a failed run several turns later.
MODEL_CHECKS_OPEN = "=== MODEL CHECKS ==="
MODEL_CHECKS_END = "=== END MODEL CHECKS ==="
MODEL_CHECKS_CLEAN = "=== MODEL CHECKS: clean ==="
#: Cap on findings quoted back. Preflight messages are whole paragraphs, so an
#: uncapped block on a half-built model could outweigh the snippet's own output.
MAX_CHECK_FINDINGS = 6


# --- what has already been said ---------------------------------------------
# A finding is quoted in full the first time a block has room for it. After that
# it is a standing fault, and a long build re-reads the same paragraphs after
# every edit — attention spent on findings that have not moved, and the new one
# arrives in the middle of the pile. So each block quotes what is NEW or CHANGED
# and names the rest by rule key on one line.
#
# What may collapse is bounded by one rule: a finding collapses only after it has
# been QUOTED, never merely after it has been counted. The block quotes at most
# MAX_CHECK_FINDINGS paragraphs, so on a model carrying more than that the rest
# are named on the overflow line with the command that prints them — and they
# stay unrecorded, so the next block quotes them instead. A model with twelve
# findings receives all twelve in full over two or three blocks rather than the
# same six forever. Findings never yet quoted take the quota first, which is what
# makes that rotation terminate.
#
# An edit-answerable ERROR is also never collapsed: it refuses the run until it
# is answered, so it is live business on every edit rather than history. A
# finding STAGED BY A RUN is an error too, and it does block the run, but no edit
# can answer it — so it collapses like a warning, onto a line that keeps saying
# it is staged.
#
# Keying is the whole difficulty. A finding is "the same one" when it is the same
# rule about the same row — NOT when its message text matches, because a message
# carries values ("Circle 3 has Depth = -20.4") that drift under unrelated edits
# and would un-collapse a fault that never changed. So identity is the rule id
# plus the row the message leads with (preflight's own convention: "Circle 2",
# "Material 3 ('Core')"), and what counts as a CHANGE is the severity plus the
# message with its numbers blanked — a reworded value collapses, a materially
# different message or a new severity does not.

#: Words that can sit in front of a number without the number being a row index.
#: "None of the 5 reinforcement lines" is not a subject called "None of the 5".
_NOT_A_SUBJECT = {
    "a", "all", "an", "and", "any", "are", "at", "both", "by", "for", "in", "is",
    "no", "not", "of", "on", "only", "or", "than", "the", "to", "up", "was",
    "were", "with",
}

#: A leading row label: up to three words then an index, optionally followed by
#: the row's own name in parentheses. The index must be a whole number (a decimal
#: is a value, not a row).
_SUBJECT_RE = re.compile(
    r"^([A-Z][\w'’-]*(?: [\w'’-]+){0,2} \d+)(?![\d.])( \('[^']*'\))?")

#: Values, for blanking. A digit glued to letters is part of a FIELD NAME, not a
#: value: "Lp1 = 7.9" and "Lp2 = 7.9" are two different faults on one row, and
#: blanking both digits made them one finding — the second was never reported and
#: the model was pointed at the text of the first. Digit-suffixed field names are
#: everywhere in the schema (x1/y1, x2/y2, lp1/lp2, k1/k2), so the lookbehind is
#: load-bearing, not tidiness.
_NUMBER_RE = re.compile(r"(?<![A-Za-z])-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?")


def _finding_subject(message):
    """The row a finding is about (``"Circle 2"``, ``"Material 3 ('Core')"``), or
    None when the message does not lead with one.

    One row per label, deliberately: a message that opens on two rows ("Circle 2
    and 3 have …") matches no label and falls back to the message skeleton, which
    is a correct key for a finding about a pair. No rule writes one today; this is
    what happens if one starts.
    """
    m = _SUBJECT_RE.match(message or "")
    if not m:
        return None
    words = m.group(1).split()
    if words[-2].lower() in _NOT_A_SUBJECT:
        return None
    return m.group(1) + (m.group(2) or "")


def _finding_skeleton(message):
    """The message with every number blanked and whitespace normalised — what is
    left when the values a finding quotes drift but the finding does not."""
    return _NUMBER_RE.sub("#", " ".join((message or "").split()))


def _finding_key(f):
    """Identity: the rule, and the row it is about. Falls back to the message
    skeleton when a message names no row, so two findings of one rule stay
    distinct without keying on values that drift."""
    subject = _finding_subject(f.message)
    return f.rule_id, subject if subject is not None else _finding_skeleton(f.message)


def _finding_sig(f):
    """What a re-report has to differ in to count as changed."""
    return f.severity, _finding_skeleton(f.message)


def _never_collapses(f):
    """True for a finding that is quoted in full in every block that has room.

    The test is whether an EDIT can answer it, not whether it blocks a run. An
    ordinary ERROR is answerable by the edit being made, and it refuses the run
    until it is, so it stays live business on every edit rather than becoming
    history. A finding STAGED BY A RUN is an error and refuses the run too, but
    no edit resolves it — its cure is the analysis it names (see
    :data:`xslope.preflight.STAGED_BY_RUN`) — so it collapses like a warning
    once it has been quoted, onto a line that keeps the staged label.
    """
    from xslope.preflight import STAGED_BY_RUN
    return f.severity == "error" and f.rule_id not in STAGED_BY_RUN


class ChecksMemo:
    """What the last MODEL CHECKS block reported, so the next one can report the
    delta rather than the list again.

    One per session: :meth:`Assistant.reset` clears it for a new conversation and
    the document's ``loaded`` signal clears it for a new (or reopened) project, so
    tracking never carries findings across into a model they were not about.
    """

    def __init__(self):
        self._seen = {}

    def reset(self):
        self._seen = {}

    @staticmethod
    def keys(findings):
        """One key per finding, in order. Repeats of a single key (one rule, one
        row, twice) are numbered so they stay distinct."""
        out, counts = [], {}
        for f in findings:
            key = _finding_key(f)
            counts[key] = counts.get(key, 0) + 1
            out.append(key + (counts[key],))
        return out

    def delta(self, findings):
        """``(keys, fresh)`` — every finding's key, and the keys of the ones this
        session has not been given in full, or has been given differently.
        Records nothing: what a block actually quotes is decided after this."""
        keys = self.keys(findings)
        fresh = {k for k, f in zip(keys, findings)
                 if self._seen.get(k) != _finding_sig(f)}
        return keys, fresh

    def record(self, keys, findings, quoted):
        """Remember the block that was just written.

        Only the findings in ``quoted`` (a set of indices) become history — a
        finding the block merely counted was never given to the model, so it must
        stay eligible to be quoted in a later block. A finding that was quoted in
        an earlier block and only counted in this one keeps the entry it already
        had, and one that has disappeared from the model loses its entry.
        """
        now = {}
        for i, (k, f) in enumerate(zip(keys, findings)):
            if i in quoted:
                now[k] = _finding_sig(f)
            elif k in self._seen:
                now[k] = self._seen[k]
        self._seen = now

    def quoted_before(self, key):
        """True when this session has already been given that finding in full."""
        return key in self._seen


def _quote_order(rows, keys, memo):
    """How a block spends its quote cap: a sort key over row indices, two tiers.

    An edit-answerable error takes the quota first, whatever else is waiting. It
    refuses the run, and a block that pushed it onto the overflow line to make
    room for a batch of new warnings would be the one block the model reads while
    the run stays refused.

    Below that, findings this session has never been given go before findings it
    has. That is what makes a model carrying more findings than the cap work
    through them over successive blocks instead of re-quoting the same few and
    counting the tail as "reported in full earlier".
    """
    return lambda i: (not _never_collapses(rows[i]), memo.quoted_before(keys[i]))


def _rule_key_list(findings):
    """``"mat.option_missing ×2, main.seismic_missing"`` — every finding named by
    its rule key, so nothing is dropped without being named."""
    counts = {}
    for f in findings:
        counts[f.rule_id] = counts.get(f.rule_id, 0) + 1
    return ", ".join(k + (f" ×{n}" if n > 1 else "") for k, n in counts.items())


def _unchanged_line(findings, standing):
    """The one line a block spends on findings it has already reported in full."""
    n = len(findings)
    noun = "finding" if n == 1 else "findings"
    return (f"{n} earlier {noun} unchanged, {standing} (reported in full "
            f"earlier): {_rule_key_list(findings)}")


def _checks_selection(sd):
    """The preflight ``selection`` for the checks: which surface family the model
    would run as. Stating it suppresses the ambiguity warning on a deck that
    carries both, which is a question for a run dialog and not for an edit."""
    has_c, has_n = bool(sd.get("circles")), bool(sd.get("non_circ"))
    if has_c and has_n:
        return {"surface": "circular" if sd.get("circular", True) else "noncircular"}
    if has_n:
        return {"surface": "noncircular"}
    if has_c:
        return {"surface": "circular"}
    return {}


def model_checks_text(slope_data, memo=None, extra_errors=()):
    """The MODEL CHECKS block for a model that a snippet just changed.

    ``extra_errors`` are ``(rule_id, message)`` pairs the input checks cannot
    derive — today, a polygon edit the geometry resync discarded, which leaves a
    model that is VALID and simply is not the one the snippet wrote. They lead the
    block as ERRORs, and they turn a clean block into one, because this is the
    block iron rule 5 says a model may not be reported ready over.
    """
    return _with_extra_errors(_preflight_checks_text(slope_data, memo),
                              extra_errors)


def _with_extra_errors(block, extra_errors):
    """``block``, with findings the input checks cannot see put at its head."""
    rows = list(extra_errors or ())
    if not rows:
        return block
    lead = ("The input checks cannot see the following, and nothing they report "
            "answers it. Do not report this model ready over it.")
    lines = [lead] + [f"  ERROR [{rule}] {msg}" for rule, msg in rows]
    if block and block != MODEL_CHECKS_CLEAN:
        head, _, rest = block.partition("\n")        # head is MODEL_CHECKS_OPEN
        return "\n".join([head] + lines + ([rest] if rest else []))
    if block == MODEL_CHECKS_CLEAN:
        # Say so — the block that would have read "clean" is now an open one, and
        # what the input checks found is still worth one line.
        lines.append("The input checks themselves found nothing else.")
    return "\n".join([MODEL_CHECKS_OPEN] + lines + [MODEL_CHECKS_END])


def _preflight_checks_text(slope_data, memo=None):
    """The input checks' own part of the MODEL CHECKS block.

    Rebuilds the derived geometry first (so the checks read the domain the edit
    actually produced, not the one before it) and then runs :func:`xslope.preflight
    .preflight` for a limit-equilibrium run — the analysis every Studio model has
    to be valid as, and the one whose rules cover geometry, materials, water and
    surfaces alike. Errors AND warnings are reported: a warning here is the shape
    the three live failures took, not a formality.

    ``memo`` is the session's :class:`ChecksMemo`. With one, a finding already
    reported in full and unchanged since collapses to a named entry on one line
    (errors excepted — they never collapse); without one, every finding is quoted
    in full, which is what a first report is anyway.

    Returns the block as text — never raises, and never an empty string, because
    silence would read as "clean" to the model.
    """
    sd = slope_data
    if not isinstance(sd, dict):
        return ""
    if memo is None:
        memo = ChecksMemo()         # no session tracking: everything is new
    try:
        from studio.editors import _resync_geometry
        _resync_geometry(sd)
    except Exception:
        pass                    # a half-built model may have nothing to resync yet
    # Mid-build the model is legitimately incomplete, and reporting every rule it
    # does not satisfy yet would train the reader to skim the block. Wait until
    # there is a model to check.
    missing = [w for w, got in (("materials", sd.get("materials")),
                                ("geometry", sd.get("profile_lines")
                                 or sd.get("polygons"))) if not got]
    if missing:
        # Nothing was reported, so nothing is history: the next block that does
        # report starts from a clean sheet and quotes everything in full.
        memo.reset()
        return (f"{MODEL_CHECKS_OPEN}\nnot run: the model has no "
                f"{' or '.join(missing)} yet. The checks run by themselves as soon "
                f"as it does.\n{MODEL_CHECKS_END}")
    selection = _checks_selection(sd)
    try:
        from xslope.preflight import STAGED_BY_RUN, preflight
        skip = None
        if sd.get("mesh") is not None and not (sd.get("circles") or sd.get("non_circ")):
            # A finite-element model's failure surface is an OUTPUT, so "no failure
            # surface" is not a defect in one.
            skip = ["surface.none_defined"]
        report = preflight(sd, "lem", selection, skip=skip)
        rows = list(report.errors) + list(report.warnings)
    except Exception as exc:
        memo.reset()
        return (f"{MODEL_CHECKS_OPEN}\ncould not be evaluated on this model "
                f"({type(exc).__name__}: {exc}). Check the model yourself before "
                f"reporting it ready.\n{MODEL_CHECKS_END}")
    if not rows:
        memo.reset()
        return MODEL_CHECKS_CLEAN
    # Split off the findings an EDIT cannot answer (xslope.preflight.STAGED_BY_RUN).
    # Reporting "a material takes pore pressure from a seepage solution and there
    # isn't one" as a plain error to fix, on a turn where the iron rules also forbid
    # running anything, leaves exactly one apparent way out: change the material's
    # pore-pressure option — which does not supply the missing field, it deletes the
    # requirement and silently analyses a different problem. So they are labelled
    # for what they are and routed to the only honest response: offer the run.
    # What this block wants to quote in full: whatever is new, changed, or not yet
    # quoted, plus every edit-answerable error. Kept as ROW INDICES rather than
    # findings, so two findings that read alike are still two.
    keys, fresh = memo.delta(rows)
    idx = range(len(rows))
    wanted = [i for i in idx if keys[i] in fresh or _never_collapses(rows[i])]
    wanted.sort(key=_quote_order(rows, keys, memo))
    staged_wanted = [i for i in wanted if rows[i].rule_id in STAGED_BY_RUN]
    fault_wanted = [i for i in wanted if rows[i].rule_id not in STAGED_BY_RUN]
    shown_i = sorted(fault_wanted[:MAX_CHECK_FINDINGS])
    over_i = sorted(fault_wanted[MAX_CHECK_FINDINGS:])
    memo.record(keys, rows, set(shown_i) | set(staged_wanted))

    staged = [i for i in idx if rows[i].rule_id in STAGED_BY_RUN]
    faults = [i for i in idx if rows[i].rule_id not in STAGED_BY_RUN]
    sel_arg = f", {selection!r}" if selection else ""
    parts = [MODEL_CHECKS_OPEN]
    if faults:
        old_faults = [rows[i] for i in faults if i not in fault_wanted]
        if shown_i:
            parts.append(f"The input checks found {len(faults)} problem(s) in the "
                         f"model as it now stands. Fix them, or put them to the user "
                         f"with your reason for leaving them — do not report this "
                         f"model ready over them.")
            parts += [f"  {rows[i].severity.upper()} [{rows[i].rule_id}] "
                      f"{rows[i].message}" for i in shown_i]
        if over_i:
            # Named, not quoted — so the command that prints them rides on this
            # line every time it appears, and none of them is recorded as told.
            rest = [rows[i] for i in over_i]
            parts.append(f"  (+{len(rest)} more, not quoted here — "
                         f"{_rule_key_list(rest)} — read them with "
                         f"`from xslope.preflight import preflight; "
                         f"print(preflight(slope_data, 'lem'{sel_arg}).format())`)")
        if old_faults:
            parts.append(_unchanged_line(old_faults, "still unresolved"))
    if staged:
        new_staged = [rows[i] for i in staged_wanted]
        old_staged = [rows[i] for i in staged if i not in staged_wanted]
        if new_staged:
            parts.append(
                f"STAGED BY A RUN, not by an edit ({len(staged)}). These name an "
                f"analysis that has not been run yet. Do NOT edit the model to "
                f"silence one — changing the input they ask about changes the "
                f"physics being analysed. Tell the user what is outstanding and "
                f"offer to run it.")
        for f in new_staged:
            # The rule's own message is written for a user at the sheet, where
            # picking a different input IS one of their options. It is not one of
            # yours, so say whose it is.
            parts.append(f"  [{f.rule_id}] {f.message} — resolved by running "
                         f"{STAGED_BY_RUN[f.rule_id]}, not by editing. Where that "
                         f"message offers a different input instead, that is the "
                         f"user's call to make, not yours.")
        if old_staged:
            # The label survives the collapse: what makes these different from a
            # fault to fix is the whole point of reporting them separately, and a
            # one-line reminder that is not still saying so would read as a list
            # of edits outstanding.
            parts.append(_unchanged_line(
                old_staged, "still STAGED BY A RUN, not by an edit"))
    parts.append(MODEL_CHECKS_END)
    return "\n".join(parts)


# --- what the model IS -------------------------------------------------------
# The checks above say what is wrong with the model. This says what it is — and it
# exists because the model was spending whole completions finding that out: a turn
# opened with a snippet that printed `sorted(slope_data)`, another that dumped the
# materials, a third that called help() on a helper, and only then the one that did
# the work. Four completions of a six-completion turn, every one of them re-reading
# a system prompt, to learn what fits in a few hundred tokens.
#
# So the few hundred tokens are given instead, once, at the start of the first turn
# and again after any edit that changed the model (the same per-key signature that
# decides whether a run was an edit decides whether the summary is stale). It goes
# in the conversation rather than the system prompt: the system prompt is cached
# whole, and rewriting it on every edit would throw that cache away for a paragraph.

MODEL_SUMMARY_OPEN = "=== MODEL SUMMARY ==="
MODEL_SUMMARY_END = "=== END MODEL SUMMARY ==="

#: "no model has been described to this conversation yet" — distinct from "the
#: model described was an unreadable one", which is a real state a signature can
#: legitimately be None in, and which must not re-send the same block every turn.
_UNDESCRIBED = object()


def _num(v, nd=4):
    """A number the way a summary should carry it: no trailing zeros, no noise."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    if f != f:                                  # NaN
        return "—"
    text = f"{f:.{nd}f}".rstrip("0").rstrip(".")
    return text or "0"


def _material_line(i, m):
    """One material as one line: only the fields that are actually set."""
    bits = [f"{i}. {m.get('name') or f'material {i}'}"]
    opt = str(m.get("option") or "mc")
    bits.append(f"gamma={_num(m.get('gamma'))}")
    if m.get("gamma_sat"):
        bits.append(f"gamma_sat={_num(m.get('gamma_sat'))}")
    bits.append(opt)
    if opt in ("mc", "pow", "hb"):
        # c and phi always, even at zero: a blank in a summary reads as "not
        # stated", and phi = 0 (undrained) is a fact about the model, not an
        # omission from it.
        bits.append(f"c={_num(m.get('c') or 0)}")
        bits.append(f"phi={_num(m.get('phi') or 0)}")
        for key in ("cp", "d", "r_elev"):
            if m.get(key):
                bits.append(f"{key}={_num(m.get(key))}")
    elif opt == "cp":
        bits.append(f"c={_num(m.get('c') or 0)} at r_elev={_num(m.get('r_elev') or 0)}")
        bits.append(f"cp={_num(m.get('cp') or 0)} per unit depth")
    elif opt == "ratio":
        bits.append(f"s_u = max(c={_num(m.get('c') or 0)}, "
                    f"cp={_num(m.get('cp') or 0)} * sigma'_v)")
    if opt == "elastic":
        bits.append("(infinite strength)")
    bits.append(f"u={m.get('u') or 'none'}")
    for key in ("t_cut", "phi_b", "s_cap", "E", "nu", "k1", "kr0"):
        if m.get(key):
            bits.append(f"{key}={_num(m.get(key))}")
    if any(m.get(k) for k in ("sigma_gamma", "sigma_c", "sigma_phi", "sigma_cp",
                              "sigma_d", "sigma_psi")):
        bits.append("has sigmas")
    return " ".join(bits)


def _extent_line(sd):
    """Ground-surface extents and the base, read off the derived geometry when it
    is there and off the source lines when it is not (a half-built model).

    The range is labeled with what it is the range OF. Printed bare after the
    zone count it read as the zones' own extent, and a session told a user that
    "the zones only go down to y = 0" on a model whose foundation runs to its
    maximum depth at -10, and suggested raising the maximum depth to 0.
    """
    xs, ys = [], []
    gs = sd.get("ground_surface")
    coords = list(getattr(gs, "coords", []) or [])
    what = "ground surface"
    if not coords:
        what = "input lines"
        for line in sd.get("profile_lines") or []:
            coords += list(line.get("coords") or [])
        for poly in sd.get("polygons") or []:
            p = poly.get("polygon") if isinstance(poly, dict) else poly
            coords += list(getattr(getattr(p, "exterior", None), "coords", []) or [])
    for pt in coords:
        try:
            xs.append(float(pt[0]))
            ys.append(float(pt[1]))
        except (TypeError, ValueError, IndexError):
            pass
    if not xs:
        return "Geometry: none yet"
    # Name the source the model is built FROM. A profile-line model carries
    # derived polygons too, and calling its geometry "polygons" invited edits
    # to them, which the rebuild after every snippet throws away.
    lines = sd.get("profile_lines") or []
    zones = sd.get("polygons") or []
    if lines:
        kind = "profile lines (%d)" % len(lines)
        if zones:
            kind += ", which build %d zones" % len(zones)
    else:
        kind = "polygons (%d zones)" % len(zones)
    return (f"Geometry: {kind}; {what} x {_num(min(xs))}..{_num(max(xs))}, "
            f"y {_num(min(ys))}..{_num(max(ys))}; "
            f"max_depth={_num(sd.get('max_depth'))} (the base of the section)")


def _water_line(sd):
    bits = [f"gamma_water={_num(sd.get('gamma_water'))}"]
    for key, label in (("piezo_line", "piezo line"), ("piezo_line2", "piezo line 2")):
        pts = sd.get(key) or []
        if pts:
            bits.append(f"{label} ({len(pts)} pts)")
    for key, label in (("dloads", "distributed-load block"),
                       ("dloads2", "stage-2 distributed-load block")):
        blocks = sd.get(key) or []
        if blocks:
            bits.append(f"{len(blocks)} {label}" + ("s" if len(blocks) > 1 else ""))
    for key, label in (("seepage_bc", "seepage BC"), ("seepage_bc2", "seepage BC 2")):
        bc = sd.get(key) or {}
        from xslope.seep import exit_faces
        n = (sum(len(bc.get(k) or []) for k in ("specified_heads", "specified_fluxes"))
             + len(exit_faces(bc)))
        if n:
            bits.append(f"{label} ({n} entries)")
    if sd.get("seep_u") is not None:
        bits.append("solved seepage field on the model (seep_u)")
    if len(bits) == 1:
        bits.append("no piezo line, no water load, no seepage BC")
    return "Water: " + "; ".join(bits)


def _surface_line(sd):
    """The failure surfaces, and the family a run would use — only once the model
    defines a surface. A new project carries a family flag but no surface, and
    naming a family there states a choice nobody made."""
    circles, non_circ = sd.get("circles") or [], sd.get("non_circ") or []
    if not circles and not non_circ:
        return ("Failure surfaces: none yet (no circles, no non-circular "
                "surface)")
    if circles and non_circ:
        # Both defined: the model's own choice, as the Run LEM dialog opens on it.
        fam = str(sd.get("surface_family") or "").strip().lower()
        circular = (not fam.startswith("non")) if fam else sd.get("circular", True)
        family = "circular" if circular else "non-circular"
    else:
        family = "circular" if circles else "non-circular"
    bits = [f"family={family}"]
    bits.append(f"{len(circles)} circle(s)")
    if circles:
        c = circles[0]
        r = c.get("R")
        if r is None and c.get("Yo") is not None and c.get("Depth") is not None:
            r = float(c["Yo"]) - float(c["Depth"])
        bits.append(f"first Xo={_num(c.get('Xo'))} Yo={_num(c.get('Yo'))} "
                    f"R={_num(r)}")
    bits.append(f"{len(non_circ)} non-circular point(s)")
    return "Failure surfaces: " + "; ".join(bits)


def _settings_line(sd):
    bits = []
    for key, label in (("k_seismic", "k_seismic"), ("k_vertical", "k_vertical"),
                       ("tcrack_depth", "tcrack_depth"), ("tcrack_water", "tcrack_water")):
        if sd.get(key):
            bits.append(f"{label}={_num(sd.get(key))}")
    for key, label in (("lem_method", "declared LEM method"),
                       ("num_slices", "num_slices"),
                       ("element_type", "element type"),
                       ("target_size", "target element size"),
                       ("k0", "K0")):
        if sd.get(key) not in (None, ""):
            bits.append(f"{label}={sd.get(key)}")
    bits.append("mesh built" if sd.get("mesh") is not None else "no mesh")
    if sd.get("ssr_zones"):
        bits.append(f"{len(sd['ssr_zones'])} SSR zone(s)")
    if sd.get("refine_zones"):
        bits.append(f"{len(sd['refine_zones'])} refine zone(s)")
    if sd.get("joint_zones"):
        bits.append(f"{len(sd['joint_zones'])} joint region(s)")
    return "Settings: " + "; ".join(bits or ["defaults"])


#: What ``doc.results`` may hold, and what to call each one to the model.
_RESULT_LABELS = (("lem_solution", "an LEM solution"),
                  ("fem_solution", "an FEM/SSRM solution"),
                  ("mesh", "a mesh"),
                  ("transient_seep", "a transient seepage solution"),
                  ("fs_vs_time", "an FS-vs-time series"),
                  ("sensitivity", "a sensitivity study"),
                  ("design", "a design study"),
                  ("reliability", "a reliability study"))


def model_summary_text(slope_data, results=None, name=None):
    """A few hundred tokens saying what the open model IS.

    Materials, geometry extents, the water definition, the failure surfaces, the
    load/reinforcement/pile counts, the analysis settings, and which results the
    session already holds — so the model answers from this instead of spending
    completions dumping ``slope_data`` and calling ``help()``.

    Never raises: a summary that could fail a turn would be worse than no summary.
    """
    sd = slope_data
    if not isinstance(sd, dict) or not sd:
        return (f"{MODEL_SUMMARY_OPEN}\nNo project is open yet. An empty project "
                f"starts on your first snippet, and every list in `slope_data` is "
                f"[].\n{MODEL_SUMMARY_END}")
    lines = [MODEL_SUMMARY_OPEN]
    try:
        head = []
        if name:
            head.append(str(name))
        head.append("units: %s" % (sd.get("unit_system") or "not declared"))
        if sd.get("template_version"):
            head.append("template v%s" % sd["template_version"])
        lines.append("Model: " + " · ".join(head))
        lines.append(_extent_line(sd))
        mats = sd.get("materials") or []
        lines.append("Materials (%d):" % len(mats))
        lines += ["  " + _material_line(i, m) for i, m in enumerate(mats, start=1)]
        lines.append(_water_line(sd))
        lines.append(_surface_line(sd))
        counts = [f"{len(sd.get('reinforcement_lines') or [])} reinforcement line(s)",
                  f"{len(sd.get('joint_lines') or [])} joint line(s)",
                  f"{len(sd.get('pile_lines') or [])} pile(s)",
                  f"{len(sd.get('line_loads') or [])} line load(s)"]
        lines.append("Loads & structures: " + ", ".join(counts))
        lines.append(_settings_line(sd))
        held = [label for key, label in _RESULT_LABELS if (results or {}).get(key)]
        lines.append("Solved this session: "
                     + (", ".join(held) if held else "nothing yet"))
    except Exception:
        lines.append("(the summary could not be completed; inspect `slope_data` "
                     "if you need a field it does not name)")
    lines.append("The helpers named in your instructions are already loaded in the "
                 "kernel and documented there — call them; do not call help() and "
                 "do not re-derive this summary.")
    lines.append(MODEL_SUMMARY_END)
    return "\n".join(lines)


def _clean(o):
    if hasattr(o, "wkt"):
        return o.wkt
    try:
        import numpy as np
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, np.generic):
            return o.item()
    except Exception:
        pass
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(x) for x in o]
    return o


def _source_key_sigs(sd):
    """Per-key JSON signatures of the editable source inputs, to tell whether (and
    which part of) a code run changed the inputs vs a read-only query. Returns None
    if it can't be built (then the caller treats the run as a possible edit)."""
    try:
        return {k: json.dumps(_clean(sd.get(k)), sort_keys=True, default=str)
                for k in _SOURCE_KEYS}
    except Exception:
        return None


def _assistant_edit_label(changed_keys):
    """A short 'Assistant: …' label from the source keys an edit touched."""
    tags = []
    for k in changed_keys:
        tag = _KEY_LABELS.get(k, k)
        if tag not in tags:
            tags.append(tag)
    if not tags:
        return "Assistant edit"
    shown = ", ".join(tags[:3]) + ("…" if len(tags) > 3 else "")
    return f"Assistant: {shown}"


#: The Studio brief's filename inside the xslope package's resources.
BRIEF_RESOURCE = "studio_assistant_brief.md"


def _load_brief_text():
    """The Studio brief (:data:`BRIEF_RESOURCE`), best-effort.

    One file, shipped as package data, so a pip install and a repo checkout read
    the same text — unlike the Claude Code skill, whose editable master lives under
    docs/ and is mirrored into the wheel. There is nothing to keep in sync here
    because there is only one copy.
    """
    try:
        from importlib import resources
        return (resources.files("xslope") / "resources" / BRIEF_RESOURCE).read_text(
            encoding="utf-8")
    except Exception:
        pass
    # Source tree without the package importable (a bare checkout on sys.path).
    import os
    here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    try:
        with open(os.path.join(here, "xslope", "resources", BRIEF_RESOURCE),
                  encoding="utf-8") as f:
            return f.read()
    except Exception:
        return ""


#: The model the token counter is calibrated against. Any Claude tokenizer gives
#: the same answer to within a percent, and the number is a budget, not a bill.
_COUNTER_MODEL = "claude-3-5-sonnet-20241022"


def count_tokens(text):
    """Tokens in ``text``, by litellm's counter; ``None`` when it is unavailable.

    The one counter the brief's budget, the guardrail check and any measurement
    run all read, so a number quoted in one place means the same thing in the
    others.
    """
    try:
        from litellm import token_counter
        return int(token_counter(model=_COUNTER_MODEL, text=text or ""))
    except Exception:
        return None


# --- what a turn cost --------------------------------------------------------
# Tokens, and only tokens. A price would have to be a table of per-model rates,
# and those move faster than a release: a stale table quoting dollars is worse
# than no dollars at all. The counts are exact, come from the provider's own
# response, and are the number a user checks a long agentic turn against.

def _usage_value(usage, *names):
    """One usage field, wherever this provider's response object keeps it.

    LiteLLM normalizes most of the shape but not all of it — an object here, a
    dict there, and the cached-prompt count under a different name per provider —
    so each field is asked for by every name it goes by, and anything missing or
    unreadable counts as zero. A usage readout must never be able to fail a turn.
    """
    for name in names:
        value = None
        if isinstance(usage, dict):
            value = usage.get(name)
        else:
            value = getattr(usage, name, None)
        if value is None:
            continue
        try:
            return int(value)
        except (TypeError, ValueError):
            continue
    return 0


def usage_from_response(response):
    """``{"input", "cached_input", "output"}`` for one completion. Never raises.

    ``cached_input`` is the part of ``input`` the provider served from its prompt
    cache (Anthropic's cache reads, or the automatic prefix caching OpenAI, Kimi
    and Z.ai do) — it is a SUBSET of the input count, not an addition to it, which
    is why the readout prints it in parentheses.
    """
    usage = getattr(response, "usage", None)
    if usage is None and isinstance(response, dict):
        usage = response.get("usage")
    if usage is None:
        return {"input": 0, "cached_input": 0, "output": 0}
    details = getattr(usage, "prompt_tokens_details", None)
    if details is None and isinstance(usage, dict):
        details = usage.get("prompt_tokens_details")
    cached = _usage_value(details, "cached_tokens") if details is not None else 0
    if not cached:
        cached = _usage_value(usage, "cache_read_input_tokens")
    return {"input": _usage_value(usage, "prompt_tokens", "input_tokens"),
            "cached_input": cached,
            "output": _usage_value(usage, "completion_tokens", "output_tokens")}


def _reply_message(resp):
    """The completion's reply as one message: its text and every tool call.

    A chat completion puts both in ``choices[0]``. LiteLLM's bridge onto
    OpenAI's Responses API (the route the gpt-5.6 and gpt-6 models take) makes
    one choice per output item instead, so a reply that says what it is about to
    do and then calls the tool arrives as a text choice followed by a tool-call
    choice; reading only the first dropped the call, and the turn ended on the
    announcement. The text of every choice is joined, in order, and the tool
    calls of every choice are kept.
    """
    import types

    choices = list(getattr(resp, "choices", None) or [])
    if len(choices) <= 1:
        return choices[0].message
    texts, calls = [], []
    for choice in choices:
        m = getattr(choice, "message", None)
        if m is None:
            continue
        text = getattr(m, "content", None)
        if isinstance(text, str) and text.strip():
            texts.append(text)
        calls.extend(getattr(m, "tool_calls", None) or [])
    return types.SimpleNamespace(content="\n\n".join(texts) if texts else None,
                                 tool_calls=calls or None)


#: Marks a failure message that is already the user's sentence (the ChatGPT plan
#: route explains its own errors), so ``_friendly`` passes it through.
PLAN_MESSAGE = "[plan] "


def _zero_usage():
    return {"input": 0, "cached_input": 0, "output": 0}


def format_usage(turn, session):
    """The dock's one-line readout: this turn, then the session behind it."""
    def part(u):
        text = f"{u['input']:,} in"
        if u.get("cached_input"):
            text += f" ({u['cached_input']:,} cached)"
        return text + f" / {u['output']:,} out"
    return f"this turn: {part(turn)} · session: {part(session)}"


class _AgentWorker(QThread):
    """Runs the LiteLLM tool-use loop off the GUI thread."""

    text = Signal(str)              # an assistant text block
    tool_call = Signal(object)      # {id, name, input, holder} — handled on GUI thread
    usage = Signal(object)          # {input, cached_input, output} for one completion
    failed = Signal(str)
    done = Signal()

    def __init__(self, kwargs, system, messages, tools, cache_system=False,
                 text_fallback=False, parent=None):
        super().__init__(parent)
        self._kwargs = kwargs       # provider/model kwargs for litellm.completion
        self._system = system
        self._messages = messages   # shared list (OpenAI format), mutated in place
        self._tools = tools
        self._cache_system = cache_system   # Anthropic prompt caching of the system
        # Recover code from an assistant message that made no structured tool call
        # (:func:`_extract_code`). Providers WITHOUT tool calling only — see
        # :func:`text_fallback_enabled`.
        self._text_fallback = text_fallback
        self._cancel = threading.Event()
        self._pending_tool = None   # the holder _run is waiting on, if any

    def _system_message(self):
        # Anthropic prompt caching: a content block carrying cache_control. The
        # large skill prompt then bills at cache-read rates on repeat turns. The
        # one-hour TTL covers the gaps a person leaves between turns while they
        # read a result or edit the model; the default five minutes did not.
        # Plain string for other providers (a list-content system can 400 there).
        if self._cache_system:
            return {"role": "system", "content": [
                {"type": "text", "text": self._system,
                 "cache_control": {"type": "ephemeral", "ttl": "1h"}}]}
        return {"role": "system", "content": self._system}

    @staticmethod
    def _with_cache_mark(msg):
        """A copy of ``msg`` carrying a cache_control mark on its last block.

        The mark goes on the LAST message of every request, so the cache prefix
        walks forward with the conversation: each completion reads everything
        before it at cache-read rates and writes only the new tail. The system
        block alone was cached before, and on a long turn the history behind it
        dwarfed the brief — the Anthropic console's "low cache hit rate" warning
        was this. The shared history is never mutated (a mark left behind would
        accumulate past the four-breakpoint limit and 400 the request).
        """
        mark = {"type": "ephemeral"}
        role = msg.get("role")
        content = msg.get("content")
        if role == "user":
            out = dict(msg)
            if isinstance(content, list) and content:
                blocks = list(content)
                blocks[-1] = dict(blocks[-1], cache_control=mark)
                out["content"] = blocks
            elif isinstance(content, str) and content:
                out["content"] = [{"type": "text", "text": content,
                                   "cache_control": mark}]
            return out
        if role == "tool":
            # LiteLLM carries a message-level mark onto the tool_result block.
            return dict(msg, cache_control=mark)
        return msg

    def _request_messages(self):
        """The message list for one completion: system first, history, with the
        moving cache mark on the last message when the provider caches."""
        msgs = [self._system_message()] + list(self._messages)
        if self._cache_system and self._messages:
            msgs[-1] = self._with_cache_mark(self._messages[-1])
        return msgs

    def cancel(self):
        """End the turn now: out of a reply still on its way (:meth:`_completion`)
        and out of a tool call waiting on the window, which never runs it once
        Studio is quitting."""
        self._cancel.set()
        holder = self._pending_tool
        if holder is not None:
            holder["event"].set()

    def _completion(self, litellm, **kwargs):
        """``litellm.completion``, given up on if the turn is cancelled meanwhile.

        The request runs on a daemon thread while this one waits for it, checking
        for a cancel, so Stop and quitting return at once instead of after the
        reply. A QThread still running when Studio exits makes Qt abort the whole
        process, which is what quitting during a reply did (Norm's crash report,
        2026-11-04); a daemon thread left waiting does not hold up the exit.
        Returns None when cancelled, and re-raises what the request raised.
        """
        box = {}
        kwargs = dict(kwargs)
        if kwargs.pop("plan_route", None) == "chatgpt":
            # The ChatGPT plan: OpenAI's Responses API with the sign-in's token,
            # through its own client (studio/ai/chatgpt_plan.py).
            from .chatgpt_plan import completion as complete
        else:
            complete = litellm.completion

        def call():
            try:
                box["resp"] = complete(**kwargs)
            except BaseException as exc:      # handed back to the worker below
                box["exc"] = exc

        request = threading.Thread(target=call, name="assistant-request", daemon=True)
        request.start()
        while request.is_alive():
            request.join(0.1)
            if self._cancel.is_set():
                return None
        if "exc" in box:
            raise box["exc"]
        return box["resp"]

    def run(self):
        try:
            import litellm
            litellm.drop_params = True          # ignore params a provider doesn't support
            litellm.suppress_debug_info = True
        except Exception:
            self.failed.emit("The 'litellm' package is not installed. "
                             "Install it with: pip install \"xslope[ai]\"")
            return
        try:
            for _ in range(MAX_STEPS):
                if self._cancel.is_set():
                    break
                resp = self._completion(
                    litellm, messages=self._request_messages(),
                    tools=self._tools, max_tokens=MAX_TOKENS, **self._kwargs)
                if resp is None:                # cancelled while the reply was due
                    break
                # Every completion in the turn counts, not just the last: an
                # agentic turn is a dozen of these, and the tool results between
                # them are what the input count grows by.
                self.usage.emit(usage_from_response(resp))
                msg = _reply_message(resp)
                tool_calls = getattr(msg, "tool_calls", None) or []

                # Fallback for models that don't make a structured tool call but
                # write the code (as JSON, a ```python run fence, or bare Python).
                # Off for a provider that HAS tool calling: there, prose is prose.
                code_call, pure = ((None, False)
                                   if tool_calls or not self._text_fallback
                                   else _extract_code(msg.content))

                assistant_msg = {"role": "assistant", "content": msg.content or ""}
                if tool_calls:
                    assistant_msg["tool_calls"] = [
                        {"id": tc.id, "type": "function",
                         "function": {"name": tc.function.name,
                                      "arguments": tc.function.arguments}}
                        for tc in tool_calls]
                self._messages.append(assistant_msg)

                # Show assistant text, but suppress a message that is only code.
                if msg.content and msg.content.strip() and not (code_call and pure):
                    self.text.emit(msg.content)

                if tool_calls:
                    produced = False
                    for tc in tool_calls:
                        if self._cancel.is_set():
                            break
                        try:
                            args = json.loads(tc.function.arguments or "{}")
                        except Exception:
                            args = {}
                        self._messages.append({
                            "role": "tool", "tool_call_id": tc.id,
                            "content": self._run(tc.function.name, args)})
                        produced = True
                    if not produced:
                        break
                elif code_call:
                    # No tool-call protocol — feed the result back as a plain user
                    # turn so any provider can continue.
                    result = self._run("run_python", {"code": code_call})
                    self._messages.append({
                        "role": "user", "content": f"[run_python output]\n{result}"})
                else:
                    break
            self.done.emit()
        except Exception as exc:
            from .chatgpt_plan import PlanError, friendly_error
            if isinstance(exc, PlanError):
                # Already the user's sentence: what happened and what to do.
                self.failed.emit(PLAN_MESSAGE + friendly_error(exc))
                return
            self.failed.emit(f"{type(exc).__name__}: {exc}")

    def _run(self, name, args):
        """Marshal one tool call to the GUI thread and wait for its result text."""
        if self._cancel.is_set():
            return ""
        holder = {"event": threading.Event(), "content": ""}
        self._pending_tool = holder         # so cancel() can release the wait
        self.tool_call.emit({"id": "x", "name": name, "input": args, "holder": holder})
        holder["event"].wait()
        self._pending_tool = None
        return holder["content"]


class Assistant(QObject):
    """Owns the conversation + kernel; drives a worker per user turn and executes
    tools (with a confirm gate) on the GUI thread."""

    assistant_text = Signal(str)
    tool_ran = Signal(str, str, object)   # code, output_text, [figure_paths]
    tool_declined = Signal(str)           # code
    usage_changed = Signal(object)        # {"turn": {...}, "session": {...}}
    failed = Signal(str)
    finished = Signal()

    def __init__(self, main_window):
        super().__init__(main_window)
        from .kernel import PythonKernel
        self._mw = main_window
        self._kernel = PythonKernel(main_window.doc, window=main_window)
        self.config = AssistantConfig(getattr(main_window, "settings", None))
        self._messages = []
        self._worker = None
        # Tokens this turn and this session. Accumulated from every completion the
        # worker makes (an agentic turn is many), so the dock can show what a long
        # autonomous run is actually costing while it is still running.
        self._usage = {"turn": _zero_usage(), "session": _zero_usage()}
        # What the MODEL CHECKS blocks have already said, so a later block reports
        # the delta. A new or reopened project is a different model, and its
        # findings are different findings, so the document clears it too.
        self._checks_memo = ChecksMemo()
        # The model state the summary last described, as the same per-key
        # signature an edit is detected by. _UNDESCRIBED = the model has not been
        # described to this conversation yet, which makes the first turn carry it.
        self._summary_sig = _UNDESCRIBED
        try:
            main_window.doc.loaded.connect(self._checks_memo.reset)
            main_window.doc.loaded.connect(self._forget_summary)
        except AttributeError:
            pass

    def _forget_summary(self, *args):
        """A different project is a different model: describe it again."""
        self._summary_sig = _UNDESCRIBED

    # --- lifecycle -------------------------------------------------------
    def is_busy(self):
        return self._worker is not None and self._worker.isRunning()

    # --- tokens ----------------------------------------------------------
    @property
    def usage(self):
        """``{"turn": {...}, "session": {...}}`` — tokens read and written, each
        ``{input, cached_input, output}``. ``turn`` covers every completion since
        the last :meth:`send`; ``session`` every completion since the conversation
        began. ``cached_input`` is the part of ``input`` the provider served from
        its prompt cache, so it is inside that count rather than beside it."""
        return {"turn": dict(self._usage["turn"]),
                "session": dict(self._usage["session"])}

    def add_usage(self, delta):
        """Add one completion's tokens (:func:`usage_from_response`'s dict) to the
        turn and the session, and announce the new totals."""
        for scope in ("turn", "session"):
            for key in ("input", "cached_input", "output"):
                self._usage[scope][key] += int((delta or {}).get(key) or 0)
        self.usage_changed.emit(self.usage)

    def reset(self):
        self._messages = []
        self._kernel.reset()          # fresh kernel — variables cleared, re-seeds
        self._checks_memo.reset()     # nothing has been reported to this session
        self._summary_sig = _UNDESCRIBED   # nor has the model been described to it
        # A new conversation is a new session: its cost starts at zero, like the
        # transcript and the history it is the cost of.
        self._usage = {"turn": _zero_usage(), "session": _zero_usage()}
        self.usage_changed.emit(self.usage)

    def _system(self):
        # The Studio brief for the providers that can carry a reference body
        # (prompt-cached, or with server-side prefix caching); the compact rulebook
        # for the rest. The brief carries the modeling rules in full, so only the
        # record schemas are appended after it (LAST, so they win on recency — no
        # .xlsx diving to learn the schema) and MODELING_BRIEF is left out, since
        # it would only duplicate them.
        #
        # The fence convention is appended only where it is the protocol in force —
        # a model with no tool calling. A model that HAS tool calling would only be
        # told about a channel it never uses, on a turn it pays for.
        extra = (RUN_FENCE_NOTE
                 if text_fallback_enabled(self.config.capabilities()) else "")
        if self.config.wants_skill():
            brief = _load_brief_text()
            if brief:
                return STUDIO_SYSTEM + _BRIEF_HEADER + brief + SCHEMA_BRIEF + extra
        # No brief loaded (local/other model): the modeling rules live only here.
        return STUDIO_SYSTEM + SCHEMA_BRIEF + MODELING_BRIEF + extra

    def pending_model_summary(self):
        """The MODEL SUMMARY block this turn owes the model, or ``""``.

        Owed on the first turn of a conversation, on the first turn after a
        different project is opened, and on the first turn after an edit changed
        the model — decided by the same per-key signature that decides whether a
        snippet was an edit, so nothing has to remember to invalidate it.

        Calling this MARKS the summary delivered, so it is called once per turn,
        by :meth:`send`.
        """
        doc = getattr(self._mw, "doc", None)
        sd = getattr(doc, "slope_data", None)
        sig = _source_key_sigs(sd) if isinstance(sd, dict) else None
        if self._summary_sig is not _UNDESCRIBED and sig == self._summary_sig:
            return ""
        self._summary_sig = sig
        name = None
        path = getattr(doc, "path", None)
        if path:
            name = os.path.basename(str(path))
        return model_summary_text(sd, getattr(doc, "results", None), name=name)

    def _user_content(self, user_text, images=None):
        """The content of the user message for one turn, in OpenAI/LiteLLM format.

        The turn's MODEL SUMMARY (when one is owed) rides in FRONT of the user's
        words, inside the same message, rather than as a message of its own: a
        second consecutive user turn is a shape some providers reject, and a system
        message would rewrite the cached prefix. The block is labelled as Studio's,
        not the user's, so it is never answered as if the user had typed it.
        """
        summary = self.pending_model_summary()
        text = user_text or ("(see image)" if images else "")
        if summary:
            text = (summary.replace(MODEL_SUMMARY_OPEN,
                                    MODEL_SUMMARY_OPEN + " (from Studio, not the "
                                    "user's words)", 1) + "\n\n" + text)
        if not images:
            return text
        # Multimodal user turn (OpenAI/LiteLLM format; translated to the Anthropic
        # image format for Claude). ``images`` are data: URLs.
        return ([{"type": "text", "text": text}]
                + [{"type": "image_url", "image_url": {"url": u}} for u in images])

    def send(self, user_text, images=None):
        if self.is_busy():
            return
        if not self.config.is_ready():
            if PROVIDERS.get(self.config.provider(), {}).get("signin"):
                self.failed.emit("Sign in with ChatGPT in the assistant's Settings "
                                 "to use your ChatGPT plan.")
            else:
                self.failed.emit("No API key set for "
                                 f"{self.config.display_name()}. Open the assistant "
                                 "Settings to add one (or switch to a local Ollama "
                                 "model).")
            return
        self._messages.append({"role": "user",
                               "content": self._user_content(user_text, images)})
        self._usage["turn"] = _zero_usage()      # a new turn, counted from zero
        self._worker = _AgentWorker(self.config.completion_kwargs(), self._system(),
                                    self._messages, [RUN_PYTHON_TOOL],
                                    cache_system=self.config.supports_prompt_cache(),
                                    text_fallback=text_fallback_enabled(
                                        self.config.capabilities()),
                                    parent=self)
        self._worker.text.connect(self.assistant_text)
        self._worker.tool_call.connect(self._on_tool_call)   # queued -> GUI thread
        self._worker.usage.connect(self.add_usage)
        self._worker.failed.connect(self._on_failed)
        self._worker.done.connect(self._on_done)
        self._worker.start()

    def cancel(self):
        if self._worker is not None:
            self._worker.cancel()

    def stop(self, timeout_ms=3000):
        """Cancel a turn in flight and wait for its worker to end. Called when
        Studio closes or quits (MainWindow.stop_threads): Qt aborts the process if
        it destroys a worker thread that is still running."""
        worker = self._worker
        if worker is not None and worker.isRunning():
            worker.cancel()
            worker.wait(timeout_ms)

    # --- tool execution (GUI thread) ------------------------------------
    def _on_tool_call(self, req):
        holder = req["holder"]
        if req["name"] != "run_python":
            holder["content"] = f"Unknown tool: {req['name']}"
            holder["event"].set()
            return
        code = (req["input"] or {}).get("code", "")

        if self.config.confirm_before_run() and not self._confirm_run(code):
            self.tool_declined.emit(code)
            holder["content"] = "The user declined to run this code."
            holder["event"].set()
            return

        stdout, outputs, error, checks, warnings = self._run_python(code)
        from .kernel import POLYGON_EDIT_DISCARDED, POLYGON_EDIT_WARNING

        parts = []
        # A discarded polygon edit leads the result, ahead of the snippet's own
        # output: the snippet PRINTED the polygons it wrote — before the rebuild
        # threw them away — so its stdout reads as the edit applied. Said
        # underneath that read-back, it lost to it twice in one benchmark. Said
        # first, the printed values are labelled before any of them is read.
        led = POLYGON_EDIT_WARNING in warnings
        if led:
            parts.append(POLYGON_EDIT_DISCARDED)
        # The snippet's own printout and traceback are capped; what the harness
        # adds after them (the discard line above, the warnings and the checks
        # block below) is never cut, since it is what the model must act on.
        if stdout.strip():
            parts.append(cap_output(stdout.rstrip()))
        if outputs:
            names = ", ".join(os.path.basename(p) for p in outputs)
            parts.append(f"[saved {len(outputs)} file(s) the user can open: {names}]")
        if error:
            parts.append("ERROR:\n" + cap_output(error))
        if not parts:
            parts.append("(no output)")
        # A geometry edit made on the source the resync overwrites: the snippet
        # succeeded, the model did not change, and nothing else would say so.
        # (The polygon one already led the result; it is not said twice.)
        parts += [w for w in warnings
                  if not (led and w == POLYGON_EDIT_WARNING)]
        if checks:
            parts.append(checks)        # LAST: the final thing the model reads
        result_text = "\n".join(parts)

        holder["content"] = result_text
        holder["event"].set()
        self.tool_ran.emit(code, result_text, outputs)

    def _run_python(self, code):
        """Run one snippet and return
        ``(stdout, outputs, error, checks, warnings)``.

        ``checks`` is the MODEL CHECKS block, and it is produced when the snippet
        actually changed the model — the same per-key signature comparison that
        decides whether the run becomes an undo step — or when a geometry edit was
        discarded, which is a change the snippet MEANT to make and the signature
        cannot see. A read-only query costs nothing extra, and an edit pays one
        preflight pass. The session's :class:`ChecksMemo` carries what earlier
        blocks already said, so a repeat of a standing finding costs one line
        instead of its paragraph.

        ``warnings`` is the kernel's own account of a geometry edit made on the
        source the resync rebuilds FROM — polygons on a profile-line model — which
        the input checks cannot see, because after the rebuild the geometry is
        valid and merely not the one the snippet wrote.
        """
        doc = self._mw.doc
        if self._mw._run_going():
            return self._run_python_during_run(code)
        if doc.slope_data is None:
            # The assistant builds into a live document; if nothing is open, start
            # an empty project so `slope_data` is a real dict from the first snippet
            # (otherwise the model wastes turns on doc.new() + re-fetch).
            doc.new()
        before = _source_key_sigs(doc.slope_data)
        mesh_before = self._mw.mesh_signature(doc.slope_data)
        doc.begin_edit("Assistant edit")    # snapshot for undo / rollback
        stdout, outputs, error = self._kernel.run(code)
        edited = geom_changed = False
        if error:
            # Transactional: a snippet that raised leaves no partial edit, so
            # trial-and-error retries can't compound (e.g. a +5 applied 5 times).
            doc.rollback_edit()
        else:
            # Circles or a non-circular surface the snippet defined name the family
            # the model runs as, as the Circles editor makes them do — inside this
            # edit, so the change is part of the snippet's undo step.
            from .kernel import keep_surface_family_in_step
            keep_surface_family_in_step(doc.slope_data)
            after = _source_key_sigs(doc.slope_data)
            if before is None or after is None:
                changed = None              # couldn't compare -> assume an edit
            else:
                changed = [k for k in _SOURCE_KEYS if before.get(k) != after.get(k)]
            if changed is None or changed:
                doc.commit_edit()           # real edit -> re-render + mark dirty
                edited = True
                if changed:                 # tag the undo step by what it touched
                    doc.relabel_last_edit(_assistant_edit_label(changed))
                geom_changed = self._mw.mesh_signature(doc.slope_data) != mesh_before
            else:
                doc.cancel_edit()           # read-only run -> no dirty, no undo step
        try:
            if edited:
                # Inputs changed: any cached solution is now stale (and the mesh
                # too, if the geometry changed).
                self._mw.invalidate_results(clear_mesh=geom_changed)
                # …except a solution THIS snippet made, which was solved on the
                # edited model. "Change the face and rerun" is one snippet, and
                # the sweep above runs after it: without this the run the user
                # was just shown is not the session's run, and the report that
                # documents the session finds nothing to document.
                self._kernel.restore_fresh_results()
            self._mw.refresh_inputs_view()
        except Exception:
            pass
        warnings = self._kernel.geometry_warnings()
        # The discarded polygon edit is business for the block as well as the lead
        # line: the checks read the model AFTER the rebuild, where the geometry is
        # valid and merely not the one the snippet wrote, so they would report it
        # clean. Forced even when nothing counted as an edit — a snippet that
        # resynced its own discarded edit changed the model not at all, which is
        # precisely the case that must not come back silent.
        from .kernel import POLYGON_EDIT_DISCARDED_FINDING, POLYGON_EDIT_WARNING
        extra = ([POLYGON_EDIT_DISCARDED_FINDING]
                 if POLYGON_EDIT_WARNING in warnings else [])
        checks = (model_checks_text(doc.slope_data, self._checks_memo,
                                    extra_errors=extra)
                  if (edited or extra) else "")
        return stdout, outputs, error, checks, warnings

    def _run_python_during_run(self, code):
        """:meth:`_run_python` while a Studio run is going, when the model can be read
        and not changed (Norm 1223a). The snippet gets a copy, so nothing it does can
        reach the model the run is solving; one that changed the copy is refused, and
        the results it made go with it."""
        import copy

        from ..document import _same_value
        doc = self._mw.doc
        held = doc.slope_data
        results = {k: dict(v) if isinstance(v, dict) else v
                   for k, v in doc.results.items()}
        # The mesh is only ever replaced whole; a "_" key is the solver's own memo.
        inputs = {k: v for k, v in list((held or {}).items()) if not k.startswith("_")}
        doc.slope_data = {k: v if k == "mesh" else copy.deepcopy(v)
                          for k, v in inputs.items()}
        stdout, outputs, error = self._kernel.run(code)
        after = doc.slope_data or {}
        doc.slope_data = held
        changed = ({k for k in after if not k.startswith("_")} != set(inputs)
                   or any(after[k] is not v if k == "mesh" else not _same_value(after[k], v)
                          for k, v in inputs.items()))
        if changed and not error:
            error = RUN_GOING_REFUSED
        if changed or error:
            doc.results.clear()
            doc.results.update(results)
        self._mw.refresh_inputs_view()
        return stdout, outputs, error, "", self._kernel.geometry_warnings()

    def output_dir(self):
        """Folder where the assistant writes generated files (plots, CSVs, …)."""
        return self._kernel.outdir

    def _confirm_run(self, code):
        from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QLabel,
                                       QPlainTextEdit, QVBoxLayout)
        dlg = QDialog(self._mw)
        dlg.setWindowTitle("Run code?")
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("The assistant wants to run this Python:"))
        view = QPlainTextEdit(code)
        view.setReadOnly(True)
        view.setMinimumSize(560, 280)
        lay.addWidget(view)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Run")
        bb.button(QDialogButtonBox.Cancel).setText("Don't run")
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        return dlg.exec() == QDialog.Accepted

    # --- worker signals --------------------------------------------------
    def _on_failed(self, message):
        self.failed.emit(self._friendly(message))
        self._cleanup()

    def _friendly(self, message):
        """Turn a raw provider/litellm error into a short, actionable line."""
        import re
        if message.startswith(PLAN_MESSAGE):
            return message[len(PLAN_MESSAGE):]
        m = message.lower()
        prov = self.config.provider()
        if "credit balance is too low" in m or "plans & billing" in m:
            return ("Your Anthropic API account is out of credits. Add credits at "
                    "console.anthropic.com → Plans & Billing, then try again.")
        if ("invalid x-api-key" in m or "authentication" in m
                or "invalid_api_key" in m or "no api key" in m or " 401" in m):
            return "Invalid or missing API key — open Settings and check the key."
        if ("connection error" in m or "connection refused" in m
                or "max retries" in m or "failed to establish" in m
                or "all connection attempts failed" in m or "timed out" in m):
            if prov == "ollama":
                return (f"Can't reach Ollama at {self.config.ollama_base()} — is it "
                        "running? Start the Ollama app, or run 'ollama serve'.")
            return "Network error reaching the model — check your connection."
        if "not found" in m and prov == "ollama":
            model = self.config.model()
            return (f"Model '{model}' isn't available in Ollama. Pull it with "
                    f"'ollama pull {model}', or fix the name in Settings.")
        if "rate limit" in m or " 429" in m or "overloaded" in m:
            return "Rate limited or overloaded — wait a moment and try again."
        # Fallback: pull the human message out of the provider JSON, else trim.
        inner = re.search(r'"message"\s*:\s*"([^"]+)"', message)
        if inner:
            return inner.group(1)
        return message if len(message) < 200 else message[:200] + "…"

    def _on_done(self):
        self.finished.emit()
        self._cleanup()

    def _cleanup(self):
        if self._worker is not None:
            self._worker.deleteLater()
            self._worker = None
