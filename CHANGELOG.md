# Changelog

What is new, fixed, and changed in each release of XSLOPE: the `xslope` Python
package and XSLOPE Studio. The newest release is first. Installers for every
release are on the [releases page](https://github.com/njones61/xslope/releases).

## Unreleased

### Fixed

- A circular search with an entry or exit range could stop short of the range's
  limit. A trial circle ending just outside the range was thrown away, so when
  the critical surface sat on the limit, the search settled on a circle just
  inside it, at a higher factor of safety. A trial circle with one end outside its
  range now keeps its center and is moved onto the limit. On the Hassiotis pile
  row 23.1 m from the toe, whose surface enters on the crest-side limit, Bishop
  gives 1.276 (it was 1.289), and Lowe-Karafiath and Morgenstern-Price drop by
  about as much. On the row 13.7 m from the toe the limits do not bind; the search
  takes a different route there and its results rise by up to 0.002. Imported
  Slide2 and GeoStudio models bring their search limits as a window, so a
  vendor's slope limit at the toe or crest is now searched up to. See
  [Search-Window Limits](https://xslope.org/en/latest/lem/search/#search-window-limits)
  and the
  [pile-stabilized slope](https://xslope.org/en/latest/lem/samples/#7-pile-stabilized-slope-hassiotis-et-al-1997).
- The search no longer skips a trial surface because more than a quarter of its
  slices have a negative effective normal force on the base. The rule was meant
  to keep the Ordinary Method of Slices off meaningless surfaces under a full
  reservoir, but it also skipped real critical surfaces in a rapid drawdown.
  Where transient seepage leaves the pore pressure below a drained reservoir
  above the total stress, a third of the slices on the critical circle can be
  in tension, and the search returned a circle about 5% above the critical one,
  or none at all. No shipped result changes, including the drawdown
  factor-of-safety-vs-time series. The solver still refuses an answer with base
  tension on more than half its slices
  ([Interslice Tension](https://xslope.org/en/latest/lem/overview/#interslice-tension)).
  On the upstream earth dam sample, where the
  [Ordinary Method of Slices](https://xslope.org/en/latest/lem/oms/) is not
  reported, its search now settles on a factor of safety of essentially zero
  rather than 0.897.
- A distributed load that ends at a slice edge was still counted at that edge
  when another load carried on past it: two strips meeting end to end, or a
  short strip lying on a longer one. The slices beside the joint carried too
  much load. Two 20 kPa strips meeting on a level crest put 280.6 kN/m on the
  slope instead of 266.6, and Bishop gave 2.774 instead of 2.804. The edge is now
  read from the loads that carry on into each slice. Two verification results
  move in the third decimal: VP60's Spencer F is 1.010 (Slide 1.009) and FHWA
  E5's searched Spencer F is 1.639.
- A distributed load whose end lay within 0.01 of a slice edge was ramped in
  from zero across the whole slice. Slices break at every point of a load, but
  two points closer than that are merged into one slice edge, which left the
  load's end just inside the slice, and the slice read its load from its two
  corners alone. A slice with a load point inside it now integrates the load
  piece by piece along its top. Two strips of 20 and 30 kPa with a 1 mm gap
  between them gave Bishop 2.731, and 2.717 on the same model mirrored; both now
  give 2.724, as with the strips meeting. The search now finds slightly lower
  circles on two shipped models: LEM-2's modified embankment with Corps of
  Engineers gives 1.050 (was 1.051), and the Video 6 loads model with Spencer
  gives 0.893 (was 0.895).
- A tangent reinforcement force (Dir = Tangent, such as a geogrid) acts where
  its line crosses the slip surface, along the surface there. It used to act
  along the straight base of the slice it crossed, so it turned through a whole
  slice's angle each time its crossing moved into the next slice, and the factor
  of safety jumped: by about 0.002 in Spencer as the layers of a reinforced
  slope were moved up 0.02 ft at a time. Spencer's jumps are now about a third
  as large, and those of Morgenstern-Price, Bishop, Lowe-Karafiath and the
  Corps of Engineers are smaller too; OMS and Janbu show jumps of up to 0.004
  where the force meets a slice corner. Reinforced results move in the third
  decimal: Tutorial LEM-8's Spencer search finds 1.588 (it was 1.589) on a
  slightly different circle, and FHWA Example E1's searched surface gives
  1.429 (it was 1.427). See
  [Force Direction](https://xslope.org/en/latest/reinforcement/lem/#force-direction-dir).
- GeoStudio (SLOPE/W) import: a tension crack line that starts on a vertical
  face, such as a wall, was read as one of constant depth, with no note. The
  point on the face was measured from the toe instead of the crest and dropped.
  XSLOPE's crack has one depth, so the import takes the deepest point; the note
  now says the crack varies and gives the range. On Pockoski and Duncan's soil
  nail wall it varies from 2.49 to 12.85 ft. See
  [GeoStudio files](https://xslope.org/en/latest/usage/geostudio/).
- GeoStudio (SLOPE/W) import: a pile brings in its shear force, applied along
  the slip surface where the surface crosses the pile, as SLOPE/W applies it. A
  pile used to be imported with no force. On SLOPE/W's Yamagami
  stabilizing-pile example, XSLOPE's factors of safety are within 0.2% of
  SLOPE/W's (the median over its trial circles), where they were 8.5% low. See
  [Reinforcement](https://xslope.org/en/latest/usage/geostudio/#reinforcement).
- GeoStudio (SLOPE/W) import: the unsaturated friction angle φb was never read,
  because the import looked for a tag SLOPE/W does not write, so suction added no
  strength. φb now imports, with SLOPE/W's suction cap as `s_cap`. On SLOPE/W's
  rainfall examples XSLOPE's factors of safety were up to 50% low; they are now
  within 0.1%. See
  [Water and pore pressure](https://xslope.org/en/latest/usage/geostudio/#water-and-pore-pressure).
- GeoStudio (SLOPE/W) import: where SLOPE/W's critical surface is a circle cut off
  at its entry and exit points, the import took the whole circle, which runs on
  under the ground and slides a heavier mass. On SLOPE/W's tension crack examples
  that gave factors of safety 44% and 47% high. The import now takes the arc
  between the two points, as a non-circular surface, and the two programs agree
  to within 0.1%. See
  [The failure surface](https://xslope.org/en/latest/usage/geostudio/#the-failure-surface).
- GeoStudio (SLOPE/W) import: a pile whose shear acts perpendicular to it came in
  with no force. It now comes in as an XSLOPE pile with that force. On SLOPE/W's
  Snailz example XSLOPE was 8.0% low and is now 1.3% low. A tension crack saved
  under its older name came in as no crack and now imports, and a crack set by
  an angle is named in a note. See
  [Reinforcement](https://xslope.org/en/latest/usage/geostudio/#reinforcement) and
  [Tension cracks](https://xslope.org/en/latest/usage/geostudio/#tension-cracks).
- GeoStudio (SLOPE/W) import: the note on reinforcement sets said to enter their
  lines by hand, but the import already brings every line a set generates, so
  following the note doubled the reinforcement. The note now says the lines are
  in. A vertical surcharge on sloping ground came in pushing normal to the
  ground; it now pushes straight down, as SLOPE/W applies it.
- GeoStudio (SLOPE/W) import: a model whose pore pressure comes from a SIGMA/W
  analysis stopped the import with an error. It now imports.
- A non-circular search stopped with an error when a trial surface gave no slices,
  for example a trial lying along the ground. The trial is now rejected and the
  search carries on.
- GeoStudio (SLOPE/W) export: several features were left out of the file, or
  written so that SLOPE/W would solve a different model, mostly with no note. A
  model exported and read back gave a different factor of safety: a tension crack
  was dropped (+7.1%), ru was dropped (+81%), piles were dropped (−14%), Hoek-Brown
  was written as Mohr-Coulomb (−30%), and a normal load on a slope was written as
  vertical (−39%). Every reinforcement went out without its force distribution,
  so SLOPE/W would spread the force along the bar instead of applying it at the
  crossing as XSLOPE does. The method was always written as Morgenstern-Price,
  and the number of slices, the search window and the failure surface were not
  written. The export now writes all of these, and φb and the suction cap too. A
  tieback goes out as an anchor, the type SLOPE/W has. A model whose pore
  pressure is a seepage field no longer also writes its reservoir as a
  surcharge, which SLOPE/W would have counted twice. Exported and read back, 37
  cases from 23 shipped models now give the same factor of safety to within 0.1%.
  See [Exporting to GeoStudio](https://xslope.org/en/latest/usage/geostudio/#exporting-to-geostudio).
- Slide2 and RS2 import: every water table and piezometric line came in as Type
  `phreatic`, which lowers the pore pressure by cos² of the line's slope. Neither
  program does that by default: Slide2's Hu = 1 and RS2's plain piezometric line
  both take the full pressure, γw times the vertical depth. A line now comes in
  as `piezo` unless every material on it uses the reduction (Slide2's Hu Auto,
  RS2's Hu-type option), and a note names any material that differs. On
  Slide2's Hand Calculation 2, the ratio of Bishop's wet to dry factor of
  safety was 6.2% higher than Slide2's, on the unsafe side; it is now within
  0.4%. See
  [Slide2 water](https://xslope.org/en/latest/usage/rocscience/#water) and
  [RS2 water](https://xslope.org/en/latest/usage/rocscience/#water-and-loads).
- Slide2 import: several material and model settings were read wrongly or not
  at all, with no note. An ru ratio came in as zero; the unsaturated friction
  angle φb and the unit weight below the water table were not read; a material
  with a Shear/Normal function strength came in as impenetrable, so no slip
  surface could enter it, and now comes in as a power curve fitted to the
  function; a tension crack filled to the water table came in dry; and the
  horizontal seismic coefficient pointed the wrong way in a finite element run.
  See [Slide2](https://xslope.org/en/latest/usage/rocscience/#slide2).
- RS2 import: a model in MPa came in with its soil a thousand times too light
  against its water. Its stresses, moduli and unit weights are now converted to
  kPa and kN/m³. The seismic coefficients were never read; ponded water given
  as a total head, and line loads, were dropped with no note; and a staged model
  came in at its first stage, not the last one, which the strength reduction
  runs on. On RS2's verification model #003, with its seismic coefficient,
  initial stress and tensile setting, XSLOPE's strength reduction factor is
  0.954 against RS2's 0.97 (it was 1.349). See
  [RS2](https://xslope.org/en/latest/usage/rocscience/#rs2).
- The documentation and Studio's SSR exclusions tooltip said that RS2 holds the
  elements outside its SSR Search Area, or inside an SSR Exclusion Area, at full
  strength. RS2 makes them elastic, which is XSLOPE's `ssr elastic` zone; an
  `ssr hold` zone keeps its full strength but can still yield. See
  [SSR search areas and exclusion zones](https://xslope.org/en/latest/fem/solver/#ssr-exclusion-zones).
- A tension crack as deep as the slope is high could make the slicer face the
  slope the wrong way. It read the facing from the ends of the surface after the
  crack had lowered the uphill end to the level of the toe; it now reads it where
  the surface meets the ground. On SLOPE/W's Lanester Embankment example (a 4 m
  crack in a 4 m embankment), XSLOPE now matches SLOPE/W on all 42 of its circles
  (median −0.03%), where 41 of them gave no answer and the 42nd was 149% off. See
  [tension cracks](https://xslope.org/en/latest/lem/overview/).
- Morgenstern-Price could fail to find a solution that exists on a non-circular
  surface. It starts from Bishop's factor of safety, which a non-circular
  surface does not have; when that first attempt finds no solution it now tries
  again from Janbu's. On SLOPE/W's ACADS External Load example it gives 0.689
  against SLOPE/W's 0.689, where it reported no solution. Surfaces that solved
  before keep their answers. See
  [Morgenstern–Price](https://xslope.org/en/latest/lem/mprice/).
- A model drawn as polygons whose base rises across the section could take the
  base for the ground surface, so no circle could be cut. The ground was the
  stretch of the outline with the higher average corner elevation, which a
  rising base with many corners can win over a ground line with few; it is now
  the top of the outline, from the top-right corner round to the top-left. Of
  1,294 ground surfaces built from the GeoStudio, Slide2 and RS2 example files
  and XSLOPE's own workbooks, only the 8 RS2 models of Ng and Shi's cut slope
  change. See [the polygon sheet](https://xslope.org/en/latest/usage/input_template/#worksheet-polygon).
- Automatic water loads could drop the water on a seepage boundary that starts
  where another ends. On a river drawn as one boundary along the floodplain and
  another up the slope, the slope got no water, and preflight reported the
  floodplain's water as stopping at the toe (`water.pool_cut_short`). The water
  now runs on from one boundary to the next, and two at the same level form one
  pool. No shipped workbook's water load changes. See
  [Where the water load comes from](https://xslope.org/en/latest/usage/preflight/#where-the-water-load-comes-from).
- GeoStudio (SLOPE/W) import: a stability analysis fed by a solved SEEP/W analysis
  takes the water standing on the slope from SEEP/W's head boundaries, which now come
  across with its seepage model, on Water loads = auto. The water used to be read from
  SEEP/W's pore pressures a short way below the ground and written as loads, which
  took the pressure under a seepage face or in a ditch for water standing there. On
  SLOPE/W's levee example that made the factor of safety 5.9% high; it is now within
  0.11% of SLOPE/W. See
  [Pore pressure from a SEEP/W analysis](https://xslope.org/en/latest/usage/geostudio/#pore-pressure-from-a-seepw-analysis).

### Changed

- GeoStudio (SLOPE/W) import: a material on SLOPE/W's Hoek-Brown model imports
  as XSLOPE's Hoek-Brown option with its σci, mi, GSI and D. It used to import with
  no strength. SLOPE/W's Pit Slope Design example now matches SLOPE/W to within
  0.3% on every slip surface. See
  [GeoStudio files](https://xslope.org/en/latest/usage/geostudio/).
- GeoStudio (SLOPE/W) import: the analysis's method and number of slices come
  across, and Studio's Run LEM dialog opens on them. A High Strength material
  imports as `elastic`, which no slip surface enters. Whatever the import leaves
  out is named in a note with its likely effect on the factor of safety, among
  them strength from the water-content function, pore-air pressure and SLOPE/W's
  finite element stress methods. See
  [Method and number of slices](https://xslope.org/en/latest/usage/geostudio/#method-and-number-of-slices).
- GeoStudio (SLOPE/W) import: a critical surface that is not a circle (a block,
  fully specified or optimized surface) comes in as a non-circular surface built
  from SLOPE/W's saved slices. Such an analysis used to arrive with no surface, or
  with a less critical circle. Over the 64 analyses this applies to, the sliding
  mass weighs the same as SLOPE/W's on 62, and of the 53 XSLOPE solves, 43 are
  within 0.5% of SLOPE/W. SLOPE/W's search definition fills the search window
  (entry and exit ranges, center box, tangent depth), and XSLOPE's own search run
  with it stays inside every limit. A shear-normal strength curve imports as a
  power curve fitted to its points (SLOPE/W's example, +10.2% → −0.1%), and a
  spatial pore-pressure function as a pore-pressure field (SLOPE/W's example,
  +40% → −0.2%). See
  [The failure surface](https://xslope.org/en/latest/usage/geostudio/#the-failure-surface).
- Slide2 import: supports, loads and rapid drawdown come across. Tiebacks,
  geosynthetics and end-anchored supports go on the reinforce sheet, RSPile piles on
  the piles sheet (their resistance is in a separate RSPile file, so H is left for
  you to enter), and distributed loads on the dloads sheet. A Duncan, Wright and
  Wong rapid drawdown imports as XSLOPE's own, with the drawdown line as piezometric
  line 2 and the undrained envelope as d and ψ: on Rocscience's Tutorial 17, Bishop's
  search gives 1.042 against Slide2's 1.047. Hoek-Brown imports as `hb` and SHANSEP
  as `ratio` (at an overconsolidation ratio of 1, named in a note). Slide2's methods
  set the LEM method, its slope limits and slip-center grid set the search window, a
  weak layer becomes a thin zone, normal random variables fill the σ columns, and
  Studio keeps Slide2's material colors. See
  [Slide2](https://xslope.org/en/latest/usage/rocscience/#slide2).
- RS2 import: the strength-reduction search and exclusion areas, joints, liners,
  bolts, Hoek-Brown and power-curve strengths, and water given as a pore-pressure
  grid come across. An exclusion area, and the model outside a search area, stay
  elastic, as RS2's own solver files show it does: on RS2's Talbingo dam model
  XSLOPE's strength reduction factor is 1.869 against RS2's 1.9 (1.644 without
  the areas). Joint models come in with RS2's own zones and match our hand-built
  verification models in geometry, properties and zones, apart from a joint
  cohesion our verification pages set to zero by ruling. A Drucker-Prager material comes in as its plane-strain
  Mohr-Coulomb equivalent, with a note. See
  [RS2](https://xslope.org/en/latest/usage/rocscience/#rs2).
- Slide2 and RS2 import: more of the model comes across. Slide2 brings its
  material names and number of slices. RS2 brings a gravity field stress as K0
  and whether its strength reduction also reduces the tensile strength (Tension
  SRF). Whatever the import leaves out is named in a note with its likely
  effect on the factor of safety, among them Slide2's rapid drawdown, B-bar,
  weak layers and Sarma's method. Notes that said XSLOPE lacks a feature it has,
  such as Hoek-Brown, joints and supports, now say where to enter it. See
  [Rocscience Import](https://xslope.org/en/latest/usage/rocscience/).
- Strength reduction on a model with rock joints runs faster. Each iteration
  now skips two kinds of work that never changed the result: recalculating
  rock that is set to stay elastic, and visiting the zero-stiffness line
  elements that carry each joint. Every result is the same to the last digit.
  The slowest jointed verification models take a little under 60% of their
  former time (RJ-3 and RJ-5) and about three-quarters (RJ-20). See
  [Running a Jointed Model](https://xslope.org/en/latest/fem/joints/#running-a-jointed-model).
- RS2 import: a model whose pore pressure comes from RS2's finite element
  groundwater analysis, steady or transient, now arrives as XSLOPE's own
  seepage model: RS2's fixed heads, seepage faces, conductivities, storage,
  and time functions, with the materials on `u = seep`. It used to import
  with zero pore pressure and a warning. On RS2's steady verification
  models with a seepage face, the factor of safety comes within 0.1–1.6%
  of Slide2's published answers.
  RS2's built-in Simple unsaturated curve, which the file stores no
  parameters for, is approximated: for the General and Silt soil types, by
  a van Genuchten curve fitted to Rocscience's own published seepage
  results. On Rocscience's dam drained after a drawdown (#102), the factor
  of safety stays within 1.2% of Slide2's through 1,500 hours, with and
  without suction strength. The verification pages' own model of that dam,
  [VP102](https://xslope.org/en/latest/verification/rocscience/#vp102), now
  uses the same curve, and its drawdown series is within 1.1% of Slide2's,
  where it was up to 2.7% low. See
  [RS2](https://xslope.org/en/latest/usage/rocscience/#water-and-loads).
- Slide2 import: a model whose pore pressure comes from Slide2's finite
  element groundwater analysis, steady or transient, now arrives as
  XSLOPE's own seepage model, as an RS2 model does. It used to import with
  zero pore pressure, or, if transient, with one stage's water table. See
  [Slide2](https://xslope.org/en/latest/usage/rocscience/#finite-element-groundwater).
- Seepage: a specified head may be a single point, such as a toe drain, a
  pipe drain, or a well point. The mesher puts a node there and the analysis
  holds that node alone; the model checks used to refuse a head with fewer
  than two points. Studio draws the point as a dot, a double-click on it
  selects it, and adding one marks the mesh for rebuilding. See
  [Specified head](https://xslope.org/en/latest/seep/overview/#specified-head-dirichlet).
- The input template is version 29. The seep bc sheet holds ten boundary tables,
  Seep BC #1 to Seep BC #10, each one boundary: a type cell (a dropdown reading
  head, flux, reservoir, or exit face; seep bc (2) has no reservoir), the value to
  its right, and the points below. A set may have several exit faces, such as the
  downstream slope and a drain's outlet, and an exit face may be a single point,
  such as a lysimeter's outlet, held at zero pressure while water flows out
  there. The sheet used to hold one exit face, in columns B and C, and five head
  or flux tables. Workbooks made on earlier versions still load, and the
  workbooks the seepage tutorials use are saved on version 29. See
  [Worksheet: seep bc](https://xslope.org/en/latest/usage/input_template/#worksheet-seep-bc).
- Studio: the Seep BC editor holds one list of boundaries, with **Add boundary**
  and **Remove boundary**, and each boundary has a **Type** (head, flux,
  reservoir, or exit face), as on the seep bc sheet; a set holds up to ten. It
  used to have buttons for heads and fluxes and one Exit face entry on every set,
  empty where there was none. See
  [Editing Inputs](https://xslope.org/en/latest/studio/editing/#the-inputs-tree-and-the-editors).
- GeoStudio import: SEEP/W lines that hold the same condition and meet end to end
  come across as one boundary. SEEP/W often states one condition line by line:
  its drainage-basin example puts its recharge on 41 lines, which now fit one
  table. See
  [SEEP/W's seepage model](https://xslope.org/en/latest/usage/geostudio/#seepw-model).
- Seepage: a model with no exit face is now solved as saturated–unsaturated
  flow, as RS2, Slide2 and SEEP/W solve it. The water table finds its own
  level, and above it each material's conductivity falls off by its
  unsaturated law. Such a model used to be solved as confined flow, saturated
  everywhere. A material whose unsaturated settings are left blank is held
  saturated, so a model whose materials are all blank, such as a sheet pile in
  saturated ground, solves as before. RS2's verification models with no
  seepage face, imported as they stand, now come within 1.2% and 3.8% of
  RS2's flows. SEEP/W's rapid drawdown example now starts from heads within
  0.02 m of SEEP/W's, where they were up to 0.20 m low, and its factor of
  safety before drawdown is 1.669 (it was 1.688; SLOPE/W gives 1.672). See
  [Confined and unconfined problems](https://xslope.org/en/latest/seep/overview/#confined-and-unconfined-problems).
- Seepage: a transient run now needs specific yield (Sy) on each material
  with an unsaturated law, as well as on every material of a model with an
  exit face. The water table can now move through such a material on a model
  with no exit face too, and a blank Sy would let it drop the instant the pool
  does, which gives the least safe pore pressures. A material held saturated,
  with its unsaturated settings blank, may still leave Sy blank. See
  [Specific yield](https://xslope.org/en/latest/seep/transient/#specific-yield-s_y).
- Seepage: the model checks no longer refuse heads that all hold one level
  when an exit face reaches down to that level. That is a still water table,
  such as a slope fully drained to its pool, and the seepage solves to a flat
  water table at that level. RS2's two verification models of a slope fully
  drained after drawdown now import and solve. See
  [What is checked](https://xslope.org/en/latest/usage/preflight/#what-is-checked).

## 1.1.1 — 2026-11-29

### New

- Flow trace: an animation of steady seepage, with particles that stream along
  the solved velocity field, so the paths through a filter or under a cutoff
  stand out at a glance. In Studio, tick Flow trace on the seepage view's
  Display panel; it starts at once, and Save animation writes it to an animated
  GIF (or MP4 when ffmpeg is installed). In Python, `animate_flow_trace` does
  the same. See
  [Flow trace in Studio](https://xslope.org/en/latest/studio/analysis/#flow-trace)
  and [Flow trace in Python](https://xslope.org/en/latest/seep/overview/#results).
- A transient seepage run can be saved as an animated GIF: Save animation on
  Studio's transient play bar, or `save_transient_animation` in Python.
- Seepage plots can turn their contour lines off: a Contour lines box on
  Studio's seepage Display panel, or `contour_lines=False` in
  `plot_seep_solution`, to show filled contours, flow lines, or the flow trace
  on their own.
- Studio's Reliability · MC tab has a Convergence sub-tab, between Plot and
  Table. It draws the running probability of failure against the number of
  realizations, with its 95% confidence band and the run's stopping target when
  it had one.
- The Taylor series reports the normal reliability index, β_N, and its
  probability of failure beside the lognormal ones, in limit equilibrium and the
  finite element method, as Monte Carlo and the response surface already did.
  The Log, Studio's summary, and the Python result show both.

### Fixed

- Distributed loads where two load strips meet at a vertical step in the ground
  were counted twice on the slice beside the step (GitHub #11). Two 20 kPa
  strips meeting at a 3 m step put 382.6 kN/m on the slope instead of 296.1, and
  Bishop gave 3.182 instead of 3.206. Such a slice now takes its load along the
  ground.
- A new profile line or polygon in Studio starts with no rows. It used to start
  with a (0, 0) row, so adding one row per point left a stray last point at
  (0, 0): on Tutorial LEM-3 that gave F = 1.007 instead of 1.245, with no
  warning. A profile line that turns back on itself is now refused, naming the
  line and the point.
- A circle that meets the ground only at a vertex, such as the toe, exits there.
  It used to be refused ("Expected at least 2 intersection points") unless
  round-off put the vertex exactly on the circle, so a critical circle saved to
  a file and reloaded could fail to solve.
- Studio keeps a blank bottom elevation blank; it was saved as 0.
- Studio's seepage results and mesh survive edits that cannot change them, such
  as a strength-only Materials edit. When a seepage solution is dropped, the
  pore pressures it wrote are cleared too, and saving deletes the stale
  _seep.csv file.
- A finite element run on a material with u = seep and no seepage solution is
  refused, as limit equilibrium runs already were. It used to run with zero
  pore pressure in those elements.
- 1D Details reads a pile's moment at failure from the element end that carries
  the hinge. On Tutorial FEM-4 with the tips fixed it read 268,367% of capacity;
  it now reads 100%.
- The finite element results count an element as yielded when it is at its
  strength, not only over it. The plastic flag, the yielded counts, and the
  outlines on the stress and yield-function plots missed most yielded
  elements: none at all on a two-layer clay slope at F = 1.0, where 13% are at
  their strength. The factor of safety is unchanged.
- The mesher no longer fails with a traceback when a typed point lies a hair off
  a joint line, and every joint problem it finds is reported as a plain
  message. A joint line that ends just short of the outer boundary is extended
  onto it, and the Log says so.
- Opening a file starts the Run LEM, Build Mesh, and Run FEM dialogs on the run
  options the file declares. They used to keep the last run's choices, so a new
  file's mesh size or method could be ignored.
- Build Mesh starts with Refine thin zones ticked only when the model is set up
  for the finite element method. On a seepage-only model it multiplied the
  elements (7,492 instead of 2,140 on an earth dam) without changing the answers.
- Studio's Log wraps long lines at the pane's width, so a run's summary reads
  without scrolling sideways.
- The fs-vs-time plot's legend no longer covers the full-pool label.
- The seepage boundary list shows each value as typed, and the Materials table
  heads Poisson's ratio ν, not n.
- A polygon model's base is labeled Bottom boundary in plots, not Max Depth.
- The material swatches in the seepage results legend take the zones' own fill
  opacity (never below 0.6), so the key matches the zones it names.

### Changed

- A reinforcement bar drawn past the ground surface develops bond, and carries
  its face plate or end capacity, only from where it enters the ground, in both
  limit equilibrium and the finite element method. Before, the part in the air
  counted as bonded: a nail drawn 1 m past the face had a third more capacity
  at a slip surface near the face, and the finite element method refused the
  bar. None of the shipped examples has such a bar. See
  [Reinforcement](https://xslope.org/en/latest/reinforcement/overview/).
- GeoStudio (SLOPE/W) import:
  - A strength given as a curve of shear against normal stress imports as
    Hoek-Brown when its points lie on a Hoek-Brown envelope; other curves
    import as before, with a note.
  - A surcharge does not press on a vertical face, as in SLOPE/W.
  - An anchor's or nail's shear force imports as a force along the slip
    surface, and a pullout given per unit area with a bond diameter is
    multiplied by the bar's perimeter.
  - Export to GeoStudio keeps F of S Dependent, an anchor's bond length, and
    its shear force.
  - An anchor's pullout develops over its bond length only, not along the whole
    bar.
  - A search with a moment axis gives its critical circle's true center; it used
    to rebuild the circle about the axis point, a different surface.
  - "F of S Dependent" reinforcement imports as passive, and a reinforcement
    with no type imports as an anchor.
  - Spatial Mohr-Coulomb: a cohesion that varies linearly with elevation, with
    φ = 0, imports as cp; any other strength function imports as its lowest
    value, with a note.
  - A piezometric line that stops short of the model is imported as drawn, and
    the import note says where each end stops. Where materials use different
    piezometric surfaces, the note names them and the surface they were imported
    with.
  - The import notes name shear forces and reinforcement types that are not
    imported.
- Slide2 import: a material's tensile strength, when ticked, imports as its
  tensile cutoff for the finite element method.
- The documentation prints every number at the precision its test locks: 160
  printed values in 92 examples were brought up to date.
- The reliability pages are rewritten and illustrated with XSLOPE's own
  examples.

## 1.1.0 — 2026-11-24

### New

- Seismic analysis, following Duncan, Wright, and Brandon (2014), Chapter 10. A
  new Seismic Analysis section of the documentation explains each part, and
  Tutorials LEM-14 and LEM-15 walk through them. The Analysis Report and the AI
  assistant cover all of them.
  - A vertical seismic coefficient, k_v, beside the horizontal one, k_h. It is
    signed, positive downward, and makes each slice weigh W(1 + k_v) in every
    limit equilibrium method; the finite element method applies it to the weight
    of the soil. Enter it in Studio's Global parameters, or in cell D14 of the
    template's main sheet.
  - A two-stage pseudostatic analysis, for a slope that has consolidated under
    its own weight (Run LEM, Two-stage seismic). Stage 1 finds the stresses on
    each slice base before the earthquake. Stage 2 takes each slice's undrained
    strength from those stresses, by the K<sub>c</sub> = 1 envelope or by
    interpolating between it and the drained envelope as in rapid drawdown, with
    an optional strength factor, and solves with the seismic force. XSLOPE
    reproduces the factors of safety Duncan, Wright, and Brandon publish for four
    soils, dry and submerged, within 1.3%.
  - The yield coefficient, k_y: the seismic coefficient at which the factor of
    safety is 1 (Run LEM, Find the yield coefficient k_y). XSLOPE finds it on one
    slip surface, or by search, which reports k_y on the static critical surface
    and the lowest k_y of any surface. In Python,
    `xslope.seismic.fem_yield_coefficient` finds it with the finite element
    method.
  - Newmark's sliding-block displacement (Run, Newmark…): the permanent
    displacement of the sliding mass under an acceleration record, a text file of
    time and acceleration or a PEER .AT2 file, used as recorded, scaled by a
    factor, or scaled to a target peak acceleration. It matches Newmark's (1965)
    closed-form result for a rectangular pulse.
- A strength ratio material (option `ratio`): the undrained strength is the ratio
  r = S<sub>u</sub>/σ′<sub>v</sub>, entered in the c/p column, times the vertical
  effective stress, with c as a minimum. Limit equilibrium applies it at each slice
  base and the finite element method at each integration point. Part C of Tutorial
  LEM-7 uses it for two clays.
- Studio's Piezometric lines editor now sets each line's Type, piezo or
  phreatic, in a box above the line's table. Until now the Type could be set
  only in the workbook's piezo sheet.
- GeoStudio import and export carry SLOPE/W's staged rapid drawdown. The
  import takes SLOPE/W's water surfaces before and after drawdown as
  Piezometric Lines 1 and 2, and converts each soil's R envelope (c_R, φ_R) to
  XSLOPE's d and ψ; the export writes them back. On SLOPE/W's own critical
  circles, its four rapid drawdown examples read within 0.3%, 1.8%, 0.8%, and
  0.0% of SLOPE/W, and are on the GeoStudio verification page.

### Fixed

- The finite element method takes each material's pore pressure from that
  material's own u, as limit equilibrium does. It used to apply one source to
  the whole model: a single piezo row gave every material the line's pressure,
  including materials set to none, and one ru row applied every row's r_u.
  Materials may now use different sources in one model. The Analysis Report
  names each material's source.
- Suction strength (φ_b, s_cap) is no longer added to cp or ratio materials, in
  either engine, as the documentation says. These are undrained strengths, which
  already include it.
- Studio's seepage analysis lets water flow across joints. Studio's mesh is
  split along each joint for the finite element method, and seepage on that
  mesh treated the joint as a sealed wall: one joint cut an earth dam's flow
  from 42.23 to 36.73. A Python script, which builds no split, gave a different
  answer from Studio.
- A mesh Size on an ssr reduce, ssr hold, ssr elastic, or joints polygon refines
  the mesh inside it, as it does on material and refine polygons. It was
  ignored.
- A joint's tensile cutoff is reduced with the strength reduction factor when
  Tension SRF is on, as a material's is; it was never reduced. Studio's Tension
  SRF box is live when only a joint has a cutoff.
- Reliability analysis runs rapid drawdown with every engine, and varies d and ψ
  by s(d) and s(ψ). These were never read, so the uncertainty in the drawdown
  strength was left out: on Slide2's verification problem 96, the Taylor series'
  β falls from 5.37 to 3.79. A Taylor series run on a fixed surface used to
  solve the slope before drawdown, and Monte Carlo and the response surface
  refused a rapid drawdown. A Monte Carlo sample that is unstable before the
  water is lowered counts as a failure, and the run says how many there were.
  Studio's Reliability dialog checks the engine and the drawdown you chose.
- The finite element method refuses a blank strength option, as limit
  equilibrium does. It used to run it as Mohr-Coulomb.
- A limit equilibrium run that isn't a rapid drawdown no longer reads
  Piezometric Line 2. A short line 2 could stop the run.
- A seepage boundary block with a blank value no longer drops every block after
  it. The block is kept, and the model checks report the missing value. Studio
  keeps a blank boundary value blank instead of saving it as 0.
- An unsaturated-model word other than lf, vg, or gard is refused; it used to
  run as lf. A non-circular point's Movement other than Free, Horiz, or Fixed is
  refused; any other word used to fix an interior point. Both, and the circles
  sheet's Option, are matched whatever their case, and a circle with a blank
  Option opens and is reported when a run reads circles.
- The model checks no longer stop runs that don't read the field they check,
  such as reinforcement checks on a seepage run, and they check what joints
  read: Joint and Jred words, kn and ks above zero, and the joints sheet's c, φ,
  and t_cut. d and ψ are checked only on mc rows, the only rows that read them.
- Studio's editors gray only what nothing reads: a Gardner material keeps h0,
  which transient seepage reads; a blank u or unsat grays what it leaves
  unread; Adhesion and Delta stay live on a jointed reinforcement line, whose
  interface reads them, and are no longer cleared; Lp1 and Lp2 gray when
  Adhesion and Delta are both filled; the circles table grays by Option. New
  reinforcement lines start with Lp blank instead of 0, which passed every
  check as fully anchored. Studio rebuilds the mesh when a line's Joint or
  Tend changes, and shows a blank or unrecognized Movement as it is instead of
  saving it as Free.
- A material property left blank in Studio's Materials editor now reads as the
  value a blank workbook cell loads as: 0 for c, φ, γ, d, ψ, E, ν, r_u, and k1,
  and 0.5 for l. A cp or ratio material with a blank c failed with "Solve
  failed", and an mc material with a blank c left every trial surface unsolved.
  The model checks still refuse a zero γ, E, ν, or k1 by name.
- Importing a solved GeoStudio file brings in SLOPE/W's critical circle when
  SLOPE/W searched with a grid and radius, and when an older GeoStudio (version
  11.4) saved the file. The import took circles only from entry-and-exit searches
  and couldn't read the trial surfaces older versions save, so 31 analyses in 10
  of SLOPE/W's 43 verification files arrived with no failure surface.
- A GeoStudio file finds its solved results when an analysis name holds a slash
  or a colon, or ends in a period. GeoStudio saves "SLOPE/W Analysis" in a folder
  named "SLOPE&3W Analysis", so six of SLOPE/W's verification files imported no
  failure surface at all.
- A GeoStudio import applies the phreatic correction to a piezometric line only
  when the SLOPE/W analysis turns it on. Every line used to import with the
  correction, which put Zhu and Lee's wet slope 3.7% and 3.0% above SLOPE/W on
  SLOPE/W's own circles; the two are now within 0.6% and 0.3%.
- A GeoStudio analysis that takes its pore pressure from Ru imports it as
  XSLOPE's r_u, material by material. It used to import dry: on Loukidis's wet
  slope XSLOPE read 77% above SLOPE/W on SLOPE/W's own circle, and now reads
  within 0.06%.
- An optimized SLOPE/W search imports its most critical searched circle, and the
  import's notes give the lower factor of safety of SLOPE/W's optimized surface.
  It used to import a circle fitted to the optimized surface, which read 24.6%
  above SLOPE/W on Greco's layered slope; the searched circle reads 0.1% below.
- A GeoStudio analysis that takes its slip surface from another analysis imports
  a circle only when that analysis searched circles. One used to import a circle
  fitted to an automatic search's surface, 14.9% above SLOPE/W.
- A GeoStudio import brings in a SLOPE/W SHANSEP material with a constant ratio
  as XSLOPE's strength ratio material, and an S=f(depth) material as `cp`, measured
  from the top of its layer. Both used to import as Mohr-Coulomb with whatever
  cohesion and friction angle the file held. On SLOPE/W's own circles, its SHANSEP
  example read 34% above SLOPE/W and now reads within 0.1%; Borges and Cardoso's
  embankment read 53% below and now reads within 0.2%. A SHANSEP ratio that grows
  with overconsolidation imports at its lowest value, and a strength read from a
  curve imports with none; the import's notes say so.
- Exporting to GeoStudio writes a `ratio` material as SLOPE/W's SHANSEP and a `cp`
  material as S=f(depth). Both used to be written as Mohr-Coulomb.
- Exporting to GeoStudio writes a material's saturated unit weight, and a
  phreatic piezometric line as phreatic. Every material used to go out with one
  weight, and a phreatic line came back as an ordinary piezometric line.
- A GeoStudio import reads SLOPE/W's separate unit weight above the water table
  when the analysis uses it, as γ above the water table and γ_sat below. On
  SLOPE/W's Unit Weight Definition example, the sliding mass now weighs within
  0.07% of SLOPE/W's own slices; it was 18% to 25% off.
- Tie-back anchors in a GeoStudio 2025 file import with their capacity. An
  earlier 2025 build writes it under another name, and those anchors imported
  with none.
- A GeoStudio file with Eurocode partial factors says, on import, which factors
  it holds and that XSLOPE doesn't apply them.
- A Slide2 Undrained material imports with its own strength, constant or rising
  with depth below the top of its layer (`cp`). The import read it as Mohr-Coulomb
  with a tension cutoff and dropped the rise with depth without saying so.
- An RS2 material whose cohesion changes with depth below a datum imports as
  `cp`. The import kept only the cohesion at the datum: Slide2's verification
  problems 83 and 84, imported from RS2's files, read 16% to 34% below Slide2 and
  now read within 0.7%.
- A B-bar analysis imports from GeoStudio with its piezometric line, and the
  notes say the excess pore pressure from B-bar is not included; it used to
  import dry.
- A non-circular search now runs when the surface's points were entered from
  right to left. Every move was refused, and the search returned the starting
  surface as its answer: 1.313 on one model where the search, run from the same
  points entered left to right, finds 1.221.
- The non-circular search no longer settles on a notched surface that gives a
  false, far-too-low factor of safety. With the surface's points free to move,
  the search could bend the surface back down into the sliding mass until
  Spencer's method returned a solution satisfying its equations but describing
  no possible state of the mass. On five of twenty
  models searched from their critical circles, it reported 0.28 to 0.77 where
  the circles gave 0.99 to 1.50. The search now refuses any trial surface that
  bends back more than 10° at a point (`max_kink_back`), and those five models
  land on their circles. A point entered with a larger bend keeps that bend as
  its limit. Non-circular searches that already gave sound answers, including
  every one in the verification pages and tutorials, are unchanged.
- Steady unconfined seepage converges on fine meshes, and in far fewer
  iterations. Each element's relative conductivity, kr, is now its exact area
  average over the element, in closed form for the linear-front model and on a
  dense grid for van Genuchten and Gardner. Velocities, flow nets, and transient
  steps use the same value. kr used to be sampled at a few points per element,
  three on six-node triangles, so an element straddling a steep wetting front
  could flip between wet and dry from one iteration to the next. Once the exit
  face has stopped changing, the solver now finishes with Newton steps, which
  solve for the heads and the conductivities together; each step counts as one
  iteration toward Max iterations. XSLOPE's sample earth dams and Johnson
  Reservoir rapid drawdown model converge at 100 to 250 mesh divisions on every
  element type, in 23 to 70 iterations; on six-node triangles many of them did
  not converge at all. The SEEP-2 tutorial's steep example, with kr falling to
  10⁻⁴ over 10 ft of suction, converges in 75 iterations, where it took 900.
  Confined models are unchanged. Unconfined flow rates move by 0.3% or less,
  limit equilibrium factors of safety by 0.004 or less, and strength reduction
  factors by up to 0.017.
- Flow nets now carry the flow that leaves an earth dam at its toe. Where the
  phreatic surface reaches the toe with no seepage face, most of the flow
  crosses the dry slope just above the toe. Since 1.0.6 the stream function
  dropped that flow, so every flow line left through the ground beyond the toe,
  and some inside the dam ran the wrong way. The flow lines' average mismatch
  with the computed seepage velocity falls from 35% to 5% on the sample earth
  dam (`xslope_earth_dam_down_seep.xlsx`) and from 18% to 5% on Johnson
  Reservoir. Heads, pore pressures, flow rates, and factors of safety are
  unchanged.
- A seepage model in which nothing flows, such as a levee whose river stands at
  the level of the land-side water, now draws its head as one color, with no
  head contours and no flow lines. The plot used to contour the solver's
  round-off, a spread of about 10⁻¹³ m, and draw flow lines from it.
- When a seepage solve runs out of sweeps before it converges, Studio now says
  so in the status bar and in the plot's title. It used to report "Seepage
  done" and draw the last iterate, with the warning only in the log.
- A rapid drawdown analysis no longer refuses a slip surface that crosses no
  material with d and ψ. Such a surface is analyzed with drained strengths
  (c′, φ′) under the water before and after drawdown, stage 3 is not required,
  and its factor of safety is stage 2's. The search used to discard these
  circles, so on a dam with a weak free-draining shell it could miss the
  critical surface. When the critical or analyzed circle is one of them, the
  Log, the Analysis Report, and Studio's LEM Solution tab say so, and the status
  bar notes it when the run finishes.
- The Monte Carlo convergence plot keeps its 95% confidence band between 0% and
  100%. Over the first few realizations the band ran below zero, to about −15%
  on the documentation's example.
- The finite element non-circular sample and Video 14's completed model give the
  dense sand below the clay layer the water table's pore pressure, as the limit
  equilibrium sample does. Their factors of safety, 1.609 and 1.621, are
  unchanged.
- Studio's Log prints each line whole. A line the program wrote in several
  pieces appeared on three lines, the label on one, a blank line, and the value
  on the next; seepage runs printed many lines this way.
- The Number of slices in Studio's Reliability dialog reaches a Taylor series
  run and the Variance Pareto. Both always used 40 slices, or 30 in a
  non-circular search, whatever the dialog said.
- Clicking OK in one of Studio's input editors without changing anything keeps
  your results and doesn't mark the file as changed. It used to clear every
  result. A transient seepage solution cleared this way, for example by opening
  Materials just to read it, had its saved files deleted at the next Save.

### Changed

- The input template is version 28. It adds k_v to the main sheet (D14) and the
  ratio option to the mat sheet. Its gray cells follow what the analysis reads:
  ru, φ_b, and s_cap gray when u is blank; a, n, and l when unsat is blank; l
  and kr0 for a Gardner material, which reads h0; s(γ) for hb, pow, and
  elastic; and Lp1 and Lp2 when Adhesion and Delta are both filled. Workbooks
  made on earlier versions still load.
- The horizontal seismic coefficient is called k_h everywhere: in Studio, the
  model checks, the documentation, and the Analysis Report, which writes the
  seismic force as k_hW and the slice weight as W(1 + k_v).
- The Analysis Report's Rapid Drawdown section now gives one row per stage: the
  water the stage reads (Piezometric Line 1 or 2, a seepage boundary set's
  solution, or the transient solution at the stage time), the strengths it
  uses, and its factor of safety, followed by the governing factor of safety and
  the stage it comes from. When stage 3 is not needed its row reads "not
  required"; the report used to print stage 2's factor of safety as stage 3's,
  as though stage 3 had run and agreed. The stage 3 row counts the
  low-permeability slices that took the drained strength, and a sentence counts
  any slices where the negative-stress rule set the stage 2 strength. The
  `main_lem.py` summary also prints "not required" for stage 3. Factors of
  safety are unchanged.
- The Rapid Drawdown Analysis documentation page is rewritten and illustrated.
  It now explains why a drawn-down slope fails and why the method uses
  undrained strengths, which strength applies in each condition, and the three
  stages one step at a time: how consolidated undrained tests give the two
  envelopes, why the stress ratio matters, and how the strength for any stress
  ratio is interpolated between them. Two slices of Walter Bouldin Dam are
  worked through, the dam's whole critical circle is shown slice by slice, and
  the inputs table covers all three water sources and automatic water loads.
  A new section explains the R envelope, the total stress envelope that labs
  often report instead of the Kc = 1 envelope, and gives the equations that
  convert it to d and ψ for each of the two ways it is drawn, with a
  figure of both.

## 1.0.9 — 2026-11-11

### Fixed

- In the Analysis Report, the Ordinary Method of Slices and Bishop's Simplified
  Method print the named sums of their equation on a circular surface again, with
  the value of each sum and the factor of safety they give. Since 1.0.8 cut
  circles into slices of equal angle, the report printed every circle in the
  general moment-arm form it keeps for composite surfaces: each slice base is now
  a chord of the circle, its forces act slightly inside the radius, and the report
  no longer recognized the surface as a circle.
- On a slope that faces right, the Analysis Report now prints Bishop's named sums
  for a model with active axial reinforcement, such as a soil nail wall. The
  report took the vertical part of each reinforcement force with the wrong sign,
  so its sums did not return the factor of safety, and it printed the general
  moment-arm form instead. The factor of safety itself was not affected.
- A search with Spencer's method no longer runs for half an hour on a steep slip
  surface. The solver started every trial surface with the side forces inclined
  at 8°. On the steep face of a large dump, where the answer stood at 35° to 55°,
  it missed from there and fell back to a sweep of every inclination, about
  5 seconds per circle, and one search ran well past 30 minutes. It now starts at
  the surface's average base inclination, and that search takes 7 seconds. Every
  factor of safety in the test suite still matches its reference value.
- Spencer's method now solves a very small slip surface, such as a thin sliver
  on a sand face, to its true factor of safety. It stopped iterating once its
  force and moment residuals fell below a fixed amount in the model's units,
  which on a sliver weighing a few thousandths of a pound per foot is about 1%
  of its weight. One search on a 2.25:1 sand face reported 1.268 where the
  infinite-slope answer, which Bishop's method also returns, is 1.299. The
  stopping rule now tightens with the mass of a very small surface, and slopes
  of ordinary size solve exactly as before.
- A pile row with both `H` and `D` blank now stops a limit equilibrium run, and
  the model check says to enter `H`, or `D` and `S` for Ito and Matsui. The row
  used to be taken as a pile with no force, and the factor of safety came out as
  the slope's without it, with no message. Finite element runs are not affected.
- Models saved from XSLOPE Studio now open in Excel without a repair prompt.
  Since 0.2.1, Excel reported a problem with every model Studio saved and offered
  to repair it, because XSLOPE stored the main sheet's run options (LEM method,
  number of slices, and the others in column D) out of order inside the file.
  XSLOPE read these files correctly, and no result was affected. To fix a file
  saved before this release, open it in Studio and save it again.

### Changed

- The Nail preset in the reinforcement table's Type column now sets Appl to
  Active, as the other presets do, following FHWA's soil nail manual (GEC 7). A
  model saved by XSLOPE with Type Nail and Appl left to the preset now runs its
  nails as active forces, which gives a different factor of safety; set Appl to
  Passive to keep the old result. A file last saved in Excel keeps Passive,
  because it carries its own copy of the preset table.
- Studio's editors color their column headers as the input template does: green
  for a column only the limit equilibrium analysis reads, red for one both the
  limit equilibrium and finite element analyses read, and blue for finite
  element only. Red used to mark the limit equilibrium columns, and the shared
  columns were not colored. Each editor with such columns shows a key to the
  colors beside its toggles.

## 1.0.8 — 2026-11-06

### New

- On a Mac, an update now installs in one step, as it does on Windows: after
  **Download & Install**, **Install and Restart** closes Studio, puts the new
  version in place of the old one in its folder, and starts it. Until now Studio
  opened the disk image and asked you to drag the new copy to Applications, quit
  and restart, and warned about a right-click launch that the signed and
  notarized app does not need. Updating to this version from 1.0.7 still takes
  the old steps, one last time; the right-click it mentions can be skipped.
- The force each reinforcement line applies in a limit equilibrium solution is now
  listed in a table under the plot on Studio's LEM · Solution tab, and the Analysis
  Report prints the same table under each method. Each point where the surface
  crosses a line is one row, with the slice it falls on, the tension the line can
  develop there, the force applied to the sliding mass (that tension divided by the
  factor of safety for a Passive line), and whether `Tmax` or pullout from one end
  limits it. Lines the surface misses are named above the table. Until now the plot
  drew these forces without numbers, and the slice table summed them per slice
  without saying which line each came from.

### Fixed

- The Mac app now states the macOS version it really needs: macOS 14 (Sonoma)
  or later. The install page said macOS 11, but the numerical and window
  libraries inside the app are built for macOS 14, and the app has been checked
  only on 14 and later. An older Mac now shows macOS's own message that a newer
  system is required.
- Quitting Studio, or closing its window, while the assistant is waiting for a
  reply no longer crashes it. The assistant's request was the one background job
  Studio did not stop on the way out, and the operating system reported the exit as
  a crash. The assistant's Stop button also ends a turn at once now, instead of
  after the reply arrives.
- A distributed load that starts at the top of a wall drawn with its face leaning
  very slightly, such as (−0.001, 0) to (0, 25), now stays on top of the wall. One
  slice spanned the face, and its share of the load was spread down the face as a
  horizontal push into the wall, which raised the factor of safety: on a 25 ft wall
  with a 150 psf surcharge, Spencer read 1.757 where an exactly vertical face gives
  1.717. That slice now takes its load from the ground under it. A face drawn
  exactly vertical was not affected, and neither was any model shipped with
  XSLOPE.
- A circular failure surface is now cut into slices of equal angle instead of
  equal width, and each slice base on the circle takes the length of the arc
  between its corners, the inclination of the chord between them, and its pore
  pressure at the middle of the arc. Where a circle meets the ground steeply, an
  equal-width slice spanned a wide stretch of arc, and its base length, inclination
  and pore pressure all came out wrong: on a 20 ft clay slope whose critical circle
  meets the crest vertically (the slope of Duncan, Wright & Brandon's Figure 8.1),
  the Ordinary Method of Slices read 1.286 on that circle where the exact answer is
  1.345, and it now reads within 0.2% of it. Most factors
  of safety on circles move by less than 0.005; on steep exits they move by 1 to
  3%, toward the answer a finer slicing gives. A reinforcement or pile crossing
  that lands exactly on a slice corner is credited to the higher of the two
  slices, the one in the soil above the boundary.

## 1.0.7 — 2026-11-04

### Fixed

- The assistant in XSLOPE Studio works again. In 1.0.4 through 1.0.6 every
  request failed with "No module named 'mcp'": the installer picked up a new
  release of litellm, the library the assistant uses to reach the model, and that
  release needs the mcp package for any request that offers tools without
  installing it. The same error met anyone who installed `xslope[ai]` with pip.
  Both now install mcp, and the installer build sends a test request with tools
  before it ships.
- The material shading in the seepage solution and the mesh plots no longer shows
  faint lines inside the elements. Each 6-node triangle was shaded as four smaller
  triangles, and the edges between them showed through, so a solution looked as if
  it had been drawn on a mesh four times finer than the one it was solved on. Each
  material is now shaded as one shape, and a DXF export of a plot writes each
  outline of a shaded area, holes included, as its own line. The seepage mesh plot
  no longer comes up empty when the boundary conditions are hidden.

### Changed

- The checks before a limit equilibrium run warn when a φ = 0 (undrained, total
  stress) material takes pore pressure from a piezometric line, a seepage solution,
  or a pore pressure ratio. Pore pressure has no effect on a φ = 0 strength, so the
  factor of safety is the same either way, but the solution showed pore pressures
  on slice bases where they play no part in the answer. Set u to none: the water
  table, saturated unit weights, and automatic water loads still come from the
  water definition. The assistant is told the same, and it sees the warning after
  each edit. The check stays silent where pore pressure can still reach the
  strength: a material with suction strength (φᵇ) or a rapid drawdown envelope.
- The limit equilibrium note "Tension on the base of N slices near the crest.
  Consider adding a tension crack." also appears when suction strength (φᵇ) is on,
  and a slice's suction cohesion counts toward the cohesion the tension is measured
  against. Suction adds shear strength, not tensile strength. Before, suction
  strength on any slice of the run silenced the note, so a cut slope relying on
  suction near the crest got no advice. No factor of safety changes.

## 1.0.6 — 2026-11-02

### Fixed

- The water table read from a seepage solution is the highest point in each column
  where the pore pressure is positive, between that column's own top and bottom of
  mesh, in both the limit equilibrium and finite element engines. Before, suction
  read as zero, so soil under a crest at the top of the mesh weighed its saturated
  unit weight from the ground down. On a mesh with a sloping base the water table
  read low or went missing, and a wet embankment on a dry foundation read dry, so
  soil below the water table weighed its moist unit weight with no warning. A
  solution with no suction in it, such as an RS2 import, kept the crest error. Only
  models that carry a saturated unit weight and a seepage solution change, and the
  published factors of safety rise: COMBO-1's Spencer search from 1.272 to 1.276 and
  its strength reduction from 1.262 to 1.270; COMBO-2's two-steady and transient
  rapid-drawdown answers from 1.206 and 1.033 to 1.210 and 1.036, and its drained
  answer at day 50 from 1.053 to 1.057; COMBO-3's Johnson curve minimum from 1.033
  to 1.036.
- A model reads its water table again when its seepage solution is replaced, as by
  a different time step or a new solve. Before, with water loads set to manual, it
  kept the first water table: the Johnson dam at day 500 read 1.3012 where its own
  water table gives 1.3047.
- Pore pressures read from a quad8 mesh honor each point's height in its element.
  Before, every read returned the element's mid-height value, so slice-base pore
  pressures and the water table on a quad8 seepage mesh were off by up to an element
  height of water. COMBO-1's Spencer search read 1.237 on quad8 against 1.276 on
  tri6, and reads 1.277 now. No shipped model uses a quad8 mesh with a seepage
  solution.
- Studio's assistant is told that the reinforcement it edits holds capacities per
  unit width, so a nail's own capacity is divided by its Spacing before it is
  stored. Before, nothing told it so, and it could store a per-nail Tmax beside
  its Spacing and overstate the nails by that Spacing.
- The report's reinforcement table heads Area per unit width (m²/m or ft²/ft),
  which is what it prints. Before, it read m² or ft², a bar's own section.
- The report's slice table prints the reinforcement force on every slice base,
  whatever the line's Dir and Appl: active lines under P and passive lines under
  P_p, the letters the calculations use. Before, it printed only tangent active
  reinforcement, so passive and axial lines, the Nail preset among them, showed no
  reinforcement column at all. No factor of safety changes.
- Flow nets: the stream function holds one value along every no-flow boundary
  and spans exactly the total flow. Before, its boundary values counted the flow
  the finite element solution leaks across no-flow edges, so on coarse meshes
  near a sheet-pile tip or where a pool meets a dry slope the flow lines crossed
  the boundary, and on the shipped samples the drawn lines covered as little as 62%
  of the flow. Heads, pore pressures, and flow rates do not change.
- Seepage boundary conditions bind the nodes within 1/10,000 of the model's
  larger dimension of their line. Before, the tolerance was a tenth of the
  typical element size, so on a coarse mesh both nodes at the top of a thin sheet
  pile took both heads and the flow came out about twice too high.

## 1.0.5 — 2026-10-22

### Fixed

- Studio's reinforcement editor applies Spacing. Tmax, Tres, Tend1, Tend2, and
  Area are shown and entered per element, as in the reinforce sheet, and divided
  by Spacing when the editor closes. Before, the editor showed the per unit width
  values under per-element labels and divided nothing: a changed Spacing had no
  effect, and a Tmax typed per nail was analyzed as per unit width, overstating
  the reinforcement by the Spacing (a factor of 2 at a 2 m spacing). Models read
  from a workbook were not affected until they were edited in Studio.

## 1.0.4 — 2026-10-20

### Fixed

- The Johnson Reservoir dam models carry saturated unit weights of 135, 130, and
  132 pcf for the shell, core, and foundation. Before, the soil below the water
  table was weighed at its moist unit weight. The published factors of safety on
  them rise: COMBO-1's Spencer search from 1.257 to 1.272 and its strength
  reduction from 1.246 to 1.262; COMBO-2's three rapid-drawdown answers from
  1.181, 1.195, and 1.016 to 1.196, 1.206, and 1.033, and its drained answer at
  day 50 from 1.035 to 1.053; COMBO-3's Johnson curve minimum from 1.016 to 1.033;
  W-3's Bishop and Spencer from 1.231 and 1.257 to 1.245 and 1.272; the
  rapid-drawdown worked example's from 1.31 to 1.34; and the seepage-to-stability
  example's from 1.258 to 1.272 (Spencer) and 1.277 (strength reduction). Up to
  0.001 of the COMBO-2, COMBO-3, and Spencer changes comes from the seepage fixes
  below. The piezometric-line and seepage comparison models of that page and
  W-2's DXF section carry saturated weights too.
- The LEM samples' earth dam follows its source, Example 2 of Section 6.13.6 of
  Duncan, Wright, and Brandon's *Soil Strength and Slope Stability* (2nd ed.).
  Its section and piezometric line are scaled from the book's figures, and its
  seepage model uses the book's permeabilities in ft/min. Before, the section
  was a looser reading of the figure: a 590 ft base, a 50 ft crest, the core top
  at El. 307, and the foundation running 150 ft past each toe. The downstream
  slope is now analyzed the way the book does it, with the piezometric line and
  with a seepage solution, each for the toe circle and for circles tangent to
  El. 197, beside the book's Table 6.8. Before, it had one search with the
  piezometric line. The downstream models keep the book's one unit weight per
  zone. The upstream and rapid-drawdown models, and the `xslope_dam.xlsx` and
  `xslope_rapid.xlsx` inputs built from the same dam, carry saturated unit
  weights of 130, 127, 128, and 132 pcf. Upstream, Spencer moves from 1.800 to
  1.812 and Bishop from 1.815 to 1.828. Downstream, Spencer with the
  piezometric line gives 1.323 on the toe circle and 1.568 tangent to El. 197
  (1.558 before, on one search), and with the seepage solution 0.967 and 1.405.
  The saturated-unit-weight examples on the same dam move from 1.912 to 1.906
  (seepage) and from 1.099 to 1.094 (rapid drawdown).
- The input template's two piezometric-line tables center the numbers on every
  row. Before, a line with more than eight points showed the rest right-aligned.
- A report on a model where every method searched for its own surface says
  whether the searches settled on the same surface. Before, it always said the
  surfaces differ.
- Transient seepage conserves water. Each time step stores the change in the
  water the soil holds between the heads at the step's start and end, so over a
  run the water that flows in and out matches the change in stored water to
  about 0.01%. Before, the two could differ by 1 to 26%. Each step's time error is
  also held under a fraction of the head range (0.001 by default, set by the new
  `time_error_frac` argument of `run_transient_seepage`). SEEP-3 and COMBO-2 take
  hundreds of time steps where they took thousands. The heads the transient
  tutorials and samples check move by up to 0.8 ft. COMBO-3's earth dam curve
  minimum moves from 1.3312 to 1.3292. On the Rocscience verification page,
  VP102's four Slide2 comparisons during drawdown move by up to 0.008 (2.045 to
  2.053 at 300 hours), and on the RS2 page VP102's Case 2 at 300 hours moves from
  1.998 to 1.987. Every comparison keeps its rating.
- A steady unconfined seepage solve that keeps flipping one element at the edge
  of the wet zone between wet and dry, and so reaches its pass limit without
  converging, gets one more attempt: that element's conductivity is solved for
  directly at every pass, and the result must pass the usual convergence test.
  On the earth dam drawdown section meshed with six-node triangles, every mesh
  size that ended unconverged (11 of the 33 tried) now converges. A solve that
  already converged is unchanged.
- A steady unconfined seepage solve caught in a slowly shrinking cycle is
  recognized in about half the passes (261 rather than 491 on the earth dam
  samples' seepage), before Studio's default limit of 400 passes, so it converges
  instead of stopping at the limit.
- The seepage solutions shipped with 17 sample and verification models are
  re-solved with the current solver. They were saved before three solver changes
  in September 2026. Pore pressures change by up to 15 psf, nearly all above the
  water table, and every published factor of safety on them holds to its printed
  digits except the seepage-to-stability example's Spencer search, by 0.001.
- A steady seepage run whose boundary reads a time series that steps at t = 0
  takes the value before the step, as a transient run starts from. Before, it
  took the value after the step.
- In **Build Mesh**, unticking **Auto-size from geometry** puts the cursor in
  **Target element size**. Before, it jumped past it to the 1D element size.
- A finite element run in Studio no longer stalls for seconds at a time while
  other programs are busy. Studio now runs the math library NumPy uses on one
  thread, so its idle threads no longer compete with the solver for the
  processor.
- The strength plot in the Materials list view draws τ and σ′ at the same
  scale, so the envelope rises at the friction angle entered, and it shows the
  whole envelope, ending inside the frame. This applies to Mohr-Coulomb,
  power-curve, and Hoek-Brown materials.
- In Studio's tables, `Delete` (`delete` on a Mac keyboard) empties the selected
  cells. Before, a cell had to be opened with a double-click first.
- The Materials list view dims its property fields until a material exists.
  Before, an empty list left the fields open to typing with nothing to hold it.
- **Generate starting circles…** no longer makes the circles editor taller. The
  window keeps its size, the table scrolls to any circles past what it shows, and
  the generator's note takes its room from the section preview.
- The Polygons and Profile lines editors open with an empty, dimmed vertex table
  when there is no polygon or line yet. Before, the middle pane was blank.
- A number opened for typing in a Studio table stays right-justified. Before, it
  jumped to the left edge of the cell while being edited.
- A Studio table opened with no rows has room for the first row added: the
  Materials color swatch fits its column, and each choice column shows its choice.
  Before, the swatch spilled over the name column, and choices such as the
  Materials `u` were cut off.
- A pool read from seepage head boundaries covers the ground its boundary is drawn
  along and ends where the boundary ends, at full depth. Before, it spread on over
  any lower ground, so on a sheetpile section the upstream pool flooded the
  tailwater side, and a dewatered trench between two seabed boundaries filled with
  water. This affects the water drawn in LEM and FEM modes and the automatic water
  loads. A head boundary up a model side is no longer read as a pool. A new
  preflight warning, `water.pool_cut_short`, reports water that stops at the end of
  its boundary with lower ground beyond, since the inputs do not say whether it goes
  on.
- With **Water levels** on in the seepage solution view, the plot's frame includes
  every level and its water symbol. Before, the frame ended just above the mesh, so
  a pool standing above the ground, such as the upstream pool on a sheetpile
  section, was drawn outside the plot.

### Changed

- A reservoir boundary's face above the water is no-flow until the water reaches
  it. Once the water has covered a point and fallen back below it, the point is a
  seepage exit face, as before. Before, the face above the water was an exit face
  even where the water had not yet reached it. A constant level never reaches the
  face above it, so that face is no-flow for the whole run. A new preflight
  warning, `tseep.reservoir_level_above_line`, reports a level that rises above
  the top of its reservoir line onto ground no boundary covers.
- A new preflight warning, `seep.head_line_above_water`, reports a plain head
  line along the ground that the water leaves partly dry. A head line holds every
  point at the level at all times, so the dry part is held in suction and draws
  water out of the slope; a pool face should be given the reservoir type.
- Studio's Help menu, report citations, and the assistant link to the latest
  documentation, the version xslope.org opens on, instead of the documentation
  for the last release.
- **Refine thin zones** in Build Mesh leaves alone any zone that has its own
  Size on its profile line or polygon, and still refines the other thin zones.
  Before, it refined a zone past the Size you gave it.
- The RS2 verification page and the FEM samples page give ten strength
  reduction results as the current solver computes them; each moved by 0.4 to
  1.8%, and every comparison keeps its rating.
- The Rocscience verification page gives VP38, VP46, and VP71 results as the
  current solver computes them; each moved by 0.001 or 0.002, and every
  comparison keeps its rating.
- The Rocscience and GeoStudio verification pages and the limit equilibrium
  samples page give 16 more factors of safety as the current solver computes
  them, each 0.001 to 0.003 from the value given before. The VP36 reliability
  index is 2.282, where the pages gave 2.263. Every comparison keeps its rating.
- A profile line or polygon added in Studio starts with one vertex row to type
  or paste into, and on the material of its own number (line 2 on material 2),
  as the workbook's profile and polygon sheets are laid out.
- In Studio's tables, `Tab` from the last cell of the last row adds a row and
  moves into it, so a table can be typed row after row without reaching for
  **Add row**.
- The Polygons editor puts Type on a row of its own above Material and Size, so
  its middle pane is as wide as the Profile lines editor's and the section
  preview gets the width that Type took.

## 1.0.3 — 2026-10-14

### New

- Drop an input workbook (`.xlsx`) or a project package (`.xslz`) onto the Studio
  window to open it, just as **File → Open** would.

### Fixed

- The assistant in the installed app failed on every request with "Unknown
  encoding cl100k_base". It works again.
- The installed Studio no longer rebuilds its font list every time it starts. On
  macOS that held the window back 15 seconds or more.
- Parametric plots: a back-analysis lists FS = 1 once in its legend, and when a
  design study misses its target, the note saying so stays inside the plot and
  clear of the target line.

### Changed

- Studio started without a file opens on a blank project you can edit right
  away, instead of a window where nothing could be edited until **File → New**.
  **File → New** also clears the Log pane.
- The Log pane remembers its font size, and starts at 9 pt on Windows.
- The app icon is redrawn.

## 1.0.2 — 2026-10-12

### Fixed

- In the installed Mac app, every download over https failed with "unable to get
  local issuer certificate": **Open in Studio** links, the update check, and the
  assistant's model lists. The app now carries its own list of trusted
  certificates.

## 1.0.1 — 2026-10-12

### New

- **Help → Report a Problem…** opens the bug-report form on GitHub with your
  XSLOPE version and platform already filled in.
- Bug reports, feature requests, and questions each have their own form on
  GitHub.

### Fixed

- **Open in Studio** links in the documentation were refused with "xslope.org is
  not one of the sites XSLOPE publishes projects from". They work again.

### Changed

- The macOS disk image's window shows an arrow from the app to the Applications
  folder and says what to do.
- Studio's Help links, its reports, and the assistant point to the documentation
  of the released version.

## 1.0.0 — 2026-10-11

### New

- **Slip joints in the finite element analysis.** A reinforcement line can now be
  marked as a joint (the new Joint column on the reinforce sheet), so the soil can
  slide along a sheet such as a smooth liner or geotextile instead of being glued to
  it. Each jointed line takes its own normal and shear stiffness (kn, ks), and Jred
  chooses whether its strength is reduced in a strength reduction run.
- **A joints sheet and a Joints editor.** Slip joints that carry no reinforcement,
  such as rock joints, bedding planes, and the contacts between the courses of a
  block wall, are entered on a new joints sheet or in Studio's Joints editor (a new
  row in the Inputs tree). Each joint has a cohesion, friction angle, tension
  cutoff, and stiffnesses, plus an optional residual strength and dilation angle;
  clicking a joint on the Inputs plot opens its editor.
- **Joint networks.** The Build network button in the Joints editor generates a
  whole joint set (parallel, cross-jointed, or Voronoi blocks) inside the section, a
  material, or a named polygon of the new type `joints`, with a live preview. A
  generated set can be reopened and edited or removed with Remove set, and scripts
  can do the same with `parallel_set()`, `cross_jointed()`, and `voronoi()` in
  `xslope.joints`.
- **Joint results.** On a jointed model the deformed mesh panel draws the blocks
  with each joint face colored by how far it slipped, with Show joints, Color by
  block, Joint width, and Element edges controls. 1D Details plots the normal
  stress, the shear stress against its Mohr-Coulomb limit, and the slip along each
  joint; the report adds a table of joint states; and a packed project keeps the
  joint results.
- **Model checks for joints.** Before a run, the model checks name joint layouts the
  mesher cannot build (jointed lines that meet, a member ending on a joint, a point
  load on one), a jointed line with no strength entered, a bonded sheet that looks
  likely to act as a slip surface, and an iteration limit too short for a jointed
  model to settle. Studio opens the Run FEM dialog on the Hybrid criterion for a
  model with joints.
- **Two new finite element tutorials.** FEM-3, *A Block Wall on Slip Joints*, models
  a segmental block wall course by course, with and without geogrid, and shows when
  a sheet should be jointed rather than bonded. FEM-5, *A Rock Slope on Its Joints*,
  analyzes a jointed rock face, first with two typed joints and then with a
  generated joint network.
- **Displacement vs F plot and a closing summary.** Studio's FEM results gain a
  fourth plot, Displacement vs F, which shows each strength reduction trial and
  whether it stood or failed; the report includes it too. Every strength reduction
  run now ends with a plain-language summary of how each end of the factor-of-safety
  bracket was decided.
- **Continue an undecided search.** When a strength reduction search stops because a
  trial was still undecided at its iteration limit, "Continue with a higher limit…"
  on the FEM results toolbar resumes it from where it stopped instead of starting
  over. From Python, pass the earlier result back with `solve_ssrm(resume=...)`.
- **Lower-bound answers.** When a strength reduction search finds no failure within
  its iteration limit, the run says so and reports the factor of safety as a lower
  bound (FS >= X) in the plots, the report, and Studio's status bar.
- **Accelerate convergence.** The Run FEM dialog has an "Accelerate convergence"
  option that speeds up slow-settling trials and switches itself off when it cannot
  help. It is on by default for models with joints.
- **The AI Assistant reads the documentation.** The full documentation now ships
  with the package, and the assistant searches it before answering a "does XSLOPE
  support…" or "how do I…" question, then cites the page and section it used.
- **Clearer limit equilibrium output.** A search now says in plain words why some
  trial surfaces could not be solved. When the critical surface shows tension near
  the crest and the model has no tension crack, it suggests adding one. Warnings
  print before the results.
- **Warnings in sweeps.** The `sensitivity()` sweep and the AI Assistant's sweep
  helpers now report each step's warnings (unsolved trial surfaces, unreasonable
  solutions, and crest tension) in a `warnings` column and in the printout.
- **Reinforcement section in the documentation.** A new Reinforcement section has an
  Overview and a Reinforcement Types page with how-to entries for each kind of
  support and typical values cited to the FHWA manuals, alongside the LEM and FEM
  reinforcement pages.
- **Piles and Walls section in the documentation.** A new Piles and Walls section
  covers drilled shafts, micropiles, sheet-pile, soldier-pile, segmental block, and
  gravity walls, and piles carrying structural load near a slope, with figures,
  typical values, and which analysis (LEM or FEM) suits each.
- **New finite element reference pages.** The FEM documentation gains a Solver page,
  covering run settings, how trials are decided, and the convergence options, and a
  Joints and Interface Elements page.
- **RS2 Joint Corpus verification page.** A new verification page compares XSLOPE's
  jointed-rock results with the problems in Rocscience's RS2 joint verification
  manual, including block and flexural toppling, plane failure, step-path failure,
  and a Voronoi rock mass.
- **Tutorial additions.** Tutorial LEM-1 gains a step that fills the tension crack
  with water. Seven tutorials now end with the factor of safety by method, and every
  tutorial with a problem drawing opens on it, including new sketches for LEM-1,
  LEM-3, LEM-4, and SEEP-1.

### Fixed

- In Studio, a non-circular Run LEM search used the circular search's convergence
  tolerance and iteration limit. Each surface type now uses its own defaults, so
  Studio and a script give the same answer.
- A limit equilibrium search on a model with an elastic zone, such as a wall drawn
  as an elastic polygon, stopped with an error when a trial surface ran along the
  underside of that zone. The surface now takes the strength of the material
  beneath, so the search runs.
- LEM piles: the pile force direction is now taken with the higher end as the head,
  so a pile entered tip-first no longer pushes with the slide, and a battered pile
  and its mirror image give the same result. The report's pile table lists the
  higher end as the top and gives a battered pile's batter.
- FEM meshing: reinforcement and pile lines that meet (a tieback on a pile, or
  crossing bars) now share a node and are connected. A line end within the snap
  tolerance of a polygon corner snaps onto it, and a reinforcement line lying along
  a material boundary no longer makes the mesher fail or fall back to a coarse mesh.
- A second FEM run in the same Studio session no longer leaves Run FEM disabled for
  the rest of the session.
- In the reinforcement and line-load editors, clearing an optional cell now leaves
  it blank, as an empty cell reads in the workbook (for example, a blank Tres means
  no residual rather than a brittle bar, and a blank line-load angle means straight
  down). The editor's FEM view now shows Tmax, Lp1, Lp2, Tend1, and Tend2, which the
  FEM uses.
- Sensitivity F vs time in Studio now resets its saved-frame checkboxes when a
  different transient solution is loaded, and a frame you untick stays unticked when
  the dialog reopens.
- In the Global parameters dialog, the unit labels now follow the Units and Time
  choices while the dialog is open.
- The notes shown after importing a GeoStudio, Slide2, RS2, or DXF model now name
  the correct Water loads cell on the main sheet.
- A profile-line model with no bottom elevation was saved with a bottom of 0. The
  cell is now left blank, the workbook still opens, and the model checks ask for the
  bottom elevation before any run.
- The Auto size deformation scale now takes effect on at-failure FEM plots, which
  stayed at 1x before.
- Section plots no longer print matplotlib's "Ignoring fixed y limits" message to
  the console.
- The model checks no longer warn about a development length longer than its
  reinforcement line, which is how a pullout-governed member is entered. They warn
  only when the entered lengths keep the line far below its Tmax everywhere, and
  Tres above Tmax is now a warning only on FEM runs.
- AI Assistant: current OpenAI and Z.ai models are listed and work, very long
  printouts are trimmed before they are sent to the model, and tables and lists in
  the chat panel display correctly. A plot saved over an earlier file of the same
  name now appears in the chat, and a new, empty project is no longer described as
  having a surface type.

### Changed

- The input template is now version 27. It adds the joints sheet, the Joint, kn, ks,
  and Jred columns on the reinforce sheet, room for 30 reinforcement lines (up from
  20), and a `joints` polygon type for the region a joint network is generated in.
- A workbook now always opens, even when it is incomplete or holds values an
  analysis would reject, such as no failure surface, a Mat ID with no material, or a
  blank reinforcement length. The model checks report what to fix when you run an
  analysis, so any workbook Studio saves can be reopened, and seepage or FEM models
  no longer need a placeholder failure surface.
- FEM result plots: panel titles show the factor of safety to three decimals and say
  "at Last Converged" when they show the last trial that converged. The at-failure
  picture now stops once the slope has moved 20% of the model height, so the failure
  stays readable.
- A strength reduction trial that is still moving slowly when it reaches its
  iteration limit is now judged by the trend of its movement, and the solver checks
  whether it comes to rest before counting it as a failure. The summary and the Log
  name the reading that decided each trial and the run's iteration settings.
- The documentation is reorganized. Reinforcement and Piles and Walls are now their
  own sections, and the old page addresses redirect. Installation is the first page
  of the Usage Guide, Seepage Analysis comes before the Limit Equilibrium Method,
  and tables and quoted program output wrap within the page.
- Sample problems that repeated a tutorial were removed (ten limit equilibrium and
  three seepage samples), and their material moved into the tutorials. The remaining
  sample sketches were redrawn to scale, and the piles tutorial is now FEM-4.
- The earth dam rapid-drawdown sample workbooks were corrected to the source
  problem's values (clay psi of 18 and a base at El. 182), which slightly lowers
  their rapid-drawdown factors of safety.
- Tutorial W-1 (The AI Assistant) was re-recorded on current models, with a check of
  each session's work and a section comparing other models. It and the AI Assistant
  reference now say where to create an API key for each provider.
- Program messages and documentation use American spelling throughout (for example,
  the strength editor's "Mobilizable strength" column). The preferred citation is
  now the SoftwareX paper (Jones and Williams, 2026).

## Earlier releases

Releases before 1.0.0 are listed, with their commits, on the
[releases page](https://github.com/njones61/xslope/releases).
