---
title: "Finite element slope stability (SSRM) — XSLOPE"
description: "Finite element slope stability in XSLOPE: the shear strength reduction method (SSRM) with an elastic-perfectly-plastic Mohr-Coulomb model, so the critical failure mechanism emerges from the stress field instead of being assumed."
---

# Finite Element Method for Slope Stability Analysis

The finite element method (FEM) removes the central assumption of limit equilibrium analysis: that
the engineer already knows the shape and location of the failure surface. Instead of imposing a
surface and checking equilibrium on it, the FEM solves the stress-strain problem over the whole
slope domain and lets the failure mechanism emerge where the soil actually runs out of strength
(Griffiths & Lane, 1999; Dawson et al., 1999). Stress redistributes as elements yield, and the shear band
that develops is an output rather than an input.

The figure shows the difference on a two-layer clay slope, the sample file
[xslope_simple_mult_layers_clay_fem.xlsx](files/xslope_simple_mult_layers_clay_fem.xlsx): a 20 ft embankment
($c$ = 400 psf) on a 10 ft foundation ($c$ = 800 psf), both with $\phi = 0$, over a firm base. Limit equilibrium
searches circles for the critical one. Strength reduction is given no surface, and its shear band forms in nearly the
same place, at a factor of safety within 2% of Spencer's.

<!-- test: file=files/xslope_simple_mult_layers_clay_fem.xlsx, type=fem_ssrm, expected_fs=1.223, element_type=tri6, target_size=2, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, max_iter=12000, f_stand=1.21875, f_fail=1.2265625, check=edges, expected_elements=1581, expected_nodes=3306, benchmark=FEM-clay-two-layer -->

![Spencer's critical circle and the strength-reduction shear band on the two-layer clay slope](images/fem_ssrm_lem_fem.png){width=748}

XSLOPE's implementation is the viscoplastic elastic-perfectly-plastic algorithm of Griffiths &
Lane (1999) and Smith & Griffiths (2004). The factor of safety comes from the
[shear strength reduction method (SSRM)](solver.md#shear-strength-reduction-method-ssrm): the selected
soil and joint shear strengths, cohesion $c$ and the tangent of friction angle $\phi$, are divided by a trial factor $F$, the
slope is solved at that reduced strength, and $F$ is raised until the slope can no longer come to
equilibrium. The $F$ at which it stops standing is the factor of safety, the same quantity limit
equilibrium defines as the ratio of available to mobilized strength; see the [Solver](solver.md) page. Material properties,
geometry, water and loads come from the same Excel input file the limit-equilibrium solvers read,
with Young's modulus $E$ and Poisson's ratio $\nu$ added on the **mat** sheet.

A strength reduction run also returns the deformed mesh and the displacement vectors. On the same
slope, at the last trial that stood:

![The deformed mesh and the displacement vectors of the two-layer clay slope at F = 1.219](images/fem_ssrm_mechanism.png){width=617}

The block above the band moves down and out of the face, bulging at the toe; the soil below and
behind the band hardly moves.

The same analysis runs point-and-click in [XSLOPE Studio](../studio/index.md): build a mesh, run a
single trial or an SSRM search (with cancel), and view deformation and shear-strain results. See
[Studio → Running Analyses](../studio/analysis.md#finite-element-fem).

## Governing equations

The stress field must balance the applied loads, while the material law relates stress to strain
and sets the strength beyond which plastic deformation occurs.

### Equilibrium

Let $x$ and $y$ be the horizontal and vertical coordinates, $\sigma_x$ and $\sigma_y$ the normal
stresses on planes perpendicular to those axes, $\tau_{xy}$ the shear stress on those planes,
and $b_x$ and $b_y$ the body forces per unit volume. In two dimensions, static equilibrium requires

>>$\dfrac{\partial \sigma_x}{\partial x} + \dfrac{\partial \tau_{xy}}{\partial y} + b_x = 0$

>>$\dfrac{\partial \tau_{xy}}{\partial x} + \dfrac{\partial \sigma_y}{\partial y} + b_y = 0$

With unit weight $\gamma$, gravity alone gives $b_x = 0$ and $b_y = -\gamma$; a
pseudo-static [seismic](#seismic-forces) term adds a horizontal component when one is applied.
Stresses are tension-positive throughout the solver, so the compressive stress of self weight is
negative.

### Elastic stress-strain

Write the normal strains as $\varepsilon_x$ and $\varepsilon_y$, and engineering shear strain as
$\gamma_{xy}$. Below yield the material is linear elastic: the stress vector $\{\sigma\} = (\sigma_x, \sigma_y,
\tau_{xy})$ is related to the strain vector $\{\varepsilon\} = (\varepsilon_x, \varepsilon_y,
\gamma_{xy})$ by $\{\sigma\} = [D_e]\{\varepsilon\}$, where $[D_e]$ is the plane-strain
constitutive matrix

>>$[D_e] = \dfrac{E}{(1+\nu)(1-2\nu)} \begin{bmatrix}
1-\nu & \nu & 0 \\
\nu & 1-\nu & 0 \\
0 & 0 & \dfrac{1-2\nu}{2}
\end{bmatrix}$

$E$ is Young's modulus and $\nu$ is Poisson's ratio, both required for every material. Plane strain
means the out-of-plane strain $\varepsilon_z$ is zero, so the out-of-plane stress
$\sigma_z = \nu(\sigma_x + \sigma_y)$ is carried without being an unknown.

#### Typical elastic parameters

The table gives typical **drained** ranges, to be refined by site-specific testing where deformations
matter. Undrained moduli, which differ, follow it.

| Soil Type | Young's Modulus $E$ [kPa] | Young's Modulus $E$ [psf] | Poisson's Ratio $\nu$ | Notes |
|-----------|:-------------------------:|:-------------------------:|:--------------------:|-----------------|
| **Soft Clay** | 2,000 - 15,000 | 41,800 - 313,000 | 0.40 - 0.50 | Use lower E values for very soft clays |
| **Medium Clay** | 15,000 - 50,000 | 313,000 - 1,044,000 | 0.35 - 0.45 | Plasticity index affects stiffness |
| **Stiff Clay** | 50,000 - 200,000 | 1,044,000 - 4,175,000 | 0.20 - 0.40 | Overconsolidated clays have higher E |
| **Loose Sand** | 10,000 - 25,000 | 209,000 - 522,000 | 0.25 - 0.35 | Depends on relative density |
| **Medium Sand** | 25,000 - 75,000 | 522,000 - 1,565,000 | 0.30 - 0.40 | Well-graded sands toward upper range |
| **Dense Sand** | 75,000 - 200,000 | 1,565,000 - 4,175,000 | 0.25 - 0.35 | Angular particles give higher stiffness |
| **Loose Silt** | 5,000 - 20,000 | 104,000 - 418,000 | 0.30 - 0.45 | Non-plastic silts toward lower ν |
| **Dense Silt** | 20,000 - 100,000 | 418,000 - 2,088,000 | 0.25 - 0.40 | Cementation increases stiffness |
| **Gravel** | 100,000 - 500,000 | 2,088,000 - 10,440,000 | 0.15 - 0.30 | Well-graded, dense materials |
| **Rock Fill** | 50,000 - 300,000 | 1,044,000 - 6,260,000 | 0.20 - 0.35 | Depends on gradation and compaction |
| **Soft Rock** | 1,000,000 - 10,000,000 | 20,880,000 - 208,800,000 | 0.15 - 0.30 | Weathered or fractured rock |

Enter $E$ in kPa with metric inputs and psf with English inputs, consistent with the unit weights
and cohesions.

For **undrained** conditions, the modulus $E_u$ is measured directly by UU triaxial or unconfined
compression tests. With undrained shear strength $S_u$, it can also be estimated from
$E_u = (150-1500)\,S_u$ — the low end for soft clays, the high end for stiff ones.
Laboratory moduli generally exceed field values because of sample disturbance.

How precisely $E$ must be known depends on the question. Under the SSRM the factor of safety is
governed by $c$ and $\phi$; $E$ scales the computed displacements but has little effect on the
critical strength reduction factor. Approximate moduli are therefore adequate unless the deformation
prediction is itself a deliverable.

On the two-layer clay slope at the top of this page, multiplying every $E$ by 0.1 and by 10 gives:

| Stiffness | Factor of safety | Largest displacement at $F$ = 1 |
|---|:-:|:-:|
| every $E$ × 0.1 | 1.207 | 1.53 ft |
| as given: 150,000 psf (embankment), 300,000 psf (foundation) | 1.223 | 0.153 ft |
| every $E$ × 10 | 1.223 | 0.0153 ft |

A hundredfold change in stiffness moves the factor of safety by about 1%, while the displacements scale with
$1/E$. With an assumed modulus, only the pattern of the displacements means anything, not their size.

### Mohr-Coulomb failure criterion

Elastic behavior holds only up to a limit, and for soils that limit is set by the Mohr-Coulomb
criterion. On a plane with normal stress $\sigma$ and pore-water pressure $u_w$, the effective
normal stress is $\sigma' = \sigma - u_w$. With cohesion $c$ and friction angle $\phi$, the
shear strength $\tau_f$ is

>>$\tau_f = c + \sigma' \tan \phi = c + (\sigma - u_w) \tan \phi$

Here normal stresses are plotted compression-positive, the opposite sign to the solver's
components defined under [Equilibrium](#equilibrium). Plotted against $\sigma'$, the strength is a
straight line, the failure envelope, and a stress state is at failure when its Mohr circle touches it:

![mc_envelope.png](images/mc_envelope.png){width=800px}

With $\sigma_1'$ the largest and $\sigma_3'$ the smallest compression-positive principal
effective stresses, the criterion becomes the yield function $f$:

>>$f(\sigma_1', \sigma_3') = \dfrac{\sigma_1' - \sigma_3'}{2} - \left(\dfrac{\sigma_1' + \sigma_3'}{2} \sin \phi + c \cos \phi\right)$

with $f < 0$ elastic, $f = 0$ on the yield surface and $f > 0$ inadmissible — a state the
viscoplastic algorithm returns to the surface.

In principal-stress space the yield function is the surface below:

![yield_surface.png](images/yield_surface.png)

The six-sided cone bounds the stresses the soil can carry; its faces are the shear limits
for the different pairs of principal stresses. The cone applies to a two-dimensional model too.
Plane strain still carries the out-of-plane stress $\sigma_z$, so every point has three principal
stresses, and the solver checks all three against the cone. The in-plane Mohr circle governs when
$\sigma_z$ lies between the two in-plane principal stresses; when it lies outside them, the circle
through $\sigma_z$ reaches the envelope first.

The solver evaluates $f$ at every Gauss point, an integration point inside an element where stress
is computed; the form it uses is given on the
[Solver](solver.md#viscoplastic-iteration-process) page.

Mohr-Coulomb is the usual choice, but it is one of six strength options a material can carry on
the **mat** sheet. The FEM accepts `mc`, the criterion above; `cp`, an undrained strength that
increases with depth from a reference elevation, assigned to each element at its centroid; `ratio`,
an undrained strength that is a ratio of the vertical effective stress, set at each Gauss point
from the same soil column, surface loads, and pore pressure the limit equilibrium slices use (the
results report each element's value at its centroid); `pow`
and `hb`, the curved envelopes described next; and `elastic`, for a material that is never checked
against a yield criterion and so stays elastic at every strength reduction factor (Rocscience RS2's
"Plasticity: None"). Any other option is refused rather than run as zero-strength soil, and so is a
blank option on a material the mesh uses; only a material row that no zone uses may leave it
blank. The inputs
for each are on the [mat worksheet](../usage/input_template.md#worksheet-mat) page.

### Curved failure envelopes

Two of the five options, the power curve (`pow`) and the generalized Hoek-Brown criterion (`hb`),
give an envelope of shear strength $\tau$ against effective normal stress $\sigma'$ that curves
instead of following the straight line above;
both are defined on the [LEM overview](../lem/overview.md#hoek-brown-strength). The FEM has no
separate yield function for them. At every Gauss point, on every iteration, it draws the tangent
to the curve at that point's current normal stress and applies the Mohr-Coulomb formulation with
the tangent's own cohesion and friction angle, $c_i$ and $\phi_i$. As the iteration converges the
stress at each point settles, the tangent settles with it, and at equilibrium every yielding
point sits on the true curve at its own normal stress.

The normal stress at which the tangent is taken differs between the two. The power curve bends
gently, and the center of the in-plane Mohr circle, $s' = -(\sigma_x + \sigma_y)/2$ (compression
positive), serves. Hoek-Brown bends sharply, and the tangent is taken at the normal stress on the
failure plane, $\sigma_n = s'\cos^2\phi_i - c_i\sin\phi_i\cos\phi_i$, computed from the previous iteration's
reduced tangent. The Mohr circle touches its tangent line at this normal stress, which is also
the normal stress the LEM uses at a slice base.

Strength reduction divides $c_i$ and $\tan\phi_i$ by $F$ after the tangent is taken. The curve's own
constants are never divided: dividing the intact strength $\sigma_{ci}$ by $F$ would be a different
envelope, because of the Hoek-Brown exponent $a$, and would give a wrong factor of safety.

The Hoek-Brown implementation is verified against Example 1 of Hammah, Yacoub, Corkum & Curran
(2005); see the [verification page](../verification/ssrm.md#hoek-brown).

## Finite element formulation

The continuum equations are solved on a mesh by interpolating displacement within each element
and assembling the element stiffnesses into a system of nodal equations.

### Discretization

The domain is divided into triangular or quadrilateral elements. Within each element the
displacement at any point, $\mathbf{u} = (u, v)$ with horizontal component $u$ and vertical
component $v$, is interpolated from the displacements of the
element's nodes, $\{u_e\}$, through the element's shape functions $[N]$:
$\mathbf{u} = [N]\{u_e\}$. The shape functions are polynomials in the element's local coordinates,
linear for a three-node triangle or four-node quadrilateral and quadratic for the six-, eight-
and nine-node forms, and each takes the value 1 at its own node and 0 at the others.

A typical slope mesh is shown below.

![sample_mesh.png](images/sample_mesh.png)

The elements cover the section and share nodes along their edges.

XSLOPE supports linear and quadratic triangles and quadrilaterals. The figure shows every element
type with its local node numbers; the quadratic forms add midside nodes (and a center node for
quad9), alongside the 2- and 3-node line elements.

![Soil and line elements with local node indices](images/all_element_nodes.png){width=800}

Quadratic line elements also have a midside node, so a member on a quadratic soil edge shares
all three of that edge's nodes.

[Mesh Generation](mesh.md) covers mesh construction and
[element choice for FEM analyses](mesh.md#element-choice-for-fem-analyses).

### Stiffness and assembly

Let $[B]$ be the strain-displacement matrix, which gives the strains
$(\varepsilon_x, \varepsilon_y, \gamma_{xy})$ from the nodal displacements by
$\{\varepsilon\} = [B]\{u_e\}$. The elastic matrix $[D_e]$ is defined under
[Elastic stress-strain](#elastic-stress-strain), $A_e$ is the element's area and $dA$ an area
increment. Superscript $T$ denotes transpose. Each element's stiffness $[K_e]$ follows from virtual work:

>>$[K_e] = \int_{A_e} [B]^T [D_e] [B] \, dA$

For a linear triangle of area $A$, $[B]$ is constant. The nodal coordinates are $(x_i, y_i)$,
where $i$ numbers the three nodes; set $b_1 = y_2 - y_3$ and $c_1 = x_3 - x_2$, and use
cyclic permutations for $b_2$, $b_3$, $c_2$ and $c_3$. Then

>>$[B] = \dfrac{1}{2A} \begin{bmatrix}
b_1 & 0 & b_2 & 0 & b_3 & 0 \\
0 & c_1 & 0 & c_2 & 0 & c_3 \\
c_1 & b_1 & c_2 & b_2 & c_3 & b_3
\end{bmatrix}$

For higher-order elements $[B]$ varies over the element and the integral is evaluated numerically
at Gauss points. Assemble the element matrices by shared nodes into the global stiffness $[K]$.
With $\{U\}$ holding every nodal displacement and $\{F\}$ the nodal forces from body forces,
surface loads and the viscoplastic body loads of the
[iteration](solver.md#viscoplastic-iteration-process), the global system is

>>$[K] \{U\} = \{F\}$

Its solution gives the nodal displacements, and from them the strains and stresses used in the yield check.

## Boundary conditions

The assembled equations describe a body that can translate and rotate freely; before they can be
solved, the model has to be held in place, and the forces acting on it have to be applied. Both
are done at the boundary. For a slope the base is fixed, and the sides, where the real ground
continues beyond the model, are held on rollers or fixed, as described below. Loads act on the
ground surface: distributed loads from the **dloads** sheet, line loads from the **lloads** sheet
(a concentrated force at a point on the surface, such as a strip footing or an anchor head), and
the weight of ponded water on a submerged face. The water table is not a boundary condition of
this kind; it enters through the pore pressures, which reduce the effective stress inside the
soil. The figure shows each of these on a simple slope:

![FEM boundary restraints, surface loads and water table](images/fem_boundary_conditions.png){width=800px}

The red arrows are applied loads; the water table supplies pore pressures, not a boundary traction.
Each is described in the subsections that follow.

### Displacement boundary conditions

<span id="what-xslope-assigns-automatically"></span>

`build_fem_data()` derives every displacement boundary condition from the mesh geometry, with
nothing specified by hand. All nodes start free. **Fixed supports** ($u = v = 0$) hold the base,
the boundary that is neither ground surface nor a side edge, along its whole length, undulating
or not. On a flat-bottomed domain these are the nodes at the minimum $y$.

The sides are found as the boundary edges reaching the extreme $x$, so a slightly off-plumb
truncation is still restrained along its whole face. The main sheet's **Side BC** cell (in Studio,
**Side BC** in Global parameters) chooses
**roller supports** ($u = 0$, $v$ free), the default, or fixed supports in both directions.
Rollers let ground continuing beyond the model settle under its own weight; fixed sides match
RS2's setting, but add shear restraint and stiffen a domain truncated close to the slope. Corner
nodes where a side meets the base keep the fixed condition either way. **Free boundaries**, the
ground surface and slope face, carry zero traction except where loads are applied; a loaded node
retains any displacement constraint it already carries.

A base fixed too close to the slope constrains the mechanism and raises the factor of safety by
several percent, so the model should extend below the toe, to a stiff layer where there is one and
otherwise by about a slope height, and the flat ground beyond the toe and crest should run about
twice the slope height so the mechanism can form freely.

Prescribed displacements are imposed on the assembled system by direct modification of the
constrained rows; applied forces enter $\{F\}$ directly and leave $[K]$ unchanged.

The figure below shows the result for the reinforced slope built in [FEM-2](../tutorials/fem02_reinforcement.md):
fixed supports (triangles) along the base, x-rollers (circles) on the sides, a free ground surface,
arrows for the 240 psf surcharge on the crest, and reinforcement elements in red.

![reinforce_fem_mesh.png](images/reinforce_fem_mesh.png){width=1000}

The base cannot move; the side rollers permit vertical settlement while restraining horizontal
movement, and the surcharge acts only on the loaded crest.

### Loads {#distributed-loads}

Surface loads become nodal forces; body forces use the moist and saturated soil weights, with the
water table setting where each weight applies.

Distributed loads are a pressure along a stretch of the ground surface, given as coordinates with
intensities on the **dloads** sheet and shared with the limit-equilibrium solvers, which convert
them to a resultant on each slice.

Line loads on the [lloads worksheet](../usage/input_template.md#worksheet-lloads) give a point on the
surface, a force magnitude per unit out-of-plane width, and a direction. The FEM applies each as
a concentrated force at the nearest mesh node; point constraints can put a node exactly at the
load point, and the build warns if the nearest node is too far away.

Hydrostatic pressure on a submerged face need not be entered at all. With the main sheet's **Water
loads** selector on `auto`, the ponded-water load is derived from the model's own water definition
and applied here as tractions — from the *same* derivation the limit-equilibrium slice forces use,
so the two engines always apply the same water. Because it is a load rather than a strength,
strength reduction does not change it: the derived reservoir is constant at every trial factor. See
[Automatic water loads](../usage/preflight.md#automatic-water-loads).

For the FEM, let $N_i$ be the shape function for edge node $i$, $p$ the pressure and $\Gamma$
the loaded edge, with length increment $d\Gamma$. The loads become nodal forces $F_i$ by
**consistent** integration: $F_i = \int N_i\, p\, d\Gamma$.
For a linear intensity variation from $q_1$ to $q_2$ over
a length $L$ this gives

>>$F_1 = \frac{L}{6}(2q_1 + q_2) \qquad F_2 = \frac{L}{6}(q_1 + 2q_2)$

and on a quadratic edge under uniform pressure the 1/6–2/3–1/6 corner–midside–corner split.

**Direction.** A load block's **Direction** column chooses how the traction is oriented: `normal`
(the default) applies it perpendicular
to the surface, resolved into components from the local surface angle $\beta$; `vertical` applies
the same magnitude straight down, which is what a gravity surcharge on an inclined crest is — the
normal form would give it a horizontal thrust of $\tan\beta$ times the surcharge that the load does
not have. A model may mix the two. Derived water loads always act normal to the surface.

The drawing compares the equivalent nodal forces and the two surface-load directions:

![Consistent nodal forces and normal versus vertical surface loading](images/fem_surface_loads.png){width=1000}

On the left, the varying pressure produces two nodal forces, while a uniform pressure on a
quadratic edge puts two thirds of the force at the midside node. On the right, the same
pressure magnitude acts either normal to the inclined crest or vertically downward.

The pressure is directed into the soil regardless of the order in which the load line's points
were entered.

**Body forces.** With the body-force vector $\{b\} = (b_x, b_y)$, self weight enters as
$b_y = -\gamma$. Its nodal load vector $\{F\}_b$ is summed over elements $e$:

>>$\{F\}_b = \sum_{e} \int_{A_e} [N]^T \{b\} \, dA$

**Moist and saturated unit weight.** Soil below the water table weighs more than the same soil above
it, and the **mat** sheet holds both weights: $\gamma$ is the moist unit weight, $\gamma_{sat}$ the
saturated one. When a material carries both, $\gamma$ is not a constant over the element — it is
evaluated at every Gauss point of the body-force integral, $\gamma_{sat}$ at a point at or below the
water table and $\gamma$ at one above it. An element the water table cuts through therefore carries
the weight it really has, part saturated and part moist, rather than one compromise weight for the
whole element. Leave $\gamma_{sat}$ blank and the soil weighs $\gamma$ everywhere.

The water table itself is a property of the **problem**, not of any material: there is one per model,
and it is read from the seepage solution's $u_w = 0$ contour when the model carries one and from the
piezometric line otherwise. That is the same surface, chosen the same way, that the
[LEM slicer](../lem/overview.md) splits slice weights at. It is independent of each material's
pore-pressure option, so a total-stress material (`u = none`) standing below the water table still
weighs $\gamma_{sat}$, and a piezometric line drawn on a model whose materials read no pore pressure
from it still locates the water table. A model that declares $\gamma_{sat}$ but no water table has no
elevation to split at, and is weighed $\gamma$ throughout.

Two other quantities are weighed from the same split: the vertical overburden integral behind the
[K0 initial stress](#k0-initial-stress) and the soil column the [`ru`
pore-pressure option](#pore-pressure-options) reads. Both are integrated $\gamma_{sat}$ over the part of the column below the
water table and $\gamma$ over the part above it.


## Seismic forces

Seismic loading uses the pseudo-static method in both the limit-equilibrium and finite element
solvers: a constant horizontal acceleration, expressed as a fraction $k$ of gravity, applied to the
whole soil mass as an additional body force,

>>$b_{x,seismic} = k \gamma, \qquad b_{y,seismic} = 0$

integrated to nodal forces exactly as self weight is,
$\{F\}_{seismic} = \sum_e \int_{A_e} [N]^T \{b\}_{seismic} \, dA$, and added to the load vector. The
horizontal equilibrium equation gains the corresponding term:

>>$\dfrac{\partial \sigma_x}{\partial x} + \dfrac{\partial \tau_{xy}}{\partial y} + k\gamma = 0$

**Sign of $k$ in the FEM.** The driving direction is the one that promotes sliding:
negative $x$ for a left-facing slope, positive $x$ for a right-facing one. The limit-equilibrium
solvers work out which from the location and geometry of the failure surface and use the magnitude
of $k$ only. The finite element solver has no failure surface to read, and analyzes both faces of a
dam or levee at once, so it uses the **signed** value exactly as entered: enter $k$ negative to
drive a left-facing slope and positive to drive a right-facing one.

The mirrored slopes below show the horizontal seismic body force in each driving direction:

![Signed seismic body forces driving left- and right-facing slopes](images/fem_seismic_direction.png){width=680px}

A negative $k$ drives the left-facing slope to the left; a positive $k$ drives the right-facing
slope to the right. The arrows act through the soil mass, not as loads on its surface.

**Vertical seismic coefficient.** A vertical coefficient $k_v$ scales the self weight, so the
vertical body force becomes

>>$b_{y} = -(1 + k_v)\,\gamma$

with $k_v$ positive downward, as in the limit-equilibrium solvers. It has no direction to choose,
so both engines read the same signed value the same way. A run applies it in the direction
entered, so checking both directions takes two runs.

## Pore pressures {#pore-pressure-options}

Soil strength depends on the effective stress, the part of the total stress carried by the soil
skeleton. In the solver's tension-positive convention, $\sigma' = \sigma + u_w$, where $u_w$ is
the pore-water pressure: a positive $u_w$ moves the effective stress toward tension and lowers the
strength the Mohr-Coulomb criterion allows. The solver therefore needs $u_w$ at every Gauss point.
Each material names where it comes from in the **u** column of the **mat** sheet, and every element
takes its pore pressure from its own material's source, as each slice base does in the
[limit equilibrium analysis](../lem/overview.md#pore-pressures). `none`, or a blank cell, means no
pore pressure. The materials of one model may use different sources: a dry fill (`none`) over a
`piezo` foundation, or a clay core analyzed in total stress (`none`) between shells that read a
seepage field (`seep`). A material row that no zone of the mesh uses is not read.

In the table, $\gamma_w$ is water's unit weight, $y_{piezo}$ and $y_{gp}$ are the piezometric
line and Gauss-point elevations, $r_u$ is the pore-pressure ratio, and $\sigma_v$ is the
compression-positive weight of the soil column above the point. The seepage value $u_{w,i}$
belongs to node $i$, with interpolation weight $N_i$.

| `u` | Source | Pore pressure at a Gauss point |
|:----|:-------|:-------------------------------|
| `none` | none | $u_w = 0$; the yield check is a total-stress check |
| `piezo` | piezometric line | $u_w = \gamma_w (y_{piezo} - y_{gp})$ from the line elevation above the point |
| `ru` | pore-pressure ratio | $u_w = r_u\,\sigma_v$, with $r_u$ the material's own ratio and $\sigma_v$ the weight of the soil column above the point |
| `seep` | seepage solution | $u_w = \sum N_i u_{w,i}$ interpolated from the seepage analysis' nodal values |

Each source is evaluated **once**, at `build_fem_data()` time, at the Gauss points of the elements
whose material reads it. The **ru** column is read only on a row whose **u** is `ru`.

For `ru`, distributed loads and crack water are excluded from $\sigma_v$. In a uniform soil,
with depth below ground written $z$ here, the ratio is $r_u = u_w/(\gamma z)$.
The usual `ru` model has no water table and is
weighed moist throughout.

A piezometric line must extend across every material set to `piezo`, because pore pressure is read
from it at each of their nodes and Gauss points; the build stops at any such point the line does not
cover. A material that reads no pore pressure from the line does not need it to reach.

Where a material that takes pore pressure meets one that does not, or two take it from different
sources, the pore pressure jumps across their common boundary. Equilibrium is written in total
stress, as the next paragraph shows, so the total stress stays continuous across that boundary and
the effective stress takes the jump: the water in the wet material presses on the face of the dry
one. That is how a material analyzed in total stress, or an impervious zone, stands against
saturated soil.

**Walls and other elastic materials.** An `elastic` material (a wall, a sheet pile, or bedrock
that is not to fail) reads its own **u** like every other material. It cannot yield, so its **u**
never changes its strength; it changes how the water loads it. A sealed wall is `u = none`: it
carries no pore pressure, and the water in the soil beside it presses on its face. A permeable
wall, or rock that water passes through, is `seep` or `piezo`: it carries the same pore pressure
as its neighbors, so there is no push at its face. GeoStudio and RS2 set a wall's pore pressure
the same way. An elastic material takes no suction strength, so its `phi_b` and `s_cap` are not
read. Only the finite element analysis reads an elastic material's **u**: a limit equilibrium
surface can run along an elastic zone but never takes a slice's base pore pressure from it.

**How pore pressure enters the equilibrium.** Equilibrium is written in total stress, with
$\sigma = \sigma' - u_w m$ and $m = [1, 1, 0, 1]^T$ for the four components
$(\sigma_x, \sigma_y, \tau_{xy}, \sigma_z)$, and the pore-pressure term is moved to the
load side. Here $F_{ext}$ is the external load vector $\{F\}$ of body forces and surface loads,
and $dV$ is the differential volume per unit out-of-plane width. In this four-component notation,
$B$ has an extra zero row for the total out-of-plane strain:

>>$\int B^T \sigma'\, dV = F_{ext} + \int B^T m\, u_w\, dV$

The soil is weighed at its full unit weight and the pore pressure acts as a load, so the stresses
the solution returns are effective stresses. When the pore pressures come from a seepage analysis,
the same load term carries the seepage forces.

### Matric suction (apparent cohesion above the water table)

Above the water table the pore pressure is negative: the water in the pores is in suction, and
suction pulls the grains together and adds strength. By default XSLOPE gives no credit for it:
the pore pressure used in the yield check is clamped at zero, $u_w = \max(0, u_w)$, so soil above
the water table is treated as if it had no pore pressure at all. This is the conservative choice,
since suction is lost when the soil wets up.

Where suction is a real part of the strength, an unsaturated cut slope for instance, a material
can take credit for it through an unsaturated friction angle $\phi^b$, the parameter of Fredlund's
extended Mohr-Coulomb criterion. Write $c'$ and $\phi'$ for effective-stress cohesion and
friction angle, $\sigma_n$ for the compression-positive normal stress on the plane, and $u_a$
for pore-air pressure. Then

>>$\tau_f = c' + (\sigma_n - u_a)\tan\phi' + (u_a - u_w)\tan\phi^b$

With $u_a$ taken as zero, define suction $s = \max(0, -u_w)$ and its optional ceiling $s_{cap}$.
The last term is an added cohesion, $c_{suction} = \min(s, s_{cap})\tan\phi^b$.
The frictional term keeps the clamped pore pressure,
so only the cohesion gains. Below the water table $s = 0$ and the credit vanishes. Under strength
reduction $c_{suction}$ is divided by $F$ along with $c'$ and $\tan\phi'$.

The credit needs a pore-pressure source that is negative above the water table, so it works with
`u = piezo` or `u = seep` on an effective-stress material (`mc`, `pow`, `hb`) and does nothing for
`none`, `ru`, `cp`, `ratio` or `elastic`, as in the
[LEM](../lem/overview.md#matric-suction-apparent-cohesion-above-the-water-table).
$\phi^b$ and $s_{cap}$ are the `phi_b` and `s_cap` columns of the
[mat worksheet](../usage/input_template.md#worksheet-mat); `solve_fem()` and `solve_ssrm()`
read them from the file, and their `suction_phi_b` and `suction_cap` arguments override it.

A piezometric line gives a suction that grows without limit with height above the line, so with
`u = piezo` always set `s_cap`. A seepage solution's suction is bounded by the unsaturated-flow
physics, and a cap there is a backstop.

## K0 initial stress

Before any strength is reduced, the ground already carries stress from its own weight, and the
analysis computes deformation from changes to that state. The vertical stress is fixed by the
overburden, but the lateral stress is not: the same slope, with the same strengths and loads, can
have been left by its history with a little lateral stress or a lot, and nothing in the mesh
specifies which. XSLOPE offers the two conventions in general use for setting it:

1. **Gravity turn-on** starts from zero stress and switches on self weight, letting the elastic
   solution decide the lateral stress.
2. **At-rest initialization** sets the lateral effective stress directly as $K_0$ times the
   vertical effective stress, where $K_0$ is the at-rest earth-pressure coefficient.

To use at-rest initialization, enter $K_0$ in the **K0 initial stress (FEM)** cell on the main sheet,
pass `k0=` to `solve_fem()` / `solve_ssrm()`, or check **K0 initial stress** in Studio's Run FEM dialog
and enter a value. Leave the cell blank, omit `k0=`, and keep the checkbox unchecked for gravity turn-on.

### The two conventions

Under gravity turn-on, with zero lateral strain and elastic conditions, the horizontal effective
stress is fixed by Poisson's ratio $\nu$:

Write the horizontal and vertical effective stresses as $\sigma'_h$ and $\sigma'_v$. Then

>>$\sigma'_h = \dfrac{\nu}{1-\nu}\,\sigma'_v$

At $\nu = 0.3$ the coefficient is approximately 0.43, equal to the normally consolidated value from
[Jaky's formula](#choosing-a-value) at $\phi' \approx 35^\circ$, but it does not represent the
locked-in stress of compacted fill or overconsolidated clay. At-rest initialization instead specifies
that stress history through $K_0$, building the effective stress at each Gauss point from the
weight of the soil column above it, with $\sigma'_z$ the out-of-plane effective stress:

>>$\sigma'_v = -\!\!\int \gamma\,dy \;+\; u_w \qquad
  \sigma'_h = \sigma'_z = K_0\,\sigma'_v \qquad \tau_{xy} = 0$

Stresses are tension-positive; $x$ is horizontal, $y$ vertical and $z$ out-of-plane, and $u_w$ is
pore-water pressure. The out-of-plane stress is therefore $K_0\sigma'_v$ rather
than the plane-strain elastic value $\nu(\sigma'_x+\sigma'_y)$.

The initial-stress method (Smith & Griffiths, 2004) adds the prescribed field $\{\sigma_0\}$ to
the stress from deformation. Here $[D]$ is the four-component elastic stiffness, $[B]$ has the
extra zero out-of-plane row, and $\{\varepsilon^{vp}\}$ is the accumulated viscoplastic strain:

>>$\{\sigma\} = \{\sigma_0\} + [D]\big([B]\{U\} - \{\varepsilon^{vp}\}\big)$

Substitution into equilibrium,
$\int [B]^T\{\sigma\}\,dV = \{F_{ext}\}$, gives

>>$[K]\{U\} = \{F_{ext}\} - \int [B]^T\{\sigma_0\}\,dV + \int [B]^T[D]\{\varepsilon^{vp}\}\,dV$

The prescribed field therefore enters twice: as the load term $-\int [B]^T\{\sigma_0\}\,dV$,
and as part of the stress the yield check tests.

The figure pairs an element at depth with the vertical and horizontal effective-stress profiles
for each convention:

![fem_ov_k0_initial.png](images/fem_ov_k0_initial.png){width=700}

Both panels are for a dry, uniform soil under level ground, $\gamma = 19$ kN/m³, with stresses
plotted as compression. The vertical stress is the same under either convention. Under gravity
turn-on the horizontal stress follows from Poisson's ratio alone, $\nu/(1-\nu)$ of the vertical,
about half of it at $\nu = 0.3$, and the shaded band shows its range for $\nu$ between 0.2 and
0.4. Under at-rest initialization it is whatever $K_0$ specifies: normally consolidated soil lies
below the vertical-stress line, overconsolidated soil may lie above it, and at $K_0 = 1$ the two
coincide.

An at-rest field is in equilibrium under level ground with no additional loads, provided it lies
inside the soil's yield envelope. There, the vertical stress balances the weight above it and the
horizontal stress is the same everywhere along a row, so nothing is out of balance and the solver
has nothing to do: it converges on the first iteration with no displacement. Under a slope the
field is not in equilibrium, because the soil beside the face is missing and nothing balances
the horizontal stress the face would have carried. XSLOPE therefore begins an at-rest analysis
with one solve at full strength (its result and warning are on the
[Solver](solver.md#in-situ-equilibration)), in which the imbalance
redistributes and the slope settles into a stable state. Every strength-reduction trial starts
from that state, and displacements are measured from it, so a trial's displacement is the
movement caused by the reduction in strength and not by the initial stress. Surface loads are
applied in that same solve; they are not part of the overburden.

### Choosing a value

The usual $K_0$ estimates for retaining-wall and settlement calculations apply, with OCR the
overconsolidation ratio:

- Normally consolidated soil: Jaky's $K_0 = 1 - \sin\phi'$, roughly 0.4–0.5 for sands and
  0.5–0.7 for soft clays, decreasing as the friction angle rises.
- Overconsolidated soil: $K_0 \approx (1 - \sin\phi')\,\mathrm{OCR}^{\sin\phi'}$.
  Light overconsolidation gives 0.7–1.0; heavily overconsolidated
  clay exceeds 1.0 and can approach the passive limit.
- Compacted fill: the compaction plant overconsolidates it, so $K_0 = 1$ or above is normal.
- Unknown history: run both conventions and report [their factor-of-safety range](#what-to-expect).

Published results carry their own convention: Griffiths & Lane (1999) and most SSRM benchmarks
use gravity turn-on, XSLOPE's default; [Rocscience's RS2 verification models](../verification/rs2.md)
use an isotropic at-rest state, so set $K_0 = 1$ to compare with their results.

### What to expect

How much the factor of safety moves with $K_0$ depends on how much of the strength is frictional.
A larger $K_0$ raises the confining stress and with it the frictional strength, but cohesion does not
depend on confinement: a homogeneous cohesive embankment changes little, whereas the thin, tall
reinforced-soil block of a geosynthetic wall or a near-cohesionless soil depends mainly on confinement.
The table gives the SSRM factor of safety of six models under each convention:

| Model | FS, gravity turn-on | FS, $K_0 = 1$ | Change |
|---|---|---|---|
| [Griffiths & Lane Example 1](../verification/ssrm.md#verification-griffiths1) — homogeneous embankment | 1.372 | 1.378 | +0.5% |
| [RS2-31](../verification/rs2.md#rs2-31) Mohr-Coulomb member, $c' = 11.6$ kPa | 1.529 | 1.529 | 0.0% |
| [RS2-31](../verification/rs2.md#rs2-31) Mohr-Coulomb member, $c' = 0.39$ kPa | 0.931 | 0.969 | +4.0% |
| [RS2-31](../verification/rs2.md#rs2-31) power-curve member, $\tau(0) = 0$ | 0.921 | 0.973 | +5.6% |
| [RS2-48](../verification/rs2.md#rs2-48) multi-tier geosynthetic wall | 0.956 | 0.994 | +3.9% |
| [RS2-4](../verification/rs2.md#rs2-4) Talbingo dam, under RS2's own exclusion area | 1.869 | 1.894 | +1.3% |

In RS2-31 the change grows as cohesion falls: 0.0% at $c' = 11.6$ kPa, 4.0% at 0.39 kPa
and 5.6% for the power curve through the origin. Each $K_0 = 1$ result is equal to or higher
than its gravity-turn-on result, so gravity turn-on is the conservative choice for these models.

## Element type and volumetric locking {#element-type-selection-and-volumetric-locking}

The element types were introduced under [Discretization](#discretization), but for a plasticity
analysis the choice between linear and quadratic elements decides whether the answer is right.
Under Mohr-Coulomb with dilation angle $\psi = 0$, plastic flow causes no volume change.
A linear element has too few degrees
of freedom to keep its volume and take the shape the failure mechanism needs at the same time,
so it resists plastic deformation more than the soil does, more strength has to be removed before
the slope fails, and the factor of safety comes out too high. This is **volumetric locking**. The
three-node triangle (tri3), with one integration point and six degrees of freedom, is the worst
affected; the four-node quadrilateral (quad4) is better but still locked.

Quadratic elements — tri6, quad8 and quad9 — have enough degrees of freedom to represent
incompressible plastic deformation without artificial stiffness. The table gives SSRM results for
the [Griffiths & Lane (1999) Example 1](../verification/ssrm.md#verification-griffiths1) slope
(homogeneous, $c/\gamma H = 0.05$ with slope height $H$, $\phi = 20°$, slope angle 26.57°) on each
element type at a target mesh size of 5. Every run uses the Non-convergence failure criterion,
which the Run FEM dialog opens on for a model without joints, and the dialog's other defaults
(bracket 1.0 to 2.0, tolerance 0.01). Each error is measured against 1.372, the factor of safety
the verification page reports for this slope on a finer quad8 mesh (target size 3.5); Griffiths &
Lane report 1.4.

| Element Type | Nodes per Element | SSRM Factor of Safety | Error vs. 1.372 |
|:---:|:---:|:---:|:---:|
| tri3 | 3 | 1.762 | +28% |
| quad4 | 4 | 1.738 | +27% |
| **tri6** | **6** | **1.395** | **+1.7%** |
| **quad8** | **8** | **1.379** | **+0.5%** |
| **quad9** | **9** | **1.402** | **+2.2%** |

<!-- test: file=files/xslope_griffiths1.xlsx, type=fem_ssrm, expected_fs=1.762, element_type=tri3, target_size=5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, f_stand=1.7578125, f_fail=1.765625, check=edges, expected_elements=545, expected_nodes=312, benchmark=FEM-locking-tri3 -->
<!-- test: file=files/xslope_griffiths1.xlsx, type=fem_ssrm, expected_fs=1.738, element_type=quad4, target_size=5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, f_stand=1.734375, f_fail=1.7421875, check=edges, expected_elements=232, expected_nodes=267, benchmark=FEM-locking-quad4 -->
<!-- test: file=files/xslope_griffiths1.xlsx, type=fem_ssrm, expected_fs=1.395, element_type=tri6, target_size=5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, f_stand=1.390625, f_fail=1.3984375, check=edges, expected_elements=545, expected_nodes=1168, benchmark=FEM-locking-tri6 -->
<!-- test: file=files/xslope_griffiths1.xlsx, type=fem_ssrm, expected_fs=1.379, element_type=quad8, target_size=5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, f_stand=1.375, f_fail=1.3828125, check=edges, expected_elements=232, expected_nodes=765, benchmark=FEM-locking-quad8 -->
<!-- test: file=files/xslope_griffiths1.xlsx, type=fem_ssrm, expected_fs=1.402, element_type=quad9, target_size=5, tolerance=0.01, f_min=1.0, f_max=2.0, criterion=non_convergence, f_stand=1.3984375, f_fail=1.40625, check=edges, expected_elements=232, expected_nodes=987, benchmark=FEM-locking-quad9 -->

Use quadratic elements for every stress analysis, whether a single trial or a strength-reduction
search; tri6 is the default. Linear elements lock, and the only place for them is a seepage
analysis, where the unknown is a scalar head and nothing can lock. The
[mesh page](mesh.md#element-choice-for-fem-analyses) covers the choice among the three quadratic
types and how the midside nodes are added.

## Structural elements

XSLOPE supports two kinds of one-dimensional structural element embedded in the 2D soil mesh. Bonded
reinforcement and piles share nodes with the surrounding soil elements and participate in the viscoplastic
iteration through body-force corrections; [jointed sheets](../reinforcement/fem.md#two-ways-to-represent-a-sheet)
couple to the soil through interfaces instead.

For a member of length $L$, $A$ is its cross-sectional area and $I$ its second moment of area;
$E$ is the member's Young's modulus, not the soil's.

- **[Soil Reinforcement](../reinforcement/fem.md)**: geotextiles, soil nails and ground anchors as
  tension-only truss elements with axial stiffness $EA/L$, on every node of the soil edge they lie
  on — including the failure modes (perfectly
  plastic pullout, peak-residual softening, brittle rupture) and typical material properties.

- **[Piles and Concrete Piers](../piles/fem.md)**: beam elements carrying both axial stiffness ($EA/L$) and
  lateral bending stiffness ($12EI/L^3$), and — unlike reinforcement — both tension and compression.
  Pile nodes carry a rotational DOF as well as their two translations; other nodes carry only the
  translations. See the [mixed DOF system](../piles/fem.md#mixed-dof-system).

Structural properties are **not reduced** during strength reduction; only soil $c$ and $\tan\phi$
are. The factor of safety is therefore the margin in the soil strength, given the structural
elements as designed.

Bonded reinforcement and pile lines are embedded in the same mesh, so their 1D elements are edges of the
soil elements around them and every 1D node is a soil node. That coupling makes their discretization
a mesh question rather than a per-member one: refining a member means refining the soil it transfers
its load to. A line enters the mesh as its two endpoints, subdivided at the 1D element size — its
capacity, and the law behind it, are read by the solver and never decide the discretization. The
**1D element size** on the main sheet sets it, blank to mesh them at the global target size like everything else. A stated size
is applied as a graded band around the lines, so the structural elements and the soil sharing their
nodes both come back at that size and grow back to the target away from them, and a member can be
discretized finely without a finer mesh across the whole section. It only ever refines: a value at
or above the target size cannot coarsen the lines and is ignored.

The [FEM-2 reinforced slope](../tutorials/fem02_reinforcement.md) below is meshed for this
illustration at a soil target size of 5 ft and a 1D element size of 2.5 ft. The upper panel shows
the whole mesh; the lower panel enlarges two reinforcement layers. Both have equal aspect.

![FEM-2 whole mesh and two reinforcement layers sharing soil nodes](images/fem_structural_meshes.png){width=800}

The red members follow soil-element edges; their nodes sit on soil corners and midsides.
A few rows of smaller elements follow each layer, grading back to the larger soil target size.

The [Solver](solver.md) page describes how one trial at a reduced strength is
iterated and decided, how the search over $F$ finds the factor of safety, and the
settings that control both.

## Visualization of results

Results are drawn as panels of the deformed mesh, strain and stress fields, displacement vectors,
the displacement-vs-F curve and the pore pressure the solver used; `plot_fem_results()` stacks the
ones named in `plot_type`:

| Plot Type | Description |
|-----------|-------------|
| `deformation` | Deformed mesh over a dashed light outline of the original extent. Viscoplastic displacements (total minus elastic) are used when available, so the panel shows the failure mechanism rather than gravity settlement. With a captured at-failure field the title reads "…at Failure". The exaggeration is auto-sized so the maximum deformation is about `deform_percent` of the mesh height, measured on the field actually drawn. |
| `shear_strain` | Viscoplastic maximum shear strain contours — the most useful panel for identifying the mechanism, since high shear strain reveals the failure surface with no prior assumption about its shape or location. Falls back to total shear strain when viscoplastic data is unavailable. |
| `displace_vector` | Displacement vectors at corner nodes, viscoplastic where available. Vectors below a threshold fraction of the maximum are hidden to reduce clutter. |
| `displace_mag` | Displacement magnitude contours. |
| `stress` | Von Mises stress contours with yielded elements highlighted. |
| `strain` | Von Mises equivalent strain contours from total strains. |
| `yield` | Mohr-Coulomb yield function contours; positive values are yielding. |
| `ssrm_curve` | Displacement vs F: the maximum displacement of every strength reduction trial against its factor, drawn from the run record passed as `ssrm_record` (see [Displacement vs F](#displacement-vs-f)). |
| `pore_pressure` | The pore pressure each element is given, from the piezometric line, the seepage solution or a pore pressure ratio. It is an input, the same at every $F$ (see [Pore pressure](#pore-pressure)). |

The default is `['deformation', 'shear_strain', 'displace_vector']`. The example below is the
non-circular problem from [FEM Samples](samples.md) Problem 1, where a thin weak clay layer controls
the mechanism:

![Slope with a weak clay layer](../tutorials/images/lem05_problem_sketch.png){width=1000}

The sand fill rests on a sand foundation over a thin soft-clay layer and dense sand;
the dashed limit-equilibrium surface runs along the clay layer.

The SSRM results below show the deformed mesh, the concentration of shear strain in the clay layer,
and the displacement vectors showing lateral sliding along it.

![non_circ_results.png](images/non_circ_results.png){width=1000}

The shear band follows the weak layer, and the vectors show the ground above it sliding outward.

Common options:

- `fs` — the SSRM factor of safety. When it differs at display rounding from the $F$ the field was
  rendered at, the titles name both.
- `failure_solution` — the at-failure field captured by `solve_ssrm()`
  (`result['failure_solution']`). Supplied, it is what the panels draw.
- `field_state` — which field every panel renders when `failure_solution` is given: `'failure'`
  (default) or `'converged'`, so a multi-panel figure never mixes states.
- `show_original` — the original-mesh reference on the deformation panel: `'outline'` (default),
  `'mesh'` for the full light grid, or `False`.
- `deform_scale` / `deform_percent` — an explicit exaggeration factor, or the target deformation as
  a percentage of mesh height when the factor is auto-sized (default 15). The auto factor has no floor: a field that has already moved further than that percentage is drawn at a factor below 1.
- `deformed_color` — color of the deformed grid (default black).
- `show_mesh` — mesh lines where the mesh *is* the content: the deformation panel's grid and the
  vector panel's edge context. It does **not** overlay edges on the filled-contour panels; that is
  `mesh_on_fields` (default `False`), kept separate because element edges muddy a filled field.
- `color_by_magnitude` / `vector_cmap` — color the displacement arrows by $|\mathbf{u}|$ with a colorbar
  instead of the default solid black.
- `cmap`, `cbar_shrink` — the shear-strain color ramp and the colorbar length.
- `vmin` / `vmax` — the ends of the shear-strain color scale (default `None`, the field's own
  range). Strains beyond them are drawn in the end color, with an arrow on the colorbar at that
  end. Set `vmax` when one local concentration leaves the rest of the slip surface pale.
- `material_boundaries` — draw the boundaries between material zones as thin dark lines on every
  section panel, on the deformed mesh in the `deformation` panel (default `False`).
- `show_reinforcement` (default `True`), `label_elements`, `figsize` (default `(12, 8)`),
  `save_png`, `save_dxf`, `dpi` (default 300).
- `ssrm_record` — the run the `ssrm_curve` panel is drawn from: `solve_ssrm()`'s result, or
  `import_fem_meta(stem)` for a saved run.

A typical SSRM call passes the captured at-failure field so the panels show the collapse mechanism,
and the run itself for the fourth panel:

```python
plot_fem_results(fem_data, result['last_solution'],
                 plot_type=['deformation', 'shear_strain', 'displace_vector', 'ssrm_curve'],
                 fs=result['FS'],
                 failure_solution=result.get('failure_solution'),
                 ssrm_record=result,
                 save_png=True)
```

A single plot type may be given as a string rather than a list:

```python
plot_fem_results(fem_data, solution, plot_type='shear_strain')
```

### Displacement vs F

The `ssrm_curve` panel plots each trial's largest displacement against its strength reduction
factor $F$. It is also available as `xslope.plot_fem.plot_ssrm_curve(ax, record)`.

The [FEM-1 embankment](../tutorials/fem01_strength_reduction.md) gives the curve below:

![FEM-1 embankment displacement curve](images/fem01_ssrm_curve.png){width=800}

Each filled point is a trial in which the slope came to rest, and its displacement grows as the
strength is reduced. The open markers to the right of the shaded band are the trials the slope
could not stand, drawn where each was when it was stopped, and the one nearest the band sets its
top. The band is the final bracket between the last standing trial and the first failed one,
and the factor of safety is its midpoint. On this slope the displacement rises sharply just
before the band; that is common, but a slope can also creep steadily toward failure, as the next
example shows.

A top trial still slowing when the iteration limit comes is left undecided, and the plot reports
"FS ≥" the last standing trial because no failure was shown. Raise the iteration limit with the
[Continue option](solver.md#creep-trend) to decide it.

### Pore pressure

The pore pressure each element is given can be drawn so the water can be checked before a run,
and before the result is trusted. It is an input, not a result, and needs no solution: in Studio it
is the **Pore pressure** option of the [FEM · Mesh view](../studio/analysis.md#finite-element-fem),
and in Python it is `plot_fem_data(fem_data, pore_pressure=True)`, which draws it on the mesh with
the supports and loads, or `xslope.plot_fem.plot_pore_pressure(ax, fem_data)` on its own. The
`pore_pressure` plot type of `plot_fem_results` draws it too.

Each material takes its pore pressure from its own source: the piezometric line, the seepage
solution or a pore pressure ratio $r_u$, or it carries none. The plot contours each material on its
own, so where a material with water meets one without, the plot shows the step instead of a ramp
across the boundary. Pressures below zero are used as zero, and ground with no pore pressure is
white, marked **Dry** at the low end of the color bar. The default color ramp is BGYR, and a
contour interval can be set in place of the default twenty levels.

In the [non-circular sample](samples.md) the soft clay is analyzed with its undrained strength, so it
carries no pore pressure, between two sand layers below the piezometric line (blue):

![Pore pressure in the non-circular sample](images/fem_ov_pore_pressure_layers.png){width=800}

With a seepage solution the plot stops at the phreatic surface, drawn in black as in the seepage
results. In the Johnson Reservoir dam the water drops through the core to a low phreatic surface in
the downstream shell:

![Pore pressure in the Johnson Reservoir dam](images/fem_ov_pore_pressure_seepage.png){width=800}

In an element the phreatic surface cuts, the solver interpolates nodal pressures that were already
set to zero above the surface, so it gives a small pressure just above it. On this dam's mesh that
is at most about 1 ft of water.

## Exported files

A solve is expensive, so its results are saved to disk: the stresses, strains and displacements
at every node and element, the captured failure mechanism, and the forces in any reinforcement or
piles. From these files a solution can be reloaded and re-plotted, read into a report or a
spreadsheet, or checked against another program, without solving again. Every output file takes
the input file's name as its stem. The mesh is written when it is generated; the results are
written after a solve by `export_fem_solution(fem_data, solution, output_stem)`, as a pair of
CSVs holding the nodal and element results. An SSRM run that captured its failure mechanism
writes a second pair for that snapshot, with a small metadata file; a model with reinforcement or
piles writes a further CSV for each. The files are:

| File | Description |
|------|-------------|
| `*_mesh.json` | Finite element mesh definition used by the analysis, so the mesh can be reused. |
| `*_fem_nodes.csv` | One row per node containing displacement results. |
| `*_fem_elements.csv` | One row per 2D element containing stress, strain, and yielding results. |
| `*_fem_meta.json` | The run record: the factor of safety, the options and criterion, the final bracket, and every strength reduction trial with its verdict and maximum displacement, which the Displacement vs F plot is drawn from after a reload (`import_fem_meta(stem)`). |
| `*_fem_reinf.csv` | One row per reinforcement 1D element: ids, endpoints, axial force, capacities, the cap the solve enforced, mobilization, and failure flags. |
| `*_fem_piles.csv` | One row per pile beam element: ids, endpoints, axial/shear forces, end moments, structural capacities, and yield flags. |
| `*_fem_failure_nodes.csv` | At-failure nodal displacements, same columns as `*_fem_nodes.csv`. |
| `*_fem_failure_elements.csv` | At-failure element results, same columns as `*_fem_elements.csv`. |
| `*_fem_failure_reinf.csv` | At-failure reinforcement results, same columns as `*_fem_reinf.csv`. |
| `*_fem_failure_piles.csv` | At-failure pile results, same columns as `*_fem_piles.csv`. |
| `*_fem_failure_meta.json` | Scalar metadata for the at-failure snapshot, including its trial strength reduction factor. |

Each is written only when the corresponding data exists, so a model without reinforcement, piles or
a captured mechanism simply omits those rows.

**Output units.** XSLOPE never converts units; when the model declares a unit system (the **Units**
selector on the main sheet) it labels the result colorbars and writes a `# units:` header into the
exported CSVs with that system's units, and leaves an undeclared model's output unchanged.

### Mesh file contents

The mesh file records nodal coordinates, connectivity and material assignments for the 2D domain
and any 1D structural elements.

| Field | Description |
|-------|-------------|
| `nodes` | Node coordinates. |
| `elements` | Element connectivity. |
| `element_types` | Number of active nodes in each element. |
| `element_materials` | Material id assigned to each 2D element. |
| `elements_1d` | 1D reinforcement or pile element connectivity, when present. |
| `element_types_1d` | Number of active nodes in each 1D element, when present. |
| `element_materials_1d` | Reinforcement or pile line id for each 1D element, when present. |

### Nodal results columns

The nodal results locate each node and give its total and viscoplastic displacement.

| Column | Description |
|--------|-------------|
| `node_id` | 1-based node number. |
| `x`, `y` | Node coordinates. |
| `u_x`, `u_y`, `u_mag` | Total displacement components and magnitude. |
| `u_x_vp`, `u_y_vp`, `u_mag_vp` | Viscoplastic displacement (total minus elastic) components and magnitude. |

### Element results columns

The element results describe the stress, strain and yield state within the 2D domain.

| Column | Description |
|--------|-------------|
| `element_id` | 1-based element number. |
| `material_id` | Material id assigned to the element. |
| `x_centroid`, `y_centroid` | Element centroid coordinates. |
| `sigma_x`, `sigma_y`, `tau_xy` | Average element stresses. |
| `sigma_vm` | Von Mises stress. |
| `eps_x`, `eps_y`, `gamma_xy` | Average element strains. |
| `max_shear_strain` | Maximum shear strain from the strain state. |
| `vp_shear_strain` | Viscoplastic maximum shear strain. |
| `plastic` | Whether the element yielded. |
| `yield_function` | Mohr-Coulomb yield function for the final stress state. |

### Reinforcement results columns

For reinforcement, the results pair each element's axial force with its capacity and softening state.
The line's peak tensile capacity is $T_{max}$ and its entered residual capacity is $T_{res}$.

| Column | Description |
|--------|-------------|
| `element_id` | Global 1D element index. |
| `line_id` | 1-based reinforcement line id. |
| `x_start`, `y_start`, `x_end`, `y_end` | Element endpoint coordinates. |
| `axial_force` | Axial (tensile) force carried by the element. |
| `t_allow` | Allowable tensile capacity (reduced toward the ends by the pullout ramp). |
| `t_res` | Residual tensile capacity after softening: the smaller of the $T_{res}$ entered for the line and the capacity the embedment develops at that element. Zero only where the line's $T_{res}$ is zero — brittle rupture. Blank where the line declares no $T_{res}$ and so never softens. |
| `mobilization` | Ratio of axial force to allowable capacity. |
| `failed`, `softened` | Whether the element reached its capacity, and whether it dropped to residual. |

These two flags, together with whether the elements at capacity sit inside a pullout ramp or out on the
$T_{max}$ plateau, are what the line's reported state is built from — *within capacity*, *near capacity*,
*pullout*, *yielded*, *softened*, *ruptured* or *inactive*, defined in
[The state of a line](../reinforcement/fem.md#the-state-of-a-line).

### Pile results columns

For piles, the results include axial and lateral forces, bending moments and the capacity flags
and plastic rotations that describe yielding.

| Column | Description |
|--------|-------------|
| `pile_index` | 0-based pile element index (the order used by the pile-force arrays and colorbar). |
| `element_id` | Global 1D element index. |
| `line_id` | 1-based pile line id. |
| `x_start`, `y_start`, `x_end`, `y_end` | Element endpoint coordinates. |
| `axial_force`, `shear_force` | Axial and lateral forces in the element. |
| `moment_1`, `moment_2` | Bending moments at the element's two nodes. |
| `v_cap`, `m_cap` | Structural shear and moment capacity per unit width (`inf` when uncapped). |
| `plastic_rotation_1`, `plastic_rotation_2` | Plastic hinge rotation at the element's two nodes (zero where no hinge formed). |
| `yielded_shear`, `yielded_moment`, `yielded` | Capacity flags. |

## References

Dawson, E.M., Roth, W.H., & Drescher, A. (1999). Slope stability analysis by strength reduction. *Géotechnique*, 49(6), 835-840.

Griffiths, D.V., & Lane, P.A. (1999). Slope stability analysis by finite elements. *Géotechnique*, 49(3), 387-403.

Hammah, R.E., Yacoub, T.E., Corkum, B., & Curran, J.H. (2005). *The shear strength reduction method
for the generalized Hoek-Brown criterion*. Proc. 40th U.S. Symposium on Rock Mechanics
(ARMA/USRMS), Paper 05-810.

Smith, I.M., & Griffiths, D.V. (2004). *Programming the Finite Element Method* (4th ed.). John Wiley & Sons.
