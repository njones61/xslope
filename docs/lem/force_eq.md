# The Force Equilibrium Method

The force equilibrium method is a common method used to analyze the stability of slopes. It works for both circular 
and non-circular surfaces. It satisfies the force equilibrium equations for each slice, but it does not satisfy the 
moment equilibrium equations. There are several variations of the force equilibrium method, depending on the 
assumptions used for the side force inclination. In **xslope**, two variations of the force equilibrium method are 
supported: the **Lowe and 
Karafiath** method and the **US Army Corps of Engineers** method. Both methods use the same equations, but they differ in 
the side force assumptions. Because they satisfy force but not moment equilibrium, the computed factor of safety depends on the assumed side-force inclination and can be inaccurate — too high or too low — so these methods are best used for comparison, with a complete-equilibrium method such as Spencer preferred for design (see [Conventions and Limitations](#conventions-and-limitations) below).

## Forces Acting on the Slice

To formulate the force equilibrium equations, consider the following slice diagram:

![slice_ex.png](images/slice_ex.png){width=350px }

Note that the side forces are defined by the vertical ($X_i$) and horizontal ($E_i$) components of the force acting on 
the slice. The side forces can also be defined by the magnitude ($Z_i$) and the angle of inclination ($\theta_i$) of 
the force as follows:

![slice_ztheta.png](images/slice_ztheta.png){width=350px }

The shear force ($S$) acting on the bottom of the slice is the mobilized shear strength of the soil, which is equal to:

>>$S = \tau_m  \Delta \ell$

where $\tau_m$ is the mobilized shear strength of the soil and $\Delta \ell$ is the length of the slice. The mobilized shear strength is equal to:

>>$\tau_m = \dfrac{c + (\sigma-u)\tan\phi}{F}$
 
>>$\tau_m = c_m + \sigma' \tan\phi_m$

where:

- $c$ = the cohesion of the soil
- $c_m$ = the mobilized cohesion of the soil = $c/F$
- $\sigma$ = the normal stress acting on the slice
- $\sigma'$ = the effective normal stress acting on the slice = $\sigma - u$
- $u$ = the pore water pressure acting on the slice
- $\phi$ = the angle of internal friction of the soil
- $\tan\phi_m$ = the mobilized friction of the soil = $\tan\phi/F$
- $F$ = the factor of safety

Inserting $\tau_m$ into the equation for $S$ gives:

>>$S = \left[c_m + (\sigma')  \tan\phi_m\right]  \Delta \ell$

>>$S = c_m  \Delta \ell + N'  \tan\phi_m$

where:

>>$N'$ = the effective normal force acting on the slice = $\sigma'  \Delta \ell$

>>$N$ = the total normal force acting on the slice = $N' + u \Delta \ell$

## Solving for Unknown Forces

To satisfy force equilibrium, we need to solve for the unknown forces acting on each slice. The ultimate goal is to solve for the factor of safety, F. However, the mobilized shear strength ($c_m$ and $\tan \phi_m$) is a function of the factor of safety. Therefore, we first assume a value for the factor of safety and then solve the equilibrium equations for all slices. If the forces balance, we are done. If not, we adjust the factor of safety and repeat until balance is achieved. Also, the side force inclination ($\theta$) is required for all slice boundaries. There are a number of methods for 
establishing the side force inclination. These methods will be reviewed below. For now, we will assume we have a value for the side force inclinations.

So our next step is to use the force equilibrium equations to solve for the unknown forces acting on each slice. We do this by starting on the bottom slice (slice 1) and working our way up to the top slice (slice n). For the first slice, we have:

![slice_fe_left.png](images/slice_fe_left.png){width=400px }


The unknowns in this case are the normal force ($N'$) and magnitude of the side force ($Z_{i+1}$). We do know the side 
force inclination ($\theta_{i+1}$). So we have two equations: $\sum F_x = 0$ and $\sum F_y = 0$ and two unknowns. After 
solving for the unknowns, we proceed to the next slice:

![sclice_fe_next.png](images/sclice_fe_next.png){width=700px }

The side force on the left side ($Z_{i-1}$) is known from the previous slice. The side force on the right side ($Z_
{i+1}$) is unknown. The effective normal force ($N'$) is also unknown. So again, we have two equations and two unknowns. 

We can continue this process until we reach the top slice:

![slice_fe_last.png](images/slice_fe_last.png){width=400px }

At this point, there is no side force on the right side, so we have two equations and one unknown ($N'$), if both 
equilibrium equations are balanced (no residual forces), then the factor of safety is correct. If not, we need to adjust the factor of safety and repeat the process.

## Matrix Solution for Unknown Forces

As shown in the previous section, we need to solve for two unknowns at each slice. For the general case, we can set up equations to solve for the unknowns as follows. First, we sum forces in the x-direction:

>>$\sum F_x = 0 \Rightarrow \left[c_m \Delta \ell + N'  \tan(\phi_m)\right]  \cos(\alpha) - (N' + u \Delta \ell)  \sin(\alpha) + Z_{i}
>   \cos(\theta_i) - Z_{i+1}  \cos(\theta_{i+1}) = 0$

>>$c_m \Delta \ell   \cos(\alpha) + N'  \tan(\phi_m)  \cos(\alpha) - N'  \sin(\alpha) - u \Delta \ell  \sin(\alpha) - + Z_{i}  cos
> (\theta_{i}) - Z_
> {i+1}  \cos(\theta_{i+1}) = 0$

>>$c_m \Delta \ell   \cos(\alpha) + N' \left[\tan(\phi_m) \cos(\alpha) - \sin(\alpha)\right] - u \Delta \ell \sin(\alpha) + Z_{i}
>  \cos
> (\theta_{i}) - Z_{i+1} \cos(\theta_{i+1}) = 0$

Rearranging in terms of our two unknowns ($N'$ and $Z_{i+1}$) gives:

>>$N' \left[\tan(\phi_m) \cos(\alpha) - \sin(\alpha)\right] - Z_{i+1} \cos(\theta_{i+1}) = - c_m \Delta \ell  \cos(\alpha) + u 
> \Delta \ell \sin(\alpha) - Z_{i} \cos(\theta_i)   \qquad (1)$

Likewise, we can sum forces in the y-direction:

>>$\sum F_y = 0 \Rightarrow \left[c_m \Delta \ell + N' \tan(\phi_m)\right] \sin(\alpha) + (N' + u \Delta \ell) \cos(\alpha) - 
> W + Z_{i} \sin(\theta_{i}) - Z_{i+1} \sin(\theta_{i+1}) = 0$

>>$c_m \Delta \ell  \sin(\alpha) + N' \tan(\phi_m) \sin(\alpha) + N' \cos(\alpha) + u \Delta \ell \cos(\alpha) - W + Z_{i} sin
> (\theta_{i}) - 
> Z_{i+1} \sin(\theta_{i+1}) = 0$

>>$c_m \Delta \ell  \sin(\alpha) + N' \left[\tan(\phi_m) \sin(\alpha) +  \cos(\alpha)\right] + u \Delta \ell \cos(\alpha) - W + 
> Z_{i} \sin
> (\theta_{i}) - Z_{i+1} \sin(\theta_{i+1}) = 0$

Rearranging in terms of our two unknowns ($N$ and $Z_{i+1}$) gives:

>>$N' \left[\tan(\phi_m) \sin(\alpha) + \cos(\alpha)\right] - Z_{i+1} \sin(\theta_{i+1}) = -c_m \Delta \ell  \sin(\alpha) - u\Delta \ell \cos(\alpha) + W - Z_{i} \sin(\theta_{i})   \qquad (2)$ 

Now we can take equations (1) and (2) and rearrange them into a matrix form. We can write the two equations as:

>>$Ax = b$

where:

- $A$ is a 2x2 matrix of coefficients
- $x$ is a 2x1 vector of unknowns
- $b$ is a 2x1 vector of constants

The matrix $A$ is given by:

>>$A = \begin{bmatrix}\tan(\phi_m) \cos(\alpha) - \sin(\alpha) & -\cos(\theta_{i+1})\\tan(\phi_m) \sin(\alpha) + \cos(\alpha) & -\sin(\theta_{i+1})\end{bmatrix}    \qquad (3)$

The vector $x$ is given by:

>>$x = \begin{bmatrix}N'\\Z_{i+1}\end{bmatrix}   \qquad (4)$

The vector $b$ is given by:

>>$b = \begin{bmatrix}- c_m \Delta \ell  \cos(\alpha) + u \Delta \ell \sin(\alpha) - Z_{i} \cos(\theta_{i})\\-c_m \Delta \ell  \sin(\alpha) - u\Delta \ell \cos(\alpha) + W - Z_{i} \sin(\theta_{i})\end{bmatrix}   \qquad (5)$

Solving this 2x2 system gives $N'$ and $Z_{i+1}$ in closed form. Because $b$ depends on the incoming side force $Z_i$ linearly, the outgoing side force is an affine function of the incoming one, $Z_{i+1} = p_i + q_i Z_i$, with $p_i$ and $q_i$ built from the entries of $A$ and $b$. That makes the slice sequence a linear recurrence, which **xslope** evaluates for all slices at once from cumulative products and sums rather than inverting a matrix slice by slice.

## Complete Formulation

For a complete implementation of the Force Equilibrium method, we need to consider additional forces acting on the slice. The full set of forces are shown in the following figure:

![slice_fe_complete.png](images/slice_fe_complete.png){width=400px}

where:

>$D$ = distributed load resultant force <br>
$\beta$ = inclination of the distributed load (perpendicular to slope) <br>
$k_hW$ = horizontal seismic force for pseudo-static seismic analysis <br>
$k_vW$ = vertical seismic force, positive downward <br>
$c.g.$ = center of gravity of the slice <br>
$P$ = reinforcement force at point $r$ on the base of the slice, at angle $\psi$ from horizontal ($\psi$ = the direction of the slip surface where the line crosses it for tangent/flexible reinforcement, the default; $\psi$ = the line's own inclination for axial/rigid reinforcement) <br>
$T$ = tension crack water force <br>
$H$ = pile/pier force at point $e$ on the failure surface <br>
$\theta_p$ = angle of pile force from horizontal (positive = counterclockwise/upward) <br>
$L$ = line load at point $f$ on the top of the slice, at angle $\delta$ from horizontal (default $-90°$ = straight down) <br>

Each of these forces is described in detail in the [Ordinary Method of Slices (OMS)](oms.md) section. The forces $D$, $k_hW$, $k_vW$, $P$, $T$, $H$, and $L$ are included in the Force Equilibrium method as follows. Because the force-equilibrium method resolves each external force into global horizontal and vertical components, the generalization from tangent to axial reinforcement is immediate: $P\cos(\alpha)$ and $P\sin(\alpha)$ simply become $P\cos(\psi)$ and $P\sin(\psi)$. When Appl = Active (the default) $P$ is not divided by $F$; when Passive, the $P$ terms are divided by $F$ together with the soil strength ($c_m$, $\tan\phi_m$).

Once again, we begin by summing forces in the x-direction, but now we include the additional forces. The pile force $H$ at angle $\theta_p$ has a horizontal component $H \cos \theta_p$ that resists sliding (same direction as the reinforcement horizontal component $P \cos \psi$), and the line load contributes $L \cos \delta$ (zero for a straight-down load):

>>$\sum F_x = 0 \Rightarrow \left[c_m \Delta \ell + N' \tan (\phi_m)\right] \cos (\alpha) + P \cos (\psi) + H \cos \theta_p + L \cos \delta - (N' + u \Delta \ell) \sin (\alpha) + Z_{i} \cos (\theta_i) - Z_{i+1} \cos (\theta_{i+1}) + D \sin \beta - k_hW - T = 0$

>>$c_m \Delta \ell \cos (\alpha) + N' \tan (\phi_m) \cos (\alpha) + P \cos (\psi) + H \cos \theta_p + L \cos \delta - N' \sin (\alpha) - u \Delta \ell \sin (\alpha) + Z_{i} \cos (\theta_i) - Z_{i+1} \cos (\theta_{i+1}) + D \sin \beta - k_hW - T= 0$

>>$c_m \Delta \ell \cos (\alpha) + N' \left[\tan (\phi_m) \cos (\alpha) - \sin (\alpha)\right] + P \cos (\psi) + H \cos \theta_p + L \cos \delta - u \Delta \ell \sin (\alpha) + Z_{i} \cos (\theta_i) - Z_{i+1} \cos (\theta_{i+1}) + D \sin \beta -k_hW -T  = 0$

Rearranging in terms of our two unknowns ($N'$ and $Z_{i+1}$) gives:

>>$N' \left[\tan (\phi_m) \cos (\alpha) - \sin (\alpha)\right] - Z_{i+1} \cos (\theta_{i+1}) = - c_m \Delta \ell \cos (\alpha) - P \cos (\psi) - H \cos \theta_p - L \cos \delta + u \Delta \ell \sin (\alpha) - Z_{i} \cos (\theta_i) - D \sin \beta + k_hW + T   \qquad (6)$

It should be noted that the tension crack water force ($T$) only applies to right side of the top slice on a left-facing slope. For a right-facing slope, the tension crack water force is applied to the left side of the top slice and would act in the opposite direction. Therefore, the sign on $T$ would be negative in that case.

Likewise, we can sum forces in the y-direction. The pile force has a vertical component $H \sin \theta_p$ (upward for positive $\theta_p$), which acts in the same direction as the reinforcement vertical component $P \sin \psi$; the line load contributes $L \sin \delta$ ($= -L$ for a straight-down load, i.e. it adds to the weight):

>>$\sum F_y = 0 \Rightarrow \left[c_m \Delta \ell + N' \tan (\phi_m)\right] \sin (\alpha) + P \sin (\psi) + H \sin \theta_p + L \sin \delta + (N' + u \Delta \ell) \cos (\alpha) - W(1 + k_v) + Z_{i} \sin (\theta_{i}) - Z_{i+1} \sin (\theta_{i+1}) - D \cos \beta = 0$

>>$c_m \Delta \ell \sin (\alpha) + N' \tan (\phi_m) \sin (\alpha) + P \sin (\psi) + H \sin \theta_p + L \sin \delta + N' \cos (\alpha) + u \Delta \ell \cos (\alpha) - W(1 + k_v) + Z_{i} \sin (\theta_{i}) - Z_{i+1} \sin (\theta_{i+1}) - D \cos \beta = 0$

>>$c_m \Delta \ell \sin (\alpha) + N' \left[\tan (\phi_m) \sin (\alpha) +  \cos (\alpha)\right] + P \sin (\psi) + H \sin \theta_p + L \sin \delta + u \Delta \ell \cos (\alpha) - W(1 + k_v) + Z_{i} \sin (\theta_{i}) - Z_{i+1} \sin (\theta_{i+1}) - D \cos \beta = 0$

Rearranging in terms of our two unknowns ($N'$ and $Z_{i+1}$) gives:

>>$N' \left[\tan (\phi_m) \sin (\alpha) +  \cos (\alpha)\right] - Z_{i+1} \sin (\theta_{i+1}) = -c_m \Delta \ell \sin (\alpha) - P \sin (\psi) - H \sin \theta_p - L \sin \delta - u\Delta \ell \cos (\alpha) + W(1 + k_v) - Z_{i} \sin (\theta_{i}) + D \cos \beta   \qquad (7)$

Now we can take equations (6) and (7) and rearrange them into a matrix form. We can write the two equations as:

>>$Ax = b$

The matrix $A$ is given by:

>>$A = \begin{bmatrix}\tan (\phi_m) \cos (\alpha) - \sin (\alpha) & -\cos (\theta_{i+1})\\\tan (\phi_m) \sin (\alpha) +  \cos (\alpha) & -\sin (\theta_{i+1})\end{bmatrix}   \qquad (8)$

The vector $x$ is given by:

>>$x = \begin{bmatrix}N'\\Z_{i+1}\end{bmatrix}   \qquad (9)$

The vector $b$ is given by:

>>$b = \begin{bmatrix}- c_m \Delta \ell \cos (\alpha) - P \cos (\psi) - H \cos \theta_p - L \cos \delta + u \Delta \ell \sin (\alpha) - Z_{i} \cos (\theta_i) - D \sin \beta + k_hW + T\\-c_m \Delta \ell \sin (\alpha) - P \sin (\psi) - H \sin \theta_p - L \sin \delta - u\Delta \ell \cos (\alpha) + W(1 + k_v) - Z_{i} \sin (\theta_{i}) + D \cos \beta\end{bmatrix}   \qquad (10)$

Note that $A$ and $x$ are the same as before, but $b$ has changed to include the additional forces. The two unknowns ($N'$ and $Z_{i+1}$) follow from the same closed-form recurrence described above.

Once again, care must be taken to ensure that the tension crack water force ($T$) is applied correctly based on the slope direction.

## Solving for the Factor of Safety

The factor of safety enters the slice equations only through the mobilized strength: a trial value of $F$ fixes $c_m = c/F$ and $\tan\phi_m = \tan\phi/F$, and the side force inclinations $\theta_i$ come from the chosen convention (see [Side Force Inclination Assumptions](#side-force-inclination-assumptions) below). Every coefficient in equations (6) and (7) is then known, and the slices are solved from left to right. Slice 1 starts with $Z_1 = 0$ — there is no soil to its left to push on it — and each slice contributes the effective normal force $N'$ on its base together with the side force $Z_{i+1}$ it passes to the next, so the side force is carried from slice 1 through to slice $n$ by the recurrence $Z_{i+1} = p_i + q_i Z_i$ set out above.

The sweep ends past the last slice, where there is likewise no soil left to push back, so the side force carried out of the far end must vanish. That leftover force, $Z_{n+1}$, is a function of the trial $F$ alone, and it is the residual the solution drives to zero:

>>$Z_{n+1}(F) = 0$

$Z_{n+1}(F)$ has more than one root on many surfaces. The recurrence divides by the determinant of $A$, which reduces to $\cos(\alpha_i - \theta_{i+1}) + \tan\phi_i \sin(\alpha_i - \theta_{i+1}) / F$ and vanishes at $F = -\tan\phi_i \tan(\alpha_i - \theta_{i+1})$ on any slice whose base is inclined more than $90°$ away from its side force. Each pole separates one root from the next, and only one root corresponds to a physically possible sliding mass. **xslope** scans $F$ from 0.05 to 10, brackets every sign change, and tests each root on three measures: the determinant stays clear of zero, the largest side force stays within the total driving load on the mass (its weight plus every applied load), and no more than half the slices carry base tension. A root standing more than twice below the moment-equilibrium factor of safety on the same slices (Bishop's on a circular surface, Spencer's on a non-circular one) is rejected as well, since these methods give values above the moment-equilibrium answer by construction. When the [tension cutoff](overview.md#tension-cutoff) has cracked the surface and the moment method has no solution on the slices that remain, its factor of safety before the crack is used instead. If the moment method still has no solution, the root is compared with Spencer's factor of safety, or with Janbu's if Spencer's method has none. If none of these methods can solve the surface, the root is rejected. Among the roots that remain, the one nearest the moment answer is reported, and the roots passed over are listed in the solution warnings with the measure each failed. Where none passes, the method reports that it has no admissible solution on the surface rather than substituting another method's. Tension in the side forces is reported rather than refused; see [Interslice tension](overview.md#interslice-tension).

**The whole-mass force balance.** Summing equation (6) over all $n$ slices telescopes the side force terms: the force $Z_i \cos\theta_i$ that leaves one slice enters the next, so every interior pair cancels, leaving only $Z_1 \cos\theta_1$ and $Z_{n+1} \cos\theta_{n+1}$. The first is zero by definition; the second is zero when the trial $F$ is the solution. What survives is horizontal force equilibrium of the entire sliding mass. As with equations (6) and (7), the support forces $P$ and $H$ below are written for Appl = Active, so they stand at full value; support designated Passive mobilizes with the soil and is divided by $F$, which moves those terms alongside $c_m$ and $\tan\phi_m$:

>>$\sum \left[ c_m \Delta \ell \cos\alpha + N' \tan\phi_m \cos\alpha + P \cos\psi + H \cos\theta_p + L \cos\delta + D \sin\beta \right] = \sum \left[ N' \sin\alpha + u \Delta \ell \sin\alpha + k_hW + T \right]   \qquad (11)$

The mobilized base shear and the horizontal components of the support and load forces stand on the left; the horizontal thrust of the base normal, the pore force, the seismic force and the tension crack water force stand on the right. As elsewhere on this page, $T$ contributes on the top slice only.

Substituting $c_m = c/F$ and $\tan\phi_m = \tan\phi/F$ and solving for the factor of safety gives the quotient form, with Passive support again carried in the numerator:

>>$F = \dfrac{\sum \left( c \Delta \ell + N' \tan\phi \right) \cos\alpha}{\sum \left[ N' \sin\alpha + u \Delta \ell \sin\alpha + k_hW + T - P \cos\psi - H \cos\theta_p - L \cos\delta - D \sin\beta \right]}   \qquad (12)$

Equation (12) is not a direct formula for $F$: the factor of safety is already inside the mobilized strength it was derived from, and $N'$ itself comes from the slice-by-slice solution at the trial $F$. It is the balance the converged solution satisfies — (11) and (12) hold at the root found above, not at an arbitrary trial $F$.

## Side Force Inclination Assumptions

The side force inclination is a critical parameter in the force equilibrium method. Two solution methods are 
supported in **xslope**:

### Lowe and Karafiath

The Lowe and Karafiath method assumes that the side force inclinations are equal to the average slope of ground 
surface and slip surface as defined by the top and bottom of the slice. 

!!! warning "Lowe-Karafiath on non-circular surfaces"
    Because the side-force inclination is tied to the **base slope**, the Lowe and Karafiath method is sensitive to the *shape* of a non-circular surface. Where the base steepens — typically the segment rising to the toe — the assumed interslice angle steepens with it, and the force balance can return an artificially **low** factor of safety. During an automated non-circular search this creates a spurious local minimum: the surface is drawn toward a near-vertical toe segment because that geometry keeps lowering the Lowe-Karafiath factor of safety (the more the toe steepens, the lower the FS), even though the surface is not physically realistic. The rigorous Spencer method, which solves for a single constant interslice angle from full force *and* moment equilibrium, is not affected in this way.

    xslope's non-circular search limits this with a base-angle cap (`max_base_angle`, default 65°, the active-wedge angle for φ ≈ 40°), which keeps the search off the near-vertical surfaces. Because Lowe-Karafiath surfaces still tend to reach that cap on irregular geometries, treat its result there as a rough check rather than the governing value, and prefer Spencer when the methods disagree. The cap does not affect circular surfaces, where the base slope varies smoothly and the assumption is well-behaved.

    For ordinary surfaces the Lowe-Karafiath assumption is well regarded: EM 1110-2-1902 (§C-4) — which describes it as the per-slice average of the ground-surface and shear-surface inclinations — judges it "better than" the single-line side-force assumptions and notes it is normally within about 10 percent of complete-equilibrium methods (Duncan & Wright 1980). The behavior above is the exception that arises only when an automated search is free to drive the base toward vertical, a case that typical-use guidance does not contemplate.

### US Army Corps of Engineers

The US Army Corps of Engineers method assumes the side-force inclinations are parallel to the slope. The figure
below (from EM 1110-2-1902) illustrates three such conventions; xslope implements the top and bottom ones:

![uscoe_theta.png](images/uscoe_theta.png){width=500px }

- **Convention #1** (top panel) — a single constant inclination parallel to a line connecting the bottom of the failure
  surface to the top of the failure surface (the crest-to-toe chord). This matches the "Corps of Engineers #1"
  option in commercial packages.
- **Convention #2** (bottom panel) — the inclination at each slice boundary is parallel to the ground surface
  at the top of that slice (the "Corps of Engineers #2" option).

Studio and the input template always use convention #2; there is no cell or control that selects the other one.
Convention #1 is reachable only from the Python API, through the `variant` argument of `corps`
(`corps(slice_df, variant=1)`).

The **middle panel** of the figure — all side forces parallel to the average embankment slope (a single straight
line from the crest to the toe of the slope) — is a third Corps convention that xslope does not currently support.
EM 1110-2-1902 (§C-4) notes that this average-embankment-slope assumption can yield unconservative (too-high)
factors of safety relative to complete-equilibrium methods such as Spencer.

Because xslope can drive its own non-circular search, a single fixed inclination (#1) can return a spuriously low
factor of safety on surfaces with steep segments — the search will seek out exactly those surfaces. The per-slice
ground-parallel inclination (#2) is robust to this, which is why it is the one Studio and the template run. Use
`variant=1` when you need to reproduce another code's "#1" result on a fixed surface.

Convention #2 is the default because of that robustness; it is not a conservative choice. The ground-parallel ("Corps #2")
convention systematically produces the **highest (least conservative)** factor of safety among xslope's methods —
typically a few percent to ~15% above Spencer. EM 1110-2-1902 cautions that methods which do not satisfy all
conditions of equilibrium "may involve significant inaccuracies and should be used only under the restricted
conditions described herein"; use a rigorous, complete-equilibrium method (Spencer) for design and report Corps for
comparison.

## Conventions and Limitations

The following apply to **both** the Lowe & Karafiath and Corps of Engineers methods, since they share xslope's force-equilibrium engine.

**Inter-slice inclination sign convention.** The force-equilibrium engine assembles slices from left to right with
a fixed sliding sense. Both Corps conventions and Lowe & Karafiath therefore take the inter-slice inclination from
the *signed* ground (or base) slope and negate it on right-facing slopes, so the computed factor of safety is the
same for a slope and its mirror image. (A force-equilibrium factor of safety differing from Spencer's — in either
direction — is expected given the side-force assumption, not a numerical error.)

**Limitation — undrained ($\phi = 0$) surfaces with a dominant vertical load.** Because the force-equilibrium
methods satisfy only horizontal force equilibrium, they are unreliable on $\phi = 0$ surfaces carrying a large
vertical load (for example a submerged slope with ponded water modeled as a distributed load). In that
configuration the horizontal force balance can be satisfied at a factor of safety several times larger than the
true value — the method returns a genuine but grossly non-conservative root, not a numerical failure, so it is not
caught by convergence checks. On the submerged $\phi = 0$ sample, evaluated on the model's own specified circle, the
Corps and Lowe & Karafiath factors of safety are three and nearly six times the moment-method value (Ordinary = Bishop
= Spencer, which coincide on a $\phi = 0$ circle); each searching for its own critical circle they still give values well
above it — see [sample problem 2](samples.md#2-submerged-slope). Use a moment-satisfying
method (Bishop, Spencer, Morgenstern-Price) for undrained or heavily surcharged slopes; the force-equilibrium
methods are appropriate for drained, frictional materials.

## References

- Lowe, J., and Karafiath, L. (1960). "Stability of earth dams upon drawdown." *Proceedings of the First Pan-American Conference on Soil Mechanics and Foundation Engineering*, Mexico City, Vol. 2, pp. 537–552.
- U.S. Army Corps of Engineers (2003). *Slope Stability*. Engineer Manual [EM 1110-2-1902](https://www.publications.usace.army.mil/Portals/76/Publications/EngineerManuals/EM_1110-2-1902.pdf), Department of the Army, Washington, DC.
- Duncan, J. M., Wright, S. G., and Brandon, T. L. (2014). *Soil Strength and Slope Stability*, 2nd ed. John Wiley & Sons, Hoboken, NJ.