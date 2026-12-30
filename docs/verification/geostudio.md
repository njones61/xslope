# GeoStudio (SLOPE/W) Verification Corpus

The [GeoStudio slope stability verification manual](https://files.seequent.com/GeoStudio/Manuals/Slope%20Stability%20Verification%20Manual.pdf)
(Seequent, 2025.2 edition) solves 47 two-dimensional problems with SLOPE/W (its separate 3D chapter verifies
SLOPE3D and is out of scope). Problems 2.1 to 2.9 come from the Association for Computer Aided
Design's (ACADS) 1989 review of slope stability programs (Donald & Giam 1989). Seven SEEP/W transient-seepage examples (T01–T07) and one SIGMA/W
strength-reduction example (SRS), from GeoStudio's example libraries rather than from the manual, are carried
at the foot of the table. Each row carries XSLOPE's results against the published values, a match dot
following the corpus-wide [scoring convention](index.md#how-the-match-dots-are-scored), and where a problem
is not fully built and verified one of the [shared status terms](index.md#status-terms).

## Methodology

- **Models.** Most problems are transcribed from the manual's coordinate-labeled figures and tabulated
  data; several are built instead from Seequent's own model files, read with the
  [GeoStudio importer](../usage/geostudio.md) and not redistributed here.
- **Vendor circles.** A file saved solved carries SLOPE/W's factor of safety for each trial surface it
  evaluated, so the rows built from one compare on SLOPE/W's own circles rather than on independent
  searches.
- **Janbu.** XSLOPE's Janbu carries the f₀ correction where SLOPE/W's "Janbu" column is the uncorrected
  force solution, so the two are never a same-method pairing.
- **Shared problems.** Most of these problems are also in the [Slide2 corpus](rocscience.md); where one is
  built there the row reads *covered* and links to it, and one XSLOPE input file serves both pages.
- **SEEP/W and SIGMA/W.** The SEEP/W rows are uncoupled transient-seepage runs, compared by total head at
  named points and save times against SEEP/W's own solved `node.csv`; the SIGMA/W row is a strength
  reduction compared with XSLOPE's [SSRM](ssrm.md). Their `.gsz` files are Seequent's and are not
  redistributed.

Full bibliographic details for the author-year citations on this page are on the shared
[References](references.md) page.


<div class="corpus-summary match" markdown>

| # | Match | Problem | Results | Notes |
|:---:|:-:|---|---|---|
| [2.1](#gs-2-1) | 🟢 | ACADS Simple Slope | Bishop 0.985 vs ACADS 1.00 (−1.5%) · vs Slide 0.987 (−0.2%) | |
| [2.2](#gs-2-2) | 🟢 | ACADS Tension Crack | Bishop 1.590 vs Slide 1.596 (−0.4%) · M-P 1.586 vs Slide 1.592 (−0.4%) | SLOPE/W reads higher and sits closer to the ACADS band — tension-crack water handling and search |
| [2.3](#gs-2-3) | 🟢 | ACADS Non-Homogeneous | Bishop 1.403 vs SLOPE/W 1.414 (−0.8%) · M-P 1.372 vs SLOPE/W 1.382 (−0.7%) | |
| [2.4](#gs-2-4) | 🟢 | ACADS Non-Homogeneous + Seismic | Bishop 1.013 vs SLOPE/W 1.02 (−0.7%) · M-P 0.987 vs SLOPE/W 0.989 (−0.2%) | |
| [2.5](#gs-2-5) | 🟢 | ACADS Talbingo Dam – Dry | All methods (infinite-slope mechanism) 1.955 vs SLOPE/W 1.951 (+0.2%) | |
| [2.6](#gs-2-6) | 🟢 | ACADS Talbingo – Specified Surface | Bishop 2.206 vs SLOPE/W 2.207 (0.0%) · M-P 2.299 vs SLOPE/W 2.299 (0.0%) | |
| [2.7](#acads-weak-layer) | 🟢 | ACADS Weak Layer | M-P 1.248 vs SLOPE/W M-P 1.261 (−1.0%) · Spencer 1.258 vs ACADS ≈ 1.26 (−0.2%) | |
| [2.8](#gs-2-8) | 🟢 | ACADS Weak Layer – Specified Surface | M-P 1.260 vs SLOPE/W 1.261 (−0.1%) | |
| [2.9](#gs-2-9) | 🟢 | ACADS External Loading | Spencer 0.724 vs the ACADS published band 0.67–0.81 (inside) · corrected Janbu 0.718 (inside) | search-sensitive. SLOPE/W's own Bishop 0.699 and M-P 0.689 are cross-method beside XSLOPE's Spencer and stay bare |
| [2.10](#gs-2-10) | <span class="nodata">⊘</span> | Lanester Embankment | | *planned* — the manual prints the pressure grid point by point, with coordinates |
| [2.11](#gs-2-11) | 🟢 | Arai & Tagyo Homogeneous | Bishop 1.404 vs SLOPE/W 1.417 (−0.9%) · M-P 1.401 vs SLOPE/W 1.414 (−0.9%) | |
| [2.12](#gs-2-12) | 🟢 | Arai & Tagyo Pore-Water Pressure | Bishop 1.113 vs Arai & Tagyo's own Bishop 1.138 (−2.2%) · vs Slide 1.118 (−0.4%) | SLOPE/W is the outlier of the four sources |
| [2.13](#gs-2-13) | 🟢 | Greco Layered Slope | Circular Spencer 1.430 vs SLOPE/W M-P 1.389 (+3.0%) | sits just above the Greco reference range |
| [2.14](#gs-2-14) | 🟢 | Greco Weak Layer | Noncircular Spencer 1.082 vs Greco 1.08 (+0.2%) · vs SLOPE/W Spencer 1.054 (+2.7%) | |
| [2.15](#gs-2-15) | 🟢 | Chen & Shao Frictionless Slope | Spencer 1.052 vs Chen & Shao 1.05 (+0.2%) · vs Slide 1.051 (+0.1%) | *covered* — [Slide2 VP25](rocscience.md#vp25) |
| [2.16](#gs-2-16) | 🟢 | Prandtl Bearing Capacity | Lowe & Karafiath 1.017 vs the closed-form 1.0 (+1.7%) · Spencer 1.043 vs the closed-form 1.0 (+4.3%) | *covered* — [Slide2 VP26](rocscience.md#vp26); XSLOPE's methods bracket the closed form (0.98–1.10), and the row is rated on the closest of them. The same file's SSRM solution returns ≈ 1.0, and SLOPE/W's own fully-specified M-P brackets the closed form from below |
| [2.17](rocscience.md#vp28) | 🟢 | [Chowdhury & Xu (1995)](https://doi.org/10.1016/0951-8320(94)00063-T), 5 examples | XSLOPE reproduces the ten cases on SLOPE/W's own imported circles, with Taylor σ_F within ≈ 1% of SLOPE/W's Monte Carlo | *covered* (3 of 10 cases built, with their reliability checked) |
| [2.18](#gs-2-18) | 🟢 | Borges & Cardoso Geosynthetic Emb. #2 | On SLOPE/W's own critical circle M-P 1.155 vs 1.171 (−1.4%) · vs Borges & Cardoso 1.15 (+0.4%) | |
| [2.19](rocscience.md#vp32) | 🟢 | Borges & Cardoso Geosynthetic Emb. #3 | Two fill stages on SLOPE/W's own solves: 1.220 vs 1.229 (−0.7%) · 0.982 vs 0.972 (+1.0%) | *covered*; identical materials and geometry (verified to <1 cm), and the vendor reinforcement-friction difference (39.6° vs 31.0°) is immaterial — the fully-embedded bar develops its full 200 kN/m either way; also [RS2 #24](rs2.md#rs2-24) |
| [2.20](rocscience.md#vp33) | 🟢 | Probabilistic – Syncrude Dike | Bishop 1.321 on Slide's circle vs Slide 1.305 (+1.2%) · vs El-Ramly et al. 1.31 (+0.8%) | *covered* (deterministic) |
| [2.21](rocscience.md#vp34) | 🟢 | Cannon Dam | M-P 2.384 vs Wolff & Harr 2.36 (+1.0%) · Spencer 2.423 vs Slide 2.383 (+1.7%) | *covered* |
| [2.22](#gs-2-22) | 🟢 | Cannon Dam #2 | All nine Hassan & Wolff fixed circles: Morgenstern-Price within 0.18% of SLOPE/W's own M-P · Bishop within 0.5% of Slide2 Table 35.2 on eight of nine · slice weight within 0.17% | nine fixed surfaces; the reliability side is *covered* under [Slide2 VP35](rocscience.md#vp35) |
| [2.23](#gs-2-23) | 🟢 | Li & Lumb – Reliability Index | Bishop 1.334 vs Hassan & Wolff 1.334 (0.0%) · β_ln 2.284 vs Hassan & Wolff 2.336 (−2.2%) | SLOPE/W instead searches for the minimum β across surfaces, so its β and FS are not on this surface |
| [2.24](#gs-2-24) | 🟢 | Tandjiria – Geosynthetic Reinforced Emb. | On SLOPE/W's own circles the imported geosynthetic reproduces its factor of safety to −0.27% (clay) and −0.64% (sand) | the reinforcement benchmark for the importer |
| [2.25](#gs-2-25) | 🟢 | Baker & Leshchinsky – Earth Dam | On Slide's circle Spencer 1.926 vs Slide 1.925 (+0.1%) · on Baker's surface 1.882 vs Baker & Leshchinsky 1.91 (−1.5%) | *covered* — [Slide2 VP42](rocscience.md#vp42) |
| [2.26](#gs-2-26) | 🟢 | Baker – Planar Homogeneous | Spencer / Janbu / M-P 1.352 vs SLOPE/W's own solve of the identical toe plane 1.352 (0.0%) · vs Baker ≈ 1.35 (+0.1%) | the fixed crest offset controls the answer |
| [2.27](#gs-2-27) | 🟢 | Sheahan – Amherst Soil Nails | Janbu 0.899 vs Slide 0.890 (+1.0%) · vs Sheahan & Ho's trial wedge 0.887 (+1.4%) | *covered* — [Slide2 VP47](rocscience.md#vp47) |
| [2.28](rocscience.md#vp48) | 🟢 | Sheahan – Clouterre Test Wall | On the 55° plane Janbu 0.991 vs Slide 0.989 (+0.2%) · vs Sheahan 0.989 (+0.2%) | *covered* |
| [2.29](rocscience.md#vp49) | 🟢 | Snailz – Reinforced Slope | Janbu (corrected) 1.469 vs Slide 1.479 (−0.7%) | *covered* |
| [2.30](#gs-2-30) | 🟢 | Snailz – Geotextile Layers | M-P / Spencer 1.576 vs SLOPE/W M-P 1.606 (−1.9%) · Janbu (corrected) 1.448 vs SNAILZ 1.46 (−0.8%) | |
| [2.31](#gs-2-31) | 🟢 | Zhu – Four Layer Slope | Spencer 1.294 vs SLOPE/W 1.299 (−0.4%) · M-P 1.304 vs SLOPE/W 1.310 (−0.5%) | wider spread on the Lowe and Corps side-force assumptions |
| [2.32](#gs-2-32) | 🟢 | Zhu & Lee – Heterogeneous Slope | Wet Spencer 1.180 vs Slide 1.189 (−0.8%) | |
| [2.33](#gs-2-33) | 🟢 | Priest – Rigid Blocks | M-P 1.049 vs SLOPE/W 1.049 (0.0%) · Janbu 1.049 vs Priest's hand calculation 1.049 (0.0%) | |
| [2.34](#gs-2-34) | 🟢 | Yamagami – Stabilizing Piles | Unreinforced Bishop 1.101 vs SLOPE/W 1.102 (−0.1%) · with piles 1.186 vs Yamagami 1.20 (−1.2%) | pile-force conventions differ program to program |
| [2.35](#gs-2-35) | 🟢 | Pockoski & Duncan – Tie-Back Wall | Bishop 1.142 vs Slide 1.147 (−0.4%) · Spencer 1.140 vs Slide 1.145 (−0.4%) · Spencer 1.140 vs SLOPE/W 1.135 (+0.4%) | *covered* — [Slide2 VP58](rocscience.md#vp58); SLOPE/W's own file solves Spencer only, so the SLOPE/W Bishop value is the one Pockoski & Duncan report |
| [2.36](#gs-2-36) | 🟢 | Pockoski & Duncan – Reinforcement | Lowe-Karafiath 0.596 vs Slide 0.588 (+1.4%) | *covered* — [Slide2 VP59](rocscience.md#vp59); under-designed, so every published factor of safety is below 1; SLOPE/W's own values are not paired (see the section) |
| [2.37](#gs-2-37) | 🟢 | Pockoski & Duncan – Soil Nails | Without the top nail: Spencer 1.010 vs SLOPE/W's own 1.000 (+1.0%) · vs Slide 1.009 (+0.1%) | *covered* — [Slide2 VP60](rocscience.md#vp60) |
| [2.38](#gs-2-38) | 🟢 | Loukidis – Seismic Coefficient | Spencer 1.001 in both cases vs SLOPE/W 1.00 (+0.1%) | |
| [2.39](#gs-2-39) | 🟢 | Loukidis – Seismic Coefficient #2 | Spencer FS 1.001 at the paper's k꜀ = 0.155 vs Loukidis 1.000 (+0.1%) | *covered* — [Slide2 VP63](rocscience.md#vp63); the `critical_kc` analysis also solves k꜀ directly, landing inside the paper's rigorous bounds |
| [2.40](#gs-2-40) | 🟢 | Rapid Drawdown – Walter Bouldin Dam | Spencer 1.048 vs the published DWW 1.04 (+0.8%) · vs SLOPE/W's Spencer 1.026 (+2.1%) · SLOPE/W's own model on its critical circle: Spencer 1.023 vs SLOPE/W 1.026 (−0.3%) | Duncan-Wright-Wong 3-stage |
| [2.41](#gs-2-41) | 🟢 | Rapid Drawdown – USACE Benchmark | Spencer 1.435 vs the published 1.44 (−0.3%) · Bishop 1.432 vs 1.44 (−0.6%) · SLOPE/W's own model on its critical circle: Spencer 1.434 vs SLOPE/W 1.461 (−1.8%) | Duncan-Wright-Wong 3-stage, on the specified circle; SLOPE/W's answer sits above USACE's and Slide2's |
| [2.42](#gs-2-42) | 🟢 | Rapid Drawdown – Pumped Storage Dam | Spencer 1.527 vs SLOPE/W 1.550 (−1.5%) · vs DWW 1.56 (−2.1%) · SLOPE/W's own model on its critical circle: M-P 1.538 vs SLOPE/W 1.550 (−0.8%) | Duncan-Wright-Wong 3-stage |
| [2.43](#gs-2-43) | 🟢 | Rapid Drawdown – Pilarcitos Dam | Spencer 1.044 vs Slide 1.043 (+0.1%) · vs DWW 1.05 (−0.6%) · SLOPE/W's own model on its critical circle: M-P 1.050 vs SLOPE/W 1.050 (0.0%) | Duncan-Wright-Wong 3-stage |
| [2.44](rocscience.md#vp75) | 🟢 | Probability – James Bay Case History | Bishop free search 1.424 vs Duncan & Wright 1.45 (−1.8%) · vs SLOPE/W 1.46 (−2.5%) | *covered* (deterministic); probabilistic case *blocked* — the 8 Bishop analyses are a pure spatial-averaging study differing *only* in a `SamplingDistance` (autocorrelation length): every-slice (0 m) / 30 / 40 / 50 / 80 / 100 m / none, over one set of plain σ's (marine-clay c σ = 8.14, lacustrine c σ = 8.65, fill γ and φ σ = 1). SLOPE/W's own results trace the variance-reduction curve directly: mean FS ≈ 1.46 throughout, **σ_F 0.065 → 0.215** and **PF 0 → 1.45%** as the averaging length grows. Only the "no spatial consideration" point-variance case (σ_F 0.215, PF 1.45%) is reproducible; the other seven vary a spatial-averaging length, and XSLOPE has no autocorrelation-length input — the same absence [Slide2 #33](rocscience.md#vp33) names |
| [2.45](#gs-2-45) | 🟢 | Eurocode 7 – Cutting in Clay | Spencer 1.173 vs SLOPE/W's Overdesign Factor 1.174 (−0.1%) · Bishop 1.172 vs 1.173 (−0.1%) | Design Approach 3 partial factors baked into the material |
| [2.46](#gs-2-46) | 🟢 | Eurocode 7 – Earth Dam | M-P free search 1.073 vs SLOPE/W's composite minimum 1.091 (−1.6%) · Bishop free search 1.075 vs Bishop 1.07 in *Smith's Elements of Soil Mechanics* (+0.5%) | DA1-C2 factors with pore pressures from XSLOPE's own finite-element seepage |
| [2.47](#gs-2-47) | <span class="nodata">⊘</span> | Compound Strength vs Anisotropic Function | | *blocked* — needs a dip-relative strength model |
| [T01](#seepw-t01) | 🟢 | SEEP/W – Simulating consolidation | Center excess pore pressure within 0.02 kPa of the Terzaghi closed form at 25 / 50 / 75% consolidation (t = 150 / 604 / 1460 s; 9.96 / 7.78 / 3.95 kPa) — 0.2% of the 10 kPa initial excess | saturated storage S<sub>s</sub>, where SEEP/W's ten exponential time steps lag the closed form at late time |
| [T02](#seepw-t02) | 🟢 | SEEP/W – Infiltration into dry soil | Wetted zone behind the front within 0.02 m of SEEP/W head at t = 46,800 s (0.3% of the 8 m suction step) | unsaturated storage C(ψ) and van Genuchten–Mualem k<sub>r</sub>(ψ) — the mid-front crossing sits 0.01 m deeper than SEEP/W's (lumped- versus consistent-mass front diffusion) |
| [T03](#seepw-t03) | 🟢 | SEEP/W – Rapid drawdown | Interior total head tracks SEEP/W within 0.001–0.079 m through the 30-day drawdown (0.01–1.0% of the 8 m drawdown); the published factor-of-safety-vs-time curve is reproduced at every saved step of both drawdown rates | both drawdown rates; the reference columns are the vendor's own solved `node.csv` field, read inside the element of SEEP/W's mesh that holds each station, and its solved minimum factor of safety per step |
| [T04](#seepw-t04) | 🟢 | SEEP/W – Leakage from pond with clay liner | Interior head within ±0.02 m of SEEP/W at the near-steady leaking state (0.3% of the 6.5 m pond head) · 0.07–0.12 m low mid-fill (1.8% at worst) | the residual is in the filling *rate*, on a problem whose timing the saturated-only storage convention governs outright |
| [T05](#seepw-t05) | 🟢 | SEEP/W – Mineral heap leaching | Head within 0.003 m of SEEP/W at the initial frame and 0.07 m at the high-rate near-steady, over the checked stations | specified-flux (Neumann) top boundary on a gravity-drained unsaturated column, the van Genuchten pair fitted to the vendor's conductivity table over the suctions the column reaches |
| [T06](#seepw-t06) | <span class="nodata">⊘</span> | SEEP/W – Infiltration into multi-layered system | The 14-layer infiltration leg needs a measured, non-steady per-layer initial condition no steady solve returns, and a unit-gradient (free-drainage) base boundary that is not in the solver's boundary-condition set. The drainage leg is hysteretic, and XSLOPE carries one retention curve per material. | *blocked* |
| [T07](#seepw-t07) | 🟢 | SEEP/W – GeoStudio-PEST Multistep Outflow | Column total head within 0.0004 m of SEEP/W's `node.csv` at every station and every reported stage — 0.4% of the 0.102 m the base suction is stepped through | stepped base suction through a time-varying head (plain-Dirichlet) series, carrying the vendor's own van Genuchten α, n and Mualem l read back out of its two tabulated curves |
| [SRS](#sigmaw-wall) | 🔴 | SIGMA/W – Slope stabilization with a sheet pile wall | No wall: SSRM 1.048 vs SIGMA/W SRS 1.025 (+2.2%) — with the same project's FE stability 1.035 (+1.3%) and Morgenstern-Price 1.033 (+1.5%) · with the wall: SSRM 1.691 vs SIGMA/W SRS 1.4 (+20.8%) | the like-for-like case without the wall agrees. Both published factors are readings of a stepped SRS run rather than solver outputs, and the wall case is read off a curve still rising where it is read. The wall's moment and shear reproduce the published shape and turning point at about four-fifths of the published peaks |

</div>

---

## Problem details

### 🟢 2.1 — ACADS Simple Slope {#gs-2-1}

The headline ACADS limit-equilibrium benchmark: a simple homogeneous 2:1 slope analyzed with a circular search against the ACADS accepted consensus.

**Input:** [xslope_acads_simple.xlsx](../lem/files/xslope_acads_simple.xlsx) · **Rocscience detail:** [VP1](rocscience.md#vp1)

![xslope_acads_simple: inputs and representative solution](images/xslope_acads_simple.png)

| Method | XSLOPE | SLOPE/W | Slide | ACADS |
|---|---|---|---|---|
| Bishop | 0.985 | 0.963 (+2.3%) | 0.987 (−0.2%) | 1.00 (−1.5%) |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.1; Donald & Giam (1989), Giam & Donald (1992).

### 🟢 2.2 — ACADS Tension Crack {#gs-2-2}

ACADS problem 1(b): a homogeneous slope with a water-filled tension crack, verifying tension-crack handling in the limit-equilibrium solution.

**Input:** [vp002.xlsx](files/rocscience/vp002.xlsx) · **Rocscience detail:** [VP2](rocscience.md#vp2)

![vp002: inputs and representative solution](images/vp002.png)

| Method | XSLOPE | SLOPE/W | Slide | ACADS band |
|---|:---:|:---:|:---:|:---:|
| Bishop | 1.590 | 1.664 (−4.4%) | 1.596 (−0.4%) | 1.65–1.70 |
| Morgenstern-Price | 1.586 | 1.660 (−4.5%) | 1.592 (−0.4%) | 1.65–1.70 |

SLOPE/W sits closer to the ACADS reference band than XSLOPE or Slide2; the difference traces to tension-crack water handling and search.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.2; Giam & Donald (1989).

### 🟢 2.3 — ACADS Non-Homogeneous {#gs-2-3}

ACADS benchmark 1(c): a non-homogeneous three-layer slope analyzed for its critical circular surface.

**Input:** [vp003.xlsx](files/rocscience/vp003.xlsx) · **Rocscience detail:** [VP3](rocscience.md#vp3)

![vp003: inputs and representative solution](images/vp003.png)

| Method | XSLOPE | SLOPE/W | ACADS |
|---|---|---|---|
| Bishop | 1.403 | 1.414 (−0.8%) | 1.39 (+0.9%) |
| Morgenstern-Price | 1.372 | 1.382 (−0.7%) | 1.39 (−1.3%) |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.3; Donald, I.B. & Giam, P. (1989), ACADS.

### 🟢 2.4 — ACADS Non-Homogeneous + Seismic {#gs-2-4}

ACADS 1(d): the three-material non-homogeneous slope of §2.3 with a horizontal pseudo-static seismic coefficient of 0.15 added, verifying seismic loading over layered strengths.

**Input:** [vp004.xlsx](files/rocscience/vp004.xlsx) · **Rocscience detail:** [VP4](rocscience.md#vp4)

![vp004: inputs and representative solution](images/vp004.png)

| Method | XSLOPE | SLOPE/W | ACADS |
|---|---|---|---|
| Bishop | 1.013 | 1.02 (−0.7%) | 1.00 (+1.3%) |
| Morgenstern-Price | 0.987 | 0.989 (−0.2%) | 1.00 (−1.3%) |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.4; Donald, I.B. & Giam, P. (1989), ACADS suite.

### 🟢 2.5 — ACADS Talbingo Dam – Dry {#gs-2-5}

ACADS benchmark 2(a): the four-zone Talbingo Dam at end of construction (dry), searched for the critical circular surface, whose minimum collapses to a shallow infinite-slope mechanism parallel to the steeper upstream face.

**Input:** [vp005.xlsx](files/rocscience/vp005.xlsx) · **Rocscience detail:** [VP5](rocscience.md#vp5)

![vp005: inputs and representative solution](images/vp005.png)

| Method | XSLOPE | SLOPE/W | Reference |
|---|---|---|---|
| All methods (infinite-slope mechanism) | 1.955 | 1.951 (+0.2%) | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.5; Giam & Donald (1989), ACADS benchmark 2(a).

### 🟢 2.6 — ACADS Talbingo – Specified Surface {#gs-2-6}

ACADS benchmark 2(b): the Talbingo Dam, a four-material embankment evaluated on a single specified circular slip surface, verifying that XSLOPE and SLOPE/W agree on a fixed surface.

**Input:** [vp006.xlsx](files/rocscience/vp006.xlsx) · **Rocscience detail:** [VP6](rocscience.md#vp6)

![vp006: inputs and representative solution](images/vp006.png)

| Method | XSLOPE | SLOPE/W | Reference |
|---|---|---|---|
| Bishop | 2.206 | 2.207 (0.0%) | — |
| Morgenstern-Price | 2.299 | 2.299 (0.0%) | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.6; ACADS benchmark (Giam & Donald).

### 🟢 2.7 — ACADS Weak Layer (non-circular) {#acads-weak-layer}

The ACADS weak-layer case: a 2:1 slope crossed by a thin low-strength interlayer with a piezometric
line at its base. The critical surface is non-circular, sliding along the weak layer with a back scarp
to the crest, and the row verifies the non-circular search against the ACADS accepted value.

| Property | Soil 1 | Weak layer |
|---|---|---|
| Cohesion, $c'$ (kPa) | 28.5 | 0 |
| Friction angle, $\phi'$ | 20° | 10° |
| Unit weight, $\gamma$ (kN/m³) | 18.84 | 18.84 |

Excel input file: [xslope_acads_weak_layer.xlsx](../lem/files/xslope_acads_weak_layer.xlsx) ·
**Rocscience corpus:** Slide2 #7 resolves here

![xslope_acads_weak_layer: inputs and representative solution](images/xslope_acads_weak_layer.png)

Results for the methods applicable to non-circular surfaces:

| Method | XSLOPE FOS | SLOPE/W | ACADS reference | Note |
|---|---|---|---|---|
| Spencer | 1.258 | — | ~1.26 (−0.2%) | — |
| Morgenstern-Price | 1.248 | 1.261 (−1.0%) | ~1.26 (−1.0%) | SLOPE/W's Bishop on this problem reads 1.269 |
| Corps of Engineers | 1.336 | — | ~1.26 (+6.0%) | — |
| Lowe & Karafiath | 1.296 | — | ~1.26 (+2.9%) | rides the base-angle admissibility bound — see note |
| Simplified Janbu | 1.278 | — | ~1.26 (+1.4%) | — |

The non-circular search moves its interior points horizontally only, so their starting elevation
is the sliding plane; the model starts them just above the base of the weak layer, the standard
practice that matches the reference. Corps of Engineers reads high on this steep-scarped surface
through its ground-parallel side-force inclinations (the "Corps #2" convention, see
[Force Equilibrium Methods](../lem/force_eq.md)), and Lowe & Karafiath because its factor of safety
falls as the entry scarp steepens, so its search rides the 65° base-inclination limit.

**Sources:** GeoStudio [SLOPE/W Verification Manual](https://files.seequent.com/GeoStudio/Manuals/Slope%20Stability%20Verification%20Manual.pdf),
sec. 2.7; Donald, I.B. & Giam, P. (1989), ACADS.

<!-- fs-table -->
**Factor of safety by method** (each method's own critical surface):

| OMS | Bishop | Janbu | Corps | Lowe | Spencer | M-P |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| — | — | 1.278 | 1.336 | 1.296 | 1.258 | 1.248 |
<!-- /fs-table -->

<!-- test: file=../lem/files/xslope_acads_weak_layer.xlsx, type=noncircular_search, num_slices=50, fs_janbu=1.278, fs_corps=1.336, fs_lowe=1.296, fs_spencer=1.258, fs_mprice=1.248, benchmark=LEM-2 -->

### 🟢 2.8 — ACADS Weak Layer – Specified Surface {#gs-2-8}

The ACADS 3(b) weak-layer slope analyzed on a fully specified non-circular slip surface, verifying XSLOPE against SLOPE/W for a two-material section with a thin weak seam.

**Input:** [vp008.xlsx](files/rocscience/vp008.xlsx) · **Rocscience detail:** [VP8](rocscience.md#vp8)

![vp008: inputs and representative solution](images/vp008.png)

| Method | XSLOPE | SLOPE/W | Note |
|---|---|---|---|
| Morgenstern-Price | 1.260 | 1.261 (−0.1%) | — |
| Janbu (corrected) | 1.294 | — | SLOPE/W's uncorrected force solution 1.197 (×fo ≈ 1.29) — not a same-method pairing |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.8; Donald, I.B. & Giam, P. (1989), *Soil slope stability programs review*, ACADS, Melbourne.

### 🟢 2.9 — ACADS External Loading {#gs-2-9}

The ACADS benchmark (Slide #9): a two-material slope with a weak layer, a piezometric water table, and two surcharge strips, solved with a non-circular search.

**Input:** [vp009.xlsx](files/rocscience/vp009.xlsx) · **Rocscience detail:** [VP9](rocscience.md#vp9)

![vp009: inputs and representative solution](images/vp009.png)

| Method | XSLOPE | SLOPE/W | Published band |
|---|---|---|---|
| Spencer | 0.724 | — | 0.67–0.81 |
| Janbu (corrected) | 0.718 | — | 0.67–0.81 |
| Bishop | — | 0.699 | 0.67–0.81 |
| Morgenstern-Price | — | 0.689 | 0.67–0.81 |

All four results fall inside the published band, which is wide because the benchmark is search-sensitive. No pairing is like-for-like — XSLOPE's converging methods here are Spencer and Janbu, the manual's are Bishop and Morgenstern-Price — so the columns stand side by side without a delta.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.9; ACADS benchmark study (Giam & Donald).

### ⊘ 2.10 — Lanester Embankment {#gs-2-10}

A test embankment on soft ground, with pore pressures supplied as a grid of point values across
the section rather than as a water table. The values are **measured** excess pore pressures the fill
generated in the soft foundation, not a steady flow field, so no seepage solution reproduces them.
The manual prints them as 22 points with their coordinates (its Table 25). A printed grid of this
kind enters XSLOPE as a nodal pore-pressure field interpolated onto a mesh, as the 44-point grid of
[RS2-9](rs2.md#rs2-9) does, so the row is *planned*.

Same problem as [Slide2 #12](rocscience.md).

**Sources:** GeoStudio SLOPE/W Verification Manual §2.10.

### 🟢 2.11 — Arai & Tagyo Homogeneous {#gs-2-11}

A homogeneous 20 m, 1.5:1 slope in total-stress soil (Arai & Tagyo 1985, example 1), used to verify the automated critical-circle search against SLOPE/W and the published reference.

**Input:** [xslope_arai_tagyo.xlsx](../lem/files/xslope_arai_tagyo.xlsx) · **Rocscience detail:** [VP14](rocscience.md#vp14)

![xslope_arai_tagyo: inputs and representative solution](images/xslope_arai_tagyo.png)

| Method | XSLOPE | SLOPE/W | Arai & Tagyo |
|---|---|---|---|
| Bishop's Simplified | 1.404 | 1.417 (−0.9%) | 1.451 (−3.2%) |
| Morgenstern-Price | 1.401 | 1.414 (−0.9%) | 1.451 (−3.4%) |

The full six-method set for this shared input is tabulated with [VP14](rocscience.md#vp14).

**Sources:** GeoStudio SLOPE/W Verification Manual §2.11; [Arai & Tagyo (1985)](https://doi.org/10.3208/sandf1972.25.43).

### 🟢 2.12 — Arai & Tagyo Pore-Water Pressure {#gs-2-12}

Arai & Tagyo (1985) example 3: a homogeneous slope with a water table, verifying pore-water pressure handling on a circular search.

**Input:** [vp016.xlsx](files/rocscience/vp016.xlsx) · **Rocscience detail:** [VP16](rocscience.md#vp16)

![vp016: inputs and representative solution](images/vp016.png)

| Method | XSLOPE | SLOPE/W | Slide | Arai & Tagyo | Note |
|---|---|---|---|---|---|
| Bishop | 1.113 | 1.190 (−6.5%) | 1.118 (−0.4%) | 1.138 (−2.2%) | Arai & Tagyo's own Bishop is the originating reference; SLOPE/W is the outlier of the four sources |

SLOPE/W's own file starts the piezometric line at x = 30, so its 1.190 has no water left of there, while the manual's Figure 34 and the other sources draw the line along the toe.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.12; Arai & Tagyo (1985).

### 🟢 2.13 — Greco Layered Slope {#gs-2-13}

A four-layer slope with no water (Greco 1996, example 4 / Yamagami & Ueta 1988), verifying the critical-surface search against a shallow non-circular benchmark optimum.

**Input:** [vp019.xlsx](files/rocscience/vp019.xlsx) · **Rocscience detail:** [VP19](rocscience.md#vp19)

![vp019: inputs and representative solution](images/vp019.png)

| Method | XSLOPE | SLOPE/W | Greco |
|---|---|---|---|
| Spencer / M-P | 1.430 | 1.389 (+3.0%) | 1.40–1.42 |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.13; [Greco (1996)](https://doi.org/10.1061/(ASCE)0733-9410(1996)122:7(517)), [Yamagami & Ueta (1988)](https://doi.org/10.1201/9781003763291-97).

### 🟢 2.14 — Greco Weak Layer {#gs-2-14}

A four-layer slope with a 0.5 m weak seam running along the inclined model base beneath a water table, verifying the search for a noncircular slip surface through a weak layer.

**Input:** [vp020.xlsx](files/rocscience/vp020.xlsx) · **Rocscience detail:** [VP20](rocscience.md#vp20)

![vp020: inputs and representative solution](images/vp020.png)

| Method | XSLOPE | SLOPE/W | Greco |
|---|---|---|---|
| Spencer (noncircular) | 1.082 | 1.054 (+2.7%) | 1.08 (+0.2%) |
| Spencer (circular) | 1.091 | — | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.14; Greco (1996) ex. 5; [Chen & Shao (1988)](https://doi.org/10.1139/t88-084).

### 🟢 2.15 — Chen & Shao Frictionless Slope {#gs-2-15}

The classical Prandtl bearing mechanism on a weightless, frictionless 60° slope under a critical strip load, verifying limit equilibrium against the closed-form factor of safety on an analytically constructed slip surface.

**Input:** [vp025.xlsx](files/rocscience/vp025.xlsx) · **Rocscience detail:** [VP25](rocscience.md#vp25)

![vp025: inputs and representative solution](images/vp025.png)

| Method | XSLOPE | SLOPE/W | Slide | Theory |
|---|---|---|---|---|
| Spencer | 1.052 | 1.036 (+1.5%) | 1.051 (+0.1%) | 1.0 (+5.2%) |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.15; Chen & Shao (1988).

### 🟢 2.16 — Prandtl Bearing Capacity {#gs-2-16}

The classical Prandtl bearing mechanism on level ground: a weightless (γ ≈ 0), c = 20 kPa, φ = 0 soil under a strip surcharge of 102.83 kPa — exactly c·N<sub>c</sub>, so the closed-form factor of safety is unity by construction. Both ground crossings of the slip surface sit at the same elevation, which leaves the facing direction ambiguous; the `right_facing` override settles it.

The SLOPE/W model carries the comparison directly: its "Fully Specified" analysis solves the identical non-circular Prandtl surface with Morgenstern-Price, and that factor of safety is read from the model's saved results with `read_gsz_results` rather than re-solved, because the `.gsz` importer does not rebuild a fully-specified surface into an XSLOPE slip surface.

**Input:** [vp026.xlsx](files/rocscience/vp026.xlsx) · **Rocscience detail:** [VP26](rocscience.md#vp26)

| Method | XSLOPE | SLOPE/W | Slide2 | Theory | Note |
|---|---|---|---|---|---|
| Spencer | 1.043 | 0.960* (+8.6%) | 0.941 (+10.8%) | 1.0 (+4.3%) | the closed form is the governing anchor |

\* SLOPE/W's own Morgenstern-Price solution on its fully-specified surface, not an XSLOPE re-solve.

XSLOPE's Spencer and SLOPE/W's own Morgenstern-Price lie on opposite sides of the theoretical
1.0, the same interslice-convention spread that separates XSLOPE's Spencer from Slide2's.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.16; [Prandtl (1921)](https://doi.org/10.1002/zamm.19210010102).

### 🟢 2.18 — Borges & Cardoso – Geosynthetic Embankment #2 {#gs-2-18}

[Borges & Cardoso (2002)](https://doi.org/10.1016/S0266-1144(02)00014-6)'s Case 2: a 5 m geosynthetic-reinforced embankment (c′ = 0,
φ′ = 35°, γ = 20) over four soft-clay layers whose undrained strength increases with
depth. All four clays are GeoStudio "Su-varies-with-depth" (SFnDepth) materials. The upper
two have no rate, so their strength is constant. The two deeper ones map onto XSLOPE's `cp`
option (Su = c + cp·max(0, r_elev − y)) at rates that reproduce the manual's printed
layer-bottom strengths to the digit. The geosynthetic
(Tmax = 200 kN/m, interface friction 33.7°, unanchored) is laid at y = 1.0 across the
embankment base as an axial geosynthetic; on the critical surface it is fully embedded, so
the full 200 kN/m develops, carries a large share of the resistance, and leaves the factor
of safety insensitive to the bond length. This is also [Slide2 VP31](rocscience.md), the
same Borges & Cardoso Case 2.

**Input:** [gs2_18.xlsx](files/geostudio/gs2_18.xlsx)

![gs2_18: inputs and representative solution](images/gs2_18.png)

| Method | XSLOPE | SLOPE/W | Borges & Cardoso | Note |
|---|:---:|:---:|:---:|---|
| Morgenstern-Price | 1.155 | 1.171 (−1.4%) | 1.15 (+0.4%) | — |
| Bishop | 1.156 | 1.170 (−1.2%) | — | — |
| Janbu | 1.334 | 1.233 | — | XSLOPE's f₀-corrected value against the manual's uncorrected Janbu column — not a same-method pairing |

The comparison runs on SLOPE/W's own critical circle, which a grid search confirms is
also XSLOPE's critical.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.18; Borges & Cardoso (2002).

<!-- test: file=files/geostudio/gs2_18.xlsx, type=single_circle, num_slices=60, fs_bishop=1.156, fs_spencer=1.150, fs_mprice=1.155, fs_janbu=1.334, benchmark=GS-2.18 -->

### 🟢 2.22 — Cannon Dam #2 {#gs-2-22}

[Hassan & Wolff (1999)](https://doi.org/10.1061/(ASCE)1090-0241(1999)125:4(301))'s
reliability study of the Clarence Cannon Dam, Missouri, prints factors of safety on **nine fixed
circular surfaces**: its Figure 7 surfaces A–E and its Figure 8 surfaces B, F, G and H. The SLOPE/W
model stores all nine as saved Morgenstern-Price analyses of one geometry, each with the vendor's own
factor of safety and per-slice table. The dam is a total-stress model, seven zones over six
Mohr-Coulomb materials with no piezometric line, taken from the Slide2 manual's printed Table 35.1.

**Input:** [gs2_22.xlsx](files/geostudio/gs2_22.xlsx) · **Reliability detail:** [Slide2 VP35](rocscience.md#vp35)

![gs2_22: inputs and the Figure 7 surface A solution](images/gs2_22.png)

| Surface | Center (x, y), radius (m) | XSLOPE M-P | SLOPE/W M-P | XSLOPE Bishop | Slide2 Bishop (Table 35.2) | Hassan & Wolff |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| Fig. 7 A | (320.2, 313.3), 168.0 | 2.560 | 2.560 (0.0%) | 2.549 | 2.551 (−0.1%) | 2.753 |
| Fig. 7 B | (295.2, 277.6), 121.3 | 2.804 | 2.806 (−0.1%) | 2.815 | 2.820 (−0.2%) | 2.352 |
| Fig. 7 C | (303.7, 310.2), 154.3 | 2.770 | 2.771 (0.0%) | 2.779 | 2.777 (+0.1%) | 2.523 |
| Fig. 7 D | (322.2, 310.2), 164.8 | 2.589 | 2.589 (0.0%) | 2.577 | 2.583 (−0.2%) | 2.457 |
| Fig. 7 E | (327.7, 324.0), 176.9 | 2.703 | 2.703 (0.0%) | 2.690 | 2.692 (−0.1%) | 2.602 |
| Fig. 8 B | (304.2, 307.9), 152.5 | 2.671 | 2.673 (−0.1%) | 2.673 | 2.672 (0.0%) | 2.995 |
| Fig. 8 F | (313.1, 304.8), 144.4 | 3.581 | 3.586 (−0.1%) | 3.591 | 3.598 (−0.2%) | 3.916 |
| Fig. 8 G | (314.9, 305.6), 139.8 | 6.060 | 6.069 (−0.1%) | 6.061 | 6.074 (−0.2%) | 10.576 |
| Fig. 8 H | (316.2, 305.6), 135.1 | 11.562 | 11.583 (−0.2%) | 11.563 | 11.230 (+3.0%) | 6.293 |

XSLOPE's Morgenstern-Price reproduces SLOPE/W's own on all nine surfaces to **0.18%** or
better, and its Bishop reproduces the Slide2 manual's Bishop column to **0.5%** on eight
of nine (Fig. 8 H, the shallowest and lightest circle, +3.0%). Summed slice weight matches
SLOPE/W's own per-slice table to **0.13–0.17%** on every surface.

**The paper's printed factors of safety for surfaces G and H read as transposed.**
Hassan & Wolff print G = 10.576 and H = 6.293, while Slide2 (6.074 / 11.230), SLOPE/W
(6.069 / 11.583) and XSLOPE (6.060 / 11.562) all agree on the opposite ordering, the one a
nested sequence of shrinking circles in a cohesion-dominated fill must follow. Reversing the
paper's two rows moves XSLOPE's residuals against them from −42.7% / +83.7% to −3.7% / +9.3%.

The circles are checked on this file rather than on the Slide2 corpus's
[vp035.xlsx](files/rocscience/vp035.xlsx), whose section, digitized from the paper, sits 1.8 m rms
off this one: carried onto it, the same nine surfaces cut 33–372% too much weight.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.22; Slide2 Verification Manual
§35 (Tables 35.1, 35.2); Hassan & Wolff (1999).

<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=0, num_slices=50, fs_mprice=2.560, fs_bishop=2.549, benchmark=GS-2.22-f7a -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=1, num_slices=50, fs_mprice=2.804, fs_bishop=2.815, benchmark=GS-2.22-f7b -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=2, num_slices=50, fs_mprice=2.770, fs_bishop=2.779, benchmark=GS-2.22-f7c -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=3, num_slices=50, fs_mprice=2.589, fs_bishop=2.577, benchmark=GS-2.22-f7d -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=4, num_slices=50, fs_mprice=2.703, fs_bishop=2.690, benchmark=GS-2.22-f7e -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=5, num_slices=50, fs_mprice=2.671, fs_bishop=2.673, benchmark=GS-2.22-f8b -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=6, num_slices=50, fs_mprice=3.581, fs_bishop=3.591, benchmark=GS-2.22-f8f -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=7, num_slices=50, fs_mprice=6.060, fs_bishop=6.061, tolerance=0.02, benchmark=GS-2.22-f8g -->
<!-- test: file=files/geostudio/gs2_22.xlsx, type=single_circle, circle_index=8, num_slices=50, fs_mprice=11.562, fs_bishop=11.563, tolerance=0.03, benchmark=GS-2.22-f8h -->

### 🟢 2.23 — Li & Lumb – Reliability Index {#gs-2-23}

The [Li & Lumb (1987)](https://doi.org/10.1139/t87-068) / Hassan & Wolff (1999) reliability benchmark: a homogeneous slope with an r_u pore-pressure ratio for which both the deterministic Bishop factor of safety and the lognormal reliability index β are computed from the variability in c′, φ′, and γ.

**Input:** [vp036.xlsx](files/rocscience/vp036.xlsx) · **Rocscience detail:** [VP36](rocscience.md#vp36)

![vp036: inputs and representative solution](images/vp036.png)

| Quantity | XSLOPE | Hassan & Wolff | SLOPE/W (min-β search) | Note |
|---|:---:|:---:|:---:|---|
| Bishop (deterministic FS) | 1.334 | 1.334 (0.0%) | 1.190 | SLOPE/W searches for the minimum β across surfaces, not on this one |
| Reliability index β_ln | 2.284 | 2.336 (−2.2%) | 2.04 | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.23; Li & Lumb (1987), Hassan & Wolff (1999).

### 🟢 2.24 — Tandjiria – Geosynthetic Reinforced Emb. {#gs-2-24}

[Tandjiria (2002)](https://doi.org/10.1016/S0266-1144(02)00015-8)'s required-reinforcement half-embankment on soft clay, evaluated as a clay fill and as a sand fill with a geosynthetic at the embankment base. It is the geosynthetic-reinforcement benchmark for the SLOPE/W importer.

**Input:** [vp039a.xlsx](files/rocscience/vp039a.xlsx) · **Rocscience detail:** [VP39](rocscience.md#vp39)

![vp039a: inputs and representative solution](images/vp039a.png)

| Case, on SLOPE/W's own critical circle | XSLOPE against SLOPE/W's own reinforced factor of safety |
|---|---|
| Clay fill, reinforced (imported geosynthetic) | −0.3% |
| Sand fill, reinforced (imported geosynthetic) | −0.6% |

Run on SLOPE/W's own critical circles, the imported geosynthetic reproduces SLOPE/W's reinforced factor of safety to within −0.27% (clay fill) and −0.64% (sand fill), which isolates the reinforcement handling from any difference in search.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.24; Tandjiria (2002).

### 🟢 2.25 — Baker & Leshchinsky – Earth Dam {#gs-2-25}

[Baker & Leshchinsky (2001)](https://doi.org/10.1061/(ASCE)1090-0241(2001)127:2(135))'s safety-map clay-core dam: granular fill (c′ = 0, φ′ = 40°,
γ = 21.5) around a diamond core (c′ = 20, φ′ = 20°, γ = 20) on a hard base (c′ = 200,
φ′ = 45°), a half-full upstream reservoir, a phreatic surface dropping through the core
to the downstream toe, and a 5-m cracked crest layer modeled as a dry tension crack.

**Input:** [vp042.xlsx](files/rocscience/vp042.xlsx) · **Rocscience detail:** [VP42](rocscience.md#vp42)

![vp042: inputs and representative solution](images/vp042.png)

| Surface | XSLOPE (rigorous statics) | SLOPE/W (own solve) | Slide | Baker & Leshchinsky (2001) |
|---|---|---|---|---|
| Spencer, Slide's critical circle | 1.926 | — | 1.925 (+0.1%) | — |
| Spencer, Baker's surface | 1.882 | — | — | 1.91 (−1.5%) |
| Sliding-mass weight, SLOPE/W's own circle | ≈ 56,020 | 56,127 (−0.2%) | — | — |

Both sides use total unit weight with phreatic pore pressure, as B&L (2001) specify and
this model's own materials set; the reservoir load reproduces the equivalent
buoyant-weight statics exactly, and XSLOPE's phreatic matches this model's own
piezometric line to within ~0.2 m along the failure surface. Baker & Leshchinsky (2001)
supplies the phreatic geometry the vendor manuals leave unlabeled (its Fig. 5(a)) and
reports the dam's global minimum Fmin = 1.91 by Spencer's method.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.25; Baker & Leshchinsky (2001).

### 🟢 2.26 — Baker – Planar Homogeneous {#gs-2-26}

Baker (2001)'s planar-slip-surface benchmark: a homogeneous, dry c′-φ′ slope (H = 10 m,
face angle 76.0°, c′ = 30, φ′ = 30°, γ = 20) evaluated on planes through the toe, with
FS plotted against the daylight point's normalized position X = x/H on the backslope.
The critical plane sits at X = 0.85. The SLOPE/W model fixes the crest offset at 2.5 m,
and that offset controls the answer: moving it moves the factor of safety well outside
the reference cluster.

**Input:** [gs2_26.xlsx](files/geostudio/gs2_26.xlsx) · **Rocscience detail:** [VP43](rocscience.md#vp43)

![gs2_26: inputs and representative solution](images/gs2_26.png)

| Method | XSLOPE | SLOPE/W | Baker & Leshchinsky (2001) |
|---|---|---|---|
| Spencer / Janbu / Morgenstern-Price | 1.352 | 1.352 (0.0%) | ≈ 1.35 (+0.1%) |

XSLOPE's Spencer, Janbu and Morgenstern-Price match SLOPE/W's own solved value (1.352,
on the identical toe plane; sliding-mass weight 600 kN/m agrees exactly)
to within 0.01%, and the Baker & Leshchinsky reference to 0.15%. The Corps and
Lowe-Karafiath methods return the same value: on a single straight plane α is constant
for every slice, so all of them pose the same equilibrium. That equilibrium is satisfied with much
of the interslice force field in tension — a property of the 76° plane rather than of
any one method's side-force assumption, and each method
[reports it](../lem/overview.md#interslice-tension) alongside its answer.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.26; Baker (2001); Baker &
Leshchinsky (2001).

<!-- test: file=files/geostudio/gs2_26.xlsx, type=single_noncirc, num_slices=50, fs_spencer=1.352, fs_janbu=1.352, fs_mprice=1.352, benchmark=GS-2.26 -->

### 🟢 2.27 — Sheahan – Amherst Soil Nails {#gs-2-27}

The Amherst test wall — a 6 m vertical cut in undrained clay retained by two rows of soil nails and a shotcrete facing, which failed in the field test — evaluated on planar surfaces through the toe.

**Input:** [vp047.xlsx](files/rocscience/vp047.xlsx) · **Rocscience detail:** [VP47](rocscience.md#vp47)

![vp047: inputs and representative solution](images/vp047.png)

| Method | XSLOPE | Sheahan | Slide | SLOPE/W |
|---|---|---|---|---|
| Janbu | 0.899 | 0.887 (+1.4%) | 0.890 (+1.0%) | — |

The manual tabulates no SLOPE/W factor of safety for this section.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.27; Sheahan & Ho (2003).

### 🟢 2.30 — Snailz – Geotextile Layers {#gs-2-30}

A reinforced-slope problem from the Caltrans SNAILZ reference manual — a multi-row nail/geotextile-reinforced wall evaluated on a predefined deep wedge surface — verifying XSLOPE's reinforcement handling against SLOPE/W and the published SNAILZ solution.

**Input:** [vp050.xlsx](files/rocscience/vp050.xlsx) · **Rocscience detail:** [VP50](rocscience.md#vp50)

![vp050: inputs and representative solution](images/vp050.png)

| Method | XSLOPE | SLOPE/W | SNAILZ | Note |
|---|---|---|---|---|
| Janbu (corrected) | 1.448 | — | 1.46 (−0.8%) | SLOPE/W's uncorrected force solution 1.354 (×fo ≈ 1.44) — not a same-method pairing |
| Morgenstern-Price / Spencer | 1.576 | 1.606 (M-P, −1.9%) | — | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.30; Caltrans SNAILZ reference manual.

### 🟢 2.31 — Zhu – Four Layer Slope {#gs-2-31}

Zhu, Lee & Jiang's four-layer slope with a water table, a 5 m dry tension crack, and seismic loading (k=0.1), analyzed on a specified circle.

**Input:** [vp051.xlsx](files/rocscience/vp051.xlsx) · **Rocscience detail:** [VP51](rocscience.md#vp51)

![vp051: inputs and representative solution](images/vp051.png)

| Method | XSLOPE | SLOPE/W |
|---|---|---|
| Bishop | 1.278 | 1.284 (−0.5%) |
| Spencer | 1.294 | 1.299 (−0.4%) |
| Morgenstern-Price | 1.304 | 1.310 (−0.5%) |
| Lowe-Karafiath | 1.297 | 1.283 (+1.1%) |
| Corps of Engineers | 1.404 | 1.368 (+2.6%) |

The wider spread is confined to the Lowe-Karafiath and Corps side-force assumptions.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.31; [Zhu, Lee & Jiang (2003)](https://doi.org/10.1680/geot.2003.53.4.377).

### 🟢 2.32 — Zhu & Lee – Heterogeneous Slope {#gs-2-32}

The Zhu & Lee heterogeneous benched slope (four materials, water table, tension crack), verifying that an unconstrained circular search lands in the governing deep failure family. Like SLOPE/W's model, it has a dry tension crack 1.015 m deep at the crest, which SLOPE/W draws as a line at y = 13.985. Its water table follows the arc through the three points of the manual's Table 88, drawn as 40 short chords.

**Input:** [vp052b.xlsx](files/rocscience/vp052b.xlsx) · **Rocscience detail:** [VP52](rocscience.md#vp52)

![vp052b: inputs and representative solution](images/vp052b.png)

| Method | XSLOPE | Slide | SLOPE/W |
|---|---|---|---|
| Spencer (wet, deep family) | 1.180 | 1.189 (−0.8%) | — |

**Sources:** GeoStudio SLOPE/W Verification Manual §2.32; [Zhu & Lee (2002)](https://doi.org/10.1002/nag.260).

### 🟢 2.33 — Priest – Rigid Blocks {#gs-2-33}

Priest (1993), *Discontinuity Analysis for Rock Engineering*: a classical rock-slope
planar failure — a single rigid block translating on one straight failure plane
(despite the section title, not a multi-block assembly) — with a 15 m tension crack at
the crest, 25% water-filled. One Mohr-Coulomb material: c′ = 20, φ′ = 30°, γ = 25, with a
60° face. The failure plane dips at 30° from the toe, and the 15 m tension-crack depth truncates
it at SLOPE/W's own solved endpoint.

**Input:** [gs2_33.xlsx](files/geostudio/gs2_33.xlsx)

![gs2_33: inputs and representative solution](images/gs2_33.png)

| Method | XSLOPE | SLOPE/W | Priest (hand) |
|---|---|---|---|
| Janbu | 1.049 | 1.049 (0.0%) | 1.049 (0.0%) |
| Morgenstern-Price | 1.049 | 1.049 (0.0%) | — |

All XSLOPE methods agree to four decimals on this surface and Janbu's f₀ correction is
exactly 1.00, as they must for a single straight plane — the same behavior the manual's
FS-vs-λ figure shows for SLOPE/W. Total sliding weight matches SLOPE/W's to 0.004%.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.33; Priest (1993).

<!-- test: file=files/geostudio/gs2_33.xlsx, type=single_noncirc, num_slices=50, fs_janbu=1.049, fs_mprice=1.049, fs_spencer=1.049, benchmark=GS-2.33 -->

### 🟢 2.34 — Yamagami – Stabilizing Piles {#gs-2-34}

A homogeneous slope stabilized by a row of micro-piles, verifying pile-reinforced limit equilibrium against the unreinforced baseline.

**Input:** [vp054a.xlsx](files/rocscience/vp054a.xlsx) (no pile),
[vp054b.xlsx](files/rocscience/vp054b.xlsx) (with the pile row) · **Rocscience detail:**
[VP54](rocscience.md#vp54)

![vp054a: inputs and representative solution](images/vp054a.png)

| Method | XSLOPE | SLOPE/W | Slide | Yamagami |
|---|---|---|---|---|
| Bishop (no pile) | 1.101 | 1.102 (−0.1%) | — | — |
| Bishop (with piles) | 1.186 | 1.223 (−3.0%) | 1.193 (−0.6%) | 1.20 (−1.2%) |

The reinforced factor of safety spreads because pile-force conventions differ program to
program.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.34; Yamagami.

### 🟢 2.35 — Pockoski & Duncan – Tie-Back Wall {#gs-2-35}

Pockoski & Duncan (2000)'s tied-back excavation wall: a 44-ft wall in eight horizontal
soil layers (granular and cohesive fills over organic silt, an over-consolidated crust,
marine clays and glaciomarine deposits), water table at grade in front and el. 102.5
behind, retained by three tieback rows at 20° whose capacity is bond-governed at 40,000
lb/ft of wall.

**Input:** [vp058.xlsx](files/rocscience/vp058.xlsx) · **Rocscience detail:** [VP58](rocscience.md#vp58)

![vp058: inputs and representative solution](images/vp058.png)

| Method | XSLOPE | Slide | UTEXAS4 | P&D's SLOPE/W | SLOPE/W | Note |
|---|---|---|---|---|---|---|
| Bishop | 1.142 | 1.147 (−0.4%) | 1.14 (+0.2%) | 1.14 (+0.2%) | — | the vendor file solves Spencer only |
| Spencer | 1.140 | 1.145 (−0.4%) | 1.14 (0.0%) | — | 1.135 (+0.4%) | SLOPE/W's critical circle in the vendor file |

The vendor `.gsz` is solved with Spencer's method, and SLOPE/W's critical factor of safety in it
is 1.135. For Bishop's method, the SLOPE/W reference is the value Pockoski & Duncan reported
(1.14). Pockoski & [Duncan (2000)](https://doi.org/10.1061/(ASCE)1090-0241(2000)126:4(307))
supplies the eight-layer section, strengths and anchor capacities.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.35; Pockoski & Duncan (2000).

### 🟢 2.36 — Pockoski & Duncan – Reinforcement {#gs-2-36}

Pockoski & Duncan (2000)'s single-row tieback wall in homogeneous sand (c′ = 0, φ′ = 30°)
with the water table drawn down to the wall face — under-designed on purpose, so every
published factor of safety is below 1.

**Input:** [vp059.xlsx](files/rocscience/vp059.xlsx) · **Rocscience detail:** [VP59](rocscience.md#vp59)

![vp059: inputs and representative solution](images/vp059.png)

| Method | XSLOPE | SLOPE/W (own circular search) | Slide | P&D's SLOPE/W | Note |
|---|---|---|---|---|---|
| Lowe-Karafiath | 0.596 | 0.587 | 0.588 (+1.4%) | — | — |
| Janbu (corrected) | 0.579 | 0.575 (simplified) | 0.583 (simplified) | 0.61 (simplified) | cross-method; published Bishop values alone span 0.56–0.74 |
| Corps of Engineers | 0.577 | — | — | — | no source publishes it |
| Spencer | — | 0.564 | — | — | no solution on the prescribed surface |
| Bishop | — | 0.531 | — | — | applies only to circles, and the prescribed surface is not one |

XSLOPE's Lowe-Karafiath value matches Slide's, on the same surface, more closely than the
historical inter-program spread this problem was built to expose. Spencer has no solution
on the prescribed non-circular surface in XSLOPE — its force and moment residuals stay
bounded away from zero over the whole admissible range of F and θ — so the
force-equilibrium methods carry the comparison. SLOPE/W's own values are not paired with
XSLOPE's: they come from its own search on circular surfaces, and SLOPE/W spreads the
anchor's force equally over the slices between the wall and the slip surface, where XSLOPE
applies it where the anchor crosses the slip surface. XSLOPE reports Janbu's
corrected factor of safety; the other programs publish the simplified one. The P&D (2000)
report supplies the sand strengths, drawn-down water table and anchor layout.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.36; Pockoski & Duncan (2000).

### 🟢 2.37 — Pockoski & Duncan – Soil Nails {#gs-2-37}

Pockoski & Duncan (2000)'s 25-ft soil-nailed wall in undrained sandy clay (c = 800 psf,
φ = 0) under a 250-psf crest surcharge plus a 500-psf strip, with a dry 7-ft tension crack
and five passive nail rows at 15°.

**Input:** [vp060_four_nails.xlsx](files/rocscience/vp060_four_nails.xlsx) · **Rocscience detail:** [VP60](rocscience.md#vp60)

The comparison leaves out the top nail, which crosses the tension crack above the end of the slip
surface. [VP60](rocscience.md#vp60) also gives the result with all five nails.

![The nailed wall without its top nail: inputs and Spencer solution](images/vp060_four_nails.png)

| Method | XSLOPE | SLOPE/W (own solve) | Slide | P&D's SLOPE/W |
|---|:---:|:---:|:---:|:---:|
| Spencer | 1.010 | 1.000 (+1.0%) | 1.009 (+0.1%) | 1.02 (−1.0%) |
| Bishop | — | 0.995 | — | — |

The nailed wall is designed for a factor of safety near 1. Pockoski & Duncan (2000)
supplies the surcharge pattern, tension-crack depth and five-row nail layout.

SLOPE/W's own example file draws the tension crack differently: as a line 2.49 ft below
the crest at the wall face, deepening to 12.85 ft from 38.7 ft behind it. XSLOPE's crack
has a single depth, so the input keeps the paper's 7 ft, and the SLOPE/W column compares
two different cracks.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.37; Pockoski & Duncan (2000).

### 🟢 2.38 — Loukidis – Seismic Coefficient {#gs-2-38}

A homogeneous slope loaded pseudo-statically at its critical seismic coefficient (dry and ru = 0.5 cases), where the factor of safety is driven to ≈ 1.

**Input:** [vp062a.xlsx](files/rocscience/vp062a.xlsx) · **Rocscience detail:** [VP62](rocscience.md#vp62)

![vp062a: inputs and representative solution](images/vp062a.png)

| Method | XSLOPE | SLOPE/W | Reference |
|---|---|---|---|
| Spencer | 1.001 | 1.00 (+0.1%) | — |

XSLOPE's Spencer factor of safety is 1.001 in both the dry and the r<sub>u</sub> = 0.5
case.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.38; Loukidis, Bandini & Salgado (2003).

### 🟢 2.39 — Loukidis – Seismic Coefficient #2 {#gs-2-39}

Loukidis, Bandini & Salgado (2003)'s second example: a three-layer dry slope — a light
c = 4 kPa cap (φ = 30°, γ = 17), a weak c = 25 kPa / **φ = 15°** middle band (γ = 19) that
the mechanism rides, and a strong φ = 45° base (c = 15, γ = 19). The target is not a
factor of safety but the **critical seismic coefficient** k꜀, the horizontal pseudo-static
coefficient at which the searched minimum FS = 1.

**Input:** [vp063.xlsx](files/rocscience/vp063.xlsx) · **Rocscience detail:** [VP63](rocscience.md#vp63) · **RS2 detail (critical_kc):** [RS2-68 Case 3](rs2.md#rs2-68), [rs2_68c.xlsx](files/rocscience/rs2_68c.xlsx)

![vp063: inputs and representative solution](images/vp063.png)

| Target | XSLOPE | SLOPE/W | Loukidis | Slide2 | Note |
|---|---|---|---|---|---|
| FS at the paper's k꜀ = 0.155 (Spencer) | 1.001 | 0.9996 (+0.1%) | 1.000 (+0.1%) | — | Loukidis defines FS = 1.000 at k꜀ by construction; SLOPE/W's value is on its optimized surface |
| Critical k꜀ (Spencer, non-circular search) | 0.156 | — | Spencer 0.155 (+0.6%), FEM 0.161 | Spencer 0.151 (+3.3%) | the paper's rigorous bounds are UB 0.172 / LB 0.148 |

The two targets are checked separately. [VP63](rocscience.md#vp63) fixes k at the paper's
0.155 and confirms the slope is just stable there; the [RS2-68 Case 3](rs2.md#rs2-68)
`critical_kc` analysis solves for k꜀ directly with a non-circular search and gives 0.156,
+0.6% above the paper's 0.155. The surface runs along the base of the thin φ = 15° band, a path
no circle can follow, and the value falls inside the paper's rigorous bounds [0.148, 0.172].

**Sources:** GeoStudio SLOPE/W Verification Manual §2.39; Loukidis, Bandini & Salgado (2003).

### 🟢 2.40 — Rapid Drawdown – Walter Bouldin Dam {#gs-2-40}

The Walter Bouldin Dam is a rolled earthfill dam that failed during a rapid drawdown in 1975; this case verifies XSLOPE's Duncan-Wright-Wong three-stage rapid drawdown procedure.

**Input:** [vp098.xlsx](files/rocscience/vp098.xlsx) · **SLOPE/W's own model:** [gs2_40.xlsx](files/geostudio/gs2_40.xlsx) · **Rocscience detail:** [VP98](rocscience.md#vp98)

![vp098: inputs and representative solution](images/vp098.png)

| Method | XSLOPE | SLOPE/W | DWW |
|---|:---:|:---:|:---:|
| DWW 3-stage (Spencer) | 1.048 | 1.026 (+2.1%) | 1.04 (+0.8%) |
| DWW 3-stage (Bishop) | — | 1.017 | — |
| DWW 3-stage (Spencer), SLOPE/W's own model on its critical circle | 1.023 | 1.026 (−0.3%) | — |

The last row is SLOPE/W's own model, read from its file with the
[GeoStudio importer](../usage/geostudio.md#staged-rapid-drawdown), rapid drawdown
included, and solved on SLOPE/W's own critical circle with SLOPE/W's method.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.40; Duncan, Wright & Wong (1990).

<!-- test: file=files/geostudio/gs2_40.xlsx, type=single_circle, rapid=true, num_slices=60, fs_spencer=1.023, benchmark=GS-2.40 -->

### 🟢 2.41 — Rapid Drawdown – USACE Benchmark {#gs-2-41}

A homogeneous embankment dam rapid-drawdown benchmark from USACE EM 1110-2-1902 (2003) Appendix G, evaluated with the Duncan-Wright-Wong 3-stage procedure on the specified circle.

**Input:** [vp096.xlsx](files/rocscience/vp096.xlsx) · **SLOPE/W's own model:** [gs2_41.xlsx](files/geostudio/gs2_41.xlsx) · **Rocscience detail:** [VP96](rocscience.md#vp96)

![vp096: inputs and representative solution](images/vp096.png)

| Method | XSLOPE | USACE | SLOPE/W |
|---|---|---|---|
| Bishop | 1.432 | 1.44 (−0.6%) | — |
| Spencer | 1.435 | 1.44 (−0.3%) | — |
| Spencer, SLOPE/W's own model on its critical circle | 1.434 | — | 1.461 (−1.8%) |

The last row is SLOPE/W's own model, read from its file with the
[GeoStudio importer](../usage/geostudio.md#staged-rapid-drawdown), rapid drawdown
included, and solved on SLOPE/W's own critical circle with SLOPE/W's method. SLOPE/W's
answer is the one that reads high: USACE publishes 1.44, Slide2 gives 1.443 on USACE's
circle ([VP96](rocscience.md#vp96)), and XSLOPE's own build of the problem from the USACE
figures, in the first two rows, agrees with both.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.41; USACE EM 1110-2-1902 (2003) Appendix G (Duncan, Wright & Wong 3-stage procedure).

<!-- test: file=files/geostudio/gs2_41.xlsx, type=single_circle, rapid=true, num_slices=60, fs_spencer=1.434, benchmark=GS-2.41 -->

### 🟢 2.42 — Rapid Drawdown – Pumped Storage Dam {#gs-2-42}

Rapid drawdown (285 → 120 ft) of a hypothetical pumped-storage dam — silty-clay core and free-draining rockfill shells — analyzed with the Duncan-Wright-Wong 3-stage procedure.

**Input:** [vp099.xlsx](files/rocscience/vp099.xlsx) · **SLOPE/W's own model:** [gs2_42.xlsx](files/geostudio/gs2_42.xlsx) · **Rocscience detail:** [VP99](rocscience.md#vp99)

![vp099: inputs and representative solution](images/vp099.png)

| Method | XSLOPE | Slide | SLOPE/W | DWW |
|---|---|---|---|---|
| Spencer (DWW 3-stage) | 1.527 | 1.534 (−0.5%) | 1.550 (−1.5%) | 1.56 (−2.1%) |
| Morgenstern-Price (DWW 3-stage), SLOPE/W's own model on its critical circle | 1.538 | — | 1.550 (−0.8%) | — |

The geometry is taken from this model's own .gsz (read with `xslope.geostudio.read_gsz`) rather than traced from Slide's unlabeled figure.

The last row is SLOPE/W's own model, read from its file with the
[GeoStudio importer](../usage/geostudio.md#staged-rapid-drawdown), rapid drawdown
included, and solved on SLOPE/W's own critical circle with SLOPE/W's method.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.42; Duncan, Wright & Wong (1990).

<!-- test: file=files/geostudio/gs2_42.xlsx, type=single_circle, rapid=true, num_slices=60, fs_mprice=1.538, benchmark=GS-2.42 -->

### 🟢 2.43 — Rapid Drawdown – Pilarcitos Dam {#gs-2-43}

A three-stage rapid-drawdown analysis of Pilarcitos Dam — a homogeneous earthfill embankment (Duncan, Wright & Wong 1990) drawn down from 72 to 37 ft, a documented drawdown-failure case. It verifies XSLOPE's staged rapid-drawdown procedure.

**Input:** [vp097.xlsx](files/rocscience/vp097.xlsx) · **SLOPE/W's own model:** [gs2_43.xlsx](files/geostudio/gs2_43.xlsx) · **Rocscience detail:** [VP97](rocscience.md#vp97)

![vp097: inputs and representative solution](images/vp097.png)

| Method | XSLOPE | DWW | Slide | SLOPE/W |
|---|---|---|---|---|
| Bishop | 1.042 | 1.05 (−0.8%) | 1.043 (−0.1%) | — |
| Spencer | 1.044 | 1.05 (−0.6%) | 1.043 (+0.1%) | — |
| Morgenstern-Price, SLOPE/W's own model on its critical circle | 1.050 | — | — | 1.050 (0.0%) |

The last row is SLOPE/W's own model, read from its file with the
[GeoStudio importer](../usage/geostudio.md#staged-rapid-drawdown), rapid drawdown
included, and solved on SLOPE/W's own critical circle with SLOPE/W's method.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.43; Duncan, Wright & Wong (1990).

<!-- test: file=files/geostudio/gs2_43.xlsx, type=single_circle, rapid=true, num_slices=60, fs_mprice=1.050, benchmark=GS-2.43 -->

### 🟢 2.45 — Eurocode 7: Cutting in Clay {#gs-2-45}

A 1:2 cutting in a homogeneous clay (characteristic c′ = 10, φ′ = 28°, γ = 20) with a
water table and a 35 kPa permanent crest surcharge, checked to Eurocode 7 Design
Approach 3 (after the *Designers' Guide to Eurocode 7*). XSLOPE has no native
partial-factor feature, so the DA3 material factors (set M2) are baked into the
authored material — c′* = 10/1.25 = 8.0 kPa, φ′* = atan(tan 28°/1.25) = 23.04° — with
soil weight and the permanent surcharge at their factor of 1.0. An ordinary analysis of
the factored model then reproduces GeoStudio's Overdesign Factor (ODF).

**Input:** [gs2_45.xlsx](files/geostudio/gs2_45.xlsx)

![gs2_45: inputs and representative solution](images/gs2_45.png)

| Method | XSLOPE | SLOPE/W (ODF) | *Designers' Guide to Eurocode 7* (Bishop) | Note |
|---|---|---|---|---|
| Spencer | 1.173 | 1.174 (−0.1%) | — | on SLOPE/W's own critical circle the two agree to −0.09% |
| Bishop | 1.172 | 1.173 (−0.1%) | 1.193 (−1.8%) | — |

Janbu is not compared (XSLOPE reports the f₀-corrected value; the manual's column is
uncorrected).

**Sources:** GeoStudio SLOPE/W Verification Manual §2.45; *Designers' Guide to
Eurocode 7*.

<!-- test: file=files/geostudio/gs2_45.xlsx, type=circular_search, num_slices=40, fs_spencer=1.173, fs_bishop=1.172, benchmark=GS-2.45 -->

### 🟢 2.46 — Eurocode 7: Earth Dam {#gs-2-46}

A homogeneous clay dam (characteristic c′ = 12, φ′ = 20°, γ = 19.2) with an upstream
reservoir at 5.1 m total head, analyzed as coupled steady-state seepage + slope
stability under Eurocode 7 Design Approach 1, Combination 2 (after *Smith's Elements of
Soil Mechanics*, ex. 5.12). Pore pressures come from an XSLOPE finite-element seepage
solve (u = 'seep'); the DA1-C2 material factors (set M2) are baked in — c′* = 9.6
kPa, φ′* = 16.23° — so an ordinary analysis yields the Overdesign Factor.

**Input:** [gs2_46.xlsx](files/geostudio/gs2_46.xlsx) (+ `gs2_46_mesh.json`,
`gs2_46_seep.csv`)

![gs2_46: inputs and representative solution](images/gs2_46.png)

| Method | XSLOPE | SLOPE/W (ODF) | *Smith's Elements of Soil Mechanics* (Bishop) | Note |
|---|---|---|---|---|
| Morgenstern-Price, free search | 1.073 | 1.091 (−1.6%, base-truncated composite minimum) | — | pore pressures from XSLOPE's own FE seepage, whose phreatic reproduces SEEP/W's to ~0.1–0.2 m |
| Bishop, free search | 1.075 | 1.092 (−1.6%, base-truncated composite minimum) | 1.07 (+0.5%) | — |

XSLOPE's free search finds a slightly more critical downstream surface than SLOPE/W's,
landing on the value in *Smith's Elements of Soil Mechanics*, where SLOPE/W reports its base-truncated composite
minimum — a search-coverage difference, not a model one. Janbu is not compared
(corrected vs uncorrected convention).

**Sources:** GeoStudio SLOPE/W Verification Manual §2.46; *Smith's Elements of Soil
Mechanics* (8th ed.), ex. 5.12.

<!-- test: file=files/geostudio/gs2_46.xlsx, type=circular_search, num_slices=40, fs_mprice=1.073, fs_bishop=1.075, fs_spencer=1.074, benchmark=GS-2.46 -->

### ⊘ 2.47 — Compound Strength vs Anisotropic Function {#gs-2-47}

A faulted rock section verifying SLOPE/W's two orientation-dependent strength models against
one another, an anisotropic strength function and a compound strength. In both, each slice's base
angle is measured against a discontinuity dip, and the strength on that base is interpolated between
the discontinuity's strength and the intact rock's. XSLOPE's material model has no such term — a
material's cohesion and friction angle are the same on every slice base that crosses it — so the
section cannot be built, and the `.gsz` importer flags this on import rather than returning a
plausible wrong answer. The vendor's own results show that the strength model accounts for all of the
difference:

| Strength model (same surface) | XSLOPE | SLOPE/W | Note |
|---|---|---|---|
| Anisotropic function | — (blocked) | 1.113 | no XSLOPE counterpart — the orientation term has no equivalent |
| Compound strength | — (blocked) | 1.118 | the two formulations differ by 0.4% on the *same* surface |

The two formulations agree with each other on a fixed surface, so a factor of safety computed
without the orientation term would be wrong for a reason no search could recover. The 21-material
section also has no printed coordinate table, so its geometry would have to be digitized from the
figure.

**Sources:** GeoStudio SLOPE/W Verification Manual §2.47.

## Transient seepage (SEEP/W) {#transient-seepage}

### 🟢 SEEPW-T01 — Simulating consolidation with SEEP/W {#seepw-t01}

The SEEP/W example that reproduces **Terzaghi one-dimensional consolidation** as an
uncoupled seepage run: a 0.05 m saturated clay column (K = 1×10⁻⁸ m/s,
m_v = 0.005 /kPa, c_v = 2.04×10⁻⁷ m²/s) carries a uniform initial excess pore pressure of
10 kPa and drains at both ends. The problem is linear and saturated, so it tests the
**saturated storage term** against a closed form. The excess pressure is carried on a 100 m
datum offset, as in the [GW15–21](rocscience_groundwater.md) consolidation problems, so
γ_w(h − 100) compares directly with SEEP/W's `node.csv` in kPa.

**Input:** [gs2_cons.xlsx](files/geostudio/gs2_cons.xlsx)

![SEEPW-T01: Terzaghi consolidation isochrones](images/gs2_cons.png){width=800px}

| t (s) | U (Terzaghi) | XSLOPE center | Terzaghi center $u_e$ | SEEP/W center |
|:---:|:---:|:---:|:---:|:---:|
| 150 | 25% | 9.96 kPa | 9.97 kPa (−0.01) | 9.86 kPa (+0.10) |
| 604 | 50% | 7.78 kPa | 7.78 kPa (0.00) | 7.86 kPa (−0.08) |
| 1460 | 75% | 3.95 kPa | 3.93 kPa (+0.02) | 4.77 kPa (−0.82) |

XSLOPE sits on the Terzaghi closed form to within 0.02 kPa at the column center at every
time. SEEP/W, beside it, agrees at early time but lags the closed form by t = 1460 s
(its own reported degree of consolidation is 24/48/69 % against Terzaghi's 25/50/75 %),
because it runs only ten exponential time steps; in the figure its green t = 1460 s dots stand
off the analytical curve while XSLOPE's open circles lie on it.

**Sources:** GeoStudio SEEP/W example "Simulating Consolidation with SEEP/W"; Terzaghi
(1943), *Theoretical Soil Mechanics*, Eq. 17.3.

<!-- test: file=files/geostudio/gs2_cons.xlsx, type=tseep_head, target_size=0.001, time=150, max_head_change_frac=0.02, points=0.005:0.0125:100.9073;0.005:0.025:101.0165;0.005:0.0375:100.9073, tolerance=0.02, precision=tolerance, precision_reason=the tag holds the closed-form value and the solve differs from it by the discretization error the tolerance covers, benchmark=SEEPW-CONS-t150 -->
<!-- test: file=files/geostudio/gs2_cons.xlsx, type=tseep_head, target_size=0.001, time=604, max_head_change_frac=0.02, points=0.005:0.0125:100.5683;0.005:0.025:100.7928;0.005:0.0375:100.5683, tolerance=0.02, precision=tolerance, precision_reason=the tag holds the closed-form value and the solve differs from it by the discretization error the tolerance covers, benchmark=SEEPW-CONS-t604 -->
<!-- test: file=files/geostudio/gs2_cons.xlsx, type=tseep_head, target_size=0.001, time=1460, max_head_change_frac=0.02, points=0.005:0.0125:100.2834;0.005:0.025:100.4008;0.005:0.0375:100.2834, tolerance=0.02, precision=tolerance, precision_reason=the tag holds the closed-form value and the solve differs from it by the discretization error the tolerance covers, benchmark=SEEPW-CONS-t1460 -->

### 🟢 SEEPW-T02 — Verification: infiltration into dry soil {#seepw-t02}

The **unsaturated** counterpart to T01: a 1 m column, initially dry at a uniform pressure
head ψ = −8 m, is ponded at the surface (ψ = 0), and a sharp wetting front advances downward
over 46,800 s. It exercises the van Genuchten moisture-capacity storage C(ψ) and the van
Genuchten–Mualem relative permeability kr(ψ) (α = 1.0 /m, n = 1.53, Ksat = 1×10⁻⁶ m/s). A
uniform ψ with a unit downward gradient is itself a steady state, so the steady initial solve
returns the dry column directly.

**Input:** [gs2_infil.xlsx](files/geostudio/gs2_infil.xlsx)

![SEEPW-T02: infiltration front vs SEEP/W](images/gs2_infil.png){width=700px}

The comparison is against SEEP/W's own `node.csv` pressure field at the final time; the
published external reference is the [Warrick, Lomen & Yates (1985)](https://doi.org/10.2136/sssaj1985.03615995004900010006x)
semi-analytical profile. XSLOPE reproduces the **wetted zone** behind the front to within
0.021 m of head:

| y (m) | XSLOPE ψ | SEEP/W ψ (Δ = XSLOPE − SEEP/W) |
|:---:|:---:|:---:|
| 0.6 | −0.1866 m | −0.166 m (−0.0206 m) |
| 0.7 | −0.0716 m | −0.064 m (−0.0076 m) |
| 0.8 | −0.0211 m | −0.020 m (−0.0011 m) |
| 0.9 | −0.0023 m | −0.003 m (+0.0007 m) |

Below the front the two agree to 0.002 m. At the front itself the mid-front (ψ = −4 m)
crossing lands at y = 0.393 in XSLOPE against y = 0.380 in SEEP/W, the expected
**lumped-mass vs consistent-mass** difference: XSLOPE's lumped mass matrix damps the front
oscillations SEEP/W's own write-up warns about, at the cost of a slightly smeared front. The
four wetted-zone points are checked at a 0.08 m tolerance, wide enough to carry that offset.

**Sources:** GeoStudio SEEP/W example "Verification – Infiltration into Dry Soil";
Warrick, Lomen & Yates (1985), *Soil Sci. Soc. Am. J.* 49.

<!-- test: file=files/geostudio/gs2_infil.xlsx, type=tseep_head, target_size=0.01, time=46800, max_head_change_frac=0.01, points=0.025:0.6:0.4134;0.025:0.7:0.6284;0.025:0.8:0.7789;0.025:0.9:0.8977, tolerance=0.08, benchmark=SEEPW-INF -->

### 🟢 SEEPW-T03 — Rapid drawdown {#seepw-t03}

A two-dimensional reservoir drawdown on a 10 m silty-clay embankment dam with a free-draining
toe drain, starting from steady state under a reservoir at el. 8. The reservoir is drained
**instantaneously** (8 → 0 m at t = 0) and **slowly** (8 → 0 m linearly over 5 days), both run
for 30 days; a node on the upstream face is held at the reservoir head only while submerged and
becomes a potential seepage face once the water line drops below it. The fill's retention curve
is fitted to van Genuchten α = 0.338 /m, n = 1.85 over the vendor's 20 tabulated points.

**Input:** [gs2_rdd_inst.xlsx](files/geostudio/gs2_rdd_inst.xlsx) (instantaneous),
[gs2_rdd_slow.xlsx](files/geostudio/gs2_rdd_slow.xlsx) (slow)

![SEEPW-T03: the dam with its seepage boundary conditions, the same section for both drawdown rates](images/gs2_rdd_inst_inputs.png){width=1000px}

![SEEPW-T03: interior total head vs time, XSLOPE vs SEEP/W](images/gs2_rdd.png)

The example is compared twice, on the pore-pressure field and on the
factor-of-safety-vs-time curve the vendor publishes from it. Each SEEP/W head below is the
vendor's own solved `node.csv` field. Both programs' heads are read inside the element of
their own mesh that holds the station:

| station (x, y) | state | XSLOPE h | SEEP/W h (Δ head) |
|---|---|:---:|:---:|
| (20, 5) | IC (full reservoir) | 7.287 m | 7.288 m (−0.001 m) |
| (25, 5) | IC (full reservoir) | 6.249 m | 6.253 m (−0.004 m) |
| (30, 3) | IC (full reservoir) | 4.978 m | 4.981 m (−0.003 m) |
| (20, 5) | slow, t = 1.2 d | 6.505 m | 6.511 m (−0.006 m) |
| (30, 3) | slow, t = 1.2 d | 4.894 m | 4.891 m (+0.003 m) |
| (20, 5) | instantaneous, t = 30 d | 3.731 m | 3.810 m (−0.079 m) |
| (35, 2) | instantaneous, t = 30 d | 2.272 m | 2.314 m (−0.042 m) |

The interior field tracks SEEP/W to within 0.001–0.079 m of head, 0.01–1.0% of the 8 m
drawdown. The steady initial condition and the slow drawdown agree to 0.006 m or better at every
station. The largest gap is the drained state at the end of the instantaneous run, where XSLOPE
sits 0.04–0.08 m below SEEP/W. Two setup differences remain untranscribed, the vendor's finer
quad-dominant core mesh and its saturated-only toe drain, and neither has been tested as the
cause of that gap.

**Factor of safety versus time.** The published answer is a curve: a stability analysis reads
the pore pressures of every saved step. Both programs run **Spencer** with entry along the crest
(x = 23–27) and exit along the lower upstream face (x = 3–10), and the reservoir load follows
the pool.

![SEEPW-T03: factor of safety vs time, XSLOPE vs SLOPE/W](images/gs2_rdd_fs.png)

Each SLOPE/W value below is the vendor's own solved minimum at that step.

**Instantaneous drawdown** (reservoir removed at t = 0):

| step | t (days) | XSLOPE FS | SLOPE/W FS (Δ) |
|:---:|:---:|:---:|:---:|
| 0 | 0 | 1.669 | 1.672 (−0.003) |
| 1 | 0.25 | 0.933 | 0.829 (+0.104) |
| 2 | 0.63 | 0.991 | 0.965 (+0.026) |
| 3 | 1.20 | 1.021 | 1.009 (+0.012) |
| 4 | 2.06 | 1.047 | 1.039 (+0.008) |
| 5 | 3.37 | 1.073 | 1.065 (+0.008) |
| 6 | 5.35 | 1.100 | 1.094 (+0.006) |
| 7 | 8.33 | 1.130 | 1.124 (+0.006) |
| 8 | 12.85 | 1.163 | 1.157 (+0.006) |
| 9 | 19.68 | 1.198 | 1.194 (+0.004) |
| 10 | 30.00 | 1.237 | 1.234 (+0.003) |

**Slow drawdown** (reservoir falls 8 → 0 m over 5 days):

| step | t (days) | XSLOPE FS | SLOPE/W FS (Δ) |
|:---:|:---:|:---:|:---:|
| 0 | 0 | 1.669 | 1.672 (−0.003) |
| 1 | 0.25 | 1.570 | 1.579 (−0.009) |
| 2 | 0.63 | 1.476 | 1.480 (−0.004) |
| 3 | 1.20 | 1.364 | 1.366 (−0.002) |
| 4 | 2.06 | 1.236 | 1.236 (0.000) |
| 5 | 3.37 | 1.116 | 1.107 (+0.009) |
| 6 | 5.35 | 1.085 | 1.078 (+0.007) |
| 7 | 8.33 | 1.120 | 1.114 (+0.006) |
| 8 | 12.85 | 1.156 | 1.151 (+0.005) |
| 9 | 19.68 | 1.194 | 1.190 (+0.004) |
| 10 | 30.00 | 1.233 | 1.231 (+0.002) |

Both curves match in shape: the instantaneous case drops below 1 immediately and climbs
back as the trapped pore pressures dissipate, the slow case never reaches 1, and both end at
the same drained state. Twenty of the twenty-two steps agree to 0.012 or better. The
exceptions are the instantaneous case's first two steps after drawdown, its minimum six hours in,
0.933 against 0.829, and 0.991 against 0.965 at 0.63 days, where the slope is held up almost
entirely by undissipated pore pressure. There the gap to SLOPE/W is 0.104 and 0.026, and it is
not traced.

**Sources:** GeoStudio SEEP/W example "Rapid Drawdown" (Seequent).

<!-- test: file=files/geostudio/gs2_rdd_inst.xlsx, type=tseep_head, target_size=0.7, time=0, max_head_change_frac=0.05, points=20:5:7.287;25:5:6.249;30:3:4.978;35:2:3.395, tolerance=0.03, benchmark=SEEPW-RDD-inst-ic -->
<!-- test: file=files/geostudio/gs2_rdd_inst.xlsx, type=tseep_head, target_size=0.7, time=2592000, max_head_change_frac=0.05, points=20:5:3.731;25:5:3.775;30:3:3.190;35:2:2.272, tolerance=0.03, benchmark=SEEPW-RDD-inst-end -->
<!-- test: file=files/geostudio/gs2_rdd_slow.xlsx, type=tseep_head, target_size=0.7, time=103638, max_head_change_frac=0.05, points=20:5:6.505;25:5:6.021;30:3:4.894;35:2:3.374, tolerance=0.03, benchmark=SEEPW-RDD-slow-mid -->
<!-- test: file=files/geostudio/gs2_rdd_slow.xlsx, type=tseep_head, target_size=0.7, time=2592000, max_head_change_frac=0.05, points=20:5:3.764;25:5:3.808;30:3:3.222;35:2:2.295, tolerance=0.03, benchmark=SEEPW-RDD-slow-end -->
<!-- test: file=files/geostudio/gs2_rdd_inst.xlsx, type=fs_vs_time, method=spencer, target_size=0.7, max_head_change_frac=0.05, num_slices=40, times=0;21600;54259;103638;178298;291181;461858;719916;1110093;1700031;2592000, expected=1.669;0.933;0.991;1.021;1.047;1.073;1.100;1.130;1.163;1.198;1.237, critical_time=21600, min_fs=0.933, tolerance=0.005, benchmark=SEEPW-RDD-inst-fs -->
<!-- test: file=files/geostudio/gs2_rdd_slow.xlsx, type=fs_vs_time, method=spencer, target_size=0.7, max_head_change_frac=0.05, num_slices=40, times=0;21600;54259;103638;178298;291181;461858;719916;1110093;1700031;2592000, expected=1.669;1.570;1.476;1.364;1.236;1.116;1.085;1.120;1.156;1.194;1.233, critical_time=461858, min_fs=1.085, tolerance=0.005, benchmark=SEEPW-RDD-slow-fs -->

### 🟢 SEEPW-T04 — Leakage from pond with clay liner {#seepw-t04}

A storage-driven **water-table rise** through an exit face. A clay-lined pond on a hillside
(a symmetric half-model) is filled to a constant level, water leaks through the liner into the
embankment, and over 240 days the water table rises from its far-field position at el. 4 to a
near-steady leaking state that drains out the downstream seepage face. The pond is the same
reservoir series as [T03](#seepw-t03), run in the filling direction, stepping to
head 10.5 m at t = 0. The fill is Ksat = 1.157×10⁻⁶ m/s and the liner about 12× less permeable,
9.259×10⁻⁸ m/s.

SEEP/W ships θ(ψ) and k(ψ) as two independent 20-point tables, and XSLOPE drives both from one
(α, n), so the pairs are fitted to the conductivity tables (fill α = 0.661 /m, n = 1.988; liner
α = 0.168 /m, n = 1.603): the liner's conductivity at the ≈7 kPa suction beneath the pond sets
the leakage rate. The model is meshed with linear elements, as SEEP/W's is, with the liner at the
vendor's own 0.125 m.

**Input:** [gs2_pond.xlsx](files/geostudio/gs2_pond.xlsx)

![SEEPW-T04: the clay-lined pond with its seepage boundary conditions](images/gs2_pond_inputs.png){width=1000px}

![SEEPW-T04: water-table rise vs time, XSLOPE vs SEEP/W](images/gs2_pond.png){width=800px}

The published answer is a water-table-rise-vs-time graph with no closed form, so the
comparison is SEEP/W's own solved `node.csv`, with both programs' heads read as on [T03](#seepw-t03):

| station (x, y) | state | XSLOPE h | SEEP/W h (Δ head) |
|---|---|:---:|:---:|
| (5, 2) | IC (pre-fill) | 4.000 m | 4.000 m (0.00 m) |
| (5, 2) | t = 24 d (filling) | 4.064 m | 4.133 m (−0.07 m) |
| (3, 5) | t = 24 d (filling) | 4.133 m | 4.251 m (−0.12 m) |
| (5, 2) | t = 240 d (near-steady) | 6.467 m | 6.464 m (+0.00 m) |
| (10, 3) | t = 240 d (near-steady) | 5.903 m | 5.900 m (+0.00 m) |
| (15, 4) | t = 240 d (near-steady) | 5.241 m | 5.238 m (+0.00 m) |

The initial condition is exact and the near-steady leaking state tracks SEEP/W to
**±0.02 m** at every station, 0.3% of the 6.5 m pond head. The largest differences are on the
*filling* frame at 24 days, where XSLOPE is 0.07–0.12 m low and fills a little more slowly
than SEEP/W. Both programs apply the specific storage S<sub>s</sub> only below the water
table and take the storage above it from the retention curve, and on a 240-day leak into
unsaturated fill that convention governs the filling rate; the same term sets the timing of
[GW18](rocscience_groundwater.md#gw18). The row is rated on the initial and 240-day states,
and the 24-day frame is shown for comparison.

**Sources:** GeoStudio SEEP/W example "Leakage from Pond with Clay Liner" (Seequent).

<!-- test: file=files/geostudio/gs2_pond.xlsx, type=tseep_head, target_size=0.5, refine_factor=2, time=0, max_head_change_frac=0.05, points=5:2:4.0000;10:3:4.0000;15:4:4.0000, tolerance=0.03, benchmark=SEEPW-POND-ic -->
<!-- test: file=files/geostudio/gs2_pond.xlsx, type=tseep_head, target_size=0.5, refine_factor=2, time=2081483, max_head_change_frac=0.05, points=5:2:4.0639;3:5:4.1329, tolerance=0.03, benchmark=SEEPW-POND-mid -->
<!-- test: file=files/geostudio/gs2_pond.xlsx, type=tseep_head, target_size=0.5, refine_factor=2, time=2.0736e+07, max_head_change_frac=0.05, points=5:2:6.4673;10:3:5.9034;15:4:5.2411, tolerance=0.03, benchmark=SEEPW-POND-end -->

### 🟢 SEEPW-T05 — Mineral heap leaching {#seepw-t05}

A one-dimensional column of leach ore under a surface irrigation flux, testing the
**specified-flux (Neumann) boundary** and the van Genuchten moisture-capacity storage in a
gravity-drained unsaturated column. The 8 m uniform ore column (Ksat = 5×10⁻⁶ m/s) drains
freely at its base and takes a downward flux at its top, bound to a `tseep` series: the initial
condition is the low-rate steady state (q = 3×10⁻⁷ m/s), and at t = 0 the series steps to the
high rate (q = 3×10⁻⁶ m/s). That initial state is a gravity-drained **unit-gradient** profile,
which only XSLOPE's unsaturated initial-condition solver finds, so the column's impermeable
upper side is declared a potential seepage face; it never activates, but it routes the t = 0
solve through that solver.

The vendor ships this ore's retention and conductivity as independent 20-point curves, and
XSLOPE carries one van Genuchten pair per material, so the pair is fitted to the
**conductivity**, by least squares in log₁₀ kr over the suctions the run reaches, the rule
[SEEPW-T04](#seepw-t04) and [GW20](rocscience_groundwater.md#gw20) are built on. The largest
suction in the mesh over the run is 0.785 m, and the fit over ψ ≤ 0.8 m gives
**α = 1.3642 /m, n = 1.9888**, holding the conductivity table to 0.0009 decades rms and the
retention table to 0.0033 in water content.

**Input:** [gs2_heap.xlsx](files/geostudio/gs2_heap.xlsx)

![SEEPW-T05: pressure-head profile vs time, XSLOPE vs SEEP/W](images/gs2_heap.png){width=800px}

The published answer is a graphical water-content and flow-rate response with no closed
form, so the comparison is SEEP/W's own solved `node.csv`:

| Frame | XSLOPE total head at y = 2 / 4 / 6 m | Δ vs SEEP/W (bound over the sampled stations) |
|---|---|---|
| Initial condition, low rate (t = 0) | 1.2206 / 3.2179 / 5.2179 | within 0.003 m of head |
| High-rate near-steady (t = 96 h) | 1.7996 / 3.8368 / 5.8370 | within 0.07 m, and 0.001 m at y = 6 m |

SEEP/W's per-station values are Seequent's and are not reproduced, so the comparison column
carries the bound the frames satisfy. Both unit-gradient plateaus land on SEEP/W's. What stands
off is the descending wetting front and the layer above the drained base, up to 0.12 m drier
across the front at the middle frame and 0.18 m in the bottom meter at the end frame: the storage
side of the same (α, n), which the conductivity fit does not reach.

**Sources:** GeoStudio SEEP/W example "Mineral Heap Leaching" (Seequent).

<!-- test: file=files/geostudio/gs2_heap.xlsx, type=tseep_head, target_size=0.2, time=0, max_head_change_frac=0.05, points=0.1:2:1.2206;0.1:4:3.2179;0.1:6:5.2179, tolerance=0.03, benchmark=SEEPW-HEAP-ic -->
<!-- test: file=files/geostudio/gs2_heap.xlsx, type=tseep_head, target_size=0.2, time=345600, max_head_change_frac=0.05, points=0.1:2:1.7996;0.1:4:3.8368;0.1:6:5.8370, tolerance=0.03, benchmark=SEEPW-HEAP-end -->

### ⊘ SEEPW-T06 — Infiltration into multi-layered system {#seepw-t06}

A laboratory column ponds water on a fourteen-layer soil profile and follows a wetting front
down (the "Infiltration" analysis), then lets it drain (a "Drainage" child). The drainage leg is
hysteretic, and XSLOPE carries a single retention curve per material, so it cannot be
reproduced. Two features of the vendor model block the infiltration leg, either one alone:

1. **A measured, per-layer initial condition**, with a −50 kPa suction spike between −5 and
   −30 kPa layers near the surface, which no steady solve returns. The transient solver takes
   an arbitrary initial field through its `h_init` argument, but the regression check computes
   the initial condition as a t = 0 **steady** solve, so the run cannot be checked against the
   vendor's.
2. **A unit-gradient (free-drainage) base boundary.** XSLOPE's seepage boundary conditions are
   specified head, specified flux and potential seepage face, and an exit face clamps the base to
   ψ = 0 rather than letting it drain under a unit gradient.

The van Genuchten storage and kr path this example would exercise is covered by
[SEEPW-T02](#seepw-t02) and [SEEPW-T05](#seepw-t05).

**Sources:** GeoStudio SEEP/W example "Infiltration into Multi-Layered System" (Seequent);
field / HYDRUS-1D references (Zettl 2011, Huang 2011).

### 🟢 SEEPW-T07 — GeoStudio-PEST Multistep Outflow {#seepw-t07}

A multistep-outflow laboratory experiment: a coarse-sand sample (S_y = 0.319) on a saturated
ceramic plate two orders of magnitude less permeable, which meters the outflow, with the base
**suction** stepped more negative in five stages over ~61 hours. It exercises the unsaturated
storage term C(ψ) under a stepped specified-pressure-head boundary. The base head is negative at
every stage (−0.073 m initially, then −0.093 … −0.175 m) and is carried by a time-varying
**head** (plain-Dirichlet) series held at every node at all times, since a *reservoir* series
holds a node only while the water stands over it and would leave the base, which the water
never covers, no-flow, dropping the suction.

The vendor's 80-point retention and conductivity splines are PEST-calibrated closed forms, so the
three parameters behind them are read back out of the tables: **α = 8.893966 /m, n = 10.190410,
l = 0.295141**, with θ<sub>s</sub> = 0.348 and θ<sub>r</sub> = 0.0290384 the tables' own
plateaus, closing the retention table to 2.3 × 10⁻¹⁰ rms in water content and the conductivity
table to 1.9 × 10⁻⁷ rms in decades. The Mualem exponent l is what the row turns on: at the
blank-cell value l = ½ used by [SEEPW-T04](#seepw-t04), [SEEPW-T05](#seepw-t05) and
[GW20](rocscience_groundwater.md#gw20), no single (α, n) reproduces both curves, and one of them
is 0.094 decades rms off.

The published answer is the lab outflow curve the PEST loop fits, so the row is held to
XSLOPE's own solved head field with SEEP/W's `node.csv` as the comparison.

**Input:** [gs2_mso.xlsx](files/geostudio/gs2_mso.xlsx)

| t (s) | Stage base suction (m) | XSLOPE total head at y = 0.02 / 0.06 / 0.10 m | Nearest SEEP/W `node.csv` frame |
|---|---|---|---|
| 46,000 | −0.093 | −0.0932 / −0.0932 / −0.0930 | 46,650 s: −0.0932 / −0.0932 / −0.0931 |
| 132,000 | −0.134 | −0.1341 / −0.1332 / −0.1186 | 133,130 s: −0.1386 / −0.1333 / −0.1190 |
| 219,600 | −0.175 | −0.1740 / −0.1557 / −0.1291 | 219,600 s: −0.1740 / −0.1560 / −0.1294 |

Both columns carry the same gradient through the sample at every reporting time: 0.0001 m
apart at the first stage and 0.0003 m at the last, against the 0.102 m the base suction is
stepped through over the test. At the middle row the nearest SEEP/W frame, 133,130 s, is 130 s
past the fourth step, so its base station has begun to follow the new stage while XSLOPE's has
not; that accounts for all of the 0.0045 m in that row's first column, and the vendor's last
pre-step frame reads −0.1341 m there, XSLOPE's value to four decimals.

<!-- test: file=files/geostudio/gs2_mso.xlsx, type=tseep_head, target_size=0.004, time=46000, points=0.003:0.02:-0.0932;0.003:0.06:-0.0932;0.003:0.1:-0.0930, tolerance=0.01, benchmark=SEEPW-T07-t46000 -->
<!-- test: file=files/geostudio/gs2_mso.xlsx, type=tseep_head, target_size=0.004, time=132000, points=0.003:0.02:-0.1341;0.003:0.06:-0.1332;0.003:0.1:-0.1186, tolerance=0.01, benchmark=SEEPW-T07-t132000 -->
<!-- test: file=files/geostudio/gs2_mso.xlsx, type=tseep_head, target_size=0.004, time=219600, points=0.003:0.02:-0.1740;0.003:0.06:-0.1557;0.003:0.1:-0.1291, tolerance=0.01, benchmark=SEEPW-T07-t219600 -->

**Sources:** GeoStudio SEEP/W example "GeoStudio-PEST – Multistep Outflow" (Seequent).

## Slope stabilization (SIGMA/W) {#sigmaw}

### 🔴 SIGMAW-SRS — Slope stabilization with a sheet pile wall {#sigmaw-wall}

A slope standing just above failure on a 1 m band of weak clay, stabilized by a continuous sheet
pile wall driven through that band into the stiff soil below, and run with
SIGMA/W's **Strength Reduction Stability (SRS)**, the procedure XSLOPE's [SSRM](ssrm.md)
implements. It is the reference behind the applicability of XSLOPE's
[pile beam element](../piles/fem.md#applicability-continuous-walls-and-discrete-pile-rows). Three
zones, all γ = 20 kN/m³ and ν′ = 0.4:

| Zone | Elevation | E′ (kPa) | c′ (kPa) | φ′ (°) | Stress model |
|---|---|:---:|:---:|:---:|---|
| Sandy Clay | 6 → ground surface | 10,000 | 20 | 30 | Mohr-Coulomb, tensile strength 0 |
| Weak Clay | 5 → 6 | 5,000 | 0 | 10 | Mohr-Coulomb, tensile strength 0 |
| OC Soil | −4 → 5 | 500,000 | — | — | isotropic elastic — it carries no strength because it cannot fail |

The wall (E = 200 GPa, A = 0.02 m²/m, I = 0.0005 m⁴/m) is **continuous** out of plane, so a
plane-strain beam's section constants transcribe unchanged with a spacing of 1. The zero tensile
strength on both Mohr-Coulomb zones is the example's own printed property and is load-bearing:
without it the sandy clay carries tension to its Mohr-Coulomb apex, 34.6 kPa. Pore pressures are
XSLOPE's own finite-element seepage solve (`u = 'seep'`) of the example's stated boundary value
problem, which reproduces the water table the example states.

**Input:** [gs2_wall_none.xlsx](files/geostudio/gs2_wall_none.xlsx) (no wall) ·
[gs2_wall.xlsx](files/geostudio/gs2_wall.xlsx) (wall)

| Case | XSLOPE SSRM | SIGMA/W SRS | Other published values for the same model |
|---|---|---|---|
| No wall | 1.048 | 1.025 (+2.2%) | FE stability 1.035 (+1.3%) · Morgenstern-Price 1.033 (+1.5%) |
| Sheet pile wall | 1.691 | 1.4 (+20.8%) | — |

**Without the wall the two programs solve the same problem by the same procedure and agree. With
the wall the published factor is a reading, not a solver output:** SIGMA/W steps the reduction
factor up to 1.5 and reads "about 1.4" from the energy upturn and the inflection in the
crest-displacement curve, a curve still rising where it is read. That reading follows the plastic
displacement accumulated along the path of reduction factors, where XSLOPE asks of each trial factor
only whether the section reaches equilibrium at it. The stiffer the wall, the further the two
readings separate; without the wall, where the transition is sharp, they agree.

**What the wall carries.** The moment and shear XSLOPE recovers reproduce the published
distributions in shape: the moment is zero at the free head and toe and peaks at the base of the
weak band, 1,279 kN·m/m, and the shear holds one sign above that elevation (peak 558 kN/m) and
reverses below it (peak 1,059 kN/m). The example's diagrams have the same form and turning point,
with peaks of roughly 1,650 kN·m/m and 750 and 1,300 kN/m. XSLOPE's three peaks are each about
four-fifths of those, a difference in how much load the wall has taken up when each is read: the
published curves are printed at the last step, past the example's factor of safety.

![gs2_wall_none: inputs and the strength-reduction mechanism without the wall](images/gs2_wall_none.png)

![gs2_wall: inputs and the strength-reduction mechanism with the wall in place](images/gs2_wall.png)

![gs2_wall: the wall's bending moment (left) and shear (right) at the mechanism](images/gs2_wall_forces.png)

**Sources:** GeoStudio SIGMA/W example "Slope stabilization with piles" (Seequent).

<!-- test: file=files/geostudio/gs2_wall_none.xlsx, type=fem_ssrm, expected_fs=1.0484, element_type=tri6, tolerance=0.01, f_min=0.95, f_max=1.25, max_iter=16000, benchmark=SIGMAW-SRS-nowall, expected_elements=6484, expected_nodes=13127, f_stand=1.04375, f_fail=1.053125, check=edges -->
<!-- test: file=files/geostudio/gs2_wall.xlsx, type=fem_ssrm, expected_fs=1.691, element_type=tri6, tolerance=0.01, f_min=1.15, f_max=1.95, max_iter=16000, benchmark=SIGMAW-SRS-wall, f_stand=1.6875, f_fail=1.69375, check=edges, expected_elements=6532, expected_nodes=13223 -->
