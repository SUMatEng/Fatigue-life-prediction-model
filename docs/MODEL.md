# Model (single version)

The `+flpm` package implements one model. There are no presets or
switches for alternative physics; `flpm.options` holds only the loading
(R, target life) and numerical settings. No specimen dimension enters.

The user-facing tool is `flpm.fatigueLimit` (README): it builds the
populations from an XCT pore table and roughness profiles
(`flpm.poresFromXCT`, `flpm.surfaceFromProfiles`; see "Populations from
measurements" below), puts them in a round bar
(`flpm.body`) and runs `flpm.monteCarlo` (`'full'`) or `flpm.weakestLink`
(`'fast'`). It adds no physics to what is described below. Functions
outside the fatigue-limit scope are in `flpm.extras`.

## Defects

Each defect is idealised as a circular disc normal to the load (a pore
seen in projection on that plane):

* `size`: √area of the whole defect (mm). The equivalent-circle radius is
  r = √area/√π.
* `depth`: depth of its centre below the free surface (mm, ≥ 0).
* `position`: position of its centre along the free surface (mm). Only
  relative positions matter.
* `axial` (optional): position along the load axis (mm). If it is absent,
  all defects lie in one plane, which is the most severe case for
  interaction.

## Stress intensity (Murakami √area, half-space)

K = Y σ √(π A), where A is the effective √area.

| Class | Condition | A | Y |
|---|---|---|---|
| Internal | ligament t = z − r > 0 | √area | 0.5 × F_sub (below) |
| Surface-breaking | z ≤ r | √(area of the disc below the surface) |0.65 from the start; 0.72 after break-through of a sub-surface defect |

A pore close to the surface stays an internal defect while its ligament
is intact. The free surface raises its K by the factor F_sub (section
Flaw interaction; 1.28 at a ligament of 0.1 r, 1.06 at 0.5 r, 1.02 at
1 r). Once a crack has grown through the ligament it is a surface crack,
judged against the threshold it has built up on the way. Murakami's
proximity rule (a pore with a ligament below r/0.8 is a surface defect
that includes the ligament, Y 0.65) is the limit of this for thin
ligaments; until 1 Dec 2026 the tool applied it over the whole band,
which FE shows to be 15 to 55 % high in K for ligaments of 0.1 to 1 r
while the ligament is intact.

Roughness valleys are described in the section Surface roughness.

## Crack growth (NASGRO with closure build-up)

```
da/dN = C1 F ΔK^(m−p) (ΔK − ΔKth)^p,     a = √area
F     = U0^m − (U0^m − U^m)(1 − e^(−√(Δa/l)))
ΔKth  = ΔKth,eff + (ΔKth,lc(R) − ΔKth,eff)(1 − e^(−√(Δa/l)))
ΔK    = Y Δσ √(π (A + rp)),   rp = (1/6π)(Kmax/σ0)²     [Acta Eq. 12]
```

* U is Newman's closure ratio. l is the build-up length `mat.lRcurve`
  (see *R-curve length* below); with `lRcurve = []` it is the difference of
  the El Haddad lengths for ΔKth,lc and ΔKth,eff with Y = 0.65.
* A crack starts to grow when F₂ΔK ≥ ΔKth,eff, with
  F₂ = U0 − (U0 − U)(1 − e^(−√(Δa/l))).
* Load ratio (decision of 2 Dec 2026). ΔK is the full range. A crack
  without a wake is open only while the load is tensile, so
  U0 = min(1, Kmax/ΔK): 1 for R ≥ 0 and 1/(1 − R) for R < 0. Closure then
  builds up from U0 to Newman's U(R). The long-crack threshold of the
  material is measured at `mat.Rref` (0.1) and scales with closure,
  ΔKth,lc(R) = ΔKth,lc U(Rref)/U(R), not below ΔKth,eff. At R = 0.1 nothing
  changes. For the three materials the arrest at R = −1 is governed by the
  check F₂ΔK ≥ ΔKth,eff; the scaled ΔKth,lc keeps the two checks consistent
  and matters only for materials whose ΔKth,lc exceeds ΔKth,eff/U(Rref). The limit amplitude of a single defect at R = −1 over that at
  R = 0.1 is 1.4 to 1.9 for Ti64-AN (largest for small defects) and about
  2.0 for AlSi10Mg-AB; before this change it was 1.0 to 1.25 and 1.1 to
  1.8, because the compressive half of the cycle counted in full at
  onset. Limits: the build-up length l is that of Rref; the defect-free
  strength `dSigma_e` is not converted and must be given at the load
  ratio of the calculation; with residual stress the same rules use the
  local load ratio, so ΔKth,lc also changes at R = 0.1 where the residual
  stress is not zero; Newman's U depends strongly on the constraint
  factor α (U(0.1)/U(−1) = 1.38 for α = 1.11, 1.99 for α = 3.53).
* The build-up goes with √(Δa/l), not Δa/l (decision of 1 Dec 2026). An
  exponential in Δa/l has a finite slope at Δa = 0, so cracks from defects
  smaller than ΔKth,eff·l / (2(ΔKth,lc − ΔKth,eff)) can never arrest and the
  strength against defect size has a kink there (slope −0.50 to −0.27
  within 10 % of size for Ti64-AN). The square-root form rises steeply at
  first, arrest is possible from any defect size and the curve is smooth.
  Measured cyclic R-curves of PBF-LB AlSi10Mg support this start: power-law
  fits ΔKth = A(Δa/Δa_LC)^b + ΔKth,eff give b = 0.48 (as-built, R = 0.1) and
  0.37 to 0.57 for other conditions (Roveda et al., Int. J. Fatigue 175
  (2023) 107808, Table A2), i.e. close to a square root.

### R-curve length (decision of 2 Dec 2026)

The default build-up length l is the difference of the El Haddad lengths
of ΔKth,lc and ΔKth,eff (`lRcurve = []`; 86 µm for AlSi10Mg-AB since ΔKth,lc 2.2 (12 µm with the
earlier 1.26), 15 µm for Ti64-AB and 76.5 µm for Ti64-AN). On the blind Hills 2023 check no single
length reproduces all four surface conditions: the El Haddad length
reproduces the as-built and the 90 min (pore-governed) limits and is
12–14 % low at 5 and 15 min, a gap attributed to the surface input; a
length fitted to single-defect Kitagawa–Takahashi data (30 µm) fits the
surface-governed conditions and is 13 % high for pores; the measured
long-crack lengths below are 10–22 % low throughout. The lengths fitted
to measured cyclic R-curves are kept as an upper bracket, set by hand
(`flpm.material(name, 'lRcurve', value)`):

| Material | l (mm) | Source and fit |
|---|---|---|
| AlSi10Mg-AB | 0.15 | Roveda et al. (2023), as-built, R = 0.1: A = 0.44, b = 0.48, Δa_LC = 0.71 mm; least squares of 1 − e^(−√(Δa/l)) to the normalised power law over 0–3 mm |
| Ti64-AB, Ti64-AN | 0.45 | Patriarca et al., Adv. Eng. Mater. 26 (2024) 2400447: 80 % of ΔKth,stab at 200 µm, 90 % at 500 µm, ΔK(Δa=0)/ΔKth,stab ≈ 0.6–0.7; the two points give l = 260–1200 µm, 450 µm for a ratio of 0.65 |

**Caveat (transfer from long to small cracks).** These R-curves are
measured on long through-thickness cracks grown from EDM notches after
compression precracking (single-edge bending specimens), under plane
strain over most of the front. A small three-dimensional crack growing from
a pore builds up closure along a shorter, curved front, partly under plane
stress where it meets the free surface, and inside a sealed pore. Whether
it needs the same extension is not established. In addition, precracking
methods cannot resolve extensions below about 0.1 mm (Perghem et al.,
FFEMS 48 (2025) 3185), so the start of the curve is inferred from the fit,
not measured. The Ti-6Al-4V curves are for heat-treated material
(740 °C/130 min and 650 °C/2 h); no as-built R-curve was available, so the
same length is used for Ti64-AB. Effect on the single-pore limit relative
to the El Haddad-derived lengths: AlSi10Mg −2 % at 60 µm, −10 % at 500 µm;
Ti-6Al-4V −6 to −21 % (docs and figures in the KT calibration folder of
the project).
* Once ΔK ≤ ΔKth the crack is arrested: it does not grow. The 1e-12 m/cycle
  creep of the 2023–2025 code is not used.

Δa in F, F₂ and ΔKth is the advance of the crack front, that is the
uniform growth e of both semi-axes (`flpm.internal.shape`). Until
1 Dec 2026 the code used the increase of √area instead, which is √π = 1.77
times larger for a disc and built the threshold up too fast.

## Flat-disk check (FE, 1 Dec 2026)

Every defect is stressed as a flat crack of its projected area. This was
checked by elastic FE with an explicit crack front (K by displacement
extrapolation, front advanced in proportion to K³ and remeshed): 55
axisymmetric models of spheroidal pores with a ring crack and 20 shapes in
3D (spheres, elongated pores, six lack-of-fusion shapes with re-entrant
outline, near-surface pores, surface pits, valleys), each solved with the
real cavity and as a flat crack of the same outline. Shapes are synthetic
(no XCT volumes). Results, as K(FE)/K(model):

* Real cavity against the flat crack of the same outline: 0.95 to 1.04
  once the crack is deeper than a quarter of the cavity radius. Rounded
  cavities are lower before that (sphere 0.35 at 0.01 R, 0.85 at 0.1 R);
  they never exceed the disc by more than 2.3 %. The disc is kept.
* Regular pores (sphere, elongated 2:1 to 5:1): 0.98 to 1.02 with the
  aspect-ratio factor.
* Irregular voids: 1.02 to 1.14 (1.21 to 1.28 in the bay of a C shape
  while it fills). A convex-hull or bounding-ellipse area does not remove
  this (K ∝ area^¼). Irregular voids therefore carry a factor on K.
  Since 2 Dec 2026 the factor follows the solidity S of the projected
  outline (projected area over the area of its convex hull, in the plane
  normal to the load), fitted to FE of 47 synthetic voids at a crack
  advance of 0.3 r_eq (residual sd 0.04; medians 1.03 for S > 0.98, 1.07
  for 0.95 to 0.98, 1.15 for 0.90 to 0.95, 1.23 below 0.85; tested
  S = 0.79 to 0.99):

  ```
  f = 1.05 + (1 − S)          (flpm.internal.irregularFactor)
  f = 1.25                    when S is not known
  ```

  The constant 1.10 used until then was right near S = 0.95 and up to
  15 % low below S = 0.85. The XCT tables hold no solidity; sphericity and
  compactness are poor proxies (Spearman 0.4 to 0.5), so 1.25 applies
  until projected and convex-hull areas are exported. Inputs:
  `'KFactor'` of `flpm.defectPopulation` and `flpm.defectSet`,
  `'Irregular', true` with optional `'Solidity', S` in
  `flpm.poresFromXCT`. Which pores are irregular is the user's call; no
  descriptor threshold has been validated.
  Since 2 Dec 2026 the factor is the value at the void and decays
  linearly to 1 as the crack grows out of it:

  ```
  f(e) = 1 + (f − 1)(1 − e/L)   for e < L,   1 beyond
  e = (√area − √area₀)/√area₀,   L = max(0.3, 2(1 − S)) = max(0.3, 2(f − 1.05))
  ```

  with √area₀ the void's own projected size; L = 0.4 for the fallback
  1.25. FE growth runs: excess within 5 % of the rule at e = 0.27 to 0.34
  for S = 0.79 to 0.89 and at e = 0.70 for S = 0.67. The rule holds for
  internal and surface-breaking voids. A linked crack takes the largest
  factor of its members and restarts the decay from the hull
  (conservative). `flpm.weakestLink` and the fast method of
  `flpm.fatigueLimit` divide the arrest map by the undecayed factor,
  which is conservative.
* Near-surface pores: 0.61 to 0.95 before the ligament breaks, 0.97 to
  1.11 after. Surface pits: 0.93 to 1.07.
  Since 2 Dec 2026 a crack that started at a sub-surface defect and has
  broken through its ligament has Y = 0.72 instead of 0.65 (FE 0.67 to
  0.75 over growth of up to one equivalent radius after break-through,
  5 cases). Defects that break the surface from the start (pits,
  valleys) keep 0.65 (FE 0.59 to 0.69, depth/half-width 0.23 to 2.3). A
  linked crack with any sub-surface member counts as broken through.
* Valley formula K = 1.12 σ √(π depth), without shielding: 0.65 to 0.69
  for a pit-shaped valley (length 3 × depth), 0.78 to 0.90 for a groove
  8 × depth long. Not changed: a line profile gives no valley length.
* Tilted flat crack (analytical): the projected area is conservative
  (0.90 at 30°, 0.65 at 60°, energy-equivalent K).

Not covered: plasticity, closure, non-planar cracks from tilted pores.

## Smooth blunt voids (FE, decision of 3 Dec 2026)

The √area rule treats every void as a crack. A smooth void (gas pore,
smooth pit) is a notch: the crack that starts at it is first a short
crack in the notch field, with a lower K than the rule. FE of 32 smooth
voids, internal and surface pits (412 growth states, 3.3 % scatter;
starter cracks down to 0.03 r within 3 %), collapses onto

```
K / K_rule = [1 + (e*/e)^p]^(−1/(2p)),   e* = 0.385 / Kt²,   p = 1.735
```

* e is the relative growth of √area out of the void, √area/√area0 − 1,
  counted from the intrinsic crack length a0e = (1/π)(ΔKth,eff /
  (0.65 Δσe))² over the equivalent radius (about 23 µm for Ti64-AN and
  24 µm for AlSi10Mg-AB). Without it a blunt void has no finite onset.
* Kt is the peak stress of the uncracked void over the applied stress.
  From geometry, `flpm.internal.bluntKt(q)`: Kt = 1 + 1.18/q^0.965 with
  q = height along the load / mean diameter normal to the load (1 for a
  sphere, Kt 2.18; fit to the FE ellipsoids, 12 % rms).
* The limits are the short crack at a notch (K ∝ Kt √depth; the constant
  from that solution would be 0.354) and the √area rule (factor 1). Flat
  voids recover the rule; there are no classes and no switch.

Use: `flpm.defectSet(..., 'Kt', Kt)` per defect,
`flpm.defectPopulation(..., 'Kt', Kt)` per population,
`flpm.poresFromXCT(..., 'HeightRatio', q)` for a scan (one value, e.g. the
median bounding-box ratio). The default is Kt = ∞: no correction.

Effect on the limit of a single internal pore, against the rule
(`flpm.fatigueStrength`, before the blend with the defect-free strength):

| Pore | √area | Ti64-AN | AlSi10Mg-AB |
|---|---|---|---|
| Sphere (Kt 2.18) | 180 µm | +1 % | +3 % |
| Sphere | 800 µm | +5 % | +26 % |
| Height 2 × width (Kt 1.6) | 180 µm | +4 % | +8 % |
| Height 2 × width | 800 µm | +29 % | +60 % |

Limits.
* Not fitted to irregular voids or roughness valleys: valleys always keep
  their own rule, and `poresFromXCT` ignores `HeightRatio` with
  `Irregular`. If a defect is given both a `KFactor` and a `Kt`, both
  apply.
* The size of the effect for large pores depends on the intrinsic length:
  halving or doubling it changes the sphere at 800 µm in AlSi10Mg-AB from
  +26 % to +61 % or +9 %; up to about 110 µm the change stays at 3 % or
  less.
* A linked crack is crack-like (Kt = ∞ after link-up).
* The fast method (arrest map of `flpm.weakestLink`) keeps the √area
  rule, which is conservative; the factor acts in the `'full'` method and
  on a scanned bar.
* One height ratio per population, not per pore.

## Flaw interaction (interaction factor, link-up on contact, two checks)

Each defect is the ellipse of its projection on the plane normal to the
load (a disc of radius r = √area/√π without an aspect ratio), centred at
(position, depth, axial). The geometry functions below were fitted on
1 Dec 2026 to 399 three-dimensional FE models (quadratic tetrahedra, K_I
along the whole front by displacement extrapolation, mesh and read-off
distance scaled with the local gap). The FE reproduces Irwin's ellipse,
Kachanov & Laures 1989 / Fabrikant 1987 (coplanar discs), Isida 1985 /
Zhan & Wang 2006 (stacked discs) and Newman & Raju 1981 (surface cracks)
to about 1 %. Errors are the function divided by FE, minus one.

**1. Two cracks** (`flpm.internal.pairInteraction`). Kachanov's method of
average tractions for two penny cracks (Int. J. Solids Struct. 23 (1987)
23; Kachanov & Laures, Int. J. Fract. 41 (1989) 289) is kept:

```
p_i = 1 + Λ_ij p_j,     Λ_ij = ⟨σ̂_j⟩ over crack i
t_i(P) = 1 + p_j σ̂_j(P)              (traction on crack i)
K_i(Q) = 1/(π√(πr)) ∫ t_i(P) √(r² − ρ_P²)/|PQ|² dA      (Galin; Kassir & Sih)
γ_ij = max_Q K_i(Q) / K_i,alone
```

σ̂_j is Sneddon's stress of a penny crack under unit pressure
(`flpm.internal.pennyStress`). It is exact enough for discs. For
elongated pores the equal-area disc at the true centre is wrong by −29 to
+13 % (90 % of random pairs), so the two discs are given an effective
radius and the true gap:

1. u is the unit vector between the centres; each ellipse has the
   half-extent h_par along u and h_perp across u.
2. Effective radius ρ = h_perp (b/c)^0.27 (b ≤ c the semi-axes).
3. Gap g = shortest distance between the two ellipses; if the projections
   overlap, g = d − h_par,i − h_par,j < 0 (d the centre distance).
4. The discs of radii ρ_i, ρ_j are placed at the centre distance
   ρ_i + ρ_j + g, or max(0, ρ_i + ρ_j + g ρ_k/h_par,k) when g < 0 (k the
   crack with the smaller h_par), with the true offset H along the load.
5. For g > 0, (γ − 1) is multiplied by 1 + 0.66 exp(−(e/ρ_min)/0.06),
   e = √(g² + H²), because average tractions under-predict K at small
   gaps (1.27 instead of 1.30 at 0.1 r).

| Checked on | Error |
|---|---|
| 335 cracks in the pairs used for the fit | median −0.3 %, 90 % within −4.5 to +2.1 % |
| 110 cracks in random pairs not used for the fit | median −0.7 %, 90 % within −11 to +4.5 % |
| spheroidal pores with a ring crack, coplanar / offset | −0.7 to +4.8 % / −7.5 to −0.3 % |

Range of the fit: gap from 0.05 ρ, aspect ratio to 4, size ratio to 0.25,
offset to 2.5 ρ. The largest errors (to −38 %) are small pores mostly
hidden under a larger one on a plane about 0.3 r away.

6. **No shielding across crossed axes** (2 Dec 2026). A factor γ < 1 is
   kept only when the long axes are parallel (within 20°, or either
   outline within 1.1:1 of a circle) and the smaller projection lies
   wholly inside the larger; otherwise γ is set to 1. FE of 2:1 cracks
   over 2:1 cracks turned by 90° (H = 0.2 to 1.0 r, lateral shift 0 or
   half the long semi-axis) gave 0.86 to 1.14, where steps 1 to 5 gave
   0.75 to 0.81 and, for the shifted pair, 0.007 to 0.32: up to 35 %
   unconservative on the governing crack. The rule also removes shielding
   from parallel pairs that overlap only in part, which FE does show
   (0.87 for a disc 72 % under a 1.5:1 ellipse; 0.93 to 0.99 for equal
   cracks shifted by half their size), so it is conservative there by up
   to 15 %. It does not raise γ above 1: the shifted crossed pair at
   H = 0.2 r is still 14 % low (FE 1.14).

**2. Several neighbours** (`flpm.internal.interactionFactor`). Each
neighbour raises K on the part of the front that faces it, so the pair
effects are summed as angular profiles and not as numbers:

```
γ_i = 1 + max_θ Σ_j (γ_ij − 1) s(Δθ_j, x_j)
s = s∞ + (1 − s∞)/(1 + (Δθ/Δ0)²),   s∞ = 0.054 + 0.0106 ln x (0.02 … 0.6),   Δ0 = 57.3° x^0.353
```

Δθ_j is the angle from the direction of neighbour j and
x_j = √(g² + H²)/ρ_i (not below 0.03). A shielding neighbour (γ_ij < 1)
acts all round the front. Pairs farther apart than 4 (r_i + r_j) between
edges are left out (amplification below about 1 %). Against FE: 12
clusters of 3 to 5 discs −2.4 to +0.3 % (the plain sum of the pair
factors is up to 35 % high); 20 clusters of scanned pores −2.2 to +1.5 %.
The pair terms are re-evaluated whenever a crack has grown by more than
1 %; the surface term is re-evaluated at every increment.

**3. Free surface** (`flpm.internal.surfaceFactor`). A crack with an
intact ligament t to the surface has

```
F_sub = 1 + 0.0552 / (X^0.743 (1 + 0.467 X)^2.257),   X = t/ρ_s,   ρ_s = w (min(w,h)/max(w,h))^0.407
```

(w, h the half-extents along and normal to the surface). In the sum of
item 2 the surface is one more neighbour of strength F_sub − 1, in the
direction of the surface, with x = 2t/w. Against FE: 32 sub-surface
cracks (4 shapes, ligament 0.05 to 2 r) −3.7 to +6.3 %; 18 spheroidal
pores −5.7 to +5.6 %. Below X = 0.05, the thinnest ligament modelled,
F_sub is held at its value there (1.49 for a disc). The surface is flat
in these models; roughness and the curvature of the bar are not in F_sub.

**4. Link-up** (`flpm.internal.coalesce`). Cracks become one defect when
their projections touch, their planes are aligned (H ≤ 0.5 (l₁ + l₂),
l = 2r, the BS 7910 alignment rule as quoted in secondary sources; the
standard itself was not accessible), and they lie in one plane or a crack
has started to grow from one of them. The merged defect is the convex
hull of the projections, with

```
K = 1.07 × 0.5 σ √(π √A_hull)
```

(FE of 14 merged shapes: 1.04 to 1.08 times Murakami's formula up to an
aspect ratio of 3, 0.99 at 4). It is carried as an ellipse of the area of
the hull with the aspect ratio and centre of the containing rectangle,
keeps the largest member extension, and is named by the member with the
largest ΔK. Link-up is transitive.

**5. The merge rule: two checks.** No merge distance is chosen. A pair,
or a pore below the surface, fails only if it passes two checks, both of
which the growth calculation applies by itself:

* *Start.* A crack must start at the ligament: K with the interaction
  factor (items 1 to 3) against the threshold of a short crack.
* *Continuation.* When the ligament is crossed the pair is one defect
  (item 4), or the pore a surface crack (Y = 0.65). It must keep growing:
  its K against the threshold built up over the ligament.

For a thick ligament the pair behaves as separate pores with interaction.
For a ligament much shorter than the build-up length of the threshold
the merged defect meets a threshold that has hardly risen, which is
Murakami's and BS 7910's "treat as one defect". Those rules merge at gaps
of about one radius, where FE gives an interaction of 1.02 and the merged
defect a K 1.44 times that of the single pore.

Pores whose projections overlap on different planes shield or amplify
each other (FE: 0.69 to 1.44, median about 1.0) until a crack starts;
then they link up.

**Limitations (to confirm).**

* All FE is elastic and gives K_I only. Shear on offset planes is
  ignored, and nothing here shows how a ligament actually breaks.
* The angular profile for neighbours on other planes and the handling of
  shielding neighbours in a cluster are assumptions (two FE clusters with
  a neighbour on another plane: −2.4 and −1.5 %).
* Surface-breaking cracks interact with their neighbours as full ellipses
  in an infinite body; F_sub applies only while the ligament is intact.
* The front advances uniformly, although the interaction raises K only on
  the part of the front that faces the neighbour.
* Roughness valleys are in the same set. A valley interacts with pores
  as a penny crack of its depth; valleys do not interact with each other
  here, because their mutual shielding is in their geometry factor
  (Surface roughness).
* Cracks are taken as flat discs normal to the load. Tilted pores enter
  through their projected area (`flpm.projectedArea`), not their tilt.

## Surface roughness

A valley of depth d is a crack of that depth. Its stress intensity is
K = F σ √(π d), with F = 1.12 for a single valley and F < 1.12 when
neighbouring valleys shield it.

**Shielding from the measured profile** (`flpm.profileValleys`). Every
valley of a profile is an edge crack of its own depth at its own
position in a half-plane, and K of all of them is solved together
(displacement discontinuity method, `flpm.internal.edgeCrackArray`),
normalised by the single edge crack on the same discretisation. Equal
valleys at equal pitch reproduce Murakami's periodic solution
(`flpm.roughnessShielding`, Mater. Des. Eqs. 7–9) within about 4 %. On a
real profile the two differ where it matters: the periodic formula with
the mean Rv and RSm gives one factor for all valleys, whereas a valley
deeper than its neighbours is nearly unshielded and a valley beside a
deeper one is strongly shielded.

**Release of the shielding.** Shielding is a property of the
configuration, not of the valley. When a crack grows out of its valley
while the neighbours stay, it leaves their shadow:

```
F(Δa) = 1.1215 − (1.1215 − F0) exp(−Δa/λ)
```

`profileValleys` computes λ for the valleys above the threshold by
extending that crack alone (default 15 µm, the scale of the closure build-up) and solving again. For equal
valleys 160 µm apart, λ is 40 to 80 µm for depths of 20 to 80 µm. The
crack that governs the fatigue limit extends by tens of micrometres
before it arrests, so part of the shielding is lost before the arrest
condition is reached. With a fixed factor the strength of a shielded
surface is overestimated.

**In the model** (`flpm.defectPopulation('surface', ...)`,
`flpm.roughnessPopulation`). A valley is a shallow, wide surface crack of
its true depth (half-length `ValleyAspect` × depth along the surface,
default 10). For such a crack Murakami's limit √area = √10 × depth
applies, and Y = 0.65 F(h)/(0.65·10^¼) gives K = F(h) σ √(π h), h being
the current depth. As the crack grows and rounds, K tends to Murakami's
semi-elliptical surface crack. The population is peaks over threshold on
the valley depth (as in the published model), each sampled valley taking
the factor F0 of one of the measured valleys above the threshold.

**Assumptions to check.**

* 2D: valleys are long grooves normal to the load. The valley length is
  not measured by a line profile; `ValleyAspect` sets both the crack
  shape and the areal density (count per mm of profile divided by the
  valley length). Areal topography or XCT of the surface would replace
  this assumption.
* A valley is a crack of its depth, whatever its root radius, and there
  is no initiation phase. This is conservative for blunt valleys.
* Depths are measured from the mean line of the filtered profile
  (Gaussian, cutoff 0.8 mm), as for Rv.
* A stylus does not see re-entrant notches and reads adhered powder as
  peaks.
* The release law is fitted at one extension, with the neighbours not
  growing. If several neighbouring cracks grow together, shielding
  increases instead; the governing crack is by definition the one that
  outgrows the others.

## Residual stress (local mean-stress shift)

`flpm.options('ResidualStress', @(z) ...)` gives the residual stress
normal to the crack plane (MPa, tensile positive) as a function of depth
z (mm). At a defect centred at depth z:

```
Kmax = (σ_max + σ_res(z)) Y √(π A),   R_loc = (σ_min + σ_res)/(σ_max + σ_res)
```

The range ΔK is unchanged. Closure uses U(R_loc), also in U0 and in
ΔKth,lc(R_loc) (see *Crack growth*). The plastic zone uses
the local Kmax, and the K_IC check also uses it. A crack with
σ_max + σ_res ≤ 0 is closed throughout the cycle and does not grow. The
residual stress is evaluated at the defect centre: there is no gradient
over the crack and no relaxation. It is a hook for measured profiles
(e.g. hole drilling or XRD after machining or shot peening). Confirmed
(20 Nov 2026) as the intended treatment: residual stress enters only
through the local R. No measured profiles are available yet.

## Projected area from XCT morphology

`flpm.projectedArea` returns Murakami's √area on the plane normal to the
maximum principal stress n. It has two forms:

* From the three XCT projections (Ayz, Axz, Axy), taking the aligned
  ellipsoid with those projections:
  A(n) = √((n_x Ayz)² + (n_y Axz)² + (n_z Axy)²). This is exact for any
  shape when n is a scan axis.
* From the equivalent ellipsoid (semi-axes and principal directions):
  A(n) = π a b c √(nᵀ M n), with M = Q diag(a⁻², b⁻², c⁻²) Qᵀ.

## Finite life and the internal environment

**Growth-law calibration.** `flpm.extras.fitGrowthLaw(dK, dadN, ...)` fits the
model's own NASGRO form to measured (ΔK, da/dN) pairs by least squares in
log da/dN:

* `'Closure', true` is for long-crack data in air. The law is
  F = U(R)^m with ΔKth = ΔKth,lc, which returns C1, m, p and ΔKth,lc.
* `'Closure', false` is for vacuum or internal-crack data. The law is
  F = 1 with ΔKth = ΔKth,eff, which returns C1 (with m and p) and the
  threshold.

The finite-life branch of the S–N curve (above the arrest step) follows
from this law. It is the part that the removed 1e-12 m/cycle creep used
to fill below the step. The model stays a fatigue-limit model: below the
step every crack arrests.

**Sealed (internal) cracks.** `mat.sealed` gives the constants of cracks
whose disc does not reach the free surface (z > r). Any of C1, ΔKth,eff
and ΔKth,lc can be given, and `closure = false` sets U = 1 for those
cracks. When a crack breaks the surface it switches to the air
constants. The default is empty, so there is no environment effect.

**Literature check (abstracts only; full texts not accessible here).**

* Yoshinaka et al., FFEMS 42 (2019), doi:10.1111/ffe.13085, used SR-µCT on
  wrought (α+β) Ti-6Al-4V in the VHCF regime. Internal crack growth rates
  were below 1e-10 m/cycle and fell to 1e-13 to 1e-11 m/cycle at
  ΔK < 5 MPa√m. These rates closely matched surface cracks in high
  vacuum, and the authors attribute the long internal-fracture lives to
  the vacuum-like environment inside the crack.
* Xue et al., FFEMS 45 (2022), doi:10.1111/ffe.13765, used nano-CT. The
  internal crack tip was blunted, as in vacuum, and its CTOD was almost
  independent of the load, unlike surface cracks.
* Yoshinaka et al., Int. J. Fatigue 142 (2021), doi:10.1016/j.ijfatigue.2020.105961,
  studied the effect of vacuum pressure on small-crack growth in
  Ti-6Al-4V. Only the title was seen.
* Vasudevan & Kujawski, FFEMS 45 (2022), doi:10.1111/ffe.13696, report that in
  vacuum ΔKth is nearly independent of R and that the small-crack effect
  is diminished. This motivates `closure = false` for sealed cracks.

**Flagged as unverified for this material.** The evidence is for wrought
Ti-6Al-4V with cracks initiated at α facets. LPBF pores contain the build
gas (argon), not vacuum. Whether a pore-initiated internal crack in LPBF
Ti-6Al-4V grows at vacuum rates has not been established here. No
vacuum constants are set by default. To use the effect, fit `mat.sealed`
from vacuum or internal-crack data, for example digitised curves from the
papers above or your own SR-CT data. Note that C1 changes only the life.
The fatigue strength at 10⁷ cycles changes only through the sealed
thresholds, because the strength is an arrest step. The closure length l
keeps its air value. As of 20 Nov 2026 no vacuum or internal da/dN data
are available, so `mat.sealed` stays empty.

## Visualising crack progression

`flpm.fatigueLife(..., flpm.options('RecordHistory', true))` stores
snapshots of every crack (`out.frames`): at the start, at every link-up,
whenever a crack has grown by 2 %, and at the end.
`flpm.extras.plotProgression(out)` draws them in the fracture plane (position
along the surface against depth, free surface at the top) next to the
largest √area against cycles; `'Animate', 'file.gif'` writes an
animation. The view shows projections along the load axis, so cracks in
different planes may appear to overlap without linking up.

![Crack progression](figures/progression_synthetic.png)

*Five pores (√area 45–70 µm) at Δσ = 300 MPa, R = 0.1 (strength of the
set 262 MPa). Three neighbouring pores near 0.2 mm depth interact, link
up at about 1.2 × 10⁴ and 1.4 × 10⁴ cycles, and the merged internal
crack grows on until K_IC. Two late link-ups (dotted lines near
1.2 × 10⁵ cycles) are the far pores being swallowed. Without a specimen
diameter the half-space lets the crack grow to unrealistic sizes, and
the stage above about 0.3 mm takes some 60 % of the life here; in a real
specimen it would be cut short. The fatigue strength, an arrest step, is
not affected.*

## 3D body (round bar, stress field)

By default the model is a half-space under uniform stress. A body makes
it three-dimensional:

```
B    = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10, 'Loading', 'bending');
set  = B.fromCartesian(x, y, z, sqrtArea);      % XCT centres relative to the bar axis
opts = flpm.options('Body', B);
```

* **Coordinates.** Load axis z, cross-section (x, y). A defect at radius ρ
  and angle θ has depth R − ρ, position Rθ along the circumference and
  axial position z. `B.toCartesian` inverts this.
* **Stress field.** The nominal stress range is multiplied by
  f(depth, position, axial): f = 1 (axial), (ρ/R)cos θ (plane bending;
  the compression side, f ≤ 0, does not grow), ρ/R (rotating bending), or
  any function handle, for example interpolated from an FE solution.
* **Stress over the crack.** For a penny crack of radius r in a linearly
  varying stress, K at a front point equals that of a uniform stress
  taken at 2/3 of the way from the centre to that point,
  K = (2/π)√(πr)[σ_c + (2/3) g r cos θ] (Tada, Paris & Irwin). The driving
  stress of a crack is therefore the largest of the field at its centre
  and at the four points 2/3 of its half-extent towards the surface, away
  from it and to either side (`flpm.internal.localStress`). It is
  re-evaluated as the crack grows, so a crack growing up a gradient sees
  the higher stress. Exact for a linear gradient over an internal disc,
  an approximation for surface cracks and non-linear fields.
  `flpm.weakestLink` still integrates the field at the defect centres.
* **Finite section.** Y is multiplied by the ratio of a round-bar
  solution to its small-crack limit, so Murakami's factors remain the
  limit for small defects. Surface cracks: Forman &
  Shivakumar (ASTM STP 905, 1986),
  F = 0.92 (2/π) sec B √(tan B / B) [0.752 + 2.02x + 0.37(1 − sin B)³],
  B = πx/2, with x the depth of the deepest point over D (the function of
  the published model). Internal cracks: Benthem & Koiter's penny crack
  in a round bar, (1 + λ/2 − 5λ²/8 + 0.421λ³)/((1 + λ)√(1 − λ)), with
  λ = 2r/D (exact for a central crack; the proximity of an internal crack
  to the free surface is F_sub, Flaw interaction).
  The correction is 0.3 % at a depth of 0.1 mm in a 7.3 mm bar and 33 %
  at a quarter of the diameter: it does not change fatigue strengths
  (arrest), it shortens finite lives and brings K to K_IC before the net
  section yields. The Benthem–Koiter coefficients are quoted from memory
  of the Tada handbook and have not been checked against the source.
* **Net section.** The calculation ends at Kmax ≥ K_IC or when
  σ_max/(1 − A_crack/A_section) ≥ σ0, with A_crack the effective area of
  the largest crack. Cracks therefore cannot outgrow the section.
* **Sampling.** `flpm.monteCarlo` and `flpm.weakestLink` take the surface
  length πD and the gauge length from the body.
* **View.** `flpm.plotBody(out, B)` draws the bar with every defect on its
  own plane and the cross-section at the governing crack, and writes a
  GIF with `'Animate'`.

Roughness is part of the same 3D set: valleys of a `'surface'` population
are surface-breaking discs on the bar surface (Mater. Des. Eqs. 7–9,
`flpm.roughnessShielding`), spread over the circumference and the gauge
length, and they interact and link up with sub-surface pores like any
other defect.

**Approximations, not yet 3D.**

* Every crack is flat and normal to the load axis; an elliptical front is
  the only shape (below).
* The finite-section correction is that of tension, also in bending,
  where the correction of a deep crack is smaller.
* In-plane distances between defects are measured in the unrolled
  (depth, position) plane. That is exact at the surface and too large by
  R/(R − depth) for deep defects, so interaction of deep pores is
  slightly underestimated.
* The net-section check uses the nominal maximum stress, also in bending.

## Aspect ratio

A defect may carry an aspect ratio (long/short axis of its projection on
the plane normal to the load) and a tilt (angle of the long axis to the
free surface; 0 = lying along the surface, 90° = pointing at it):

```
set = flpm.defectSet(sqrtArea, depth, position, 'Aspect', ar, 'Tilt', t);
pop = flpm.defectPopulation('volumetric', ..., 'Aspect', makedist(...), 'Tilt', makedist(...));
```

The size stays √area, so Murakami's parameter is unchanged; the shape
enters in four places (`flpm.internal.shape`, `stressIntensity`).

* **Internal defects.** Y = 0.5 φ, with φ = (c/b)^(−1/4) (π/2)/E(k),
  k² = 1 − (b/c)², the largest K of the embedded elliptical crack (Irwin,
  end of the minor axis) relative to the disc of the same area:
  φ = 1.04, 1.09, 1.07, 1.00, 0.87 at c/b = 1.2, 2, 3, 5, 10. At equal
  area the shape therefore changes K by less than 10 % up to c/b = 5,
  which is the basis of the √area parameter.
* **Surface rules.** The half-extent of the ellipse towards the surface
  replaces the radius in the surface-breaking rule and sets the ligament
  in F_sub, so a defect pointing at the surface has the thinner ligament.
  At the same ligament a defect lying along the surface is amplified
  more (FE). For surface defects the effective √area is limited to √10 times the
  depth of the deepest point (Murakami's limit for shallow, wide cracks;
  quoted from memory, to be checked against the source).
* **Growth.** The front advances uniformly, so both semi-axes grow by the
  same amount and the crack rounds as it grows (the aspect-ratio update
  of the published model).
* **Link-up.** Contact is tested along the line of centres with the
  radius of each ellipse in that direction; the merged crack is the
  convex hull of the members (Flaw interaction, item 4).
* **Interaction.** The pair factor uses the orientation of each ellipse
  (Flaw interaction, item 1).

Not included: surface-breaking defects (and roughness valleys) keep
Y = 0.65 without a shape factor; `flpm.weakestLink` treats all defects
as discs (use `flpm.monteCarlo` for populations with an aspect ratio).

## Termination

* Failure is Kmax ≥ K_IC (Kmax = ΔK/(1 − R), shifted by any residual
  stress), evaluated with the K of each crack without amplification by its
  neighbours (γ clipped at 1). An amplified K ≥ K_IC on the side facing a
  neighbour breaks the ligament. That is link-up, which growth reaches
  within a few increments, and not fracture of the part. Without this
  rule, the life jumped by about 8 % with the step size, depending on
  whether a crack reached K_IC just before or just after linking.
* In a finite body (`flpm.body`, below) the bar also fails when the
  net-section stress reaches σ0 (status `netSection`). The half-space has
  no cross-section and no such criterion.
* A run-out is either arrest of every crack, or N > 1.02 × the target life.

## Removed relative to the 2023–2025 code

* The Alegre round-bar solution and the net-section stress with eccentric
  bending. (The specimen diameter and the Forman–Shivakumar solution are
  back as an optional body, see 3D body.)
* The 1.0335 surface value and the 0.5/0.65 internal factor applied to the
  radius-based Alegre solution.
* 'legacy' and 'paper' presets, the fminsearch solver, fixed 100-cycle
  stepping, and creep growth of arrested cracks.

## Weakest link (closed form)

With crack arrest, a part fails at the smallest stress at which any defect
cannot arrest. `flpm.arrestMap` tabulates that stress for an isolated
defect, Δσ_w(√area, ζ = z/r), on a log-size × relative-depth grid. The
grid is finest just below the surface (ζ from 1 to 2.25), where Δσ_w
changes quickly with the ligament.
`flpm.weakestLink` then gives the strength distribution without sampling:

```
P_s(Δσ) = exp(−Λ(Δσ))              Poisson count
P_s(Δσ) = (1 − Λ(Δσ)/n)^n          fixed count n
Λ(Δσ)   = λ ∫ 1(Δσ_w(a, z)/f(x) ≤ Δσ) dF(a) dF(z) dx/|x|
```

f(x) = f(depth, position, axial) is the local stress range relative to
the nominal one, taken at the defect centre. That makes the result
transferable to notches, gradients and components. Several populations
multiply their P_s. The expectation is evaluated by quadrature at
mid-point quantiles of the truncated descriptors. The probability that
each quadrature node is the killer follows from the same expression, so
killer-size and killer-depth distributions come for free.

The closed form leaves out interaction and clustering, which only
`flpm.monteCarlo` includes. It is exact in the limit of no interaction,
and its difference from Monte Carlo measures the effect of interaction.

* **Flag (needs confirmation):** with a stress gradient, f is evaluated
  at the defect centre, and the crack-growth integration assumes uniform
  stress over the defect. For gradients that vary over a defect size, use
  a weight-function K. That is not implemented.

## Validation against S–N data and fractography

`flpm.fitSN` fits the random fatigue-limit model of Pascual & Meeker
(Technometrics 41 (1999) 277) by maximum likelihood, with run-outs
right-censored:

```
ln N = b0 + b1 ln(Δσ − γ) + ε,   ε ~ N(0, s²),   N = ∞ if Δσ ≤ γ
```

γ is either lognormal with fitted parameters, or fixed to the defect
model's fatigue-strength distribution (`'FatigueLimit', W`). In the second
case only b0, b1 and s are free, so `flpm.compareSN` (AIC, likelihood
ratio) tests whether the S–N data support the predicted fatigue-limit
scatter. The life model here is statistical; the defect model's own
finite-life prediction is stage 5.

`flpm.killerDistribution` gives the predicted killer √area and depth
distributions, from the weakest-link killer probabilities or the Monte
Carlo killers. With fractographic data it adds one-sample
Kolmogorov–Smirnov tests.

## Scatter sources

* **Threshold:** `mat.dKth_cov` is the coefficient of variation of
  ΔK_th,lc between specimens (lognormal, median ΔK_th,lc). When l comes
  from the El Haddad lengths (`lRcurve = []`) it also scatters l; a
  measured `lRcurve` is not scattered. Monte Carlo
  draws it once per simulation from its own random stream. The weakest
  link integrates over it by 7-point Gauss–Hermite quadrature, with one
  arrest map per node. ΔK_th,eff is kept fixed. **Flag:** whether the
  scatter is better treated per specimen (as here) or per defect, as
  microstructural variation would suggest, needs your judgement.
* **Size–depth dependence:** `'Copula'` (Gaussian or t) on a volumetric
  population couples the size and depth draws. In the closed form it
  enters as joint quadrature weights. `flpm.extras.testDependence` decides
  whether it is warranted (AIC and likelihood-ratio test against
  independence).
* **Detection limit:** `flpm.extras.fitSizeDistribution` fits a size distribution
  left-truncated at the XCT detection limit u. Use it with
  `'SizeBounds', [u Inf]` and the count of detected defects.
* **Sampling uncertainty:** `flpm.extras.bootstrapStrength` resamples the defect
  data, refits the descriptors with a user function, and returns
  confidence intervals of the strength quantiles. It uses the closed form.

## Defect clustering (Thomas process)

Defect locations are by default independent (a Poisson process). A
population can instead be clustered with `'Clustering', flpm.extras.clustering(...)`
(a Thomas / Neyman–Scott process):

* Cluster centres form a Poisson process of intensity κ. Their depth comes
  from `ParentDepth` (default: the population's `Depth`). Their positions
  are uniform along the surface and along the axis.
* Each centre has Poisson(μ) defects (for a `'fixed'` count, the fixed
  total is shared multinomially among round(λ/μ) centres).
* Offsets are Gaussian with spread σ_plane in the cross-section (depth and
  position along the surface) and σ_axial along the load axis. Positions
  wrap around SurfaceLength and AxialLength, and depths are reflected at
  the surface.
* The population count stays the mean total λ, so κ = λ/μ. Sizes and
  other marks are drawn per defect, independently of location.

`flpm.extras.fitClustering` estimates the process from measured centres:

* Ripley's K with translation edge correction for disc, box or cylinder
  windows. In 3D it uses the cylindrical K(r, t), which separates the
  in-plane and axial spreads:
  K(r, t) = 2tπr² + (1 − e^(−r²/4σp²)) erf(t/2σa)/κ.
* Minimum-contrast fit (Diggle, exponent 0.25) of κ and σ, with
  μ = λ/κ.
* Validation by a Monte Carlo deviation test on the border-corrected
  nearest-neighbour distribution G(r), against the fitted Thomas process
  and against Poisson.
* `'Intensity', 'radial'` (or a handle λ(x)): inhomogeneous K
  (Baddeley, Møller & Waagepetersen, Stat. Neerl. 54 (2000) 329), the
  inhomogeneous Thomas process (Waagepetersen, Biometrics 63 (2007) 252),
  and nulls thinned to λ(x). Use it for near-surface porosity, which is
  otherwise mistaken for clustering.
* Mark tests: a random-labelling permutation test of nearest-neighbour size
  correlation, and the Spearman correlation of size with depth.

**Thinning.** Keeping only defects above a size threshold, with
independent sizes, leaves κ and σ unchanged and scales μ by the retained
fraction. A fit made on all detected pores must therefore be thinned
before it is used for a population of only the largest defects.

## Populations from measurements

These are the choices `flpm.poresFromXCT`, `flpm.surfaceFromProfiles` and
`flpm.fatigueLimit` make when a population is built from an XCT table or
from roughness profiles. They follow the population-statistics check of
29 Nov 2026 (Decisions 1-7), in which the alternatives were compared on
the 16 scans by how well a fit to part of a bar predicts the strength of
its weakest pore, and by their effect on B1 (the 1 % quantile of the
predicted fatigue limit).

**Pore sizes from the median up (spliced fit).** All pores larger than
the median √area are described, so that pores of mid size, which form the
clusters, are part of the population. Above the median u the sizes are a
truncated lognormal body on (u, t] and an exponential tail above t, with
the joint t chosen by profile likelihood among the 60th-97th percentiles
of the sizes above u (`flpm.internal.splicedSize`; Behrens, Lopes &
Gamerman, Stat. Model. 4 (2004) 227; Scarrott & MacDonald, REVSTAT 10
(2012) 33). On the 16 scans the data place t at the 81st-97th percentile;
the tail then rests on the same pores as an exponential above the 90th
percentile and predicts as well for the scanned volume, and better for
four times that volume. B1 changes by at most about 7 % against the
exponential tail. A zone with fewer than 45 pores above u falls back to
the exponential above the 75th percentile (`'SizeModel', 'exponential'`
forces it).

**Bar-to-bar scatter of the count.** The number of pores in a bar is
Poisson, with a mean that itself varies between bars (gamma, coefficient
of variation c, `'CountCoV'`), i.e. a negative-binomial count. c is
estimated from the counts in five equal slabs of the scan,
c = √max(s² − m, 0)/m, capped at 1. In the closed form,
P_s = (1 + c²Λ)^(−1/c²); in the Monte Carlo each bar draws its mean count
once. Because slab-to-slab scatter also reflects clustering, c partly
double counts it; with a single scan this cannot be separated.

**Ring and core.** When the largest pores near the surface differ from
those of the interior (contour versus hatch porosity), one population
mixes two tails. The pores with centres less than 0.1R below the surface
(`'RingDepth'`) form the ring. A likelihood-ratio test of exponential
tails above the common 90th percentile (each zone ≥ 20 pores) splits the
population when p < 0.01 (`'Zones', 'auto'`); each zone is then fitted on
its own, with its depth range as bounds. `flpm.fatigueLimit` takes both
zones; in a smaller bar the core is cut at the new radius.

**Clustered positions.** The centres of the pores above u are tested
against independent positions by `flpm.extras.fitClustering` (cylinder
window, radial intensity so that near-surface porosity is not mistaken
for clustering, 39 simulations). If Poisson is rejected (p ≤ 0.05) and
the mean cluster size exceeds 1.05, the fitted Thomas process is used for
the locations (`'Clustering', 'auto'`); above 3000 pores a random subset
is fitted and μ is scaled back (independent thinning). Sizes are drawn
independently of location within a cluster. The interaction of
clustered pores is the tool's own model (continuous interaction factor
with link-up on contact, above). On 110 real clusters from the scans it
gave a median 5 % lower strength than the largest single pore, against
17 % for Murakami's envelope rule, which is conservative. Under the
tool's model clustering lowers B1 by about 2-7 %.

**Surface tail both ways.** Measured valley depths cannot tell an
unbounded exponential tail from a bounded one. With profiles,
`flpm.fatigueLimit` reports the exponential result and, when a
generalised Pareto fit gives a negative shape k (a largest possible
valley u − σ/k), also the result with that bounded tail
(`P.boundedSurface`, `'SurfaceTail', 'both'`). The difference is a
measure of how much the prediction rests on the extrapolation.

**[Rv RSm] input.** All valleys are identical; the shielding by their
neighbours is already in Murakami's Y_R, so one valley per bar is placed
and no interaction between valleys is computed, which would count the
shielding twice. This route cannot tell surfaces with the same Rv and RSm
apart; profiles should be used where they exist.

## Statistical sample size

`SurfaceLength` (mm) is the free-surface length that one Monte Carlo
simulation represents (πD for a round bar). It sets the defect count of
`CountPerLength` populations and the range of positions along the
surface. It is a sample size, not a geometry input to K. `AxialLength`
(mm) spreads defects along the load axis (3D sampling). `CountPerArea`
populations take CountPerArea × SurfaceLength × AxialLength defects.


## AlSi10Mg long-crack threshold (3 Dec 2026)

ΔKth,lc of AlSi10Mg-AB raised from 1.26 to 2.2 MPa√m at R = 0.1 (approved by
Thorsten, 3 Dec 2026). Basis: specimen-by-specimen predictions of 31 near-limit
literature KT points (Romano et al., Eng. Fract. Mech. 187 (2018) 165, 22 points;
Beretta & Romano, Int. J. Fatigue 94 (2017) 178, compiled AlSi10Mg rows, 9 points).
With 1.26 the tool limit was 0.67 of the failure stress (median, scatter ×1.26, no
point unconservative); a right shift of the KT curve by ×3.05 in √area/a0 fitted the
data, equivalent to ΔKth,lc × 1.75. With 2.2 (tool otherwise at df3b58d) the median is
0.88, scatter ×1.21, 61 % within ±20 %, 16 % unconservative. 2.2 at R = 0.1 is about
4.4 as a full range at R = −1 in the tool's closure convention, close to Romano's
measured 3.8–4.1 at R = −1 (whether that is the full range was not checked); a median
of 1.0 would need 3.2, above that measurement. The El Haddad build-up length grows
with ΔKth,lc (12 → 86 µm). ΔKth,eff, defect-free strength and growth constants are
unchanged. Ti-6Al-4V needs no change: the sets with documented effective sizes
(Ley 2026, Hu 2020, Pessard 2021) need a shift of ×1.0–1.2. Work files (literature
data, not in the repository): project folder
2_Paper2_geometry_functions_KT/Literature_specimen_predictions/.
