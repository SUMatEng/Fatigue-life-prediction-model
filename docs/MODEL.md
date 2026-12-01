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
| Internal | ligament h = z − r > r/0.8 | √area | 0.5 |
| Near-surface | 0 < h ≤ r/0.8 | √(π r (z + r)/2), the half-ellipse enclosing the defect and its ligament | 0.65 |
| Surface-breaking | z ≤ r | √(area of the disc below the surface) | 0.65 |

A is continuous where a disc touches the surface. Murakami's proximity rule
gives a step at h = r/0.8. That step is what makes a pore just inside the
proximity band the most severe position.

Roughness valleys are described in the section Surface roughness.

## Crack growth (NASGRO with closure build-up)

```
da/dN = C1 F ΔK^(m−p) (ΔK − ΔKth)^p,     a = √area
F     = 1 − (1 − U^m)(1 − e^(−√(Δa/l)))
ΔKth  = ΔKth,eff + (ΔKth,lc − ΔKth,eff)(1 − e^(−√(Δa/l)))
ΔK    = Y Δσ √(π (A + rp)),   rp = (1/6π)(Kmax/σ0)²     [Acta Eq. 12]
```

* U is Newman's closure ratio. l is the difference of the El Haddad
  lengths for ΔKth,lc and ΔKth,eff with Y = 0.65.
* A crack starts to grow when F₂ΔK ≥ ΔKth,eff, with
  F₂ = 1 − (1 − U)(1 − e^(−√(Δa/l))).
* The build-up goes with √(Δa/l), not Δa/l (decision of 1 Dec 2026). An
  exponential in Δa/l has a finite slope at Δa = 0, so cracks from defects
  smaller than ΔKth,eff·l / (2(ΔKth,lc − ΔKth,eff)) can never arrest and the
  strength against defect size has a kink there (slope −0.50 to −0.27
  within 10 % of size for Ti64-AN). The square-root form rises steeply at
  first, arrest is possible from any defect size and the curve is smooth.
  The form is a choice, not a fit to measured cyclic R-curve data.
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
  this (K ∝ area^¼). Irregular voids therefore carry a factor 1.10 on K:
  `'KFactor'` of `flpm.defectPopulation` and `flpm.defectSet`,
  `'Irregular', true` in `flpm.poresFromXCT`. Which pores are irregular is
  the user's call; no descriptor threshold has been validated.
* Near-surface pores: 0.61 to 0.95 before the ligament breaks, 0.97 to
  1.11 after. Surface pits: 0.93 to 1.07.
* Valley formula K = 1.12 σ √(π depth), without shielding: 0.65 to 0.69
  for a pit-shaped valley (length 3 × depth), 0.78 to 0.90 for a groove
  8 × depth long. Not changed: a line profile gives no valley length.
* Tilted flat crack (analytical): the projected area is conservative
  (0.90 at 30°, 0.65 at 60°, energy-equivalent K).

Not covered: plasticity, closure, non-planar cracks from tilted pores.

## Flaw interaction (continuous interaction factor, link-up on contact)

Each defect is the equivalent penny crack of radius r = √area/√π in the
plane normal to the load, centred at (position, depth, axial). Two
mechanisms act at every increment.

**1. Interaction (K amplification or shielding).** Every crack's ΔK is
multiplied by its interaction factor γ ≥ 0, which follows continuously
from the spacing, size ratio and offset of its neighbours. γ is computed
with Kachanov's method of average tractions (Kachanov, Int. J. Solids
Struct. 23 (1987) 23; Kachanov & Laures, Int. J. Fract. 41 (1989) 289):

```
p_i = 1 + Σ_j Λ_ij p_j,     Λ_ij = ⟨σ̂_j⟩ over crack i
t_i(P) = 1 + Σ_j p_j σ̂_j(P)          (traction on crack i)
K_i(Q) = 1/(π√(πr)) ∫ t_i(P) √(r² − ρ_P²)/|PQ|² dA      (Galin; Kassir & Sih)
γ_i = max_Q K_i(Q) / K_i,alone
```

σ̂_j is the exact normal stress of a penny crack under unit pressure
(Sneddon's closed form, `flpm.internal.pennyStress`, checked against
numerical Hankel integration to 5 digits). The weight-function integral is
evaluated with its singularity subtracted (the kernel integrates to 2π r)
on a 32 × 64 area-uniform grid at 24 front points.

| Configuration (equal cracks) | γ (this code) | Note |
|---|---|---|
| coplanar, edge gap 0.1 r | 1.29 | converged reference 1.292 |
| coplanar, edge gap 0.5 r | 1.06 | converged reference 1.064 |
| coaxial (stacked), 0.25 r apart | 0.74 | shielding; reference 0.744 |
| coaxial, 1 r apart | 0.83 | shielding |
| edge gap > 4 (r₁ + r₂) | 1 | cut-off, amplification < ~1 % |

The "converged reference" values are from the same formulation on a
4-times finer grid.

**Check against 3D FE (19 Nov 2026).** The cracks were modelled as thin
oblate cavities (half-thickness 0.03 r) in a block under remote tension,
using the MATLAB PDE Toolbox with linear tetrahedra
(`validation/fe/feCrackK.m`). K was taken from the crack-opening
displacement by displacement extrapolation. γ_FE is K of the pair divided
by K of the same crack alone, with the same mesh settings.

| Configuration (equal cracks) | γ, FE | γ, this code |
|---|---|---|
| single crack, K / Sneddon | 0.97 (±2.5 % around the front) | 1 |
| coplanar, edge gap 0.1 r | 1.27 / 1.25 | 1.29 |
| coplanar, edge gap 0.5 r | 1.07 / 1.06 | 1.06 |
| stacked, 0.25 r apart | 0.72 | 0.74 |
| offset: in-plane centre distance 2.2 r, 0.5 r apart along the load | 1.13 / 1.12 | 1.10 |

The factor agrees with FE to within 3 %, which is inside the FE accuracy.
It is kept as it is, with no correction. Gaps below 0.1 r, and a pair of unequal cracks (r₂ = 0.5 r₁), could not
be run within the 16 GB of memory available. Such pairs link up after a
very small amount of growth, so they matter little for the life. Published SIF tables (Kachanov & Laures 1989) were not accessible; the
factor was instead checked against 3D FE (below). The method
is known to be accurate to a few percent down to gaps of about 0.1 r and
to under-predict the amplification at smaller gaps.

γ is re-evaluated whenever any crack has grown by more than 1 % since the
last evaluation.

**2. Link-up (coalescence).** Cracks are combined only when their
projections on the plane normal to the load touch and their planes are
aligned (the BS 7910 alignment rule, H ≤ 0.5 (l₁ + l₂) with l = 2r). The
linked crack is re-characterised as in BS 7910: the rectangle containing
both projections, idealised as its inscribed ellipse (half-axes c, h), and
stored as the equal-area crack √area = √(π c h) at the centre of the
rectangle. It takes the largest member extension; the member with the
largest ΔK names it. Link-up is transitive.

This replaces the earlier binary BS 7910 combination rules (s ≤ min(l₁, l₂)
side by side, s ≤ a₁ + a₂ stacked), which merge cracks across a gap and
are known to be conservative for AM porosity (ORNL, doi:10.2172/1985290,
~40 % higher K from the bounding flaw). The interaction across a gap is now
the computed γ.

**Limitations (to confirm).**

* The free surface is not included in the interaction. It enters only
  through Murakami's Y and A of each crack. A near-surface pair is
  therefore treated as in an infinite body, and the front points above
  the surface are not excluded from the maximum.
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

The range ΔK is unchanged. Closure uses U(R_loc). The plastic zone uses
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
  limit for small defects. Surface and near-surface cracks: Forman &
  Shivakumar (ASTM STP 905, 1986),
  F = 0.92 (2/π) sec B √(tan B / B) [0.752 + 2.02x + 0.37(1 − sin B)³],
  B = πx/2, with x the depth of the deepest point over D (the function of
  the published model). Internal cracks: Benthem & Koiter's penny crack
  in a round bar, (1 + λ/2 − 5λ²/8 + 0.421λ³)/((1 + λ)√(1 − λ)), with
  λ = 2r/D (exact for a central crack; the proximity of an internal crack
  to the free surface is left to Murakami's near-surface rule).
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
  replaces the radius in the surface-breaking and near-surface rules
  (ligament ≤ h/0.8), and the enclosing half-ellipse uses the two
  extents. This is the larger effect: a defect pointing at the surface
  becomes near-surface (Y 0.5 → 0.65, larger area) at a depth where the
  same defect lying along the surface is internal. For surface and
  near-surface defects the effective √area is limited to √10 times the
  depth of the deepest point (Murakami's limit for shallow, wide cracks;
  quoted from memory, to be checked against the source).
* **Growth.** The front advances uniformly, so both semi-axes grow by the
  same amount and the crack rounds as it grows (the aspect-ratio update
  of the published model).
* **Link-up.** Contact is tested along the line of centres with the
  radius of each ellipse in that direction; the merged crack is the
  ellipse inscribed in the containing rectangle (BS 7910), with its
  aspect ratio and orientation.

Not included: the interaction factor between neighbours uses the discs
of equal area; surface-breaking defects (and roughness valleys) keep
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
grid is split at Murakami's proximity limit, where Δσ_w jumps.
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
  ΔK_th,lc between specimens (lognormal, median ΔK_th,lc). Through the
  El Haddad length, it also scatters the closure length l. Monte Carlo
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
