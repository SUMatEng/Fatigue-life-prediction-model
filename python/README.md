# flpm in Python

A line-by-line port of the MATLAB package `+flpm` (fatigue-limit prediction of
PBF-LB parts from XCT pores and surface roughness) so that runs go to the cloud
instead of a desktop MATLAB session. Same model, same defaults, same names in
snake_case. MATLAB remains the reference; it is needed only for figures.

Ported from the consolidated branch at commit `2793a15` (model state `d0c89f1`);
model changes up to `0f93590` mirrored (see below).

## Layout (grouped by the two papers)

```
flpm/                      the tool
  materials.py             constants; R-curve build-up length: mm, 'measured' or 'el_haddad',
                           rcurve_lengths() gives the bracket, with_rcurve() a copy
  mechanics.py, _fast.py   K of pores, valleys and interacting cracks, coalescence   (Paper 1)
  model.py                 crack growth, arrest and the strength search              (Paper 1)
  body.py                  half-space or round bar
  pores.py                 pore populations from XCT: spliced size tail, ring/core zones,
                           bar-to-bar count scatter, clustering                     (Paper 2)
  surface.py               valley populations from Mahr line profiles               (Paper 2)
  populations.py, distributions.py   population objects and sampling
  descriptors.py           severity descriptor (blended, p = 4) and B1              (Paper 2)
  prediction.py            arrest map, weakest link (fast), Monte Carlo (full)
  limit.py                 fatigue_limit(): median, 10-90 % band and B1 of a bar
  extras/                  fitting helpers, also exported as flpm.*: S-N random fatigue-limit
                           fit (Paper 1), size and dependence fits / copulas (Paper 2),
                           growth-law fit, threshold scatter. No feature was removed:
                           finite life, bending and sealed internal cracks stay in the tool
papers/
  paper1_validity/kt_diagram.py     single-defect strength vs El Haddad over the R-curve bracket (1b)
  paper1_validity/hills_2023.py     blind check against Hills et al. (2023)
  paper2_inputs/population_descriptors.py   spliced tail, severity of tail sizes, B1 of one scan
tests/                     ported MATLAB tests, equivalence with MATLAB (tests/reference/),
                           and tests of the additions (test_scope.py)
```

## Install and run

```bash
cd python
pip install -r requirements.txt
python3 -m pytest -q -m "not slow"     # quick tests
python3 -m pytest -q                   # all, incl. strength searches and the MATLAB equivalence cases
```

```python
import flpm
mat = flpm.material('Ti64-AN')                       # El Haddad build-up length (default), 76.5 um
P = flpm.fatigue_limit(mat, Diameter=7, GaugeLength=10, Pores=pore_table,
                       Surface=['profile_1.txt', 'profile_2.txt'], NumBars=200, workers=8)
P['amplitude'], P['B1']['amplitude']                 # median and 1 % quantile, MPa amplitude
for name, l in flpm.rcurve_lengths(mat, kt_fit=0.030).items():   # bracket the R-curve length
    print(name, flpm.fatigue_limit(flpm.with_rcurve(mat, l if name != 'el_haddad' else 'el_haddad'),
                                   Diameter=7, GaugeLength=10, Pores=pore_table, Method='fast')['amplitude'])
```

Parallel bars use `workers=` (default `$FLPM_WORKERS`, else all cores).
Scripts that run in parallel need the usual `if __name__ == '__main__':`
guard (worker processes are started with `forkserver`).

**Long runs: cache and resume.** `flpm.set_cache('folder')` (or
`$FLPM_CACHE`, or `--cache folder` on the paper scripts) keeps every strength
search of an arrest map and every simulated bar as a small file keyed by a
hash of its inputs. A run that is cut off, e.g. when the cloud container
stops, continues where it stopped when started again with the same inputs,
and a repeated fast run reuses its arrest map (about 1260 strength searches).
Put the folder on durable storage (project files), not in /tmp.

## Verification against MATLAB

1. **Deterministic engine: identical.** The MATLAB code was run unchanged in
   GNU Octave 8.4 (only a local function renamed) and compared case by case:
   single- and multi-defect lives (growth, interaction, coalescence, Kc and
   net-section endings), the strength search, and the Hills scanned bar
   (377 measured pores, 7.35 mm bar). Agreement 8-10 significant digits, e.g.
   Hills scanned bar 280.5277 MPa range in both (MATLAB R2026b reported
   140.26 MPa amplitude).
2. **Single-defect curve** (36 sizes x 3 materials, MATLAB output
   `single_defect_curve_tool_d0c89f1.csv`): 103 of 108 points within 1e-6.
   The five largest Ti64-AN pores (0.55-1.0 mm) differ by 0.2-1.5 %; at a
   fixed depth Python and Octave agree exactly, so the difference is the pore
   depth used in that reference run (large pores feel the free surface), not
   the port.
3. **Tests.** All 16 MATLAB test classes are ported to `tests/`: 112 of the
   114 MATLAB tests (the 2 plotting tests are left out; the bootstrap test is
   kept as a skip because `bootstrapStrength` is not ported). FE reference values
   (pair, cluster and free-surface interaction) are checked to the same
   tolerances as in MATLAB.
4. **Monte Carlo.** MATLAB's `mrg32k3a` streams cannot be reproduced in
   numpy, so sampled bars differ draw by draw and population results agree
   only statistically. Each simulation `k` uses its own stream
   `SeedSequence([Seed, k, stream])`, so results do not depend on the number
   of workers or the order of the runs. Tests that drew synthetic data with
   `RandStream` now draw with numpy; two of them needed a different seed
   because the numpy draw was an outlier (noted in the test).
   See the Hills table below.

### Hills et al. (2023), Ti64-AN, 16 bars, 3 mm gauge, lRcurve 0.45 mm (amplitude, MPa)

| Condition | Measured | MATLAB median (p10-p90) | Python median (p10-p90) |
|---|---|---|---|
| 0 min | 130 | 119.5 (110.5-123.2) | 115.3 (105.6-124.6) |
| 5 min | 150 | 117.4 (103.4-121.6) | 116.9 (101.8-123.7) |
| 15 min | 170 | 135.1 (125.3-142.2) | 130.1 (120.6-142.0) |
| 90 min, pores only | 190 | 176.8 (157.3-185.6) | 167.6 (155.4-179.3); 144 bars: 168.0 |

All Python medians lie inside MATLAB's 10-90 % band. The conditions share
the same pore draws, so the differences are not independent. At 90 min a
16-bar median of 176.8 has a probability of about 0.025 under the Python
distribution (144 bars), so a small difference in the pore population cannot
be excluded; the spliced-fit cancellation above is the candidate (MATLAB's
fit for these sizes has not been printed). The scanned bar (deterministic)
is identical: 140.26 MPa amplitude.

## MATLAB changes mirrored after the port

- `b5a6bc1` (approved by Thorsten, Paper 1a): `pair_interaction` step 6, no
  shielding credit (g floored at 1) unless the long axes are within 20 deg (or
  either outline within 1.1:1 of a circle) and the smaller projection lies
  wholly inside the larger; `mechanics.irregular_factor(S) = 1.05 + (1 - S)`,
  `Kirregular` 1.10 -> 1.25 when the solidity is unknown, `pores_from_xct(...,
  Solidity=)`. Checked against Octave running `b5a6bc1`: 300 random pairs agree
  to 3e-13 (121 floored); the 18 stored strength cases agree to 1e-7 (only
  `AN_stacked` moved, 413.3 -> 393.3 MPa, because its offset projection is not
  wholly inside the other).
- `f81728a` (approved by Thorsten, 2 Dec 2026): (1) the default build-up length
  is El Haddad (`lRcurve=None`; 15 / 86 / 76.5 um for Ti64-AB / AlSi10Mg-AB (ΔKth,lc 2.2) /
  Ti64-AN), `'measured'` (0.45 / 0.15 mm) stays as a hand-set upper bracket;
  (2) the irregular factor decays linearly to 1 with growth of sqrt(area),
  over `max(KirregularDecay = 0.3, 2 (f - 1.05))` (`stress_intensity`; the
  weakest-link method still divides the arrest map by the undecayed factor,
  which is conservative); (3) `Ybreak = 0.72` for a crack that started below
  the surface and broke through its ligament (`S['sub0']`), 0.65 for defects
  open from the start. Checked against Octave running `f81728a`: 23 strength
  cases and 4 lives agree to 1e-7 / 1e-9 (`tests/reference/octave_f81728a.json`).
  Numbers quoted further up in this file for the default material predate
  this change where they say 0.45 mm.
- `0f93590` (approved by Thorsten, 2 Dec 2026): closure-based load ratio.
  Material field `Rref = 0.1` (load ratio of `dKth_lc`); in the growth law
  `U0 = min(1, Kmax/dK)`, `dKth,lc(R) = dKth,lc U(Rref)/U(R)` (not below
  `dKth,eff`) for cracks with closure, and closure builds up from `U0` to
  `U(R)` along the R-curve; the growth onset is multiplied by `max(1, 1 - R)`
  when no residual stress is given. R = 0.1 without residual stress is
  unchanged. Checked against Octave running `0f93590`: 29 strength cases
  (`tests/reference/octave_0f93590.json`).
- Smooth blunt voids (approved by Thorsten, 3 Dec 2026): `mechanics.blunt_kt(q)`,
  `blunt_factor(e, Kt)`, `blunt_start(S, mat)`; `defect_set(..., Kt=)`,
  `defect_population(..., Kt=)`, `pores_from_xct(..., HeightRatio=)`. Default
  Kt = inf (no change). Ten single-defect, pit and pair cases agree with
  Octave to 6 decimals (`tests/test_physics.py::test_smooth_blunt_void`). The
  fast weakest-link method keeps the sqrt(area) rule (conservative).

## Changes against MATLAB (refactor, separate commit)

The port itself (commit `61c85e9`) is line by line. The refactor that
follows regroups the code and changes results only where stated:

- **Spliced pore-size fit made numerically robust.** `splicedSize.m`
  normalises the truncated lognormal with `logncdf(t) - logncdf(u)`. When the
  optimiser moves mu far below log(u), both round to 1 and the likelihood
  jumps to a spurious, unbounded optimum. Octave's `fminsearch` lands there
  for the Hills 2023 sizes (joint t = 74.8 instead of 71.1 um, tail fraction
  0.11 instead of 0.24). The port now takes the mass from the side of the
  normal where it does not cancel; elsewhere the two forms agree to 1e-12, so
  for well-behaved data the fit is unchanged (Hills: identical joint, phi and
  s; mu differs in the 10th digit).
- **B1** (1 % quantile) is reported by `fatigue_limit` (`P['B1']`, and a
  0.01 row in `P['quantiles']`), with a note when it rests on fewer than 500
  simulated bars.
- **R-curve length** accepts `'measured'` / `'el_haddad'` besides a length;
  `rcurve_lengths()` lists the bracket (El Haddad, measured and the range its
  source allows, plus any named extra length). The default is El Haddad, as in MATLAB.
- **Severity descriptor** `flpm.severity()` (single-pore strength over the
  defect-free strength, blended with p = 4) for Paper 2.
- Equivalence with MATLAB is re-checked after the refactor on 19 stored
  Octave cases (`tests/test_equivalence.py`, relative tolerance 1e-7).

## Speed

The pair interaction dominates. It is compiled with numba (first call compiles
for about a minute; the cache is kept in `__pycache__`). One life of the Hills
scanned bar (187 pores) takes about 15 s; a strength search about 10 lives.
Monte Carlo bars run in separate processes (`workers=`); numba threads are set
to one per process.
