# Fatigue-life-prediction-model

Defect-tolerant fatigue-life and fatigue-strength model for additively
manufactured (PBF-LB) bars, after

* N. Macallister et al., *Acta Materialia* 237 (2022) 118189: NASGRO
  short-crack growth from multiple interacting defects;
* N. Macallister, F. Deillon, T.H. Becker, *Materials & Design* 266 (2026)
  116162: stochastic fatigue strength from volumetric (XCT) and surface
  (roughness) defect populations.

The `+flpm` package replaces the 2023–2025 scripts, which remain in the
history of the `main` branch. It is driven by **statistical population
descriptors** instead of measured defect lists. It has a single model in the
Murakami √area framework, located by distance from the free surface, with no
specimen diameter ([docs/MODEL.md](docs/MODEL.md)). The review of the earlier
code is in [docs/REVIEW.md](docs/REVIEW.md).

**Python (runs in the cloud):** the same tool, ported and verified against
this MATLAB code, is in [`python/`](python/README.md). New runs use the
Python version; MATLAB is kept as the reference and for figures.

## The tool: `flpm.fatigueLimit`

One call predicts the fatigue limit of an LPBF bar, its scatter between
nominally identical bars, and which kind of defect sets it:

```matlab
addpath('path/to/Fatigue-life-prediction-model')   % the folder containing +flpm

% pores: one row per pore, mm, load axis z, bar axis at x = y = 0
T = table(x, y, z, sqrtArea);                        % your XCT export, renamed

flpm.fatigueLimit('Ti64-AN', 'Diameter', 7.3, 'GaugeLength', 10, ...
    'Pores', T, ...
    'Surface', {'sample23_0min.txt', 'sample24_0min.txt'}, ...  % Mahr profiles
    'LoadRatio', 0.1, 'RunOut', 1e7)
```

prints the median limit (as amplitude, range and maximum stress), the
10–90 % band, the share of bars set by pores and by the surface, the limit
of the scanned pores as they are, and notes on what the prediction
extrapolates. With an output argument it returns these as a struct.

| Input | Forms |
|---|---|
| material | `'Ti64-AB'`, `'Ti64-AN'`, `'AlSi10Mg-AB'`, or `flpm.material(name, field, value, ...)` |
| bar | `'Diameter'`, `'GaugeLength'` (mm), `'Loading'` (axial, bending, rotating bending), `'LoadRatio'`, `'RunOut'`, `'ResidualStress'` |
| `'Pores'` | XCT table or `[x y z sqrtArea]` (→ `flpm.poresFromXCT`), or a population; `[]` = none |
| `'Surface'` | profile files, `{[x z], ...}`, or `[Rv RSm]` (→ `flpm.surfaceFromProfiles`), or a population; `[]` = machined |
| `'Method'` | `'full'` (default: Monte Carlo over bars with every mechanism) or `'fast'` (closed form, no interaction, pores as discs) |

Pores are described from the median size up (a lognormal body joined to
an exponential tail), with the count varying between bars, a separate
near-surface ring when its largest pores differ from the core, and
clustered positions when the scan shows clustering. Roughness valleys
are described by their tail (deeper than the 75th percentile); with
profiles the result is reported for an unbounded and, where the data
suggest one, a bounded valley depth. The model behind it is one model, without
alternatives: see [docs/MODEL.md](docs/MODEL.md).

## Building blocks

The tool is built from the functions below, which can be used directly:

```matlab
addpath('path/to/Fatigue-life-prediction-model')   % the folder containing +flpm
mat = flpm.material('Ti64-AB');                      % Mater. Des. 2026, Table 2

% one defect set: sqrt(area), centre depth below the surface, position along it (mm)
d = flpm.defectSet([0.056 0.04], [0.26 0.30], [0 0.08]);
r = flpm.fatigueStrength(d, mat);                    % r.stress in MPa

% population descriptors -> strength distribution
pores = flpm.defectPopulation('volumetric', ...
    'Size',  makedist('Lognormal', 'mu', log(0.06), 'sigma', 0.2), ...
    'Depth', makedist('Gamma', 'a', 2, 'b', 0.12), ...
    'CountPerLength', 0.5);
rough = flpm.defectPopulation('surface', ...
    'Size', {'GeneralizedPareto', 'k', -0.29, 'sigma', 0.0147, 'theta', 0}, ...
    'SizeOffset', 0.050, 'CountPerLength', 0.37, 'ShieldingFactor', 1.02);
T = flpm.monteCarlo({pores, rough}, mat, 'SurfaceLength', 22.9, ...
    'NumSimulations', 400, 'Seed', 1);
median(T.stress)
```

By default the model needs no specimen dimension (half-space, uniform stress). `flpm.options('Body', flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10))` makes it a 3D bar: see docs/MODEL.md, 3D body, and examples/example05_roundBar3D.m. `SurfaceLength` is only the amount
of free surface one simulation represents, i.e. the statistical sample size.
`'AxialLength'` (gauge length, mm) spreads defects along the load axis.
Flaws interact in 3D through a K interaction factor fitted to 3D finite
elements (elongated pores, clusters and the free surface included) and
link up when their projections touch; no merge distance is chosen (see
docs/MODEL.md, Flaw interaction), and
`'CountPerArea'` gives the count per mm² of surface. A measured set takes
axial positions with `flpm.defectSet(size, depth, position, 'Axial', y)`.

## Building-block functions

| Function | Purpose |
|---|---|
| `flpm.material`, `flpm.options` | Material parameters; loading ratio, target life, numerics |
| `flpm.defectPopulation` | Statistical descriptor of a volumetric or surface population |
| `flpm.samplePopulation` | Reproducible defect sets from descriptors |
| `flpm.defectSet` | A defect set from vectors (measured data) |
| `flpm.fatigueLife` | Cycles to failure at a stress range |
| `flpm.fatigueStrength` | Stress range giving the target life |
| `flpm.monteCarlo` | Strength distribution and killer-defect statistics |
| `flpm.roughnessShielding` | Y_R and √area_R from Rv and RSm |
| `flpm.profileValleys` | Valleys of a measured profile with the shielding of each by its actual neighbours, and its release with crack growth |
| `flpm.roughnessPopulation` | Surface population (peaks over threshold, measured shielding factors) from analysed profiles |
| `flpm.projectedArea` | √area on the plane normal to the load, from XCT projections or an ellipsoid |
| `flpm.body` | 3D body: round bar, stress field over each crack (axial, bending, rotating bending, custom), finite-section correction of K, net-section failure |
| `flpm.plotBody` | 3D view of the defects and cracks in the body, with the cross-section at the governing crack (optional GIF) |
| `flpm.arrestMap`, `flpm.weakestLink` | Closed-form strength distribution P_s = exp(−Λ), stress fields, killer probabilities |
| `flpm.fitSN`, `flpm.compareSN` | Random fatigue-limit S–N fit (censored run-outs); test of the predicted limit |
| `flpm.killerDistribution` | Predicted killer size/depth, KS tests vs fractography |

## Extras (outside the fatigue-limit tool)

Finite life, the internal environment, crack-progression plots and the
location and dependence statistics are kept in `flpm.extras`. They still
work, but `flpm.fatigueLimit` does not use them.

| Function | Purpose |
|---|---|
| `flpm.extras.fitGrowthLaw` | Calibrate the near-threshold growth law (air, or sealed/vacuum) from da/dN data |
| `flpm.extras.plotProgression` | Visual of crack growth, interaction and link-up in the fracture plane, with crack size against cycles (optional GIF) |
| `flpm.extras.testDependence`, `flpm.extras.fitSizeDistribution`, `flpm.extras.bootstrapStrength` | Size–depth copula test, truncated size fits, bootstrap bands; `mat.dKth_cov` threshold scatter |
| `flpm.extras.clustering` | Thomas cluster process for defect locations (`'Clustering'` of a population) |
| `flpm.extras.fitClustering` | Fit κ, μ, σ to measured centres (Ripley's K, minimum contrast), G-test, mark tests |

The model is described in [docs/MODEL.md](docs/MODEL.md). Examples are in
`examples/`, and tests in `tests/` (`runtests('tests')`).

