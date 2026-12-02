"""Fitting helpers and secondary features (all re-exported as flpm.*).

- finite life: fit_growth_law (growth-law calibration, incl. the 'sealed'
  internal-crack environment set through material(..., sealed=...))
- S-N validation: fit_sn, compare_sn (random fatigue-limit model)
- size-distribution and dependence fits: fit_size_distribution, test_dependence
  (their copula result can be passed to defect_population(..., Copula=...))
- threshold scatter between specimens: material(..., dKth_cov=...), with
  threshold_nodes / threshold_draw
- bending and rotating bending: body(..., Loading='bending' | 'rotatingBending')

Grouping by paper: fit_sn/compare_sn serve the S-N checks of Paper 1;
fit_size_distribution/test_dependence serve the population description of
Paper 2. Nothing outside these groups was dropped from the tool.
"""
from .fitting import fit_growth_law, fit_size_distribution, test_dependence
from .sn import fit_sn, compare_sn
from ..populations import threshold_nodes, threshold_draw
