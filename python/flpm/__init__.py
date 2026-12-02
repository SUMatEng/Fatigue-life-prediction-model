"""flpm: fatigue-limit prediction of PBF-LB parts from XCT pores and surface roughness.

Python port of the MATLAB package +flpm (same model; names in snake_case),
organised around the two papers:

  model        the defect model (Paper 1: validity)
                 materials   material constants, R-curve build-up length bracket
                 mechanics   K of pores, valleys and interacting cracks, coalescence
                 model       crack growth, arrest and the strength search
                 body        half-space or round bar
  inputs       how defects are described (Paper 2)
                 pores        pore populations from XCT (spliced size tail, zones, clustering)
                 surface      valley populations from line profiles
                 populations  population objects and sampling
                 descriptors  severity descriptor and B1
  prediction   from populations to the limit of a bar
                 prediction   arrest map, weakest link (fast), Monte Carlo (full)
                 limit        fatigue_limit: median, 10-90 % band, B1
  extras       fitting helpers, all also available at top level (as before):
                 S-N comparison for Paper 1 (fit_sn, compare_sn), size-distribution and
                 dependence fits for Paper 2 (fit_size_distribution, test_dependence),
                 growth-law calibration (fit_growth_law), threshold scatter
                 (threshold_nodes, threshold_draw)

No feature was removed: finite life, bending, copulas and threshold scatter
remain part of the tool.

See README.md for the MATLAB -> Python map and the verification.
"""
from .materials import material, with_rcurve, rcurve_lengths, rcurve_length, el_haddad_length
from .model import options, defect_set, prepare_state, fatigue_life, fatigue_strength
from .body import body
from .distributions import makedist, to_distribution, Kernel, PiecewiseLinear, prctile, quantile
from .populations import defect_population, sample_population, clustering
from .pores import pores_from_xct, spliced_size, fit_clustering
from .surface import (profile_valleys, roughness_shielding, roughness_population, surface_from_profiles,
                      read_mahr)
from .prediction import arrest_map, weakest_link, monte_carlo, killer_distribution, set_cache
from .limit import fatigue_limit, print_summary
from .descriptors import severity, b1
from .extras import (fit_growth_law, fit_size_distribution, test_dependence, fit_sn, compare_sn,
                     threshold_nodes, threshold_draw)
from . import mechanics, extras
