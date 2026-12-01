"""flpm: fatigue-limit prediction of PBF-LB parts from pores and surface roughness.

Python port of the MATLAB package +flpm (same model, same names in
snake_case). See python/README.md for the mapping and the verification
against the MATLAB code.
"""
from .core import (material, options, defect_set, body, prepare_state, fatigue_life, fatigue_strength,
                   rcurve_length)
from .dists import makedist, to_distribution, Kernel, PiecewiseLinear, prctile
from .population import (defect_population, sample_population, clustering, threshold_nodes, threshold_draw)
from .weakest import arrest_map, weakest_link, monte_carlo, killer_distribution
from .xct import pores_from_xct, spliced_size, fit_clustering
from .surface import (profile_valleys, roughness_shielding, roughness_population, surface_from_profiles,
                      read_mahr)
from .limit import fatigue_limit, print_summary
from .sn import fit_sn, compare_sn
from . import internal
