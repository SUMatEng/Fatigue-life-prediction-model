function mat = material(name, varargin)
%FLPM.MATERIAL  NASGRO / short-crack parameters for PBF-LB alloys.
%
%   mat = flpm.material(name) returns the parameters of a predefined
%   material. Name-value pairs override fields, e.g.
%       mat = flpm.material('Ti64-AB', 'KIC', 55);
%
%   Predefined materials (Macallister, Deillon & Becker, Mater. Des. 266
%   (2026) 116162, Table 2; Macallister & Becker, Acta Mater. 237 (2022)
%   118189, Table 1):
%       'Ti64-AB'      PBF-LB Ti-6Al-4V, as-built / as-fabricated
%       'Ti64-AN'      PBF-LB Ti-6Al-4V, annealed
%       'AlSi10Mg-AB'  PBF-LB Al-10Si-Mg, as-built
%
%   Fields (MPa, MPa*sqrt(m), m/cycle):
%       C1, p, m      NASGRO constants (Zhang/Maierhofer form)
%       alpha         constraint factor in Newman's closure function
%       dKth_lc       long-crack threshold at the load ratio Rref
%       Rref          load ratio at which dKth_lc was measured          [0.1]
%                     At another load ratio R the model uses
%                     dKth_lc U(Rref)/U(R) (Newman's closure ratio U)
%       dKth_eff      intrinsic threshold
%       dSigma_e      defect-free fatigue strength (stress range) at the
%                     load ratio of the calculation; it is not converted
%                     between load ratios
%       KIC           fracture toughness
%       sigma0        cyclic yield strength (plastic-zone size)
%       dKth_cov      coefficient of variation of dKth_lc between specimens
%                     (lognormal, median dKth_lc); 0 = deterministic    [0]
%                     It also scatters the closure length l when l
%                     follows from dKth_lc through the El Haddad length
%                     (lRcurve = []); a given lRcurve is not scattered.
%       lRcurve       length of the threshold build-up (R-curve) in
%                     dKth = dKth,eff + (dKth,lc - dKth,eff)(1 - exp(-sqrt(Da/l))),
%                     mm; [] (default) = the difference of the El Haddad
%                     lengths of dKth,lc and dKth,eff (Y = 0.65). Lengths
%                     fitted to measured cyclic R-curves of PBF-LB alloys
%                     (long through-cracks) are an upper bracket, set by
%                     hand (see docs/MODEL.md, R-curve length):
%                       AlSi10Mg  0.15  Roveda et al., Int. J. Fatigue 175
%                                       (2023) 107808, as-built, R = 0.1
%                       Ti-6Al-4V 0.45  Patriarca et al., Adv. Eng. Mater. 26
%                                       (2024) 2400447 (heat-treated)
%       sealed        growth constants of cracks that do not break the
%                     free surface (internal environment: vacuum-like, or
%                     the build gas in the pore), as a struct with any of
%                     C1, dKth_eff, dKth_lc, closure (false: U = 1);
%                     missing fields and [] = the
%                     values above (no environment effect)            [[]]
%                     Calibrate it from vacuum or internal-crack data with
%                     flpm.extras.fitGrowthLaw. UNVERIFIED for PBF-LB: see
%                     docs/MODEL.md, Finite life.
%
%   See also flpm.options.

switch lower(strrep(name, '_', '-'))
    case {'ti64-ab', 'ti64-af', 'ti-6al-4v'}
        mat = base('Ti64-AB', 1.61e-10, 0.35, 2.77, 2.73, 2.70, 1.80, 450, 50.0, 1100, []);
    case {'ti64-an'}
        mat = base('Ti64-AN', 1.87e-11, 0.35, 2.94, 1.11, 5.6, 2.7, 487, 50.0, 900, []);
    case {'alsi10mg-ab', 'alsi10mg', 'al-10si-mg'}
        % dKth_lc 2.2 at R 0.1 (was 1.26, Mater Des 2026 Table 2): fitted to the near-limit
        % literature KT points of Romano et al. (2018) and the Beretta & Romano (2017)
        % compilation, consistent with Romano's measured long-crack threshold (3 Dec 2026)
        mat = base('AlSi10Mg-AB', 12.7e-9, 0.48, 1.30, 3.53, 2.2, 1.03, 182, 37.4, 304, []);
    otherwise
        error('flpm:material:unknown', 'Unknown material "%s".', name);
end
if mod(numel(varargin), 2) ~= 0
    error('flpm:material:args', 'Overrides must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    f = varargin{k};
    if ~isfield(mat, f)
        error('flpm:material:field', 'Unknown material field "%s".', f);
    end
    mat.(f) = varargin{k+1};
end
end

function mat = base(name, C1, p, m, alpha, dKlc, dKeff, dSe, KIC, s0, lR)
mat = struct('name', name, 'C1', C1, 'p', p, 'm', m, 'alpha', alpha, ...
    'dKth_lc', dKlc, 'dKth_eff', dKeff, 'dSigma_e', dSe, 'KIC', KIC, ...
    'sigma0', s0, 'dKth_cov', 0, 'lRcurve', lR, 'sealed', [], 'Rref', 0.1);
end
