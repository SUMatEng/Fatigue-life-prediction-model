function P = fatigueLimit(material, varargin)
%FLPM.FATIGUELIMIT  Fatigue limit of an LPBF bar from its pores and its surface.
%
%   P = flpm.fatigueLimit('Ti64-AN', 'Diameter', 7.3, 'GaugeLength', 10, ...
%           'Pores', poreTable, 'Surface', {'profile1.txt', 'profile2.txt'})
%
%   This is the entry point of the tool. It predicts the distribution of
%   the fatigue limit of nominally identical bars, and which kind of
%   defect sets it, from
%     material   a name ('Ti64-AB', 'Ti64-AN', 'AlSi10Mg-AB') or a struct
%                from flpm.material(name, field, value, ...)
%     the bar    diameter, gauge length, loading, load ratio, run-out
%     the pores  an XCT pore table (flpm.poresFromXCT) or a population
%     the surface  measured profiles, [Rv RSm] (flpm.surfaceFromProfiles)
%                or a population; [] for a machined and polished bar
%
%   The model (docs/MODEL.md) is one model, not a choice of models: each
%   pore and each surface valley is a crack in Murakami's sqrt(area)
%   framework; it grows with the NASGRO law and its threshold builds up
%   with growth (short-crack R-curve); the bar survives the run-out if
%   every crack arrests. Cracks interact and link up, pores may be
%   elongated and tilted, the stress follows the loading over each crack,
%   and K carries the finite-section correction of the bar.
%
%   Name-value pairs
%     'Diameter'        bar diameter, mm                           (required)
%     'GaugeLength'     length of the stressed gauge, mm           (required)
%     'Pores'           table or N x 4 matrix [x y z sqrtArea] (mm; see
%                       flpm.poresFromXCT), or a population from
%                       flpm.poresFromXCT / flpm.defectPopulation;
%                       [] = no internal defects                         [[]]
%     'ScanDiameter'    diameter of the scanned bar, if a pore table comes
%                       from a bar other than the one predicted ['Diameter']
%     'Surface'         profiles, [Rv RSm] or a population (see
%                       flpm.surfaceFromProfiles); [] = no surface defects
%                                                                        [[]]
%     'Loading'         'axial' | 'bending' | 'rotatingBending'     ['axial']
%     'LoadRatio'       R = sigma_min/sigma_max                         [0.1]
%     'RunOut'          cycles a bar must survive                       [1e7]
%     'ResidualStress'  @(depth) residual stress normal to the crack plane,
%                       MPa, depth in mm (a shift of the local R)        [[]]
%     'Method'          'full': Monte Carlo over simulated bars, with
%                       every mechanism;
%                       'fast': closed form (weakest link) without
%                       interaction, with pores as discs        ['full']
%     'NumBars'         simulated bars ('full')                        [100]
%     'Seed'            random seed                                       [0]
%     'UseParallel'     use an open parallel pool                      [true]
%
%   Run time: 'full' solves the strength of every simulated bar with all
%   its defects interacting, about 10 to 30 s per bar (mostly the growth of
%   the cracks above the limit, hardly the number of defects); open a pool (parpool) first. 'fast' tabulates
%   the strength of a single defect once (about 3 minutes without a pool)
%   and is then instantaneous.
%
%   Output struct (stresses in MPa)
%     amplitude, range, maxStress   median fatigue limit as stress
%                                   amplitude, range and maximum stress
%     quantiles     table: probability of failure at the run-out, and the
%                   limit as amplitude, range and maximum stress
%     governing     table: share of bars set by each population, and the
%                   median size of the defect that sets the limit
%                   (sqrt(area) of pores, depth of surface valleys, mm)
%     scanned       (pore table given) limit of the scanned pores alone,
%                   as they are, in the scanned bar
%     bars          'full': one row per simulated bar (flpm.monteCarlo)
%     killers       'fast': defects that set the limit, with probability
%     notes         plain-language limits of this prediction
%     inputs        material, populations, body and options used
%   Without an output argument a summary is printed.
%
%   See also flpm.poresFromXCT, flpm.surfaceFromProfiles, flpm.material.

ip = inputParser;
ip.FunctionName = 'flpm.fatigueLimit';
ip.addParameter('Diameter', [], @(x) isscalar(x) && x > 0);
ip.addParameter('GaugeLength', [], @(x) isscalar(x) && x > 0);
ip.addParameter('Pores', []);
ip.addParameter('ScanDiameter', [], @(x) isempty(x) || (isscalar(x) && x > 0));
ip.addParameter('Surface', []);
ip.addParameter('Loading', 'axial');
ip.addParameter('LoadRatio', 0.1, @(x) isscalar(x) && x < 1);
ip.addParameter('RunOut', 1e7, @(x) isscalar(x) && x > 0);
ip.addParameter('ResidualStress', [], @(x) isempty(x) || isa(x, 'function_handle'));
ip.addParameter('Method', 'full');
ip.addParameter('NumBars', 100, @(x) isscalar(x) && x >= 1);
ip.addParameter('Seed', 0);
ip.addParameter('UseParallel', true);
ip.parse(varargin{:});
o = ip.Results;
if isempty(o.Diameter) || isempty(o.GaugeLength)
    error('flpm:fatigueLimit:bar', 'Give the bar ''Diameter'' and ''GaugeLength'' (mm).');
end
method = validatestring(o.Method, {'full', 'fast'});
if ischar(material) || isstring(material), material = flpm.material(char(material)); end
mat = material;
notes = strings(0, 1);

% ---- the bar -----------------------------------------------------------
B = flpm.body('roundBar', 'Diameter', o.Diameter, 'GaugeLength', o.GaugeLength, ...
    'Loading', o.Loading);
opts = flpm.options('LoadRatio', o.LoadRatio, 'TargetLife', o.RunOut, ...
    'ResidualStress', o.ResidualStress, 'Body', B);

% ---- the populations ----------------------------------------------------
pops = {};
scannedPores = [];
if ~isempty(o.Pores)
    pores = o.Pores;
    if istable(pores) || (isnumeric(pores) && size(pores, 2) == 4)
        Ds = o.ScanDiameter;
        if isempty(Ds), Ds = o.Diameter; end
        pores = flpm.poresFromXCT(pores, Ds);
    elseif ~(isstruct(pores) && isfield(pores, 'type') && strcmp(pores.type, 'volumetric'))
        error('flpm:fatigueLimit:pores', ...
            '''Pores'' must be a pore table or a volumetric population.');
    end
    if isfield(pores, 'fit')
        f = pores.fit;
        if abs(f.scanDiameter - o.Diameter) > 1e-6 * o.Diameter
            notes(end+1) = sprintf(['The pore depths were measured in a %.3g mm bar and are ' ...
                'applied to a %.3g mm bar.'], f.scanDiameter, o.Diameter);
        end
        vol = o.GaugeLength / f.scanLength;
        if vol > 1.5
            notes(end+1) = sprintf(['The gauge length is %.1f times the scanned length: ' ...
                'the largest pores come from the fitted tail, not from the scan.'], vol);
        end
        if isfield(pores, 'measured'), scannedPores = pores; end
    end
    if isfield(pores, 'depthBounds')
        pores.depthBounds(2) = min(pores.depthBounds(2), o.Diameter / 2);
    end
    pops{end+1} = pores;
end
if ~isempty(o.Surface)
    surf = o.Surface;
    if ~(isstruct(surf) && isfield(surf, 'type') && strcmp(surf.type, 'surface'))
        surf = flpm.surfaceFromProfiles(surf);
    end
    if isfield(surf, 'fit') && isfield(surf.fit, 'periodic') && surf.fit.periodic
        notes(end+1) = ['The surface is described by Rv and RSm only (identical, ' ...
            'periodic valleys); surfaces with the same Rv and RSm are not told apart.'];
    end
    notes(end+1) = sprintf(['The valley length along the surface is assumed (%g times ' ...
        'its depth); a line profile does not measure it.'], surf.valleyAspect);
    pops{end+1} = surf;
end
if isempty(pops)
    notes(end+1) = 'No defects were given: the limit is the defect-free strength of the material.';
end
names = cellfun(@(p) string(p.name), pops);

% ---- the calculation ----------------------------------------------------
p = [0.05 0.10 0.50 0.90 0.95]';
P = struct();
if isempty(pops)
    q = mat.dSigma_e * ones(size(p));
    P.governing = table(strings(0,1), zeros(0,1), zeros(0,1), ...
        'VariableNames', {'population', 'share', 'medianSize'});
else
    switch method
        case 'full'
            T = flpm.monteCarlo(pops, mat, 'Options', opts, 'NumSimulations', o.NumBars, ...
                'Seed', o.Seed, 'UseParallel', o.UseParallel);
            ok = T.converged;
            if any(~ok)
                notes(end+1) = sprintf('%d of %d bars did not converge and are left out.', ...
                    nnz(~ok), height(T));
            end
            q = quantile(T.stress(ok), p);
            q(p == 0.5) = median(T.stress(ok));     % the sample median, whatever quantile's method
            share = zeros(numel(pops), 1); med = NaN(numel(pops), 1);
            for j = 1:numel(pops)
                in = ok & T.killerPopulation == j;
                share(j) = nnz(in) / max(nnz(ok), 1);
                med(j) = median(killerSize(T.killerSize(in), pops{j}));
            end
            P.bars = T;
            if o.NumBars < 100
                notes(end+1) = sprintf(['Only %d bars were simulated: the 5 %% and 95 %% ' ...
                    'quantiles are rough.'], o.NumBars);
            end
        case 'fast'
            W = flpm.weakestLink(pops, mat, 'Options', opts);
            q = arrayfun(W.quantile, p);
            K = W.killers;
            share = zeros(numel(pops), 1); med = NaN(numel(pops), 1);
            for j = 1:numel(pops)
                in = K.population == j;
                share(j) = sum(K.weight(in));
                med(j) = weightedMedian(killerSize(K.size(in), pops{j}), K.weight(in));
            end
            share = share / max(sum(share), eps);
            P.killers = K;
            notes(end+1) = ['Fast method: cracks do not interact and pores are discs; ' ...
                'use ''full'' for the complete model.'];
    end
    P.governing = table(names(:), share, med, ...
        'VariableNames', {'population', 'share', 'medianSize'});
end
R = o.LoadRatio;
P.range = q(p == 0.5);
P.amplitude = P.range / 2;
P.maxStress = P.range / (1 - R);
P.quantiles = table(p, q / 2, q, q / (1 - R), ...
    'VariableNames', {'probability', 'amplitude', 'range', 'maxStress'});

% ---- the scanned bar as it is ------------------------------------------
if ~isempty(scannedPores)
    f = scannedPores.fit;
    Bs = flpm.body('roundBar', 'Diameter', f.scanDiameter, 'GaugeLength', f.scanLength, ...
        'Loading', o.Loading);
    os = opts; os.Body = Bs;
    S = flpm.fatigueStrength(scannedPores.measured, mat, os);
    k = S.killer;
    P.scanned = struct('amplitude', S.stress / 2, 'range', S.stress, ...
        'maxStress', S.stress / (1 - R), 'killerSize', scannedPores.measured.size(k), ...
        'killerDepth', scannedPores.measured.depth(k), 'nPores', numel(scannedPores.measured.size));
end

P.method = method;
P.notes = notes;
P.inputs = struct('material', mat, 'populations', {pops}, 'body', B, 'options', opts);
if nargout == 0
    printSummary(P, mat, o);
    clear P
end
end

% -------------------------------------------------------------------------
function s = killerSize(sz, pop)
% sqrt(area) of pores; depth of surface valleys (stored as the sqrt(area)
% of a surface ellipse of that depth, flpm.samplePopulation).
s = sz;
if strcmp(pop.type, 'surface'), s = sz / sqrt(pi * pop.valleyAspect); end
end

function m = weightedMedian(x, w)
if isempty(x) || sum(w) <= 0, m = NaN; return, end
[x, i] = sort(x); w = w(i);
c = cumsum(w) / sum(w);
m = x(find(c >= 0.5, 1));
end

function printSummary(P, mat, o)
fprintf('\nFatigue limit, %s, %g mm bar, %s loading, R = %g, run-out %.3g cycles (%s method)\n', ...
    mat.name, o.Diameter, o.Loading, o.LoadRatio, o.RunOut, P.method);
fprintf('  median: amplitude %.0f MPa (range %.0f, max %.0f)\n', P.amplitude, P.range, P.maxStress);
q = P.quantiles;
fprintf('  10-90 %%: amplitude %.0f to %.0f MPa\n', q.amplitude(q.probability == 0.1), ...
    q.amplitude(q.probability == 0.9));
for j = 1:height(P.governing)
    g = P.governing(j, :);
    fprintf('  set by %s in %.0f %% of bars (median size %.0f um)\n', g.population, ...
        100 * g.share, 1e3 * g.medianSize);
end
if isfield(P, 'scanned')
    fprintf('  scanned pores alone: amplitude %.0f MPa (pore %.0f um at %.0f um depth)\n', ...
        P.scanned.amplitude, 1e3 * P.scanned.killerSize, 1e3 * P.scanned.killerDepth);
end
for k = 1:numel(P.notes)
    fprintf('  note: %s\n', P.notes(k));
end
fprintf('\n');
end
