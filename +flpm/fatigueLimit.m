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
%                       flpm.poresFromXCT), or a population (or a cell
%                       of populations, e.g. ring and core) from
%                       flpm.poresFromXCT / flpm.defectPopulation;
%                       [] = no internal defects                         [[]]
%     'ScanDiameter'    diameter of the scanned bar, if a pore table comes
%                       from a bar other than the one predicted ['Diameter']
%     'Surface'         profiles, [Rv RSm] or a population (see
%                       flpm.surfaceFromProfiles); [] = no surface defects
%                                                                        [[]]
%     'SurfaceTail'     profiles only: 'both' also predicts the limit with
%                       a bounded valley depth (generalised Pareto tail
%                       with negative shape) and reports it in
%                       P.boundedSurface, as the upper end of what the
%                       profiles allow; 'exponential' skips it      ['both']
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
%   the cracks above the limit, hardly the number of defects); open a pool
%   (parpool) first. 'SurfaceTail' 'both' doubles it. 'fast' tabulates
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
%     scanned       (pore table given) limit of the scanned pores alone (the
%                   200 most critical by Y sqrt(sqrt(area)), with interaction),
%                   as they are, in the scanned bar
%     boundedSurface  ('SurfaceTail' 'both', profiles given, bounded fit
%                   found) the same prediction with the bounded surface
%                   tail: amplitude, range, maxStress, quantiles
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
ip.addParameter('SurfaceTail', 'both');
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
scannedPores = {};
if ~isempty(o.Pores)
    pores = o.Pores;
    if istable(pores) || (isnumeric(pores) && size(pores, 2) == 4)
        Ds = o.ScanDiameter;
        if isempty(Ds), Ds = o.Diameter; end
        pores = flpm.poresFromXCT(pores, Ds);
    end
    if ~iscell(pores), pores = {pores}; end
    for k = 1:numel(pores)
        pk = pores{k};
        if ~(isstruct(pk) && isfield(pk, 'type') && strcmp(pk.type, 'volumetric'))
            error('flpm:fatigueLimit:pores', ...
                '''Pores'' must be a pore table or volumetric population(s).');
        end
        if isfield(pk, 'depthBounds')
            pk.depthBounds(2) = min(pk.depthBounds(2), o.Diameter / 2);
            if pk.depthBounds(1) >= pk.depthBounds(2)
                continue                          % zone lies outside this bar
            end
        end
        if isfield(pk, 'measured'), scannedPores{end+1} = pk; end %#ok<AGROW>
        pops{end+1} = pk; %#ok<AGROW>
    end
    notes = [notes; poreNotes(pores, o)];
end
surfB = [];
if ~isempty(o.Surface)
    surf = o.Surface;
    fromProfiles = ~(isstruct(surf) && isfield(surf, 'type')) && ...
        ~(isnumeric(surf) && numel(surf) == 2);
    if ~(isstruct(surf) && isfield(surf, 'type') && strcmp(surf.type, 'surface'))
        surf = flpm.surfaceFromProfiles(surf);
    end
    if isfield(surf, 'fit') && isfield(surf.fit, 'periodic') && surf.fit.periodic
        notes(end+1) = ['The surface is described by Rv and RSm only (identical, ' ...
            'periodic valleys, one per bar); surfaces with the same Rv and RSm are not told apart.'];
    end
    notes(end+1) = sprintf(['The valley length along the surface is assumed (%g times ' ...
        'its depth); a line profile does not measure it.'], surf.valleyAspect);
    if fromProfiles && strcmpi(o.SurfaceTail, 'both')
        try
            surfB = flpm.surfaceFromProfiles(o.Surface, 'Tail', 'gp');
            if ~(surfB.size.value.k < 0)
                notes(end+1) = ['The valley depths show no upper bound (generalised Pareto ' ...
                    'shape >= 0): only the exponential surface tail is reported.'];
                surfB = [];
            end
        catch
            surfB = [];
        end
    end
    pops{end+1} = surf;
end
if isempty(pops)
    notes(end+1) = 'No defects were given: the limit is the defect-free strength of the material.';
end
names = cellfun(@(p) string(p.name), pops);

% ---- the calculation ----------------------------------------------------
[P, notes] = predict(pops, names, mat, opts, method, o, notes);
if ~isempty(surfB)
    popsB = pops;
    popsB{end} = surfB;
    PB = predict(popsB, names, mat, opts, method, o, strings(0, 1));
    P.boundedSurface = struct('amplitude', PB.amplitude, 'range', PB.range, ...
        'maxStress', PB.maxStress, 'quantiles', PB.quantiles, 'governing', PB.governing, ...
        'maxDepth', surfB.sizeOffset - surfB.size.value.sigma / surfB.size.value.k);
    notes(end+1) = sprintf(['With the valley depth bounded (largest possible valley %.0f um), ' ...
        'the median limit is %.0f MPa amplitude instead of %.0f MPa: the measured profiles ' ...
        'cannot tell which tail is right.'], 1e3 * P.boundedSurface.maxDepth, ...
        PB.amplitude, P.amplitude);
end

% ---- the scanned bar as it is ------------------------------------------
if ~isempty(scannedPores)
    f = scannedPores{1}.fit;
    Bs = flpm.body('roundBar', 'Diameter', f.scanDiameter, 'GaugeLength', f.scanLength, ...
        'Loading', o.Loading);
    os = opts; os.Body = Bs;
    M = joinSets(cellfun(@(p) p.measured, scannedPores, 'UniformOutput', false));
    M = mostCritical(M, 200);
    S = flpm.fatigueStrength(M, mat, os);
    k = S.killer;
    P.scanned = struct('amplitude', S.stress / 2, 'range', S.stress, ...
        'maxStress', S.stress / (1 - o.LoadRatio), 'killerSize', M.size(k), ...
        'killerDepth', M.depth(k), 'nPores', numel(M.size));
end

P.method = method;
P.notes = notes;
P.inputs = struct('material', mat, 'populations', {pops}, 'body', B, 'options', opts);
if nargout == 0
    printSummary(P, mat, o);
    clear P
end
end

function [P, notes] = predict(pops, names, mat, opts, method, o, notes)
% Distribution of the fatigue limit for one set of populations.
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
            notes(end+1) = ['Fast method: cracks do not interact, pores are discs and their ' ...
                'positions independent; use ''full'' for the complete model.'];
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
end

function notes = poreNotes(pores, o)
% Plain-language notes on how the pore population was built.
notes = strings(0, 1);
f = [];
for k = 1:numel(pores)
    if isfield(pores{k}, 'fit'), f = pores{k}.fit; break, end
end
if isempty(f), return, end
if abs(f.scanDiameter - o.Diameter) > 1e-6 * o.Diameter
    notes(end+1) = sprintf(['The pore depths were measured in a %.3g mm bar and are ' ...
        'applied to a %.3g mm bar.'], f.scanDiameter, o.Diameter);
end
vol = o.GaugeLength / f.scanLength;
if vol > 1.5
    notes(end+1) = sprintf(['The gauge length is %.1f times the scanned length: ' ...
        'the largest pores come from the fitted tail, not from the scan.'], vol);
end
if numel(pores) > 1
    t = f.zoneTest;
    notes(end+1) = sprintf(['The largest pores of the outer ring and of the core differ ' ...
        '(mean excess %.0f and %.0f um, p = %.2g): the two zones are described separately.'], ...
        1e3 * t.sRing, 1e3 * t.sCore, t.p);
end
for k = 1:numel(pores)
    if ~isfield(pores{k}, 'fit'), continue, end
    g = pores{k}.fit;
    if isfield(g, 'sizeModel') && strcmp(g.sizeModel, 'spliced')
        notes(end+1) = sprintf(['%s: sizes from %.0f um (median) up, lognormal body and ' ...
            'exponential tail above %.0f um (%.0fth percentile).'], pores{k}.name, ...
            1e3 * g.threshold, 1e3 * g.spliced.t, 100 * g.spliced.tQuantile);
    elseif isfield(g, 'sizeModel')
        notes(end+1) = sprintf(['%s: exponential tail above %.0f um (too few pores for a ' ...
            'body and a tail, or chosen).'], pores{k}.name, 1e3 * g.threshold);
    end
end
if ~isempty(pores{1}.clustering)
    c = pores{1}.clustering;
    notes(end+1) = sprintf(['The pore centres are clustered (Thomas process, %.1f pores per ' ...
        'cluster, spread %.0f um in the section and %.0f um along the axis).'], ...
        c.meanClusterSize, 1e3 * c.spread(1), 1e3 * c.spread(2));
elseif isfield(f, 'clusteringFit') && ~isempty(f.clusteringFit)
    notes(end+1) = 'The pore centres are consistent with independent positions.';
end
if isfield(f, 'countCoV') && f.countCoV > 0
    notes(end+1) = sprintf(['The pore count varies between bars beyond Poisson ' ...
        '(coefficient of variation %.2f of the mean count, from slabs of the scan).'], f.countCoV);
end
end

function M = mostCritical(M, nKeep)
% The nKeep pores with the largest Y sqrt(sqrt(area)) (Y 0.65 within one
% size of the surface, else 0.5); with all pores above the median the
% interaction solve of the scanned bar would otherwise grow too large.
n = numel(M.size);
if n <= nKeep, return, end
Y = 0.5 + 0.15 * (M.depth < M.size);
[~, k] = sort(Y .* sqrt(M.size), 'descend');
k = sort(k(1:nKeep));
fn = fieldnames(M);
for j = 1:numel(fn)
    if iscolumn(M.(fn{j})) && numel(M.(fn{j})) == n, M.(fn{j}) = M.(fn{j})(k); end
end
end

function M = joinSets(sets)
% Concatenate defect sets (fields size, depth, position, axial, ...).
for k = 1:numel(sets)       % K factor of irregular voids: 1 where a set has none
    if ~isfield(sets{k}, 'kfactor'), sets{k}.kfactor = ones(size(sets{k}.size)); end
    if ~isfield(sets{k}, 'kt'), sets{k}.kt = Inf(size(sets{k}.size)); end
end
M = sets{1};
fn = fieldnames(M);
for k = 2:numel(sets)
    for j = 1:numel(fn)
        if isfield(sets{k}, fn{j}) && iscolumn(M.(fn{j}))
            M.(fn{j}) = [M.(fn{j}); sets{k}.(fn{j})];
        end
    end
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
if isfield(P, 'boundedSurface')
    b = P.boundedSurface;
    fprintf(['  with the valley depth bounded (at most %.0f um): amplitude %.0f MPa ' ...
        '(10-90 %%%%: %.0f to %.0f)\n'], 1e3 * b.maxDepth, b.amplitude, ...
        b.quantiles.amplitude(b.quantiles.probability == 0.1), ...
        b.quantiles.amplitude(b.quantiles.probability == 0.9));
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
