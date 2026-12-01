function W = weakestLink(pops, mat, varargin)
%FLPM.WEAKESTLINK  Fatigue-strength distribution in closed form (weakest link).
%
%   W = flpm.weakestLink(pops, mat, 'SurfaceLength', L)
%   W = flpm.weakestLink(pops, mat, 'SurfaceLength', L, 'AxialLength', Lz, ...
%                        'StressField', @(z, s, y) f, 'Map', M)
%   W.median, W.quantile(0.1), W.Pf(stress), W.killers
%
%   With crack arrest (fatigue limit), a defect fails the part at stress
%   range dSigma when dSigma f(x) >= dSigma_w(a, z), where dSigma_w is
%   the strength of the defect alone (flpm.arrestMap) and f(x) the local
%   stress relative to the nominal one. Without interaction, a set fails
%   at the smallest of these critical stresses. For a Poisson number of
%   defects, with marks (size, depth) and positions independent,
%
%     P_s(dSigma) = exp(-Lambda(dSigma)),
%     Lambda(dSigma) = lambda E[ 1(dSigma_w(a, z) / f(z, s, y) <= dSigma) ],
%
%   i.e. Lambda is the expected number of critical defects. For a fixed
%   count n, P_s = (1 - Lambda/n)^n. With a scatter of the mean count
%   between bars ('CountCoV' = c, gamma), P_s = (1 + c^2 Lambda)^(-1/c^2).
%   Populations combine as a product of P_s. The expectation is evaluated
%   by deterministic quadrature over the size and depth descriptors
%   (truncated inverse CDF at mid-point quantiles) and over position and
%   axial location when a stress field is given. Thresholds and roughness
%   valleys are handled as in flpm.samplePopulation.
%
%   Scatter of the threshold between specimens (mat.dKth_cov > 0) is
%   integrated over by Gauss-Hermite quadrature (7 nodes):
%   P_s = sum_k w_k P_s(dSigma | dKth_lc,k). A size-depth copula
%   (defectPopulation 'Copula') enters through joint quadrature weights.
%
%   Interaction (BS 7910) and clustering are outside this closed form;
%   flpm.monteCarlo includes both. The closed form is exact in the limit
%   of no interaction, and its difference from flpm.monteCarlo is the
%   effect of interaction.
%
%   Name-value pairs
%     'SurfaceLength'  mm, as for flpm.samplePopulation          (required)
%     'AxialLength'    mm                                               [0]
%     'StressField'    f(depth, position, axial) in mm, the local stress
%                      range relative to the nominal one, evaluated at the
%                      defect centre                                  [1]
%     'Map'            flpm.arrestMap(...) to reuse (a cell, one per
%                      threshold node, if mat.dKth_cov > 0); built if absent
%     'Options'        flpm.options(...); with 'Body' (flpm.body) the
%                      surface length, axial length and stress field
%                      default to those of the body
%     'NumQuad'        quadrature points [size depth position axial]
%                                                       [200 80 16 16]
%     'Stress'         stresses (MPa) at which to report Pf; default the
%                      critical stresses of the quadrature nodes
%
%   Output struct
%     stress, Lambda, Pf           on the reported stresses
%     Pf(s), quantile(p)           function handles
%     median                       median strength, MPa
%     killers                      table of the quadrature nodes with
%                                  population, size, depth, position,
%                                  axial, sigmaC (MPa) and weight = P(this
%                                  node is the killer); sum(weight) ~ 1
%     map                          the arrest map used
%
%   See also flpm.arrestMap, flpm.monteCarlo, flpm.killerDistribution.

ip = inputParser;
ip.FunctionName = 'flpm.weakestLink';
ip.addParameter('SurfaceLength', []);
ip.addParameter('AxialLength', 0);
ip.addParameter('StressField', []);
ip.addParameter('Map', []);
ip.addParameter('Options', []);
ip.addParameter('NumQuad', [200 80 16 16]);
ip.addParameter('Stress', []);
ip.parse(varargin{:});
o = ip.Results;
opts = o.Options;
if isempty(opts), opts = flpm.options(); end
if isfield(opts, 'Body') && ~isempty(opts.Body)
    % 3D body: its surface, gauge length and stress field are the defaults
    if isempty(o.SurfaceLength), o.SurfaceLength = opts.Body.surfaceLength; end
    if o.AxialLength == 0, o.AxialLength = opts.Body.gaugeLength; end
    if isempty(o.StressField), o.StressField = opts.Body.stressField; end
    % The arrest map is that of a single defect at unit stress in a
    % half-space: the finite-section correction is negligible at arrest
    % (crack depth << diameter) and would break the size scaling of the map.
    opts.Body = [];
end
if isempty(o.SurfaceLength)
    error('flpm:weakestLink:length', '''SurfaceLength'' (mm) is required.');
end
if isstruct(pops), pops = num2cell(pops); end
L = o.SurfaceLength; Lz = o.AxialLength;
nq = o.NumQuad;

% ---- quadrature nodes ----------------------------------------------------
P = cell(numel(pops), 1);
for i = 1:numel(pops)
    p = pops{i};
    if isfield(p, 'aspect') && ~isempty(p.aspect)
        warning('flpm:weakestLink:aspect', ...
            'Population %d has an aspect ratio; the closed form treats its defects as discs (use flpm.monteCarlo).', i);
    end
    if isfield(p, 'clustering') && ~isempty(p.clustering)
        warning('flpm:weakestLink:clustering', ...
            'Population %d is clustered; the closed form treats it as Poisson.', i);
    end
    hasCop = isfield(p, 'copula') && ~isempty(p.copula);
    [sz, ws, us] = nodes(p.size, nq(1), p.sizeBounds, ~hasCop);
    sz = sz + p.sizeOffset;
    if ~isempty(p.threshold), ws(sz <= p.threshold) = 0; end
    vd = NaN(size(sz)); vf = NaN(size(sz));
    if strcmp(p.type, 'surface')
        % valleys: nodes over the depth and over the measured shielding factors
        ar = 10; if isfield(p, 'valleyAspect') && ~isempty(p.valleyAspect), ar = p.valleyAspect; end
        Fs = p.shielding(:);
        if numel(Fs) > 5, Fs = quantile(Fs, [0.1 0.3 0.5 0.7 0.9])'; end
        [vd, vf] = ndgrid(sz, Fs);
        ws = repmat(ws(:) / numel(Fs), numel(Fs), 1);
        us = repmat(us(:), numel(Fs), 1);
        vd = vd(:); vf = vf(:);
        sz = vd * sqrt(pi * ar);
        dp = 0; wd = 1;
    else
        [dp, wd, ud] = nodes(p.depth, nq(2), p.depthBounds);
    end
    cop = isfield(p, 'copula') && ~isempty(p.copula) && strcmp(p.type, 'volumetric') ...
        && numel(sz) > 1 && numel(dp) > 1;
    if isempty(o.StressField)
        ps = 0; wp = 1; ya = 0; wy = 1;
    else
        ps = ((1:nq(3))' - 0.5) / nq(3) * L; wp = ones(nq(3), 1) / nq(3);
        if Lz > 0
            ya = ((1:nq(4))' - 0.5) / nq(4) * Lz; wy = ones(nq(4), 1) / nq(4);
        else
            ya = 0; wy = 1;
        end
    end
    [S1, D1, P1, Y1] = ndgrid(sz, dp, ps, ya);
    VD = repmat(vd(:), [1, numel(dp), numel(ps), numel(ya)]);
    VF = repmat(vf(:), [1, numel(dp), numel(ps), numel(ya)]);
    [w1, w2, w3, w4] = ndgrid(ws, wd, wp, wy);
    if cop                     % joint size-depth weights from the copula density
        [U1, U2] = ndgrid(us, ud);
        c = flpm.internal.copulaPdf(p.copula, [U1(:) U2(:)]);
        c = reshape(c, size(U1));
        c = c / sum(c(:));
        w12 = repmat(c, 1, 1, numel(wp), numel(wy));
        w12(ws <= 0, :, :, :) = 0;
        w = w12 .* w3 .* w4;
    else
        w = w1 .* w2 .* w3 .* w4;
    end
    keep = w(:) > 0;
    T = table(repmat(i, nnz(keep), 1), S1(keep), D1(keep), P1(keep), Y1(keep), ...
        VD(keep), VF(keep), w(keep), ...
        'VariableNames', {'population', 'size', 'depth', 'position', 'axial', ...
        'valleyDepth', 'shielding', 'w'});
    % count
    if ~isempty(p.countPerLength)
        mu = p.countPerLength * L;
    elseif isfield(p, 'countPerArea') && ~isempty(p.countPerArea)
        if Lz <= 0
            error('flpm:weakestLink:axial', '''CountPerArea'' needs ''AxialLength'' > 0.');
        end
        mu = p.countPerArea * L * Lz;
    else
        mu = p.count;
    end
    poisson = strcmp(p.countModel, 'poisson');
    if ~poisson, mu = round(mu); end
    cv = 0;
    if isfield(p, 'countCoV') && ~isempty(p.countCoV), cv = p.countCoV; end
    kf = 1;
    if isfield(p, 'kFactor') && ~isempty(p.kFactor), kf = p.kFactor; end
    P{i} = struct('T', T, 'mu', mu, 'poisson', poisson, 'cv', cv, 'kf', kf);
end

% ---- arrest maps (one per threshold node) -------------------------------
allT = vertcat(P{:});
allT = vertcat(allT.T);
[mats, wt] = flpm.internal.thresholdNodes(mat);
Ms = o.Map;
if isempty(Ms)
    vol = isnan(allT.valleyDepth);
    if any(vol)
        rngS = [min(allT.size(vol)), max(allT.size(vol))];
        Ms = cellfun(@(m) flpm.arrestMap(m, opts, 'SizeRange', [0.9 1.1] .* rngS), mats, ...
            'UniformOutput', false);
    else
        Ms = repmat({struct('eval', @(s, d) Inf(size(s)))}, numel(mats), 1);
    end
elseif isstruct(Ms)
    Ms = {Ms};
end
if numel(Ms) ~= numel(mats)
    error('flpm:weakestLink:map', ...
        'Give one map per threshold node (%d; flpm.internal.thresholdNodes).', numel(mats));
end
% roughness valleys: strength of the single valley, per threshold node
for i = 1:numel(P)
    p = pops{i};
    if ~strcmp(p.type, 'surface'), continue, end
    P{i}.sw = cellfun(@(m) valleyStrength(P{i}.T, p, m, opts), mats, 'UniformOutput', false);
end
f = [];
if ~isempty(o.StressField)
    f = cellfun(@(q) o.StressField(q.T.depth, q.T.position, q.T.axial), P, 'UniformOutput', false);
end

% ---- weakest link at each node, then mixed over the threshold ---------
R = cell(numel(Ms), 1);
for k = 1:numel(Ms)
    R{k} = core(P, Ms{k}, f, k);
end
sc = unique(cell2mat(cellfun(@(r) r.sc, R, 'UniformOutput', false)));
stress = o.Stress;
if isempty(stress), stress = sc; end
stress = stress(:);
[Lam, S, Sn] = deal(zeros(size(stress)), zeros(size(stress)), zeros(size(sc)));
K = cell(numel(R), 1);
for k = 1:numel(R)
    [Lk, lSk] = R{k}.at(stress);
    Lam = Lam + wt(k) * Lk;
    S = S + wt(k) * exp(lSk);
    [~, lSn] = R{k}.at(sc);
    Sn = Sn + wt(k) * exp(lSn);
    Kk = R{k}.killers;
    Kk.weight = wt(k) * Kk.weight;
    Kk.thresholdNode = repmat(k, height(Kk), 1);
    K{k} = Kk;
end
W.stress = stress;
W.Lambda = Lam;
W.Pf = 1 - S;
Pfn = 1 - Sn;
W.PfFun = @(s) stepEval(sc, Pfn, s);
W.quantile = @(q) quantileFromStep(sc, Pfn, q);
W.median = W.quantile(0.5);
W.killers = vertcat(K{:});
W.map = Ms;
if numel(Ms) == 1, W.map = Ms{1}; end
W.thresholdWeights = wt;
W.surfaceLength = L;
W.axialLength = Lz;
end

function s = valleyStrength(T, p, mat, opts)
% Fatigue strength of a single roughness valley, interpolated over its
% depth for every shielding node.
ar = 10; lam = Inf;
if isfield(p, 'valleyAspect') && ~isempty(p.valleyAspect), ar = p.valleyAspect; end
if isfield(p, 'release') && ~isempty(p.release), lam = p.release; end
s = zeros(height(T), 1);
uF = unique(T.shielding);
for j = 1:numel(uF)
    in = T.shielding == uF(j);
    d = T.valleyDepth(in);
    g = unique(exp(linspace(log(min(d)), log(max(d)), 14)));
    sg = zeros(size(g));
    for q = 1:numel(g)
        one = flpm.defectSet(g(q) * sqrt(pi * ar), 0, 0, 'Aspect', ar, ...
            'Shielding', uF(j), 'Release', lam);
        r = flpm.fatigueStrength(one, mat, opts);
        sg(q) = r.stress;
    end
    if isscalar(g)
        s(in) = sg;
    else
        s(in) = exp(interp1(log(g), log(sg), log(d), 'linear', 'extrap'));
    end
end
end

function R = core(P, M, f, k)
% critical stresses, survival functions and killer probabilities for one map
for i = 1:numel(P)
    T = P{i}.T;
    if isfield(P{i}, 'sw') && ~isempty(P{i}.sw)
        sw = P{i}.sw{k};
    else
        sw = M.eval(T.size, T.depth) / P{i}.kf;   % K factor of irregular voids: K is linear in the stress
    end
    fi = ones(height(T), 1);
    if ~isempty(f), fi = f{i}(:) .* ones(height(T), 1); end
    T.sigmaC = sw ./ max(fi, eps);
    T.sigmaC(fi <= 0) = Inf;
    P{i}.T = sortrows(T, 'sigmaC');
end
R.sc = unique(cell2mat(cellfun(@(q) q.T.sigmaC(isfinite(q.T.sigmaC)), P, 'UniformOutput', false)));
R.at = @(s) atStress(P, s);
K = cell(numel(P), 1);
for i = 1:numel(P)
    T = P{i}.T;
    logOther = zeros(height(T), 1);
    for k = 1:numel(P)
        if k == i, continue, end
        [~, lsk] = survival(P{k}, T.sigmaC, true);
        logOther = logOther + lsk;
    end
    % probability that the minimum of population i falls on node j
    % (nodes in sorted order; ties split in that order)
    cw = cumsum(T.w);
    Fb = [0; cw(1:end-1)];
    if P{i}.poisson && P{i}.cv > 0
        Sfun = @(F) (1 + P{i}.cv^2 * P{i}.mu * F).^(-1 / P{i}.cv^2);
    elseif P{i}.poisson
        Sfun = @(F) exp(-P{i}.mu * F);
    else
        Sfun = @(F) max(1 - F, 0).^P{i}.mu;
    end
    h = Sfun(Fb) - Sfun(cw);
    h(~isfinite(T.sigmaC)) = 0;
    T.weight = h .* exp(logOther);
    K{i} = T;
end
R.killers = removevars(vertcat(K{:}), 'w');
end

function [Lam, logS] = atStress(P, s)
[Lam, logS] = deal(zeros(numel(s), 1));
for i = 1:numel(P)
    [li, lsi] = survival(P{i}, s);
    Lam = Lam + li;
    logS = logS + lsi;
end
end

% =========================================================================
function [x, w, u] = nodes(d, n, bounds, tail)
% mid-point quantiles of a truncated descriptor; equal weights. With
% tail = true the last cell is split geometrically (down to a survival
% probability of 2^-24/n), so that the largest defect of a population of
% many defects is resolved and not cut off at the last quantile.
if strcmp(d.kind, 'const')
    x = d.value; w = 1; u = 0.5; return
end
lo = bounds(1); hi = bounds(2);
Flo = 0; Fhi = 1;
if isfinite(lo), Flo = cdf(d.value, lo); end
if isfinite(hi), Fhi = cdf(d.value, hi); end
u = ((1:n)' - 0.5) / n;
w = ones(n, 1) / n;
if nargin > 3 && tail
    e = 1 - 2.^-(0:24)' / n;               % edges of the split last cell
    e(end + 1) = 1;
    u = [u(1:end-1); (e(1:end-1) + e(2:end)) / 2];
    w = [w(1:end-1); diff(e)];
end
x = icdf(d.value, Flo + u * (Fhi - Flo));
x = min(max(x, lo), hi);
end

function [Lam, logS, F] = survival(Pi, s, strict)
% Lambda, log P_s of one population at stresses s; F = node mass with
% sigmaC <= s (strictly below if 'strict')
if nargin < 3, strict = false; end
T = Pi.T;
cw = [0; cumsum(T.w)];
c = T.sigmaC(isfinite(T.sigmaC));            % sorted ascending
s = s(:);
idx = zeros(size(s));
if ~isempty(c)
    if strict          % number of nodes with sigmaC < s
        [cu, ia] = unique(c, 'first');
        if numel(cu) == 1
            j = ia + 0 * s; j(s > cu) = numel(c) + 1;
        else
            j = interp1(cu, ia, s, 'next');
            j(s > cu(end)) = numel(c) + 1;
        end
        j(s <= cu(1)) = 1;
        idx = j - 1;
    else               % number of nodes with sigmaC <= s
        [cu, ia] = unique(c, 'last');
        if numel(cu) == 1
            idx = ia * (s >= cu);
        else
            idx = interp1(cu, ia, s, 'previous');
            idx(s >= cu(end)) = numel(c);
        end
        idx(s < cu(1)) = 0;
    end
end
F = cw(idx + 1);
Lam = Pi.mu * F;
if Pi.poisson && isfield(Pi, 'cv') && Pi.cv > 0     % gamma-mixed Poisson
    logS = -log1p(Pi.cv^2 * Lam) / Pi.cv^2;
elseif Pi.poisson
    logS = -Lam;
else
    logS = Pi.mu * log(max(1 - F, 0));
end
end

function y = stepEval(x, v, s)
y = zeros(size(s));
for k = 1:numel(s)
    j = find(x <= s(k), 1, 'last');
    if ~isempty(j), y(k) = v(j); end
end
end

function q = quantileFromStep(x, v, p)
q = nan(size(p));
for k = 1:numel(p)
    j = find(v >= p(k), 1, 'first');
    if ~isempty(j), q(k) = x(j); end
end
end
