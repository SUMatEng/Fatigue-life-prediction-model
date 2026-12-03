function pop = poresFromXCT(pores, diameter, varargin)
%FLPM.PORESFROMXCT  Internal-defect population from an XCT pore table of a round bar.
%
%   pop = flpm.poresFromXCT(T, D)
%   pop = flpm.poresFromXCT(T, D, 'ScanLength', 8, 'SizeModel', 'exponential')
%
%   T   one row per pore, in mm, load axis z, bar axis at x = y = 0:
%         a table with variables x, y, z, sqrtArea and, optionally,
%         aspect (long/short axis in the plane normal to the load, >= 1)
%         and tilt (angle of the long axis to the free surface, degrees);
%         or a numeric N x 4 matrix [x y z sqrtArea].
%       sqrtArea is Murakami's size: the square root of the area projected
%       on the plane normal to the load (flpm.projectedArea).
%   D   diameter of the scanned bar, mm.
%
%   The population covers the pores from the median size up, so that the
%   mid-sized pores that can link with the large ones are present:
%     * size:  'spliced' (default): a lognormal body joined to an
%              exponential tail at a threshold the data choose
%              (flpm.internal.splicedSize). In the 16 scans checked the
%              joint lies at the 81st to 97th percentile, and the tail
%              predicts the largest pore of unseen parts of a scan as well
%              as an exponential above the 90th percentile, and better for
%              four times the scanned volume. 'exponential': the excess
%              over the threshold (default the 75th percentile) is
%              exponential, as before. A zone with fewer than 45 pores
%              above its median falls back to 'exponential';
%     * depth: the measured depths (distance of the centre below the free
%              surface, R - sqrt(x^2 + y^2)) of those pores, smoothed
%              (kernel) and bounded to the zone;
%     * zones: with 'Zones' 'auto' the pores in the outer ring (depth <
%              'RingDepth') and in the core are described separately when
%              their largest pores differ (likelihood-ratio test on the
%              exponential tails above the common 90th percentile,
%              p < 0.01, at least 20 such pores in each zone). pop is then
%              a cell array {ring, core}, each with its own size, depth
%              and count;
%     * count: number of those pores per mm^2 of bar surface,
%              n / (pi D ScanLength), Poisson from bar to bar, with a
%              scatter of the mean count between bars ('CountCoV',
%              default estimated from the counts in five equal slabs
%              along the scan, with the Poisson part removed);
%     * locations: with 'Clustering' 'auto' a Thomas cluster process is
%              fitted to the centres of those pores
%              (flpm.extras.fitClustering, with the radial intensity of
%              the bar, so that a dense outer ring is not mistaken for
%              clustering) and used if it describes the centres better
%              than independent positions (Poisson G-test p <= 0.05).
%              Above 3000 pores a random subset is fitted and the mean
%              cluster size scaled back (independent thinning);
%     * aspect, tilt: the measured values of those pores, if given.
%
%   Name-value pairs
%     'ScanLength'  length of the scanned bar along z, mm
%                   [range of the pore z coordinates]
%     'SizeModel'   'spliced' | 'exponential'                  ['spliced']
%     'Threshold'   lowest size described, mm
%                   [median ('spliced') or 75th percentile ('exponential')]
%     'Zones'       'auto' | 'none'                               ['auto']
%     'RingDepth'   depth of the outer ring, mm                   [0.1 R]
%     'Clustering'  'auto' | 'none' | a fit or flpm.extras.clustering(...)
%                                                                 ['auto']
%     'CountCoV'    'auto' or the coefficient of variation of the mean
%                   count between bars (0 = Poisson only)         ['auto']
%     'Irregular'   true: the pores are irregular lack-of-fusion voids
%                   (re-entrant outline). Their K is multiplied by
%                   1.05 + (1 - Solidity), or by 1.25 without a Solidity
%                   (flpm.internal.irregularFactor, docs/MODEL.md
%                   "Flat-disk check"). Give regular and irregular pores
%                   as two tables and two calls if a scan holds both
%                                                                 [false]
%     'Solidity'    solidity of the projected outlines of the irregular
%                   pores (projected area / convex-hull area, normal to
%                   the load), one value for the set; needs 'Irregular'
%                                                    [] (unknown: 1.25)
%     'HeightRatio' height of the pores along the load over their mean
%                   diameter normal to the load (1 for a sphere), one
%                   value for the set, e.g. the median of the
%                   bounding-box ratio of the table. Smooth pores then
%                   get the blunt-void factor on K
%                   (flpm.internal.bluntKt, bluntFactor); ignored with
%                   'Irregular'. It acts in the 'full' method and on the
%                   scanned bar; the fast method keeps the sqrt(area)
%                   rule, which is conservative     [] (no correction)
%     'Name'        label                                       ['pores']
%
%   pop is an flpm.defectPopulation('volumetric', ...), or {ring, core},
%   with, in addition,
%     pop.fit       sizeModel, threshold, nPores, nExceedances, spliced
%                   (flpm.internal.splicedSize, [] for 'exponential'),
%                   meanExcess (mm), countCoV, clusteringFit, zone,
%                   zoneTest, scanLength, scanDiameter (mm), perArea
%                   (1/mm^2)
%     pop.measured  the pores above the threshold as a defect set in the
%                   scanned bar (used by flpm.fatigueLimit for the scanned
%                   bar itself)
%
%   Limits: the depth statistics belong to the scanned diameter, so a
%   prediction for a bar of another diameter extrapolates them. The tail
%   is checked against the data only within the scan. Sizes are drawn
%   independently of the location, also within clusters, although in the
%   scans checked the largest pores cluster more than the mid-sized ones,
%   which dominate the cluster fit. The between-bar scatter estimated from
%   one scan includes clustering on the slab scale, so with clustering on,
%   part of the same variation is counted twice (a conservative error).
%
%   See also flpm.fatigueLimit, flpm.defectPopulation, flpm.projectedArea,
%   flpm.extras.fitClustering, flpm.internal.splicedSize.

ip = inputParser;
ip.FunctionName = 'flpm.poresFromXCT';
ip.addParameter('ScanLength', []);
ip.addParameter('SizeModel', 'spliced');
ip.addParameter('Threshold', []);
ip.addParameter('Zones', 'auto');
ip.addParameter('RingDepth', []);
ip.addParameter('Clustering', 'auto');
ip.addParameter('CountCoV', 'auto');
ip.addParameter('Irregular', false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
ip.addParameter('Solidity', [], @(x) isempty(x) || (isscalar(x) && x > 0 && x <= 1));
ip.addParameter('HeightRatio', [], @(x) isempty(x) || (isscalar(x) && x >= 0));
ip.addParameter('Name', 'pores');
ip.parse(varargin{:});
o = ip.Results;
o.SizeModel = validatestring(o.SizeModel, {'spliced', 'exponential'});
if ~(isscalar(diameter) && isfinite(diameter) && diameter > 0)
    error('flpm:poresFromXCT:diameter', 'Give the diameter of the scanned bar (mm).');
end
[x, y, z, a, asp, tlt] = columns(pores);
R = diameter / 2;
rho = hypot(x, y);
if any(rho > 1.02 * R)
    error('flpm:poresFromXCT:outside', ['Pore centres lie outside the bar (largest radius ' ...
        '%.3f mm, R = %.3f mm). Put the bar axis at x = y = 0 first.'], max(rho), R);
end
depth = max(R - rho, 0);
Ls = o.ScanLength;
if isempty(Ls), Ls = max(z) - min(z); end
if ~(Ls > 0)
    error('flpm:poresFromXCT:length', 'Give a positive ''ScanLength'' (mm).');
end
D = struct('x', x, 'y', y, 'z', z, 'a', a, 'asp', asp, 'tlt', tlt, 'depth', depth, ...
    'z0', min(z), 'R', R, 'Ls', Ls, 'diameter', diameter);

% ---- zones ---------------------------------------------------------------
hR = o.RingDepth;
if isempty(hR), hR = 0.1 * R; end
zoneTest = struct('p', NaN, 'nRing', NaN, 'nCore', NaN, 'sRing', NaN, 'sCore', NaN);
split = false;
switch lower(char(o.Zones))
    case 'auto'
        [split, zoneTest] = testZones(a, depth < hR);
    case 'none'
    otherwise
        error('flpm:poresFromXCT:zones', 'Zones must be ''auto'' or ''none''.');
end

% ---- locations: clustering of the pores above the lowest threshold -------
u0 = o.Threshold;
if isempty(u0)
    if strcmp(o.SizeModel, 'spliced'), u0 = median(a); else, u0 = prctile(a, 75); end
end
clu = [];
cfit = [];
if isstruct(o.Clustering)
    clu = o.Clustering;
    if isfield(clu, 'clustering'), cfit = clu; clu = clu.clustering; end
elseif strcmpi(o.Clustering, 'auto')
    k = a > u0;
    [clu, cfit] = fitLocations(x(k), y(k), z(k), R);
elseif ~strcmpi(o.Clustering, 'none')
    error('flpm:poresFromXCT:clustering', 'Clustering must be ''auto'', ''none'' or a fit.');
end

if split
    inR = depth < hR;
    pop = {zonePopulation(D, inR, [0 hR], 'ring', o, clu, cfit), ...
           zonePopulation(D, ~inR, [hR R], 'core', o, clu, cfit)};
    for k = 1:2, pop{k}.fit.zoneTest = zoneTest; end
else
    pop = zonePopulation(D, true(size(a)), [0 R], '', o, clu, cfit);
    pop.fit.zoneTest = zoneTest;
end
end

% -------------------------------------------------------------------------
function pop = zonePopulation(D, in, bounds, zone, o, clu, cfit)
a = D.a(in);
model = o.SizeModel;
u = o.Threshold;
if strcmp(model, 'spliced') && nnz(a > max([u, median(a)])) < 45
    model = 'exponential';               % too few pores for a body and a tail
end
if isempty(u)
    if strcmp(model, 'spliced'), u = median(a); else, u = prctile(a, 75); end
end
ex = in & D.a > u;
if nnz(ex) < 5
    error('flpm:poresFromXCT:few', 'Fewer than 5 pores exceed the threshold of %.4g mm.', u);
end
switch model
    case 'spliced'
        sp = flpm.internal.splicedSize(a, u);
        sizeArgs = {'Size', sp.dist};
    otherwise
        sp = [];
        sizeArgs = {'Size', makedist('Exponential', 'mu', mean(D.a(ex) - u)), 'SizeOffset', u};
end
perArea = nnz(ex) / (pi * D.diameter * D.Ls);
cv = o.CountCoV;
if ischar(cv) || isstring(cv)
    cv = countScatter(D.z(ex), D.z0, D.Ls);
end
name = o.Name;
if ~isempty(zone), name = sprintf('%s (%s)', o.Name, zone); end
args = [sizeArgs, {'Depth', depthDescriptor(D.depth(ex), bounds), 'DepthBounds', bounds, ...
    'CountPerArea', perArea, 'CountModel', 'poisson', 'CountCoV', cv, 'Name', name}];
kf = 1; if o.Irregular, kf = flpm.internal.irregularFactor(o.Solidity); end
args = [args, {'KFactor', kf}];
kt = flpm.internal.bluntKt(o.HeightRatio);
if o.Irregular, kt = Inf; end          % the blunt-void rule is for smooth voids
args = [args, {'Kt', kt}];
if ~isempty(clu), args = [args, {'Clustering', clu}]; end
if ~isempty(D.asp), args = [args, {'Aspect', descriptor(max(D.asp(ex), 1))}]; end
if ~isempty(D.tlt), args = [args, {'Tilt', descriptor(D.tlt(ex))}]; end
pop = flpm.defectPopulation('volumetric', args{:});
pop.fit = struct('sizeModel', model, 'threshold', u, 'nPores', numel(a), ...
    'nExceedances', nnz(ex), 'spliced', sp, 'meanExcess', mean(D.a(ex) - u), ...
    'countCoV', cv, 'clusteringFit', cfit, 'zone', zone, 'zoneTest', [], ...
    'scanLength', D.Ls, 'scanDiameter', D.diameter, 'perArea', perArea);
B = flpm.body('roundBar', 'Diameter', D.diameter, 'GaugeLength', D.Ls);
extra = {};
if ~isempty(D.asp), extra = [extra, {'Aspect', max(D.asp(ex), 1)}]; end
if ~isempty(D.tlt), extra = [extra, {'Tilt', D.tlt(ex)}]; end
if kf ~= 1, extra = [extra, {'KFactor', kf}]; end
if isfinite(kt), extra = [extra, {'Kt', kt}]; end
pop.measured = B.fromCartesian(D.x(ex), D.y(ex), D.z(ex) - D.z0, D.a(ex), extra{:});
end

function [split, T] = testZones(a, inR)
% Do the largest pores of the ring and the core differ? Exponential tails
% above the common 90th percentile, likelihood-ratio test of equal means.
u = prctile(a, 90);
y1 = a(inR & a > u) - u; y2 = a(~inR & a > u) - u;
T = struct('p', NaN, 'nRing', numel(y1), 'nCore', numel(y2), ...
    'sRing', mean(y1), 'sCore', mean(y2));
split = false;
if numel(y1) < 20 || numel(y2) < 20, return, end
s = mean([y1; y2]);
lr = 2 * (numel(y1) * log(s / mean(y1)) + numel(y2) * log(s / mean(y2)));
T.p = 1 - chi2cdf(lr, 1);
split = T.p < 0.01;
end

function cv = countScatter(z, z0, Ls)
% Scatter of the count between five equal slabs beyond Poisson, as the
% coefficient of variation of the mean count (capped at 1).
k = min(max(floor((z - z0) / Ls * 5), 0), 4);
c = accumarray(k + 1, 1, [5 1]);
m = mean(c);
if m <= 0, cv = 0; return, end
cv = min(sqrt(max(var(c) - m, 0)) / m, 1);
end

function [clu, fit] = fitLocations(x, y, z, R)
clu = []; fit = [];
n = numel(x);
if n < 50, return, end
xyz = [x y z];
f = 1;
if n > 3000
    rs = RandStream('mrg32k3a', 'Seed', 0);
    xyz = xyz(randperm(rs, n, 3000), :);
    f = 3000 / n;
end
try
    fit = flpm.extras.fitClustering(xyz, 'Cylinder', [R min(z) max(z)], ...
        'Intensity', 'radial', 'NumSimulations', 39);
catch err
    warning('flpm:poresFromXCT:clustering', ...
        'The cluster fit failed (%s); locations are independent.', err.message);
    fit = [];
    return
end
fit.thinning = f;
if fit.pPoisson <= 0.05 && fit.mu / f > 1.05
    clu = flpm.extras.clustering('MeanClusterSize', fit.mu / f, 'Spread', fit.sigma);
end
end

function [x, y, z, a, asp, tlt] = columns(T)
asp = []; tlt = [];
if istable(T)
    need = {'x', 'y', 'z', 'sqrtArea'};
    miss = setdiff(need, T.Properties.VariableNames);
    if ~isempty(miss)
        error('flpm:poresFromXCT:columns', 'The pore table needs the variables %s (mm).', ...
            strjoin(miss, ', '));
    end
    x = T.x; y = T.y; z = T.z; a = T.sqrtArea;
    if ismember('aspect', T.Properties.VariableNames), asp = T.aspect(:); end
    if ismember('tilt', T.Properties.VariableNames), tlt = T.tilt(:); end
elseif isnumeric(T) && size(T, 2) == 4
    x = T(:,1); y = T(:,2); z = T(:,3); a = T(:,4);
else
    error('flpm:poresFromXCT:columns', ...
        'Give a table (x, y, z, sqrtArea) or an N x 4 matrix [x y z sqrtArea], in mm.');
end
x = x(:); y = y(:); z = z(:); a = a(:);
ok = all(isfinite([x y z a]), 2) & a > 0;
x = x(ok); y = y(ok); z = z(ok); a = a(ok);
if ~isempty(asp), asp = asp(ok); end
if ~isempty(tlt), tlt = tlt(ok); end
end

function d = depthDescriptor(v, bounds)
% Kernel of the measured depths, reflected at the zone's inner bound (the
% free surface for the ring or the whole bar), so that no mass is lost
% there; sampling truncates to the bounds.
if numel(unique(v)) < 2, d = v(1); return, end
d = fitdist([v; 2 * bounds(1) - v], 'Kernel');
end

function d = descriptor(v)
if numel(unique(v)) < 2, d = v(1); else, d = v; end
end
