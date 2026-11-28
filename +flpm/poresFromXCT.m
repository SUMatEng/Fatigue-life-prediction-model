function pop = poresFromXCT(pores, diameter, varargin)
%FLPM.PORESFROMXCT  Internal-defect population from an XCT pore table of a round bar.
%
%   pop = flpm.poresFromXCT(T, D)
%   pop = flpm.poresFromXCT(T, D, 'ScanLength', 8, 'Threshold', 0.03)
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
%   Only the large pores can govern the fatigue limit, so the population
%   is described by its tail (peaks over threshold, as for the surface,
%   flpm.surfaceFromProfiles):
%     * size:  pores with sqrtArea > u; the excess over u is exponential
%              with the measured mean excess (one parameter). This tail
%              extrapolates to sizes larger than any in the scan, which is
%              what a part bigger than the scanned volume needs;
%     * depth: the measured depths (distance of the centre below the free
%              surface, R - sqrt(x^2 + y^2)) of those pores, smoothed
%              (kernel) and bounded to [0, R];
%     * aspect, tilt: the measured values of those pores, if given;
%     * count: number of those pores per mm^2 of bar surface,
%              n / (pi D ScanLength).
%   Pores below u are left out. Their interaction with the large ones
%   changes the limit by a few MPa at most (docs/MODEL.md).
%
%   Name-value pairs
%     'ScanLength'  length of the scanned bar along z, mm
%                   [range of the pore z coordinates]
%     'Threshold'   u, mm                [75th percentile of sqrtArea]
%     'Name'        label                                       ['pores']
%
%   pop is an flpm.defectPopulation('volumetric', ...) with, in addition,
%     pop.fit       threshold, nPores, nExceedances, meanExcess (mm),
%                   scanLength, scanDiameter (mm), perArea (1/mm^2)
%     pop.measured  the pores above u as a defect set in the scanned bar
%                   (used by flpm.fatigueLimit for the scanned bar itself)
%
%   Limits: the depth statistics belong to the scanned diameter, so a
%   prediction for a bar of another diameter extrapolates them. The
%   exponential tail is an assumption; it is checked against the data
%   only within the scan.
%
%   See also flpm.fatigueLimit, flpm.defectPopulation, flpm.projectedArea.

ip = inputParser;
ip.FunctionName = 'flpm.poresFromXCT';
ip.addParameter('ScanLength', []);
ip.addParameter('Threshold', []);
ip.addParameter('Name', 'pores');
ip.parse(varargin{:});
o = ip.Results;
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
u = o.Threshold;
if isempty(u), u = prctile(a, 75); end
ex = a > u;
if nnz(ex) < 5
    error('flpm:poresFromXCT:few', 'Fewer than 5 pores exceed the threshold of %.4g mm.', u);
end
excess = a(ex) - u;
perArea = nnz(ex) / (pi * diameter * Ls);
args = {'Size', makedist('Exponential', 'mu', mean(excess)), 'SizeOffset', u, ...
    'Depth', depthDescriptor(depth(ex)), 'DepthBounds', [0 R], ...
    'CountPerArea', perArea, 'Name', o.Name};
if ~isempty(asp), args = [args, {'Aspect', descriptor(max(asp(ex), 1))}]; end
if ~isempty(tlt), args = [args, {'Tilt', descriptor(tlt(ex))}]; end
pop = flpm.defectPopulation('volumetric', args{:});
pop.fit = struct('threshold', u, 'nPores', numel(a), 'nExceedances', nnz(ex), ...
    'meanExcess', mean(excess), 'scanLength', Ls, 'scanDiameter', diameter, ...
    'perArea', perArea);
B = flpm.body('roundBar', 'Diameter', diameter, 'GaugeLength', Ls);
extra = {};
if ~isempty(asp), extra = [extra, {'Aspect', max(asp(ex), 1)}]; end
if ~isempty(tlt), extra = [extra, {'Tilt', tlt(ex)}]; end
pop.measured = B.fromCartesian(x(ex), y(ex), z(ex) - min(z), a(ex), extra{:});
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

function d = depthDescriptor(v)
% Kernel of the measured depths, reflected at the free surface so that no
% mass is lost below depth 0.
if numel(unique(v)) < 2, d = v(1); return, end
d = fitdist([v; -v], 'Kernel');
end

function d = descriptor(v)
if numel(unique(v)) < 2, d = v(1); else, d = v; end
end
