function V = profileValleys(x, z, varargin)
%FLPM.PROFILEVALLEYS  Valleys of a measured roughness profile and their shielding.
%
%   V = flpm.profileValleys(x, z)                 x, z in mm (z positive upwards)
%   V = flpm.profileValleys(x, z, 'Cutoff', 0.8, 'Extension', 0.015)
%
%   Every valley of the profile is treated as an edge crack of its own
%   depth at its own position, and its stress intensity is computed with
%   all its actual neighbours (flpm.internal.edgeCrackArray, 2D):
%       K_i = F_i sigma sqrt(pi d_i),   F_i = 1.1215 psi_i
%   F = 1.12 is an unshielded valley; equal valleys at equal pitch give
%   Murakami's periodic solution (flpm.roughnessShielding). A valley much
%   deeper than its neighbours is hardly shielded; a valley next to a
%   deeper one is strongly shielded.
%
%   Shielding is released when a crack grows out of its valley while its
%   neighbours stay. For the valleys above 'Threshold', K is recomputed
%   with that crack alone extended by 'Extension', and the release length
%   lambda follows from
%       F(Da) = 1.1215 - (1.1215 - F) exp(-Da / lambda).
%
%   Name-value pairs
%     'Filter'         remove form and waviness with a Gaussian filter
%                      (ISO 16610-21) and trim half a cutoff at each end [true]
%     'Cutoff'         cutoff wavelength of the filter, mm              [0.8]
%     'MinProminence'  prominence of a valley, mm                     [0.001]
%     'MinDepth'       valleys shallower than this are ignored, mm    [0.001]
%     'Threshold'      depth above which the release is computed, mm
%                      (default: the 75th percentile of the depths)
%     'Extension'      crack extension for the release, mm; 0 = skip  [0.015]
%     'Elements'       elements per crack                                [10]
%
%   Output struct
%     position, depth      of every valley, mm (depth below the mean line)
%     F                    geometry factor with the actual neighbours
%     sqrtArea             equivalent Murakami size (F/0.65)^2 depth, mm
%     release              release length lambda, mm (NaN where not computed)
%     Fext                 F after the extension (NaN where not computed)
%     length               evaluated profile length, mm
%     Rv, RSm              mean valley depth and mean spacing, mm
%     Yperiodic            flpm.roughnessShielding(Rv, RSm), for comparison
%     x, z                 the filtered profile
%
%   Limits: 2D (valleys are taken as long grooves normal to the load);
%   a valley is a crack of its depth, whatever its root radius; depths are
%   measured from the mean line; a stylus does not see re-entrant notches.
%
%   See also flpm.roughnessPopulation, flpm.roughnessShielding.

ip = inputParser;
ip.FunctionName = 'flpm.profileValleys';
ip.addParameter('Filter', true);
ip.addParameter('Cutoff', 0.8);
ip.addParameter('MinProminence', 0.001);
ip.addParameter('MinDepth', 0.001);
ip.addParameter('Threshold', []);
ip.addParameter('Extension', 0.015);
ip.addParameter('Elements', 10);
ip.parse(varargin{:});
o = ip.Results;

x = x(:); z = z(:);
if numel(x) ~= numel(z) || numel(x) < 10
    error('flpm:profileValleys:input', 'x and z must be vectors of the same length.');
end
if o.Filter
    [x, z] = gaussianFilter(x, z, o.Cutoff);
else
    z = z - mean(z);
end
isMin = islocalmin(z, 'MinProminence', o.MinProminence, 'FlatSelection', 'center');
keep = isMin & -z >= o.MinDepth;
xm = x(keep);
d = -z(keep);
if isempty(d)
    error('flpm:profileValleys:none', 'No valley deeper than ''MinDepth'' found.');
end

% shielding of every valley, in overlapping blocks of neighbours
n = o.Elements;
m = numel(d);
psi = zeros(m, 1);
blk = 30; pad = 8;
for s = 1:blk:m
    lo = max(1, s - pad); hi = min(m, s + blk - 1 + pad);
    p = flpm.internal.edgeCrackArray(xm(lo:hi), d(lo:hi), n);
    idx = s:min(m, s + blk - 1);
    psi(idx) = p(idx - lo + 1);
end
F = 1.1215 * psi;

% release of the shielding when one crack grows out of its valley
lam = NaN(m, 1); Fext = NaN(m, 1);
u = o.Threshold;
if isempty(u), u = prctile(d, 75); end
if o.Extension > 0
    for i = find(d >= u).'
        lo = max(1, i - pad); hi = min(m, i + pad);
        dd = d(lo:hi);
        dd(i - lo + 1) = dd(i - lo + 1) + o.Extension;
        p = flpm.internal.edgeCrackArray(xm(lo:hi), dd, n);
        Fext(i) = 1.1215 * p(i - lo + 1);
        % fraction of the shielding left; below 5 % it is taken as 5 %
        % (released within a third of the extension)
        if F(i) < 1.1215 - 1e-3
            q = min(max((1.1215 - Fext(i)) / (1.1215 - F(i)), 0.05), 0.999);
            lam(i) = -o.Extension / log(q);
        end
    end
end

V.position = xm;
V.depth = d;
V.F = F;
V.sqrtArea = (F / 0.65).^2 .* d;
V.release = lam;
V.Fext = Fext;
V.length = x(end) - x(1);
V.Rv = mean(d);
V.RSm = V.length / m;
V.Yperiodic = flpm.roughnessShielding(V.Rv, V.RSm);
V.threshold = u;
V.x = x;
V.z = z;
end

function [x, r] = gaussianFilter(x, z, lc)
% Roughness profile: the measured profile minus its Gaussian mean line
% (ISO 16610-21), with half a cutoff trimmed at each end.
dx = median(diff(x));
al = sqrt(log(2) / pi) * lc;
t = (-ceil(lc / dx):ceil(lc / dx))' * dx;
w = exp(-pi * (t / al).^2);
w = w / sum(w);
z = z - mean(z);
mean_line = conv(z, w, 'same') ./ conv(ones(size(z)), w, 'same');
r = z - mean_line;
in = x >= x(1) + lc / 2 & x <= x(end) - lc / 2;
x = x(in);
r = r(in);
r = r - mean(r);
end
