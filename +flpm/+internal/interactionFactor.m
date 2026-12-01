function [gam, info] = interactionFactor(S, info)
%INTERACTIONFACTOR  K amplification of every crack by its neighbours and the surface.
%   gam = interactionFactor(S) gives, for every defect of the solver state
%   S (sqrt(area) a, in-plane centre (s, z), axial position y, shape), the
%   ratio of its largest stress intensity along the front to that of the
%   same crack alone in an infinite body.
%   [gam, info] = interactionFactor(S) also returns the pair terms;
%   gam = interactionFactor(S, info) reuses them and only re-evaluates the
%   free-surface term (cheap; the ligament changes quickly as a crack
%   nears the surface).
%
%   Pairs. Each defect is the ellipse of its projection on the plane
%   normal to the load. Every pair closer than 4 (r_i + r_j) between edges
%   (r = radius of the equal-area disc; beyond that the amplification is
%   below about 1 %) gets the factor g_ij of flpm.internal.pairInteraction:
%   Kachanov's two-crack solution with an effective radius and the true
%   gap. Cracks in offset planes shield or amplify according to the sign
%   of the induced stress.
%
%   Several neighbours. Each neighbour raises K on the part of the front
%   that faces it, so pair effects are not summed as numbers but as
%   angular profiles round the front:
%       gam_i = 1 + max_theta sum_j (g_ij - 1) s(dtheta_j, x_j)
%       s = s_inf + (1 - s_inf) / (1 + (dtheta/d0)^2)
%   dtheta_j is the angle from the direction of neighbour j,
%   x_j = hypot(gap, H) / rho_i (not below 0.03), s_inf = 0.054 +
%   0.0106 ln x (between 0.02 and 0.6) and d0 = 57.3 deg x^0.353 (fitted to
%   the FE K profiles of coplanar discs). A shielding neighbour
%   (g_ij < 1) acts all round the front (s = 1). theta runs in steps of
%   5 deg and through the direction of every neighbour.
%
%   Free surface. A crack with an intact ligament t to the free surface
%   is amplified by F = flpm.internal.surfaceFactor; in the sum the
%   surface is one more neighbour of strength F - 1 in the direction of
%   the surface, with x = 2 t / w (w = half-extent along the surface).
%   Surface-breaking cracks have no such term: Murakami's surface factor
%   applies to them (flpm.internal.stressIntensity).
%
%   Roughness valleys act on pores as a disc of their depth. Valleys do
%   not interact with each other here, because their mutual shielding is
%   already in their geometry factor, and they carry no surface term.
%
%   Checks: equal coplanar discs, gap 0.1 r: 1.30 (FE 1.30, Kachanov &
%   Laures 1.296; the average-traction method alone gives 1.27); gap
%   0.5 r: 1.06; coaxial discs 0.5 r apart: 0.77 (FE 0.76); clusters of 3 to 5 discs, some below a surface: -2.4 to +0.3 %;
%   20 clusters of scanned pores: -2.2 to +1.5 %.
n = numel(S.a);
[b, c, h, w] = flpm.internal.shape(S);
rough = false(n, 1);
if isfield(S, 'F0'), rough = ~isnan(S.F0); end
if nargin < 2 || isempty(info)
    info = pairTerms(S, b, c, h, rough);
end

% free-surface term of every sub-surface crack
[F, xs] = flpm.internal.surfaceFactor(S.z - h, w, h);
F(rough) = 1;
gam = F;                                   % cracks without neighbours
if isempty(info.rows), return, end
k = info.rows;
tot = info.T + (F(k) - 1) .* profile(xs(k), info.dSurf);
gam(k) = max(1 + max(tot, [], 2), 0);      % NaN (padding) is skipped by max
end

function s = profile(x, dl)
% angular profile of the amplification by one neighbour; x relative
% distance (column), dl angle from its direction in degrees
p = [0.0535663, 0.0105820, 57.2640, 0.3529836];     % s_inf = p1 + p2 ln x, d0 = p3 x^p4
x = max(x, 0.03);
sInf = min(max(p(1) + p(2) * log(x), 0.02), 0.6);
s = sInf + (1 - sInf) ./ (1 + (dl ./ (p(3) * x.^p(4))).^2);
end

function info = pairTerms(S, b, c, h, rough)
% Sum of the pair profiles of every crack that has neighbours.
%   rows   indices of those cracks
%   T      sum_j (g_ij - 1) s(dtheta_j, x_j) at the angles th (one row per
%          crack; NaN where a row is padded)
%   dSurf  angle of th from the direction of the free surface, degrees
%   pairs  number of pairs
%   gap    smallest in-plane gap of every crack to a neighbour that it
%          can link with (Inf without one)
n = numel(S.a);
info = struct('pairs', 0, 'rows', zeros(0, 1), 'T', [], 'dSurf', [], 'gap', Inf(n, 1));
if n < 2, return, end
r = flpm.internal.alignRadius(S);
D = sqrt((S.s - S.s.').^2 + (S.z - S.z.').^2 + (S.y - S.y.').^2);
near = D - (r + r.') < 4 * (r + r.') & ~eye(n) & ~(rough & rough.');
[I, J] = find(triu(near));
m = numel(I);
info.pairs = m;
if m == 0, return, end
tilt = zeros(n, 1);
if isfield(S, 'tilt'), tilt = S.tilt; end
bb = b; cc = c;
bb(rough) = h(rough);  cc(rough) = h(rough);       % a valley: disc of its depth
ii = zeros(2 * m, 1); amp = ii; dirn = ii; x = ii;
for q = 1:m
    i = I(q); j = J(q);
    Ei = struct('s', S.s(i), 'z', S.z(i), 'b', bb(i), 'c', cc(i), 'tilt', tilt(i));
    Ej = struct('s', S.s(j), 'z', S.z(j), 'b', bb(j), 'c', cc(j), 'tilt', tilt(j));
    H = abs(S.y(i) - S.y(j));
    [gi, gj, gap, ri, rj] = flpm.internal.pairInteraction(Ei, Ej, H);
    e = hypot(max(gap, 0), H);
    if gap > 0 && H <= r(i) + r(j)
        info.gap([i j]) = min(info.gap([i j]), gap);
    end
    t0 = atan2(S.z(j) - S.z(i), S.s(j) - S.s(i));
    ii(2*q - 1) = i;  amp(2*q - 1) = gi - 1;  dirn(2*q - 1) = t0;       x(2*q - 1) = e / ri;
    ii(2*q)     = j;  amp(2*q)     = gj - 1;  dirn(2*q)     = t0 + pi;  x(2*q)     = e / rj;
end
rows = unique(ii);
grid = (0:5:355) * (pi / 180);
nMax = max(accumarray(ii, 1));
th = NaN(numel(rows), numel(grid) + nMax);
T = th;
for a = 1:numel(rows)
    k = ii == rows(a);
    uni = amp(k) <= 0;                     % shielding acts all round the front
    ak = amp(k);  dk = dirn(k);  xk = x(k);
    t = [grid, dk(~uni).'];
    dl = abs(mod(t - dk + pi, 2 * pi) - pi) * (180 / pi);     % terms x angles
    s = profile(xk, dl);
    s(uni, :) = 1;
    th(a, 1:numel(t)) = t;
    T(a, 1:numel(t)) = ak.' * s;
end
info.rows = rows;
info.T = T;
info.dSurf = abs(mod(th + pi / 2 + pi, 2 * pi) - pi) * (180 / pi);
end
