function [g1, g2, gap, rho1, rho2] = pairInteraction(E1, E2, H)
%PAIRINTERACTION  K amplification of two parallel elliptical cracks.
%   [g1, g2, gap, rho1, rho2] = flpm.internal.pairInteraction(E1, E2, H)
%
%   E1, E2  the projections of the two defects on the plane normal to the
%           load: structs with centre (s, z), semi-axes b <= c and the
%           angle tilt of the long axis to the s axis (rad)
%   H       distance between the two planes along the load
%   g1, g2  largest K along the front of each crack, relative to the same
%           crack alone (above 1: amplified, below 1: shielded)
%   gap     shortest in-plane distance between the two projections;
%           negative when they overlap
%   rho1, rho2  effective radii used for the interaction
%
%   The two-crack solution is Kachanov's (average tractions, with the
%   exact weight function of the penny crack; Int. J. Solids Struct. 23
%   (1987) 23; Kachanov & Laures, Int. J. Fract. 41 (1989) 289). It is
%   exact enough for circular cracks. For elongated cracks it is fed an
%   effective radius and the true gap, fitted to 3D finite-element
%   solutions (docs/MODEL.md, "Flaw interaction"):
%     1. u is the unit vector between the centres. Each ellipse has the
%        half-extent hpar along u and hperp across u.
%     2. Effective radius  rho = hperp (b/c)^0.27.
%     3. gap = shortest distance between the ellipses; if they overlap,
%        gap = d - hpar1 - hpar2 < 0 (d = centre distance).
%     4. Two circular cracks of radii rho1, rho2 are placed at the centre
%        distance rho1 + rho2 + gap; for overlapping projections at
%        max(0, rho1 + rho2 + gap rho_k/hpar_k), k the crack with the
%        smaller hpar. Their planes are H apart.
%     5. Kachanov's method underestimates K at small gaps; (g - 1) is
%        multiplied by 1 + 0.66 exp(-(e/min(rho))/0.06), e = hypot(gap, H),
%        for gap > 0.
%     6. Shielding (g < 1) is credited only when the long axes are
%        parallel (within 20 deg, or either outline within 1.1:1 of a
%        circle) and the smaller projection lies wholly inside the larger.
%        Otherwise g is floored at 1. FE of crossed 2:1 pairs (2 Dec 2026)
%        showed no shielding (0.86 to 1.14) where step 4 gave 0.75 to 0.81,
%        and 0.007 to 0.32 for a laterally offset crossed pair.
%   Against FE (445 cracks in pairs, aspect ratio up to 4, size ratio down
%   to 0.25, gap from 0.05 rho, offsets to 2.5 rho): median error -0.3 %,
%   90 % of cases within -4.5 to +2.1 % (pairs used for the fit) and
%   -11 to +4.5 % (random pairs not used for the fit), before step 6.
mAsp = 0.27;  cGap = [0.66 0.06];
dv = [E2.s - E1.s, E2.z - E1.z];
d = hypot(dv(1), dv(2));
[hp1, rho1] = extents(E1, dv, d, mAsp);
[hp2, rho2] = extents(E2, dv, d, mAsp);
circles = E1.c - E1.b <= 1e-12 * E1.c && E2.c - E2.b <= 1e-12 * E2.c;
if circles
    gap = d - E1.c - E2.c;
    overlap = gap <= 0;
else
    P1 = outline(E1);  P2 = outline(E2);
    overlap = any(inside(P1, E2)) || any(inside(P2, E1));
    if ~overlap
        dx = P1(:, 1) - P2(:, 1).';  dy = P1(:, 2) - P2(:, 2).';
        gap = sqrt(min(dx(:).^2 + dy(:).^2));
    end
end
if overlap
    gap = min(d - hp1 - hp2, -1e-9 * (rho1 + rho2));
    if hp1 <= hp2, f = rho1 / hp1; else, f = rho2 / hp2; end
    dd = max(0, rho1 + rho2 + gap * f);
else
    dd = rho1 + rho2 + gap;
end
[g1, g2] = twoPenny(rho1, rho2, dd, abs(H));
if gap > 0
    k = 1 + cGap(1) * exp(-(hypot(gap, H) / min(rho1, rho2)) / cGap(2));
    g1 = 1 + (g1 - 1) * k;
    g2 = 1 + (g2 - 1) * k;
end
if (g1 < 1 || g2 < 1) && ~canShield(E1, E2)
    g1 = max(g1, 1);
    g2 = max(g2, 1);
end
end

function ok = canShield(E1, E2)
% shielding needs parallel long axes and one projection inside the other
round1 = E1.c <= 1.1 * E1.b;  round2 = E2.c <= 1.1 * E2.b;
dt = abs(mod(E1.tilt - E2.tilt + pi / 2, pi) - pi / 2);
parallel = round1 || round2 || dt <= 20 * pi / 180 + 1e-12;
if ~parallel, ok = false; return, end
if E1.b * E1.c <= E2.b * E2.c, Es = E1; El = E2; else, Es = E2; El = E1; end
ok = all(inside(outline(Es), El, 1 + 1e-9));
end

function [hpar, rho] = extents(E, dv, d, m)
% half-extent along the line of centres and effective radius
if d < 1e-12 * E.c
    hpar = sqrt(E.b * E.c);  hper = hpar;
else
    phi = atan2(dv(2), dv(1)) - E.tilt;
    hpar = hypot(E.c * cos(phi), E.b * sin(phi));
    hper = hypot(E.c * sin(phi), E.b * cos(phi));
end
rho = hper * (E.b / E.c)^m;
end

function P = outline(E)
t = (0:359)' * (pi / 180);
x = E.c * cos(t);  y = E.b * sin(t);
P = [E.s + x * cos(E.tilt) - y * sin(E.tilt), E.z + x * sin(E.tilt) + y * cos(E.tilt)];
end

function in = inside(P, E, lim)
if nargin < 3, lim = 1; end
x = P(:, 1) - E.s;  y = P(:, 2) - E.z;
u = x * cos(E.tilt) + y * sin(E.tilt);
v = -x * sin(E.tilt) + y * cos(E.tilt);
in = (u / E.c).^2 + (v / E.b).^2 < lim;
end

function [g1, g2] = twoPenny(r1, r2, dd, H)
% Kachanov's method for two penny cracks: radii r1, r2, in-plane centre
% distance dd, planes H apart. Each crack carries the remote stress plus
% the stress of the other, loaded by its average traction; K along the
% front follows from the weight function of the penny crack with the
% singularity subtracted (the kernel integrates to 2 pi on the unit disc):
%   K(Q)/K_uniform = t(Q) + (1/2) sum (t - t(Q)) W.
[xq, wq, xf, Wt] = quadrature();
P1 = r1 * xq;                    P2 = [dd + r2 * xq(:, 1), r2 * xq(:, 2)];
Q1 = r1 * xf;                    Q2 = [dd + r2 * xf(:, 1), r2 * xf(:, 2)];
s12 = induced(P1, dd, r2, H);    s21 = induced(P2, 0, r1, H);
p = [1, -(wq.' * s12); -(wq.' * s21), 1] \ [1; 1];
g1 = front(1 + p(2) * s12, 1 + p(2) * induced(Q1, dd, r2, H), Wt);
g2 = front(1 + p(1) * s21, 1 + p(1) * induced(Q2, 0, r1, H), Wt);
end

function g = front(t, tQ, Wt)
g = max(tQ.' + 0.5 * sum((t - tQ.') .* Wt, 1));
end

function s = induced(Pts, cx, r, H)
% normal stress at Pts of a penny crack (centre (cx, 0), radius r, plane
% H away) under unit pressure
rho = hypot(Pts(:, 1) - cx, Pts(:, 2)) / r;
s = flpm.internal.pennyStress(rho, (H / r) * ones(size(rho)));
s(~isfinite(s)) = 0;
end

function [xq, wq, xf, Wt] = quadrature()
% mid-point rule in r^2 and theta (area-uniform), weights = dA/pi; 24
% front points; within about 2 % of a converged quadrature at a gap of
% 0.1 r
persistent X W F WT
if isempty(X)
    nr = 32; nt = 64;
    rr = sqrt(((1:nr)' - 0.5) / nr);
    th = (0:nt-1) / nt * 2 * pi;
    [R, T] = ndgrid(rr, th);
    X = [R(:) .* cos(T(:)), R(:) .* sin(T(:))];
    W = ones(numel(R), 1) / numel(R);
    tf = (0:23)' / 24 * 2 * pi;
    F = [cos(tf), sin(tf)];
    dx = X(:, 1) - F(:, 1).';  dy = X(:, 2) - F(:, 2).';
    WT = sqrt(max(1 - sum(X.^2, 2), 0)) .* W ./ (dx.^2 + dy.^2);
end
xq = X; wq = W; xf = F; Wt = WT;
end
