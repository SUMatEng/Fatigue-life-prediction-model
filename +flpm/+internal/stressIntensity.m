function [Y, A, cls, fw] = stressIntensity(S, D)
%STRESSINTENSITY  Murakami sqrt(area) geometry of every defect.
%   [Y, A, cls, fw] = flpm.internal.stressIntensity(S)      half-space
%   [Y, A, cls, fw] = flpm.internal.stressIntensity(S, D)   round bar, diameter D (m)
%   K = Y * sigma * sqrt(pi * A) with A the effective sqrt(area) (m).
%
%   Each defect is an ellipse of area S.a^2 in the plane normal to the
%   load, centred at depth S.z below the free surface, with semi-axes
%   b <= c and half-extents h (normal to the surface) and w (along it)
%   from flpm.internal.shape; a disc has b = c = h = w = r.
%     surface-breaking  z <= h      A = sqrt(area of the ellipse below the
%                                       surface), Y = 0.65
%     near-surface      z - h <= h/0.8  A = sqrt(pi w (z + h)/2), the
%                                       half-ellipse enclosing the defect
%                                       and its ligament, Y = 0.65
%     internal          otherwise   A = S.a, Y = 0.5 phi
%   cls: 0 internal, 1 near, 2 surface.
%
%   Aspect ratio. phi = (c/b)^(-1/4) (pi/2) / E(k), k^2 = 1 - (b/c)^2, is
%   the largest K of the embedded elliptical crack (Irwin, end of the
%   minor axis) relative to the disc of the same area: 1.09 at c/b = 2,
%   1.00 at 5, 0.87 at 10. For surface and near-surface defects A is
%   limited to sqrt(10) times the depth of the deepest point (Murakami's
%   limit for shallow, wide cracks).
%
%   Roughness valleys (S.F0 not NaN) are surface cracks whose Y carries
%   the shielding factor of flpm.profileValleys or flpm.roughnessShielding,
%   Y = 0.65 F(h) / (0.65 10^(1/4)), so that K = F sigma sqrt(pi h) for a
%   long shallow crack of depth h.
%
%   Finite section (D given). Y is multiplied by fw, the ratio of a
%   round-bar solution to its small-crack limit, so that Murakami's
%   factors remain the limit of small defects:
%     surface, near-surface   Forman & Shivakumar (ASTM STP 905, 1986),
%         F = 0.92 (2/pi) sec(B) sqrt(tan(B)/B) [0.752 + 2.02 x + 0.37 (1 - sin B)^3],
%         x = depth of the deepest point / D, B = pi x / 2
%     internal                Benthem & Koiter, penny crack in a round bar,
%         fw = (1 + L/2 - 5 L^2/8 + 0.421 L^3) / ((1 + L) sqrt(1 - L)),
%         L = 2 r / D (exact for a central crack). Proximity of an
%         internal crack to the free surface is not part of this
%         correction; it is Murakami's near-surface rule above.
k = flpm.internal.constants();
[b, c, h, w] = flpm.internal.shape(S);
z = S.z;
surf = z <= h;
near = ~surf & (z - h) <= h / k.proximity;

A = S.a;
ar = c ./ b;
[~, E] = ellipke(1 - 1 ./ ar.^2);
Y = k.Yinternal * ar.^(-0.25) .* (pi/2) ./ E;
if any(surf)
    t = max(z(surf) ./ h(surf), -1);
    inside = b(surf) .* c(surf) .* (acos(-t) + t .* sqrt(max(1 - t.^2, 0)));
    A(surf) = sqrt(inside);
    Y(surf) = k.Ysurface;
end
if any(near)
    A(near) = sqrt(pi * w(near) .* (z(near) + h(near)) / 2);
    Y(near) = k.Ysurface;
end
sn = surf | near;
A(sn) = min(A(sn), sqrt(10) * (z(sn) + h(sn)));
cls = zeros(size(A));
cls(near) = 1;
cls(surf) = 2;

% Roughness valleys: K = F sigma sqrt(pi h) while the crack is a long
% shallow groove (A = sqrt(10) h), with the shielding by the neighbouring
% valleys released as the crack grows out of the valley.
if isfield(S, 'F0')
    rg = ~isnan(S.F0) & surf;
    if any(rg)
        ext = max(h(rg) - S.d0(rg), 0);
        F = 1.1215 - (1.1215 - S.F0(rg)) .* exp(-ext ./ max(S.lam(rg), realmin));
        Y(rg) = Y(rg) .* F / (k.Ysurface * 10^0.25);
    end
end

% Irregular voids: factor on K (S.kf, 1 for regular defects).
if isfield(S, 'kf'), Y = Y .* S.kf; end

fw = ones(size(A));
if nargin > 1 && isfinite(D)
    x = min(max((z(sn) + h(sn)) / D, 1e-9), 0.9);
    B = pi * x / 2;
    F = 0.92 * (2/pi) * sec(B) .* sqrt(tan(B) ./ B) .* (0.752 + 2.02 * x + 0.37 * (1 - sin(B)).^3);
    fw(sn) = F / (0.92 * (2/pi) * 1.122);
    in = ~sn;
    L = min(2 * S.a(in) / sqrt(pi) / D, 0.95);
    fw(in) = (1 + L/2 - 0.625 * L.^2 + 0.421 * L.^3) ./ ((1 + L) .* sqrt(1 - L));
    Y = Y .* fw;
end
end
