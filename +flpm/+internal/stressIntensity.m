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
%     internal          otherwise   A = S.a, Y = 0.5 phi
%   cls: 0 internal, 2 surface.
%
%   A pore close to the surface stays an internal defect while its
%   ligament is intact; the free surface then raises its K through
%   flpm.internal.interactionFactor (factor F of
%   flpm.internal.surfaceFactor). When a crack has grown through the
%   ligament it is a surface crack with Y = 0.72 (constants, Ybreak; FE
%   of the re-entrant front after break-through) and the threshold it has
%   built up on the way; a defect that breaks the surface from the start
%   keeps Y = 0.65. Murakami's rule (a defect with a ligament below
%   h/0.8 is a surface defect that includes the ligament) is the limit of
%   this for thin ligaments.
%
%   Linked cracks (S.env > 0, flpm.internal.coalesce) have
%   Y = 0.5 S.env as internal defects, without the aspect-ratio factor.
%
%   Aspect ratio. phi = (c/b)^(-1/4) (pi/2) / E(k), k^2 = 1 - (b/c)^2, is
%   the largest K of the embedded elliptical crack (Irwin, end of the
%   minor axis) relative to the disc of the same area: 1.09 at c/b = 2,
%   1.00 at 5, 0.87 at 10. For surface defects A is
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
%     surface                 Forman & Shivakumar (ASTM STP 905, 1986),
%         F = 0.92 (2/pi) sec(B) sqrt(tan(B)/B) [0.752 + 2.02 x + 0.37 (1 - sin B)^3],
%         x = depth of the deepest point / D, B = pi x / 2
%     internal                Benthem & Koiter, penny crack in a round bar,
%         fw = (1 + L/2 - 5 L^2/8 + 0.421 L^3) / ((1 + L) sqrt(1 - L)),
%         L = 2 r / D (exact for a central crack). Proximity of an
%         internal crack to the free surface is not part of this
%         correction; it is flpm.internal.surfaceFactor.
k = flpm.internal.constants();
[b, c, h, w] = flpm.internal.shape(S);
z = S.z;
surf = z <= h;

A = S.a;
ar = c ./ b;
[~, E] = ellipke(1 - 1 ./ ar.^2);
Y = k.Yinternal * ar.^(-0.25) .* (pi/2) ./ E;
if isfield(S, 'env')
    Y(S.env > 0) = k.Yinternal * S.env(S.env > 0);
end
if any(surf)
    t = max(z(surf) ./ h(surf), -1);
    inside = b(surf) .* c(surf) .* (acos(-t) + t .* sqrt(max(1 - t.^2, 0)));
    A(surf) = sqrt(inside);
    Y(surf) = k.Ysurface;
    if isfield(S, 'sub0'), Y(surf & S.sub0) = k.Ybreak; end
end
sn = surf;
A(sn) = min(A(sn), sqrt(10) * (z(sn) + h(sn)));
cls = zeros(size(A));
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

% Irregular voids: factor on K (S.kf at the void, 1 for regular defects),
% decaying linearly to 1 as the crack grows out of the void.
if isfield(S, 'kf')
    kf = S.kf;
    if isfield(S, 'a0')
        e = max(S.a ./ S.a0 - 1, 0);
        L = max(k.KirregularDecay, 2 * (S.kf - 1.05));
        kf = 1 + (S.kf - 1) .* max(1 - e ./ L, 0);
    end
    Y = Y .* kf;
end

% Smooth blunt voids: a short crack in the notch field of the void has a
% lower K than the sqrt(area) rule (flpm.internal.bluntFactor).
if isfield(S, 'kt') && any(isfinite(S.kt))
    e0 = 0; if isfield(S, 'e0'), e0 = S.e0; end
    Y = Y .* flpm.internal.bluntFactor(max(S.a ./ S.a0 - 1, 0) + e0, S.kt);
end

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
