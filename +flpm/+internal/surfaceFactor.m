function [F, x] = surfaceFactor(t, w, h)
%SURFACEFACTOR  K amplification of a sub-surface crack by the free surface.
%   [F, x] = flpm.internal.surfaceFactor(t, w, h)
%   t   ligament between the crack and the free surface
%   w   half-extent of the crack along the surface
%   h   half-extent normal to the surface
%   F   largest K along the front (at the point nearest the surface)
%       relative to the same crack in an infinite body, with the ligament
%       intact
%   x   relative ligament used in the angular profile, 2 t / w
%
%   F = 1 + 0.0552 / (X^0.743 (1 + 0.467 X)^2.257),  X = t / rho_s,
%   rho_s = w (min(w, h)/max(w, h))^0.407, fitted to 3D finite-element
%   solutions of circular and elongated cracks (aspect ratio to 4, both
%   orientations) below a flat free surface, ligament 0.05 to 2 radii;
%   error -3.7 to +6.3 %. F is 1.28 at a ligament of 0.1 r, 1.06 at 0.5 r
%   and 1.02 at 1 r for a disc. Below X = 0.05, the thinnest ligament
%   modelled, F is held at its value there (1.49 for a disc). F is 1 for
%   t <= 0 (the crack breaks the surface; its K is then that of a surface
%   crack).
p = [0.4066287, 0.0552301, 0.7432199, 0.4665852];
F = ones(size(t));
x = Inf(size(t));
k = t > 0;
if ~any(k(:)), return, end
rho = w(k) .* (min(w(k), h(k)) ./ max(w(k), h(k))).^p(1);
X = max(t(k) ./ rho, 0.05);
F(k) = 1 + p(2) ./ (X.^p(3) .* (1 + p(4) * X).^(3 - p(3)));
x(k) = 2 * t(k) ./ w(k);
end
