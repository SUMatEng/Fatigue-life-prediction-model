function [b, c, h, w, S] = shape(S)
%SHAPE  Semi-axes and extents of every defect (ellipse of area S.a^2).
%   [b, c, h, w, S] = flpm.internal.shape(S)
%   b <= c  semi-axes (m); c/b is the current aspect ratio
%   h, w    half-extent normal to and along the free surface (m)
%   S       the state with the shape fields added if they were missing
%
%   A defect starts as an ellipse of area a0^2 and aspect ratio ar0 whose
%   long axis makes the angle S.tilt with the free surface (0 = parallel).
%   The front advances uniformly, so both semi-axes grow by the same e,
%   pi (b0 + e)(c0 + e) = a^2, and the crack rounds as it grows (the
%   aspect-ratio update of the published model). Without shape fields the
%   defect is a disc.
if ~isfield(S, 'ar0')
    S.ar0 = ones(size(S.a));
    S.a0 = S.a;
    S.tilt = zeros(size(S.a));
end
b0 = S.a0 ./ sqrt(pi * S.ar0);
c0 = S.ar0 .* b0;
e = (-(b0 + c0) + sqrt((b0 + c0).^2 + 4 * max(S.a.^2 / pi - b0 .* c0, 0))) / 2;
b = b0 + e;
c = c0 + e;
ct = cos(S.tilt); st = sin(S.tilt);
h = sqrt((c .* st).^2 + (b .* ct).^2);
w = sqrt((c .* ct).^2 + (b .* st).^2);
end
