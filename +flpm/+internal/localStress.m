function f = localStress(S, field)
%LOCALSTRESS  Relative stress that drives every crack in a stress field.
%   f = flpm.internal.localStress(S, field)
%   field  @(depth, position, axial) relative stress, mm in; [] = uniform
%
%   For a penny crack of radius r in a linearly varying stress, the stress
%   intensity at a front point equals that of a uniform stress taken at
%   2/3 of the way from the centre to that point (Tada, Paris & Irwin:
%   K = (2/pi) sqrt(pi r) [s_c + (2/3) g r cos(theta)]). The driving stress
%   is therefore the largest of the field at the centre and at the four
%   points 2/3 of the half-extent towards the surface, away from it and
%   to either side, so it follows the crack as it grows. Exact for a
%   linear gradient over an internal disc; an approximation otherwise.
%   Compression (f <= 0) gives no stress range.
if isempty(field)
    f = ones(size(S.a));
    return
end
[~, ~, h, w] = flpm.internal.shape(S);
z = S.z * 1e3; s = S.s * 1e3; y = S.y * 1e3;
dz = (2/3) * h * 1e3; ds = (2/3) * w * 1e3;
o = ones(size(S.a));
f = field(z, s, y) .* o;
f = max(f, field(max(z - dz, 0), s, y) .* o);
f = max(f, field(z + dz, s, y) .* o);
f = max(f, field(z, s - ds, y) .* o);
f = max(f, field(z, s + ds, y) .* o);
f = max(f, 0);
end
