function [S, merged] = coalesce(S)
%COALESCE  Link-up of cracks that touch, and re-characterisation.
%   [S, merged] = flpm.internal.coalesce(S)
%
%   Every defect is idealised as an elliptical planar crack
%   (flpm.internal.shape; a disc of radius r = sqrt(area)/sqrt(pi) without
%   an aspect ratio) in the plane normal to the load through its
%   centre (axial coordinate S.y), centred at (position S.s, depth S.z).
%   Interaction short of contact is not a merge: it raises K continuously
%   (flpm.internal.interactionFactor). Two cracks link up when
%
%   1. their projections on the plane normal to the load touch or overlap
%      (in-plane gap <= 0),
%   2. their planes are close enough to be treated as one, by the BS 7910
%      alignment rule: H = |y1 - y2| <= 0.5 (l1 + l2), l = 2r, and
%   3. they lie in the same plane, or one of them has started to grow.
%
%   Condition 3 is the start check of the merge rule: two pores whose
%   projections overlap on different planes are still two defects, which
%   shield or amplify each other (interaction factor), until a crack
%   grows from one of them. Two cracks in one plane reach contact only by
%   growing, so they have passed the start check when they touch.
%
%   Linked cracks (grouped transitively) become one defect: the convex
%   hull of their projections. It is carried as an ellipse of the area of
%   the hull, with the aspect ratio, orientation and centre of the
%   rectangle that contains the members, at the area-weighted axial
%   position, and with the envelope factor 1.07 on Murakami's internal
%   geometry factor (S.env; FE of merged pairs gives 1.04 to 1.08 times
%   0.5 sigma sqrt(pi sqrt(area of the hull)) for aspect ratios to 3).
%   The merged crack keeps the largest member extension, so that its
%   threshold is the one built up while the ligament was crossed (the
%   continuation check), and the id of the member with the largest dK.
merged = false;
[~, ~, ~, ~, S] = flpm.internal.shape(S);
if ~isfield(S, 'env'), S.env = zeros(size(S.a)); end
while numel(S.a) > 1
    A = interacting(S);
    if ~any(A(:))
        return
    end
    merged = true;
    comp = components(A);
    [bb, cc, hh, ww] = flpm.internal.shape(S);
    keep = true(numel(S.a), 1);
    for g = unique(comp(:)).'
        m = find(comp == g);
        if numel(m) < 2, continue, end
        [~, k] = max(S.dK(m));
        rep = m(k);
        s0 = min(S.s(m) - ww(m)); s1 = max(S.s(m) + ww(m));
        z0 = min(S.z(m) - hh(m)); z1 = max(S.z(m) + hh(m));
        c = (s1 - s0) / 2;  h = (z1 - z0) / 2;
        w = S.a(m).^2;
        aHull = sqrt(hullArea(S.s(m), S.z(m), bb(m), cc(m), S.tilt(m)));
        S.s(rep) = (s0 + s1) / 2;
        S.z(rep) = max((z0 + z1) / 2, 0);
        S.y(rep) = sum(w .* S.y(m)) / sum(w);
        S.a(rep) = aHull;
        S.a0(rep) = S.a(rep);                      % ellipse of the hull area
        S.env(rep) = 1.07;
        S.ar0(rep) = max(c, h) / min(c, h);
        S.tilt(rep) = (h > c) * pi / 2;
        if isfield(S, 'F0'), S.F0(rep) = NaN; end  % a linked crack is no longer a shielded valley
        S.ext(rep) = max(S.ext(m));
        if isfield(S, 'kf'), S.kf(rep) = max(S.kf(m)); end
        if isfield(S, 'sub0'), S.sub0(rep) = any(S.sub0(m)); end
        if isfield(S, 'kt'), S.kt(rep) = Inf; end   % a linked crack is crack-like
        S.dK(rep) = max(S.dK(m));
        keep(m(m ~= rep)) = false;
    end
    f = fieldnames(S);
    for q = 1:numel(f)
        S.(f{q}) = S.(f{q})(keep);
    end
end
end

function A = interacting(S)
% Contact of the projections, for cracks in aligned planes.
% In-plane contact along the line of centres, with the radius of each
% ellipse in that direction (exact for discs).
r = flpm.internal.alignRadius(S);
[b, c] = flpm.internal.shape(S);
phi = atan2(S.z - S.z.', S.s - S.s.');
rho = flpm.internal.polarRadius(b, c, S.tilt, phi);
H = abs(S.y - S.y.');
dIn = hypot(S.s - S.s.', S.z - S.z.');
grown = S.ext > 0;
A = dIn <= rho + rho.' & H <= r + r.' & (H <= 1e-9 * (r + r.') | grown | grown.');
A(1:size(A,1)+1:end) = false;
end

function A = hullArea(s, z, b, c, tilt)
% Area of the convex hull of ellipses (centres (s, z), semi-axes b <= c,
% long axis at the angle tilt to the s axis).
t = (0:2:358) * (pi / 180);
x = c .* cos(t);  y = b .* sin(t);
X = s + x .* cos(tilt) - y .* sin(tilt);
Z = z + x .* sin(tilt) + y .* cos(tilt);
k = convhull(X(:), Z(:));
A = polyarea(X(k), Z(k));
end

function comp = components(A)
n = size(A, 1);
comp = zeros(n, 1);
c = 0;
for s = 1:n
    if comp(s), continue, end
    c = c + 1;
    stack = s;
    comp(s) = c;
    while ~isempty(stack)
        v = stack(end); stack(end) = [];
        nb = find(A(:, v) & comp == 0);
        comp(nb) = c;
        stack = [stack; nb]; %#ok<AGROW>
    end
end
end
