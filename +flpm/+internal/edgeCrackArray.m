function psi = edgeCrackArray(xm, d, n)
%EDGECRACKARRAY  Shielding of parallel edge cracks of unequal depth (2D).
%   psi = flpm.internal.edgeCrackArray(xm, d)
%   psi = flpm.internal.edgeCrackArray(xm, d, n)        n elements per crack [10]
%
%   Edge cracks normal to the free surface of a half-plane, at positions
%   xm (increasing) with depths d, under remote tension parallel to the
%   surface. psi(i) is K of crack i divided by K of the same crack alone,
%   so K_i = 1.1215 psi_i sigma sqrt(pi d_i).
%
%   Method: displacement discontinuity method with constant elements
%   (Crouch & Starfield, Boundary element methods in solid mechanics,
%   1983). The free surface is a row of traction-free elements in the full
%   plane, graded away from the crack mouths and extended 30 depths beyond
%   the outer cracks. K follows from the opening of the tip element and is
%   normalised by the single crack on the same discretisation, which
%   removes the tip-element bias; the remaining error is about 3 %, and
%   values above 1 are set to 1. Checks (tests): equal periodic cracks
%   reproduce Murakami's equivalent size of periodic surface notches
%   within about 2 %.
if nargin < 3, n = 10; end
persistent ref nref
if isempty(ref) || nref ~= n
    nref = n;
    ref = tipOpening(0, 1, n);
end
xm = xm(:); d = d(:);
psi = min(tipOpening(xm, d, n) ./ d / ref, 1);      % parallel cracks only shield
end

function Dt = tipOpening(xm, d, n)
% opening of the tip element of every crack under unit remote tension
m = numel(xm);
xs = surfaceNodes(xm, d / n, 30 * max(d));
[X, Y, B, A] = deal(cell(m + 1, 1));
X{1} = (xs(1:end-1) + xs(2:end)) / 2;
Y{1} = zeros(size(X{1}));
B{1} = zeros(size(X{1}));
A{1} = diff(xs) / 2;
t = ((1:n)' - 0.5) / n;                    % tip element first
for i = 1:m
    X{i+1} = xm(i) * ones(n, 1);
    Y{i+1} = -d(i) * (1 - t);
    B{i+1} = (pi/2) * ones(n, 1);
    A{i+1} = d(i) / (2 * n) * ones(n, 1);
end
ns = numel(X{1});
x = vertcat(X{:}); y = vertcat(Y{:}); b = vertcat(B{:}); a = vertcat(A{:});
N = numel(x);
bn = zeros(N, 1);
bn(ns+1:end) = -1;                         % cracks: cancel the remote tension
M = influence(x, y, b, a);
D = M \ [zeros(N, 1); bn];
Dn = D(N+1:end);
Dt = abs(Dn(ns + (0:m-1)' * n + 1));
end

function M = influence(x, y, b, a)
% Tractions (shear; normal) at the element midpoints from unit shear and
% normal displacement discontinuities, 2G = 1, plane strain.
nu = 0.3;                                  % cancels in the ratio psi
con = 1 / (4 * pi * (1 - nu));
cb = cos(b); sb = sin(b);
dx = x - x.'; dy = y - y.';
cj = cb.'; sj = sb.'; aj = a.';
Xl = dx .* cj + dy .* sj;
Yl = -dx .* sj + dy .* cj;
r1 = (Xl - aj).^2 + Yl.^2;
r2 = (Xl + aj).^2 + Yl.^2;
Fxy = con * (Yl ./ r1 - Yl ./ r2);
Fyy = -con * ((Xl - aj) ./ r1 - (Xl + aj) ./ r2);
Fxyy = con * (((Xl - aj).^2 - Yl.^2) ./ r1.^2 - ((Xl + aj).^2 - Yl.^2) ./ r2.^2);
Fyyy = 2 * con * Yl .* ((Xl - aj) ./ r1.^2 - (Xl + aj) ./ r2.^2);
sxxS = 2 * Fxy + Yl .* Fxyy;  sxxN = Fyy + Yl .* Fyyy;
syyS = -Yl .* Fxyy;           syyN = Fyy - Yl .* Fyyy;
sxyS = Fyy + Yl .* Fyyy;      sxyN = -Yl .* Fxyy;
cg = cb .* cj + sb .* sj;
sg = sb .* cj - cb .* sj;
nrm = @(sxx, syy, sxy) sxx .* sg.^2 - 2 * sxy .* sg .* cg + syy .* cg.^2;
shr = @(sxx, syy, sxy) -(sxx - syy) .* sg .* cg + sxy .* (cg.^2 - sg.^2);
M = [shr(sxxS, syyS, sxyS), shr(sxxN, syyN, sxyN); ...
     nrm(sxxS, syyS, sxyS), nrm(sxxN, syyN, sxyN)];
end

function xs = surfaceNodes(xm, h0, L)
% Nodes of the surface: every crack mouth is a node; element size h0 at a
% mouth, growing by 1.3 per element away from it.
grow = 1.3;
pts = [xm(1) - L; xm; xm(end) + L];
hh = [NaN; h0; NaN];
C = cell(numel(pts) - 1, 1);
for k = 1:numel(pts) - 1
    pa = pts(k); pb = pts(k + 1);
    sa = hh(k); sb = hh(k + 1);
    left = zeros(0, 1); right = zeros(0, 1);
    while pb - pa > 1e-12 * L
        if ~isnan(sa) && (isnan(sb) || sa <= sb)
            s = min(sa, pb - pa);
            if pb - pa - s < 0.5 * s, s = pb - pa; end
            pa = pa + s; left(end + 1, 1) = pa; sa = sa * grow; %#ok<AGROW>
        else
            s = min(sb, pb - pa);
            if pb - pa - s < 0.5 * s, s = pb - pa; end
            pb = pb - s; right(end + 1, 1) = pb; sb = sb * grow; %#ok<AGROW>
        end
    end
    C{k} = [pts(k); left; flipud(right)];
end
xs = unique([vertcat(C{:}); pts(end)]);
xs = xs([true; diff(xs) > 1e-12 * L]);
end
