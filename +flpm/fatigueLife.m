function out = fatigueLife(stressRange, defects, mat, opts)
%FLPM.FATIGUELIFE  Cycles to failure from a set of interacting defects.
%
%   out = flpm.fatigueLife(dSigma, defects, mat)
%   out = flpm.fatigueLife(dSigma, defects, mat, flpm.options(...))
%
%   dSigma   applied stress range (MPa) at the load ratio opts.LoadRatio
%   defects  defect set (flpm.defectSet / flpm.samplePopulation):
%            size (sqrt(area), mm), depth (centre below surface, mm),
%            position (along the surface, mm)
%   mat      flpm.material(...)
%
%   With opts.Body (flpm.body) the stress range at each defect is
%   dSigma * f(depth, position, axial), evaluated over the crack
%   (flpm.internal.localStress), and K carries the finite-section
%   correction of the bar (flpm.internal.stressIntensity). Defects may
%   have an aspect ratio and a tilt (flpm.defectSet).
%
%   Model (after Acta Mater. 237 (2022) 118189 and Mater. Des. 266 (2026)
%   116162; single form, see docs/MODEL.md):
%     da/dN = C1 F dK^(m-p) (dK - dKth)^p        a = sqrt(area)
%     F     = 1 - (1 - U^m)(1 - exp(-sqrt(Da/l)))
%     dKth  = dKth,eff + (dKth,lc - dKth,eff)(1 - exp(-sqrt(Da/l)))
%     dK    = Y dSigma sqrt(pi (A + rp)),  rp = (1/6pi)(Kmax/sigma0)^2
%   with Y and the effective sqrt(area) A from Murakami's half-space rules
%   (flpm.internal.stressIntensity), U from Newman's closure function and
%   l the build-up length mat.lRcurve (fitted to measured cyclic R-curves;
%   [] = the difference of the El Haddad lengths of dKth,lc and dKth,eff,
%   Y = 0.65). A crack grows once F2*dK >= dKth,eff with
%   F2 = 1 - (1 - U)(1 - exp(-sqrt(Da/l))); below dKth it is arrested.
%   The build-up in sqrt(Da/l) rises steeply at first, so a crack can
%   arrest from a defect of any size and the strength varies smoothly
%   with defect size (an exponential in Da/l cannot arrest cracks from
%   defects below a critical size and gives a kink there).
%   Da is the advance of the crack front (the uniform growth of the
%   semi-axes, flpm.internal.shape), not the increase of sqrt(area).
%   Neighbouring cracks and the free surface multiply K by a continuous
%   interaction factor (flpm.internal.interactionFactor: Kachanov's
%   two-crack solution with geometry functions fitted to FE). Cracks whose
%   projections touch link up into one defect, the convex hull of the two
%   (flpm.internal.coalesce). A pair or a sub-surface pore therefore
%   passes two checks before it fails: a crack must start (K with
%   interaction against the threshold of a short crack) and, once the
%   ligament is crossed, the merged defect must keep growing (its K
%   against the threshold built up over the ligament). The run ends with
%     failure   Kmax >= KIC, with K not amplified by neighbours; in a
%               finite body (opts.Body, flpm.body) also when the
%               net-section stress reaches sigma0
%     run-out   no crack can grow, or N > 1.02 * TargetLife
%
%   Output struct
%     N        cycles to failure (Inf for a run-out)
%     status   'Kc' | 'netSection' | 'runout' | 'arrest' | 'noGrowth'
%     killer   original index of the defect with the largest dK at the end
%     nSteps   number of increments
%     final    state at the end (mm)
%     history  (opts.RecordHistory) N, a_max (mm), number of defects
%     frames   (opts.RecordHistory) snapshots of every crack, struct array
%              with N, size, depth, position, axial (mm), id, dK and
%              gamma, taken at the start, at every link-up, whenever a
%              crack has grown by 2 % since the last frame, and at the end
%              (for flpm.extras.plotProgression)

if nargin < 4 || isempty(opts)
    opts = flpm.options();
end
if ~(isscalar(stressRange) && isfinite(stressRange) && stressRange > 0)
    error('flpm:fatigueLife:stress', 'Stress range must be a positive scalar.');
end

S = flpm.internal.prepareState(defects);
S = flpm.internal.bluntStart(S, mat);
c = constants(mat, opts);
s = stressRange;

% initial dK picks the representative of defects that touch from the start
[Y0, A0] = flpm.internal.stressIntensity(S, c.D);
S.dK = s * field(S, c) .* Y0 .* sqrt(pi * A0);

N = 0;
nSteps = 0;
gRef = struct('id', [], 'a', [], 'pairs', [], 'tol', []);
hist = zeros(opts.RecordHistory * 1024, 3);
frames = struct('N', {}, 'size', {}, 'depth', {}, 'position', {}, ...
    'axial', {}, 'id', {}, 'dK', {}, 'gamma', {}, 'aspect', {}, 'tilt', {});
lastA = [];
lastId = [];
Nc = 0;                            % cycles reached (finite even at arrest)
while true
    nSteps = nSteps + 1;
    S = flpm.internal.coalesce(S);
    [Y, A, cls] = flpm.internal.stressIntensity(S, c.D);
    % interaction factor: the pair terms are re-evaluated when a crack has
    % grown by more than 2 Eta (1 %) of its size since the last evaluation
    if ~isequal(gRef.id, S.id) || any(abs(S.a - gRef.a) > gRef.tol)
        [~, pairs] = flpm.internal.interactionFactor(S);
        gRef = struct('id', S.id, 'a', S.a, 'pairs', pairs, 'tol', 2 * opts.Eta * S.a);
    end
    % the pair terms are reused; the free-surface term follows the ligament
    gam = flpm.internal.interactionFactor(S, gRef.pairs);
    Y = Y .* gam;                      % interaction amplifies or shields K
    sv = s * field(S, c);              % local stress range of every defect
    S.dK = sv .* Y .* sqrt(pi * A);
    if opts.RecordHistory && (~isequal(lastId, S.id) || any(S.a > 1.02 * lastA))
        frames(end + 1) = frame(S, Nc, gam); %#ok<AGROW>
        lastA = S.a; lastId = S.id;
    end

    % fracture of the specimen: K of each crack without the amplification
    % by its neighbours (amplified K >= KIC on the side facing a neighbour
    % breaks the ligament, i.e. link-up, which growth then reaches)
    if max(S.dK ./ max(gam, 1) .* local(S, c, sv)) >= mat.KIC
        status = 'Kc';
        break
    end
    % finite body: net-section stress of the largest crack reaches sigma0
    if isfinite(c.sectionArea)
        lig = 1 - max(A.^2) / c.sectionArea;
        if lig <= 0 || s / (1 - c.R) / lig >= mat.sigma0
            status = 'netSection';
            break
        end
    end
    [rate, active] = growthRates(S, Y, A, sv, c, mat);
    if nSteps == 1 && ~any(active)
        status = 'noGrowth'; N = Inf;
        break
    end
    if ~any(rate > 0)
        status = 'arrest'; N = Inf;
        break
    end
    if N > opts.MaxLife
        status = 'runout'; N = Inf;
        break
    end

    dN = stepSize(S, rate, cls, c, opts);

    % Heun predictor-corrector
    T = S;
    T.a = S.a + rate * dN;
    T.ext = S.ext + frontAdvance(T) - frontAdvance(S);
    [YT, AT] = flpm.internal.stressIntensity(T, c.D);
    YT = YT .* flpm.internal.interactionFactor(T, gRef.pairs);
    rateT = growthRates(T, YT, AT, s * field(T, c), c, mat);
    rate = 0.5 * (rate + rateT .* (rate > 0));

    e0 = frontAdvance(S);
    S.a = S.a + rate * dN;
    S.ext = S.ext + frontAdvance(S) - e0;
    N = N + dN;
    Nc = N;
    if opts.RecordHistory
        if nSteps > size(hist, 1), hist = [hist; zeros(size(hist))]; end %#ok<AGROW>
        hist(nSteps, :) = [N, max(S.a) * 1e3, numel(S.a)];
    end
end

[~, k] = max(S.dK);
out.N = N;
out.status = status;
out.killer = S.id(k);
out.nSteps = nSteps;
out.final = struct('size', S.a * 1e3, 'depth', S.z * 1e3, ...
    'position', S.s * 1e3, 'axial', S.y * 1e3, 'extension', S.ext * 1e3, 'id', S.id);
[bEnd, cEnd] = flpm.internal.shape(S);
out.final.aspect = cEnd ./ bEnd;
out.final.tilt = S.tilt * 180 / pi;
if opts.RecordHistory
    h = hist(1:min(nSteps, size(hist, 1)), :);
    h = h(h(:,1) > 0, :);
    out.history = struct('N', h(:,1), 'aMax', h(:,2), 'nDefects', h(:,3));
    gEnd = flpm.internal.interactionFactor(S);
    fEnd = frame(S, N, gEnd);
    fEnd.N = Nc;
    frames(end + 1) = fEnd;
    out.frames = frames;
    out.stress = s;
end
end

function f = frame(S, N, gam)
[b, c] = flpm.internal.shape(S);
f = struct('N', N, 'size', S.a * 1e3, 'depth', S.z * 1e3, 'position', S.s * 1e3, ...
    'axial', S.y * 1e3, 'id', S.id, 'dK', S.dK, 'gamma', gam, ...
    'aspect', c ./ b, 'tilt', S.tilt * 180 / pi);
end

% -------------------------------------------------------------------------
function c = constants(mat, opts)
k = flpm.internal.constants();
c.R = opts.LoadRatio;
c.U = flpm.internal.newmanU(c.R, mat.alpha);
c.alpha = mat.alpha;
c.res = opts.ResidualStress;
c.field = [];
c.sectionArea = Inf;
c.D = Inf;                                             % bar diameter, m
if isfield(opts, 'Body') && ~isempty(opts.Body)
    c.field = opts.Body.stressField;
    c.sectionArea = opts.Body.sectionArea * 1e-6;      % m^2
    c.D = opts.Body.diameter * 1e-3;
end
c.l = rcurveLength(mat, k);
c.rpFactor = k.rpFactor;
c.proximity = k.proximity;
end

function l = rcurveLength(mat, k)
% Length of the threshold build-up (m): measured (mat.lRcurve, mm) or the
% difference of the El Haddad lengths of dKth,lc and dKth,eff.
if isfield(mat, 'lRcurve') && ~isempty(mat.lRcurve)
    l = mat.lRcurve * 1e-3;
    return
end
a0  = (1/pi) * (mat.dKth_lc  / (k.Ysurface * mat.dSigma_e))^2;   % El Haddad
a0e = (1/pi) * (mat.dKth_eff / (k.Ysurface * mat.dSigma_e))^2;
l = a0 - a0e;
end

function e = frontAdvance(S)
% Advance of the crack front since the defect had its initial shape (m):
% the uniform growth e of both semi-axes in flpm.internal.shape. The
% closure build-up (R-curve) follows this physical extension, not the
% increase of sqrt(area), which is sqrt(pi) times larger for a disc.
b = flpm.internal.shape(S);
e = b - S.a0 ./ sqrt(pi * S.ar0);
end

function f = field(S, c)
% Stress that drives every crack, relative to the nominal one.
f = flpm.internal.localStress(S, c.field);
end

function [rate, active] = growthRates(S, Y, A, s, c, mat)
% NASGRO / Maierhofer growth rate of every defect (m/cycle); s is the
% local stress range of every defect.
dK = s .* Y .* sqrt(pi * A);
[kmax, U, isOpen] = local(S, c, s);
rp = c.rpFactor * (dK .* kmax / mat.sigma0).^2;
dKg = s .* Y .* sqrt(pi * (A + rp));
decay = exp(-sqrt(max(S.ext, 0) / c.l));    % steep start of the build-up
[C1, dKe, dKl, noCl] = flpm.internal.growthParameters(S, mat);
U = U .* ones(size(S.a));
% Load ratio. A crack without a wake is open while the load is tensile:
% U0 = min(1, Kmax/dK), which is 1/(1 - R) for R < 0. Closure then builds
% up from U0 to Newman's U(R) along the R-curve. The long-crack threshold
% was measured at mat.Rref and scales with closure,
% dKth,lc(R) = dKth,lc U(Rref)/U(R), not below dKth,eff.
U0 = min(1, kmax) .* ones(size(S.a));
cl = ~noCl;
dKl(cl) = max(dKl(cl) .* flpm.internal.newmanU(mat.Rref, mat.alpha) ./ max(U(cl), eps), dKe(cl));
U(noCl) = U0(noCl);
dKth = dKe + (dKl - dKe) .* (1 - decay);
F1 = U0.^mat.m - (U0.^mat.m - U.^mat.m) .* (1 - decay);
F2 = U0 - (U0 - U) .* (1 - decay);
active = F2 .* dK >= dKe & isOpen;
rate = zeros(size(S.a));
g = active & dKg > dKth;
rate(g) = C1(g) .* F1(g) .* dKg(g).^(mat.m - mat.p) .* (dKg(g) - dKth(g)).^mat.p;
end

function [kmax, U, isOpen] = local(S, c, s)
% Kmax/dK, closure ratio and open flag of every defect. Without residual
% stress these are the nominal 1/(1-R) and U(R).
if isempty(c.res)
    kmax = ones(size(S.a)) / (1 - c.R); U = c.U; isOpen = true(size(S.a));
    return
end
s = max(s, 1e-9);
smax = s / (1 - c.R);
sr = c.res(S.z * 1e3);
sr = sr(:) .* ones(size(S.a));
isOpen = smax + sr > 0;
kmax = max(smax + sr, 0) ./ s;
Rl = (smax .* c.R + sr) ./ max(smax + sr, eps);
U = flpm.internal.newmanU(min(Rl, 0.99), c.alpha);
end

function dN = stepSize(S, rate, cls, c, opts)
% Largest increment such that no crack advances by more than Eta of its
% governing length (its size; the closure length while the R-curve builds
% up) and that contact between discs and the break-through to the
% surface are resolved.
eta = opts.Eta;
g = rate > 0;
adv = eta * S.a;
% while the R-curve builds up, q = sqrt(ext/l) advances by at most dq per
% increment, which resolves its steep start (front advance = da/sqrt(pi))
dq = 0.02;
q = sqrt(max(S.ext, 0) / c.l);
building = q < 5;
adv(building) = min(adv(building), sqrt(pi) * (2 * q(building) * dq + dq^2) * c.l);
dN = min(adv(g) ./ rate(g));

r = S.a / sqrt(pi);
vr = rate / sqrt(pi);              % upper bound of the front advance
small = 0.01 * eta * r;
n = numel(S.a);
[b, cc, h] = flpm.internal.shape(S);
if n > 1
    % distance to contact of the projections (link-up), which closes at
    % most at (dr1 + dr2)/dN; aligned planes only (flpm.internal.coalesce)
    rho = flpm.internal.polarRadius(b, cc, S.tilt, atan2(S.z - S.z.', S.s - S.s.'));
    gap = hypot(S.s - S.s.', S.z - S.z.') - rho - rho.';
    ra = flpm.internal.alignRadius(S);
    aligned = abs(S.y - S.y.') <= ra + ra.';
    v = vr + vr.';
    allow = 0.5 * gap + min(small, small.');
    mask = v > 0 & ~eye(n, 'logical') & gap > 0 & aligned;
    if any(mask(:))
        dN = min(dN, min(allow(mask) ./ v(mask)));
    end
end
% internal -> surface (h = z): the ligament is crossed in halving steps
for j = find(g & cls < 2).'
    dN = min(dN, (0.5 * max(S.z(j) - h(j), 0) + small(j)) / vr(j));
end
dN = min(max(dN, opts.MinStep), opts.MaxStep);
end
