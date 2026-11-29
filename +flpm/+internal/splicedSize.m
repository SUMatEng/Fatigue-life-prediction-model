function f = splicedSize(a, u)
%SPLICEDSIZE  Size distribution from the threshold u up: lognormal body + exponential tail.
%
%   f = flpm.internal.splicedSize(a, u)
%
%   a   measured sizes (sqrt(area), mm); only a > u are used.
%   u   lower threshold (flpm.poresFromXCT: the median size).
%
%   The sizes above u are described by two parts joined at a threshold t
%   that the data choose (Behrens, Lopes & Gamerman, Stat. Model. 4 (2004)
%   227; Scarrott & MacDonald, REVSTAT 10 (2012) 33):
%     u < a <= t   lognormal, truncated to (u, t]          (the body)
%     a > t        t + exponential excess, mean s           (the tail)
%   with the fraction phi of the sizes above u that lie above t. Given t,
%   the two parts are fitted separately by maximum likelihood; t is the
%   value, among the 60th to 97th percentiles of the sizes above u, with
%   the largest total likelihood (at least 15 sizes in the tail and 30 in
%   the body). The body uses the mid-sized pores without letting them
%   steer the tail, which is what governs the fatigue limit.
%
%   Output struct
%     dist    makedist('PiecewiseLinear') of the size (mm) on [u, x_max],
%             exact at its nodes; x_max lies at a survival probability of
%             1e-12, far beyond any size a bar can contain
%     u, t, phi, s, mu, sigma   threshold, joint, tail fraction, tail mean
%             excess (mm), lognormal parameters of the body
%     n, nTail                  sizes above u and above t
%     tQuantile                 t as a quantile of all sizes a

a = a(:);
x = a(a > u);
n = numel(x);
if n < 45
    error('flpm:splicedSize:few', 'Only %d sizes exceed the threshold; the spliced fit needs 45.', n);
end
lx = log(x);
best = -Inf;
for q = 60:1:97
    t = prctile(x, q);
    b = x(x <= t); tl = x(x > t);
    if numel(tl) < 15 || numel(b) < 30, continue, end
    phi = numel(tl) / n;
    s = mean(tl - t);
    nll = @(p) -sum(logTruncLogn(b, p(1), exp(p(2)), u, t));
    p = fminsearch(nll, [mean(lx), log(max(std(lx), 1e-3))], ...
        optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-10, 'MaxFunEvals', 2000));
    ll = -nll(p) + numel(b) * log(1 - phi) + numel(tl) * (log(phi) - log(s)) - sum(tl - t) / s;
    if ll > best
        best = ll;
        f = struct('u', u, 't', t, 'phi', phi, 's', s, 'mu', p(1), 'sigma', exp(p(2)));
    end
end
if ~isfinite(best)
    error('flpm:splicedSize:fit', 'No admissible joint between body and tail was found.');
end
f.n = n;
f.nTail = round(f.phi * n);
f.tQuantile = mean(a <= f.t);
f.logLik = best;

% piecewise-linear CDF, dense in the body and logarithmic in the tail
Fb = @(z) logncdf(z, f.mu, f.sigma);
zb = linspace(u, f.t, 200)';
Cb = (1 - f.phi) * (Fb(zb) - Fb(u)) / (Fb(f.t) - Fb(u));
Sz = logspace(0, -12, 300)';                   % survival of the tail part
zt = f.t - f.s * log(Sz);
Ct = (1 - f.phi) + f.phi * (1 - Sz);
X = [zb; zt(2:end)];
C = [Cb; Ct(2:end)];
C(1) = 0; C(end) = 1;
[X, k] = unique(X);
C = cummax(C(k));
f.dist = makedist('PiecewiseLinear', 'x', X, 'Fx', C);
end

function v = logTruncLogn(b, mu, sg, u, t)
Z = logncdf(t, mu, sg) - logncdf(u, mu, sg);
v = log(max(lognpdf(b, mu, sg), realmin)) - log(max(Z, realmin));
end
