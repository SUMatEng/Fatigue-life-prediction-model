"""S-N validation helpers: fitSN.m and compareSN.m (random fatigue-limit model,
Pascual & Meeker, Technometrics 41 (1999) 277-289)."""
import numpy as np
from scipy import optimize, stats
from scipy.special import erfinv, erfc


def _model_quantiles(W, u, gMatrix):
    if hasattr(W, 'quantile'):
        g = np.array([W.quantile(x) for x in u], float)
    else:
        x = np.sort(np.asarray(W, float).ravel())
        g = x[np.minimum(x.size, np.maximum(1, np.ceil(u * x.size).astype(int))) - 1]
    g = g.astype(float)
    g[np.isnan(g)] = gMatrix
    return g


def _loglik(S, n, ro, b0, b1, s, g):
    if b1 >= 0 or s <= 0:
        return -1e10
    g = g[None, :]
    live = S[:, None] > g
    d = np.maximum(S[:, None] - g, np.finfo(float).tiny)
    z = (np.log(n)[:, None] - b0 - b1 * np.log(d)) / s
    Lf = np.mean(live * np.exp(-0.5 * z ** 2) / (np.sqrt(2 * np.pi) * s), axis=1)
    Lr = np.mean(~live + live * 0.5 * erfc(z / np.sqrt(2)), axis=1)
    Li = np.where(ro, Lr, Lf)
    return np.sum(np.log(np.maximum(Li, 1e-300)))


def _num_hessian(f, x):
    k = x.size; H = np.zeros((k, k))
    h = 1e-4 * np.maximum(1, np.abs(x))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k); ej = np.zeros(k); ei[i] = h[i]; ej[j] = h[j]
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h[i] * h[j])
            H[j, i] = H[i, j]
    return H


def _life_cdf(S, nn, b0, b1, s, g):
    S = np.atleast_1d(np.asarray(S, float)); nn = np.atleast_1d(np.asarray(nn, float))
    P = np.zeros(S.size)
    for k in range(S.size):
        live = S[k] > g
        z = (np.log(nn[min(k, nn.size - 1)]) - b0 - b1 * np.log(np.maximum(S[k] - g, np.finfo(float).tiny))) / s
        P[k] = np.mean(live * 0.5 * erfc(-z / np.sqrt(2)))
    return P if P.size > 1 else float(P[0])


def _life_quantile(S, p, b0, b1, s, g):
    S = np.atleast_1d(np.asarray(S, float)); out = np.zeros(S.size)
    for k in range(S.size):
        if _life_cdf(S[k], 1e30, b0, b1, s, g) < p:
            out[k] = np.inf
        else:
            out[k] = np.exp(optimize.brentq(lambda ln: _life_cdf(S[k], np.exp(ln), b0, b1, s, g) - p, 0,
                                            np.log(1e30), xtol=1e-12))
    return out if out.size > 1 else float(out[0])


def fit_sn(stress, N, runout, FatigueLimit=None, MatrixLimit=np.inf, NumNodes=400):
    """flpm.fitSN: maximum-likelihood S-N fit with a random fatigue limit.
    FatigueLimit: weakest_link result or a vector of simulated strengths (then only b0, b1, s are fitted)."""
    S = np.asarray(stress, float).ravel(); n = np.asarray(N, float).ravel(); ro = np.asarray(runout, bool).ravel()
    if not (S.size == n.size == ro.size) or np.any(S <= 0) or np.any(n <= 0):
        raise ValueError('flpm:fitSN:input: stress, N and runout must be equal-length, positive.')
    u = (np.arange(1, NumNodes + 1) - 0.5) / NumNodes
    fixed = FatigueLimit is not None
    if fixed:
        g = _model_quantiles(FatigueLimit, u, MatrixLimit)
        nll = lambda q: -_loglik(S, n, ro, q[0], q[1], np.exp(q[2]), g)  # noqa: E731
    else:
        nll = lambda q: -_loglik(S, n, ro, q[0], q[1], np.exp(q[2]),  # noqa: E731
                                 np.exp(q[3] + np.exp(q[4]) * np.sqrt(2) * erfinv(2 * u - 1)))
    fl = ~ro
    g0 = 0.6 * S.min()
    if fixed:
        gf = g[np.isfinite(g)]
        g0 = min(0.9 * S.min(), np.median(gf)) if gf.size else 0.9 * S.min()
    X = np.c_[np.ones(fl.sum()), np.log(np.maximum(S[fl] - g0, 1))]
    b = np.linalg.lstsq(X, np.log(n[fl]), rcond=None)[0]
    s0 = max(np.std(np.log(n[fl]) - X @ b, ddof=1), 0.2)
    starts = [np.array([b[0], b[1], np.log(s0)])]
    if not fixed:
        st = np.array([b[0], b[1], np.log(s0), np.log(g0), np.log(0.1)])
        starts = [st, st + [0, 0, 0, np.log(1.3), 0], st + [0, 0, 0, np.log(0.75), np.log(2)]]
    best = np.inf
    for q0 in starts:
        r = optimize.minimize(nll, q0, method='Nelder-Mead',
                              options=dict(maxfev=20000, maxiter=20000, xatol=1e-9, fatol=1e-10))
        if r.fun < best:
            best = r.fun; qb = r.x
    F = dict(params=dict(b0=qb[0], b1=qb[1], s=np.exp(qb[2])))
    if fixed:
        gam = g
    else:
        F['params'].update(mu_g=qb[3], s_g=np.exp(qb[4]))
        gam = np.exp(qb[3] + np.exp(qb[4]) * np.sqrt(2) * erfinv(2 * u - 1))
    F['logL'] = -best; F['k'] = qb.size; F['aic'] = 2 * qb.size + 2 * best
    F['se'] = np.sqrt(np.abs(np.diag(np.linalg.pinv(_num_hessian(nll, qb)))))
    F['gammaMedian'] = np.median(gam); F['gamma'] = gam
    b0, b1, s = qb[0], qb[1], np.exp(qb[2])
    F['cdf'] = lambda sv, nn: _life_cdf(sv, nn, b0, b1, s, gam)
    F['quantile'] = lambda sv, p: _life_quantile(sv, p, b0, b1, s, gam)
    F['fixedLimit'] = fixed
    F['data'] = dict(stress=S, N=n, runout=ro)
    return F


def compare_sn(Ffree, Fmodel):
    """flpm.compareSN: likelihood-ratio and AIC comparison of a free and a model-fixed fit."""
    LR = 2 * (Ffree['logL'] - Fmodel['logL'])
    df = Ffree['k'] - Fmodel['k']
    return dict(logLfree=Ffree['logL'], logLmodel=Fmodel['logL'], aicFree=Ffree['aic'], aicModel=Fmodel['aic'],
                deltaAIC=Ffree['aic'] - Fmodel['aic'], LR=LR, df=df, p=1 - stats.chi2.cdf(max(LR, 0), df),
                gammaMedianFree=Ffree['gammaMedian'], gammaMedianModel=Fmodel['gammaMedian'])
