"""Online Appendix S9 model checks at a given lease-repricing rate omega.

Python port of the checks in 04_model_matching.R (construction lag, stock decay),
04d_purchase_volumes.R (purchase-volume scenarios), 04b_identification.R
(profiles) and 05c_small_sample.R (recentred-bootstrap Monte Carlo), built on the
model and estimator of analysis/run_matched_validation.py.

Usage: OPENBLAS_NUM_THREADS=1 python s9_checks.py ARCHIVE OUTDIR --omega 0.14 [--workers 2]
ARCHIVE is the repository root after the R pipeline (clean/, output/ with
model_fit.csv, model_estimates.csv and boot_b8_*.rds); the bootstrap draws are
read with terminal_date_check.read_draws. Run from the repository root, e.g.
OPENBLAS_NUM_THREADS=1 python analysis/s9_checks.py . results/omega014 --omega 0.14
"""
import argparse, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
from scipy.signal import lfilter
from scipy.linalg import solve_toeplitz, toeplitz

SCALE5 = .1006
SC = dict(J=8, decay=.99, kind='baseline', share=0., rho=0.)
m = None


def model_s9(th, omega, scale, dense=False):
    """run_matched_validation.model with a variable construction lag, stock decay
    and purchase-volume path (scenario in SC)."""
    N, T, VARPI = m.N, m.T, m.VARPI
    J = SC['J']
    eps, rho_g, rho_d, theta, kappa, eta, chi = th
    phi = lfilter([1], [1, -rho_d], rho_g**T)
    tenure = np.r_[0, kappa*eta*(1-kappa)**T[:-1]]
    stock = np.r_[np.zeros(J), chi*SC['decay']**T[:N-J]]
    market_filter = tenure-stock
    rent_filter = omega*lfilter([1], [1, -(1-omega)], market_filter)
    price_filter = theta*(1-theta)**T
    feedback = (1-VARPI)*np.convolve(rent_filter, price_filter)[:N]
    rhs = eps*phi
    c = -feedback[1:].copy(); c[0] += 1
    r = np.r_[c[0], -(VARPI + feedback[0]), np.zeros(N-3)]
    adjusted = rhs[:-1].copy(); adjusted[-1] += (VARPI + feedback[0])*rhs[-1]
    sol = (np.linalg.solve(toeplitz(c, r), adjusted) if dense
           else solve_toeplitz((c, r), adjusted, check_finite=False))
    valuation = np.r_[sol, rhs[-1]]
    if not dense and (not np.isfinite(sol).all() or np.max(np.abs(
            valuation[:-1] - VARPI*valuation[1:]
            - np.convolve(valuation, feedback)[1:N] - rhs[:-1])) > 1e-8):
        return model_s9(th, omega, scale, dense=True)
    price = np.convolve(price_filter, valuation)[:13]
    market = np.convolve(market_filter[:13], price)[:13]
    rent = np.convolve(rent_filter[:13], price)[:13]
    amp = SC['share']/(1-SC['share'])
    if SC['kind'] == 'proportional':
        x = amp*phi[:13]
    elif SC['kind'] == 'dynamic':
        x = amp*SC['rho']**np.arange(13)
    else:
        x = np.zeros(13)
    values = np.stack([price, market, rent, phi[:13]+price+x], axis=1)
    return values * (scale/(1+price[0]+x[0]))


def setup(archive):
    global m
    sys.path.insert(0, str(Path(archive)/'analysis'))
    import run_matched_validation as mm
    m = mm
    m.model = model_s9
    m.LOW = np.array(m.LOW, float); m.HIGH = np.array(m.HIGH, float)


def fit(target, se, omega, initial, fixed=None, extra_starts=()):
    """Best fit over run_matched_validation.starts(initial) and extra starts;
    fixed = (index, value) holds one parameter at a value."""
    lo0, hi0 = m.LOW.copy(), m.HIGH.copy()
    best = None
    try:
        if fixed is not None:
            k, v = fixed
            m.LOW[k] = v*(1-1e-7) if v > 0 else 0.; m.HIGH[k] = max(v, 1e-12)
            if m.LOW[k] >= m.HIGH[k]: m.LOW[k] = m.HIGH[k]*(1-1e-7)
        for s in [initial, *extra_starts]:
            s = np.array(s, float)
            if fixed is not None: s[fixed[0]] = fixed[1]*(1-5e-8) if fixed[1] > 0 else 0.
            try:
                th, d = m.estimate(target, se, omega, SCALE5, s)
            except RuntimeError:
                continue
            if best is None or d < best[1]: best = (th, d)
    finally:
        m.LOW[:] = lo0; m.HIGH[:] = hi0
    return best


def targets(archive):
    f = pd.read_csv(Path(archive)/'output/model_fit.csv')
    y = f.data.to_numpy(); se = f.se.to_numpy()
    t = np.zeros((13, 4)); t[:, 0], t[:, 2], t[1:, 3] = y[:13], y[13:26], y[26:38]
    return t, se


def profile(t, se, omega, th0, k, grid):
    res = [fit(t, se, omega, th0, (k, v)) for v in grid]
    for _ in range(2):
        for i in range(1, len(grid)):
            b = fit(t, se, omega, res[i-1][0], (k, grid[i]))
            if b and b[1] < res[i][1]: res[i] = b
        for i in range(len(grid)-2, -1, -1):
            b = fit(t, se, omega, res[i+1][0], (k, grid[i]))
            if b and b[1] < res[i][1]: res[i] = b
    return res


def plot_profile(P, th0, path):
    """Figure S9.1: increase in distance when one parameter is held fixed."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    lab = {'theta': 'Speed of price adjustment, \u03b8', 'kappa': 'Speed of tenure switching, \u03ba',
           'eta': 'Tenure response to prices, \u03b7'}
    fig, axs = plt.subplots(1, 3, figsize=(9, 3.4), dpi=300, sharey=True)
    for ax, k in zip(axs, ['theta', 'kappa', 'eta']):
        d = P[P.param == k]
        ax.plot(d.value, d.excess.clip(lower=0), color='#1f4e79', lw=1)
        ax.scatter(d.value, d.excess.clip(lower=0), color='#1f4e79', s=8, zorder=3)
        ax.axvline(th0[m.PARAMETERS.index(k)], ls='--', color='grey', lw=.8)
        ax.set_title(lab[k], fontsize=10); ax.grid(color='#e6e6e6', lw=.6); ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(labelsize=8, length=0)
    axs[0].set_ylabel('Increase in distance over the minimum', fontsize=9)
    fig.supxlabel('Parameter value (held fixed; other six re-estimated)', fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=300)


_MC = None
def _mc_init(archive, omega, se, truth):
    global _MC
    setup(archive); _MC = (omega, se, truth)

def _mc_one(y):
    omega, se, truth = _MC
    t = np.zeros((13, 4)); t[:, 0], t[:, 2], t[1:, 3] = y[:13], y[13:26], y[26:38]
    b = fit(t, se, omega, truth)
    return [np.nan]*8 if b is None else [*b[0], b[1]]


def main(archive, out, omega, workers):
    setup(archive)
    out.mkdir(parents=True, exist_ok=True)
    t, se = targets(archive)
    official = pd.read_csv(Path(archive)/'output/model_estimates.csv').estimate.to_numpy()
    tag = f'{omega:g}'
    base = fit(t, se, omega, official)
    th0, d0 = base
    print('baseline', np.round(th0, 4), round(d0, 3), flush=True)

    # 1. construction lag and stock decay
    rows = []
    for J, dec in [(4, .99), (8, .99), (12, .99), (8, .998)]:
        SC.update(J=J, decay=dec)
        th, d = fit(t, se, omega, th0)
        rows.append(dict(J=J, decay=round(1-dec, 3), distance=d, **dict(zip(m.PARAMETERS, th))))
    SC.update(J=8, decay=.99)
    pd.DataFrame(rows).to_csv(out/f'construction_omega_{tag}.csv', index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False), flush=True)

    # 2. purchase-volume scenarios
    grid = [('baseline', 0., 0.)] + [('proportional', s, np.nan) for s in (.25, .5, .75)] + \
           [('dynamic', s, r) for r in (.25, .75, .95) for s in (.25, .5, .75)]
    rows, best = [], th0
    for kind, s, r in grid:
        SC.update(kind=kind, share=s, rho=0. if np.isnan(r) else r)
        f = fit(t, se, omega, th0, extra_starts=[best])
        g = fit(t, se, omega, f[0], fixed=(3, 1.), extra_starts=[th0])
        best = f[0]
        rows.append(dict(kind=kind, share=s, rho=r, distance=f[1], theta1_distance=g[1],
                         **dict(zip(m.PARAMETERS, f[0]))))
    SC.update(kind='baseline', share=0., rho=0.)
    P = pd.DataFrame(rows); P['increase_theta1'] = P.theta1_distance-P.distance
    P.to_csv(out/f'purchase_sensitivity_omega_{tag}.csv', index=False)
    print(P.round(4).to_string(index=False), flush=True)

    # 3. profiles and omega profile
    grids = {3: [.05, .1, .15, .2, .25, .3, .35, .4, .5, .6, .7, .8, 1],
             4: [.02, .05, .1, .15, .2, .3, .4, .5, .6, .8, 1],
             5: [.05, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1]}
    rows = []
    for k, g in grids.items():
        for v, (th, d) in zip(g, profile(t, se, omega, th0, k, g)):
            rows.append(dict(param=m.PARAMETERS[k], value=v, distance=d, excess=d-d0,
                             **dict(zip(m.PARAMETERS, th))))
    pd.DataFrame(rows).to_csv(out/f'model_profile_omega_{tag}.csv', index=False)
    plot_profile(pd.DataFrame(rows), th0, out/'fig_model_profile.png')
    print(pd.DataFrame(rows)[['param', 'value', 'excess', 'theta', 'kappa', 'eta']].round(3).to_string(index=False), flush=True)
    rows = []
    for w in [.05, .075, .1, .14, .15, .2, .25, .3, .35, .4, .5, .65, .8, 1]:
        th, d = fit(t, se, w, th0)
        rows.append(dict(omega=w, distance=d, **dict(zip(m.PARAMETERS, th))))
    pd.DataFrame(rows).to_csv(out/'model_profile_over_omega.csv', index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)

    # 4. recentred-bootstrap Monte Carlo, first 200 draws, omega fixed
    sys.path.insert(1, str(Path(__file__).resolve().parent))
    import terminal_date_check as tdc
    d = tdc.read_draws(Path(archive))
    y0 = np.r_[t[:, 0], t[:, 2], t[1:, 3]]
    truth = m.model(th0, omega, SCALE5)
    ytrue = np.r_[truth[:, 0], truth[:, 2], truth[1:, 3]]
    dev = d[[f'data{i}' for i in range(1, 39)]].to_numpy(float)[:200] - y0
    with ProcessPoolExecutor(workers, initializer=_mc_init, initargs=(archive, omega, se, th0)) as pool:
        res = list(pool.map(_mc_one, list(ytrue+dev), chunksize=4))
    MC = pd.DataFrame(res, columns=m.PARAMETERS+['distance'])
    MC.to_csv(out/f'small_sample_omega_{tag}.csv', index=False)
    print('MC n', MC.theta.notna().sum(), 'median theta', round(MC.theta.median(), 3), 'true', round(th0[3], 3),
          'kappa 5/95', MC.kappa.quantile([.05, .95]).round(3).tolist(), 'true', round(th0[4], 3), flush=True)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('archive', type=Path); a.add_argument('out', type=Path)
    a.add_argument('--omega', type=float, required=True); a.add_argument('--workers', type=int, default=2)
    x = a.parse_args()
    main(x.archive, x.out, x.omega, x.workers)
