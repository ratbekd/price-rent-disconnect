"""Replicate the matched projections and fit the original housing benchmark.
Usage: OPENBLAS_NUM_THREADS=1 python run_matched_validation.py REPO OUTPUT
REPO is the repository root after the R stages 01, 02c, 02f and 04 have run;
see analysis/README.md.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import solve_toeplitz, toeplitz
from scipy.optimize import least_squares
from scipy.signal import lfilter

CITIES = ['Sydney', 'Melbourne', 'Brisbane', 'Adelaide']
HORIZONS = range(13)
PARAMETERS = ['eps', 'rho_g', 'rho_d', 'theta', 'kappa', 'eta', 'chi']
LOW = np.array([1e-5, 0, .5, .02, .02, 0, 0])
HIGH = np.array([1, .95, .995, 1, 1, 1, .05])
LOG = [0, 3, 4]
TYPICAL = [1, .4, .2, 1, 1, .7, .01]
N = 200
VARPI = .99
J = 8
T = np.arange(N)


def read_panel(root, lease_file='new_lease_rents.csv'):
    p = pd.read_csv(root / 'clean/panel_combined.csv')
    p['quarter'] = pd.PeriodIndex(p.quarter.str.replace(' ', ''), freq='Q')
    p = p.sort_values(['city', 'quarter'])
    grouped = p.groupby('city')
    p['migration'] = grouped.net_migration.transform(lambda x: x.rolling(4).sum())
    four_completions = grouped.dwell_total.transform(lambda x: x.rolling(4).sum())
    p['migration'] /= four_completions.groupby(p.city).transform('mean')
    growth = p.assign(di=np.log(p.inv_commit_sa)).groupby('city').di.diff()
    shock = growth.std()
    new = pd.read_csv(root / 'clean_rev' / lease_file)
    new['quarter'] = pd.PeriodIndex(new.quarter, freq='Q')
    p = p[p.city.isin(CITIES)].merge(new[['city', 'quarter', 'index_sa']],
                                    on=['city', 'quarter'], validate='one_to_one')
    dates = pd.period_range(p.quarter.min(), '2025Q4', freq='Q')
    frames = []
    for city in CITIES:
        data = p[p.city == city].set_index('quarter').reindex(dates)
        z = np.log(data[['prop_price', 'index_sa', 'rents', 'inv_commit_sa']])
        z.columns = ['price', 'new', 'cpi', 'credit']
        diff = z.diff()
        rows = pd.DataFrame({'city': city, 'q': dates, 'di': diff.credit,
                             'tight': data.tightness.shift(), 'cash': data.cash_rate.diff().shift(),
                             'rent': diff.cpi, 'gap': np.log(data.price_rent).shift(),
                             'wage': np.log(data.wpi).diff(),
                             'jobs': np.log(data.employment).diff()}, index=dates)
        for k in range(1, 5):
            rows = rows.join(diff.shift(k).add_suffix(str(k)))
        for h in HORIZONS:
            rows = rows.join((z.shift(-h) - z.shift()).add_suffix(f'_h{h}'))
            if h:
                for name, source in [('w_tight', 'tightness'), ('w_mig', 'migration')]:
                    rows[f'{name}{h}'] = sum(data[source].shift(-k) for k in range(h))
                rows[f'w_cash{h}'] = data.cash_rate.shift(1-h)-data.cash_rate.shift(1)
        frames.append(rows.reset_index(drop=True))
    return pd.concat(frames, ignore_index=True), shock


def design(data, cols, outcomes, qmap):
    d = data.dropna(subset=cols + outcomes)
    return (np.column_stack([d[cols], pd.get_dummies(d.city).reindex(
        columns=CITIES, fill_value=False).to_numpy()]).astype(float),
        d[outcomes].to_numpy(float), qmap.get_indexer(d.q))


def regress(des, counts, shock, errors=False):
    x, y, t = des
    w = np.sqrt(counts[t]).reshape(-1, 1)
    coef, _, rank, _ = np.linalg.lstsq(x*w, y*w, rcond=None)
    if rank != x.shape[1]:
        raise ValueError('Rank-deficient regression')
    estimate = coef[0] * shock
    if not errors:
        return estimate
    # Bartlett Driscoll–Kraay variance for the first coefficient, as in the R archive.
    leverage = x @ np.linalg.inv(x.T @ x)[:, 0]
    scores = leverage[:, None] * (y - x @ coef)
    times = np.unique(t)
    totals = np.array([scores[t == q].sum(axis=0) for q in times])
    variance = (totals**2).sum(axis=0)
    for lag in range(1, 5):
        variance += 2 * (1-lag/5) * (totals[lag:] * totals[:-lag]).sum(axis=0)
    return estimate, shock*np.sqrt(variance)


def lp_design(panel, end):
    base = ['di', *[f'credit{k}' for k in range(1, 5)], 'tight', 'cash']
    lags = [[f'{name}{k}' for k in range(1, 5)] for name in ['price', 'new', 'cpi']]
    common = base + sum(lags, [])
    frames = []
    for h in HORIZONS:
        outcomes = [f'{name}_h{h}' for name in ['price', 'new', 'cpi', 'credit']]
        rows = panel[panel.q + h <= end].dropna(subset=common + outcomes)
        frames.append((rows, outcomes))
    qmap = pd.PeriodIndex(sorted(frames[0][0].q.unique()), freq='Q')
    own = [[design(rows, base + lags[j], [outcomes[j]], qmap)
            for j in range(3)] for rows, outcomes in frames]
    designs = [design(rows, common, outcomes, qmap) for rows, outcomes in frames]
    dynamic = design(frames[0][0], ['cpi1', 'gap', 'tight', 'wage', 'jobs'], ['rent'], qmap)
    return designs, dynamic, own, qmap


def boot_counts(n, block, draws, rng):
    starts = rng.integers(0, n-block+1, (draws, int(np.ceil(n/block))))
    origins = (starts[:, :, None] + np.arange(block)).reshape(draws, -1)[:, :n]
    return [np.bincount(q, minlength=n) for q in origins]


def model(th, omega, scale, dense=False):
    eps, rho_g, rho_d, theta, kappa, eta, chi = th
    phi = lfilter([1], [1, -rho_d], rho_g**T)
    tenure = np.r_[0, kappa*eta*(1-kappa)**T[:-1]]
    stock = np.r_[np.zeros(J), chi*.99**T[:N-J]]
    market_filter = tenure-stock
    rent_filter = omega*lfilter([1], [1, -(1-omega)], market_filter)
    price_filter = theta*(1-theta)**T
    feedback = (1-VARPI)*np.convolve(rent_filter, price_filter)[:N]
    rhs = eps*phi
    # First N-1 rows are lower Hessenberg Toeplitz. Last row fixes v_N.
    c = -feedback[1:].copy()
    c[0] += 1
    r = np.r_[c[0], -(VARPI + feedback[0]), np.zeros(N-3)]
    adjusted = rhs[:-1].copy()
    adjusted[-1] += (VARPI + feedback[0])*rhs[-1]
    sol = (np.linalg.solve(toeplitz(c, r), adjusted) if dense
           else solve_toeplitz((c, r), adjusted, check_finite=False))
    valuation = np.r_[sol, rhs[-1]]
    # A direct residual check prevents silent loss of accuracy in the fast solver.
    if not dense and (not np.isfinite(sol).all() or np.max(np.abs(
            valuation[:-1] - VARPI*valuation[1:]
            - np.convolve(valuation, feedback)[1:N] - rhs[:-1])) > 1e-8):
        return model(th, omega, scale, dense=True)
    price = np.convolve(price_filter, valuation)[:13]
    market = np.convolve(market_filter[:13], price)[:13]
    rent = np.convolve(rent_filter[:13], price)[:13]
    values = np.stack([price, market, rent, phi[:13]+price], axis=1)
    return values * (scale/(1+price[0]))


def moment(path):
    return np.r_[path[:, 0], path[:, 2], path[1:, 3]]


def transform(x):
    x = np.array(x, dtype=float)
    x[LOG] = np.log(x[LOG])
    return x


def untransform(x):
    x = x.copy()
    x[LOG] = np.exp(x[LOG])
    return x


def starts(th):
    last = th.copy()
    last[6] = .02
    slow = th.copy()
    slow[4:6] = [.1, 1]
    fast = th.copy()
    fast[4:6] = [.8, .35]
    return [th, last, slow, fast,
            [.036,.37,.966,.15,.2,.7,0], [.07,.37,.964,.10,.2,.7,0],
            [.166,.38,.96,.05,.2,.7,0], [.005,.38,.96,.50,.2,.7,0],
            [.02,.38,.96,.40,1,.1,0], [.02,.38,.96,.16,1,.13,0]]


def estimate(target, se, omega, scale, initial):
    y = moment(target)
    def resid(u):
        return (moment(model(untransform(u), omega, scale))-y)/se
    best = None
    for start in starts(initial):
        fit = least_squares(resid, transform(np.clip(start, LOW, HIGH)),
                            bounds=(transform(LOW), transform(HIGH)),
                            x_scale=TYPICAL, max_nfev=220, ftol=1e-9,
                            xtol=1e-8, gtol=1e-8)
        if fit.success and (best is None or fit.cost < best.cost):
            best = fit
    if best is None:
        for start in starts(initial):
            fit = least_squares(resid, transform(np.clip(start, LOW, HIGH)),
                                bounds=(transform(LOW), transform(HIGH)),
                                x_scale=TYPICAL, max_nfev=1100, ftol=3e-8,
                                xtol=3e-8, gtol=3e-8)
            if fit.success and (best is None or fit.cost < best.cost):
                best = fit
    if best is None:
        raise RuntimeError('All benchmark optimisation starts failed')
    return untransform(best.x), 2*best.cost


def bootstrap_fit(item):
    target, se, omega, scale, initial = item
    try:
        th, distance = estimate(target, se, omega, scale, initial)
    except RuntimeError:
        return None
    prediction = model(th, omega, scale)[:, 1]
    return th, distance, prediction


def bands(point, draws):
    se = draws.std(axis=0, ddof=1)
    z = np.divide(draws-point, se, out=np.zeros_like(draws), where=se>1e-12)
    critical = np.quantile(np.abs(z).reshape(len(draws), -1).max(axis=1), .90)
    return point-critical*se, point+critical*se


def archive_check(root, panel, shock, official):
    des, _, own, qmap = lp_design(panel, pd.Period('2025Q4'))
    counts = np.ones(len(qmap))
    p = np.array([[regress(e, counts, shock, True) for e in h] for h in own]).squeeze(-1)
    archive = pd.read_csv(root/'output/new_lease_lp.csv')
    expected = archive[['price','nl','cpi']].to_numpy()
    expected_se = archive[['price_se','nl_se','cpi_se']].to_numpy()
    np.testing.assert_allclose(p[:, :, 0], expected, atol=2e-9, rtol=0)
    np.testing.assert_allclose(p[:, :, 1], expected_se, atol=2e-9, rtol=0)
    omega = pd.read_csv(root/'output/sa_B_omega.csv').omega.iloc[0]
    expected = pd.read_csv(root/'output/model_fit.csv').model.to_numpy()
    calculated = moment(model(official, omega, .1006))
    np.testing.assert_allclose(calculated, expected, atol=2e-9, rtol=0)
    np.testing.assert_allclose(calculated, moment(model(official, omega, .1006, dense=True)),
                               atol=2e-10, rtol=0)
    lp = pd.read_csv(root/'output/sa_C_lp.csv')
    rows = [lp[lp.spec == f'{label}, baseline'].sort_values('h')
            for label in ('Price','Rent','Credit')]
    target = np.column_stack([rows[0].beta, np.zeros(13), rows[1].beta,
                              rows[2].beta.to_numpy()
                              if len(rows[2]) == 13 else np.r_[.1006, rows[2].beta]])
    se = np.r_[rows[0].se, rows[1].se, rows[2].loc[rows[2].h >= 1,'se']]
    benchmark, distance = estimate(target, se, omega, .1006, official)
    np.testing.assert_allclose(benchmark, official, atol=1e-4, rtol=0)
    np.testing.assert_allclose(distance, 11.3946980374, atol=1e-6, rtol=0)
    print(f'Archive verified: all 39 response estimates and DK errors, fitted paths, and distance {distance:.8f}. Shock {shock:.9f}.', flush=True)


def run(root, output, workers, draws):
    panel, shock = read_panel(root)
    official = pd.read_csv(root/'output/model_estimates.csv').estimate.to_numpy()
    archive_check(root, panel, shock, official)
    rng = np.random.default_rng(20261209)
    output.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, end in [('full','2025Q4'), ('pre2020','2019Q4')]:
        des, dynamic, _, qmap = lp_design(panel, pd.Period(end))
        counts = np.ones(len(qmap))
        fit = [regress(d, counts, shock, True) for d in des]
        point, dpse = (np.stack(part) for part in zip(*fit))
        omega = 1-regress(dynamic, counts, 1)[0]
        print(name, 'price, new, CPI paths h=4,8,12:', point[[4,8,12],:3],
              'omega=', omega, flush=True)
        for block in [8,12] if name=='full' else [8]:
            boot_paths = []
            boot_omega = []
            rejected = 0
            for weight in boot_counts(len(qmap), block, draws, rng):
                try:
                    path = np.stack([regress(d, weight, shock) for d in des])
                    om = 1-regress(dynamic, weight, 1)[0]
                except ValueError:
                    rejected += 1
                    continue
                boot_paths.append(path)
                boot_omega.append(om)
            b = np.stack(boot_paths)
            gap = point[:, :2] - point[:, 1:3]
            gap_draws = b[:, :, :2] - b[:, :, 1:3]
            lo, hi = bands(gap, gap_draws)
            out = pd.DataFrame(point, columns=['price','new','cpi','credit'])
            for j,label in enumerate(['price_new','new_cpi']):
                out[label] = gap[:,j]
                out[label+'_lo'] = lo[:,j]
                out[label+'_hi'] = hi[:,j]
            out['n'] = [len(d[2]) for d in des]
            out['successful_draws'] = len(b)
            out.to_csv(output/f'{name}_block{block}.csv', index_label='h')
            print(f'{name} block {block}: rejected regressions {rejected}, omega outside support '
                  f'{sum(not 0 < om <= 1 for om in boot_omega)}', flush=True)
            if name=='full' and block==8:
                results = dict(point=point, se=moment(dpse), omega=omega,
                               paths=b, omegas=np.array(boot_omega))
    point, se, omega = (results[k] for k in ('point','se','omega'))
    th, distance = estimate(point, se, omega, shock, official)
    predicted = model(th, omega, shock)
    print('Matched benchmark', dict(zip(PARAMETERS, th)), 'distance', distance,
          'new estimate and prediction', np.c_[point[:,1], predicted[:,1]][[4,8,12]], flush=True)
    paths = results['paths']
    # Constrained least-squares estimate for the scalar persistence coefficient.
    # This preserves every resample, including those whose unrestricted omega exceeds 1.
    omegas = np.clip(results['omegas'], 1e-8, 1)
    fitted = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [(path, se, om, shock, th) for path, om in zip(paths, omegas)]
        for i, estimate_draw in enumerate(pool.map(bootstrap_fit, jobs, chunksize=2), 1):
            fitted.append(estimate_draw)
            if i % 50 == 0:
                print(f'Completed {i} bootstrap fits.', flush=True)
    valid = np.array([fit is not None for fit in fitted])
    if sum(valid) < .95*len(paths):
        raise RuntimeError('Too many benchmark fits failed optimisation')
    paths, omegas = paths[valid], omegas[valid]
    fitted = [fit for fit in fitted if fit is not None]
    pars, losses, forecasts = zip(*fitted)
    prediction_draws = np.stack(forecasts)
    gap_draws = paths[:, :, 1]-prediction_draws
    error = point[:,1]-predicted[:,1]
    lo, hi = bands(error, gap_draws)
    pl, ph = np.quantile(gap_draws, [.05,.95], axis=0)
    predl, predh = np.quantile(prediction_draws, [.05,.95], axis=0)
    pd.DataFrame(dict(new_observed=point[:,1], new_predicted=predicted[:,1], prediction_lo=predl,
                      prediction_hi=predh, error=error, error_lo=pl, error_hi=ph,
                      simultaneous_lo=lo, simultaneous_hi=hi)).to_csv(
                          output/'matched_prediction.csv', index_label='h')
    draws_out = pd.DataFrame(pars, columns=PARAMETERS)
    draws_out['omega'] = omegas
    draws_out['objective'] = losses
    draws_out.to_csv(output/'benchmark_bootstrap.csv', index=False)
    out = pd.DataFrame({'param': PARAMETERS + ['omega','objective'],
                        'estimate': [*th, omega, distance],
                        'p05': draws_out.quantile(.05).to_numpy(),
                        'p95': draws_out.quantile(.95).to_numpy()})
    out.to_csv(output/'matched_estimates.csv', index=False)
    print('Completed', len(fitted), 'paired benchmark fits.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--draws', type=int, default=399)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    run(args.repo, args.output, args.workers, args.draws)
