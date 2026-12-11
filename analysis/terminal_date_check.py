"""Terminal-date check for the model solution (Sections 6.2 and 6.4).

The model is solved with the terminal condition v_200 = eps * phi_200. This
script moves the terminal date to quarter 400 and reports:

  1. point estimates: the largest change in the price, CPI-rent and lending
     responses (and, for the four-city fits, the market rent) over horizons
     0-12, as a share of each response's peak. Five-city estimates from
     output/model_estimates.csv; four-city held-out fits with omega estimated
     and fixed at 0.35 and 0.16 (Section 6.4, Table S2.1), and the held-out
     prediction at eight quarters under both terminal dates;
  2. the 399 five-city bootstrap draws: the share in which that change
     exceeds 1 and 5 percent, and the share of those with rho_d >= 0.98;
  3. re-estimation of all 399 draws with each terminal date: the 5th and 95th
     percentiles of each parameter (the intervals of Table 4), and the largest
     shift in any bound.

Usage, from the repository root, after the R pipeline (stages 01, 02c, 04 and
the bootstrap, so that output/ holds model_estimates.csv, model_fit.csv,
sa_B_omega.csv and boot_b8_1_30.rds ... boot_b8_391_399.rds):

    OPENBLAS_NUM_THREADS=1 python analysis/terminal_date_check.py . results --workers 4

Add --skip-refit to run checks 1 and 2 only (seconds instead of minutes).
Writes OUTPUT/terminal_date_check.csv (one row per statistic) and
OUTPUT/terminal_date_intervals.csv (the bounds of check 3). Reads the bootstrap
chunks with pyreadr. Uses the model, solver and design of
run_matched_validation.py.
"""
import argparse
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

import run_matched_validation as m

SCALE5 = .1006          # five-city shock scale used by 04_model_matching.R and 05_bootstrap.R
HORIZONS = (200, 400)   # the paper's terminal date and the check


def set_horizon(n):
    m.N = n
    m.T = np.arange(n)


def responses(th, omega, scale, n, cols):
    set_horizon(n)
    out = m.model(np.asarray(th, float), omega, scale)[:, cols]
    set_horizon(200)
    return out


def rel_change(th, omega, scale, cols, credit_col=None):
    """Largest change from quarter 200 to 400 over h = 0..12, as a share of each response's peak."""
    a = responses(th, omega, scale, 200, cols)
    b = responses(th, omega, scale, 400, cols)
    if credit_col is not None:          # the lending moment starts at h = 1
        a[0, credit_col] = b[0, credit_col]
    with np.errstate(all='ignore'):
        r = np.max(np.abs(a - b), axis=0) / np.max(np.abs(b), axis=0)
    return float(np.nanmax(r))


def read_draws(root):
    files = list((root / 'output').glob('boot_b8_*_*.rds'))
    rng = [tuple(map(int, re.findall(r'_(\d+)_(\d+)\.rds$', f.name)[0])) for f in files]
    order = sorted(range(len(files)), key=lambda i: rng[i])
    rng = [rng[i] for i in order]
    files = [files[i] for i in order]
    if not files or rng[0][0] != 1 or any(b[0] != a[1] + 1 for a, b in zip(rng, rng[1:])):
        raise SystemExit(f'output/boot_b8_*.rds must cover draws 1 to N once each; found {[f.name for f in files]}')
    d = pd.concat([list(pyreadr.read_r(str(f)).values())[0] for f in files], ignore_index=True)
    if len(d) != rng[-1][1]:
        raise SystemExit(f'expected {rng[-1][1]} draws, found {len(d)}')
    return d


# ---- check 3: re-estimate one draw (module level, so the worker processes can pickle it)
_SE = _OFFICIAL = None


def _init(se, official):
    global _SE, _OFFICIAL
    _SE, _OFFICIAL = se, official


def refit(args):
    y, omega, n = args
    t = np.zeros((13, 4))
    t[:, 0], t[:, 2], t[1:, 3] = y[:13], y[13:26], y[26:38]
    set_horizon(n)
    try:
        th, dist = m.estimate(t, _SE, omega, SCALE5, _OFFICIAL)
    except Exception:
        return [np.nan] * 8
    return [*th, dist]


def main(root, out, workers, skip_refit):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    add = lambda check, stat, value: rows.append(dict(check=check, statistic=stat, value=value))

    # 1. point estimates
    official = pd.read_csv(root / 'output/model_estimates.csv').estimate.to_numpy()
    omega5 = pd.read_csv(root / 'output/sa_B_omega.csv').omega.iloc[0]
    add('point', 'five-city: max relative change (price, CPI rent, lending)',
        rel_change(official, omega5, SCALE5, [0, 2, 3], credit_col=2))

    panel, shock = m.read_panel(root)
    des, dynamic, _, qmap = m.lp_design(panel, pd.Period('2025Q4'))
    counts = np.ones(len(qmap))
    fit = [m.regress(d, counts, shock, True) for d in des]
    point, dpse = (np.stack(p) for p in zip(*fit))
    se4 = m.moment(dpse)
    omega_hat = 1 - m.regress(dynamic, counts, 1)[0]
    for label, omega in [('estimated', omega_hat), ('0.35', .35), ('0.16', .16)]:
        set_horizon(200)
        th, _ = m.estimate(point, se4, omega, shock, official)
        add('point', f'four-city, omega {label}: max relative change (price, market rent, CPI rent, lending)',
            rel_change(th, omega, shock, [0, 1, 2, 3], credit_col=3))
        for n in HORIZONS:
            add('point', f'four-city, omega {label}: predicted market rent at h = 8, terminal date {n}',
                responses(th, omega, shock, n, [1])[8, 0])

    # 2. bootstrap draws at their own estimates
    d = read_draws(root)
    par = d[m.PARAMETERS].to_numpy(float)
    omegas = d['omega.dr_l1'].to_numpy(float)
    r = np.array([rel_change(p, o, SCALE5, [0, 2, 3], credit_col=2) for p, o in zip(par, omegas)])
    add('draws', 'number of draws', len(r))
    add('draws', 'share with change > 1 percent', (r > .01).mean())
    add('draws', 'share with change > 5 percent', (r > .05).mean())
    add('draws', 'share with rho_d >= 0.98 among those > 1 percent', (d.rho_d[r > .01] >= .98).mean())

    # 3. re-estimate every draw with each terminal date
    if not skip_refit:
        se5 = pd.read_csv(root / 'output/model_fit.csv').se.to_numpy()
        ys = d[[f'data{i}' for i in range(1, 39)]].to_numpy(float)
        fits = {}
        with ProcessPoolExecutor(workers, initializer=_init, initargs=(se5, official)) as pool:
            for n in HORIZONS:
                res = list(pool.map(refit, [(y, o, n) for y, o in zip(ys, omegas)], chunksize=4))
                fits[n] = pd.DataFrame(res, columns=m.PARAMETERS + ['distance'])
        q = {n: fits[n][m.PARAMETERS].quantile([.05, .95]) for n in HORIZONS}
        qr = d[m.PARAMETERS].quantile([.05, .95])
        iv = pd.DataFrame({'parameter': m.PARAMETERS,
                           'p05_archived': qr.loc[.05].values, 'p95_archived': qr.loc[.95].values,
                           'p05_t200': q[200].loc[.05].values, 'p95_t200': q[200].loc[.95].values,
                           'p05_t400': q[400].loc[.05].values, 'p95_t400': q[400].loc[.95].values})
        iv.to_csv(out / 'terminal_date_intervals.csv', index=False)
        add('refit', 'failed fits, terminal date 200', int(fits[200].isna().any(axis=1).sum()))
        add('refit', 'failed fits, terminal date 400', int(fits[400].isna().any(axis=1).sum()))
        add('refit', 'largest shift in any interval bound, 200 to 400',
            float((q[200] - q[400]).abs().max().max()))
        add('refit', 'largest gap between a terminal-date-200 bound and the archived R bound',
            float((q[200] - qr).abs().max().max()))

    res = pd.DataFrame(rows)
    res.to_csv(out / 'terminal_date_check.csv', index=False)
    with pd.option_context('display.max_colwidth', 100, 'display.width', 160):
        print(res.to_string(index=False))
        if not skip_refit:
            print(iv.round(4).to_string(index=False))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('repo', type=Path, nargs='?', default=Path('.'))
    p.add_argument('output', type=Path, nargs='?', default=Path('results'))
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--skip-refit', action='store_true')
    a = p.parse_args()
    main(a.repo, a.output, a.workers, a.skip_refit)
