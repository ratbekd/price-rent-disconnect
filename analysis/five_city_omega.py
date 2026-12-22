"""Five-city model at a fixed lease-repricing rate (v59 baseline: omega = 0.14).

Fits the model to the five-city targets in output/model_fit.csv with omega held
fixed, re-estimates it with instantaneous price adjustment (theta = 1), refits
the 399 stored bootstrap targets (output/boot_b8_*.rds, from 05_bootstrap.R)
with the same omega, and draws Figure 4 the way 06_paper_figures.R does
(projection bands data +/- 1.645 se; error bars the 5th and 95th percentiles of
the bootstrap model responses).

Usage, from the repository root, after the R pipeline (stages 01, 02c, 04, 05):

    OPENBLAS_NUM_THREADS=1 python analysis/five_city_omega.py . results/omega014 --omega 0.14 --workers 4

Writes five_city_fit_omega_<omega>.csv (estimates, distances),
five_city_bootstrap_omega014.csv (one row per draw; for omega = 0.14) and
fig_model_fit.png.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import run_matched_validation as m
import terminal_date_check as tdc

SCALE5 = .1006


def theta_one(t, se, omega, initial):
    lo, hi = np.array(m.LOW, float), np.array(m.HIGH, float)
    m.LOW, m.HIGH = lo.copy(), hi.copy()
    m.LOW[3], m.HIGH[3] = 1-1e-7, 1.
    start = initial.copy(); start[3] = 1-5e-8
    try:
        return m.estimate(t, se, omega, SCALE5, start)
    finally:
        m.LOW, m.HIGH = lo, hi


def main(root, out, omega, workers):
    out.mkdir(parents=True, exist_ok=True)
    fit = pd.read_csv(root/'output/model_fit.csv')
    se = fit.se.to_numpy(); y = fit.data.to_numpy()
    t = np.zeros((13, 4)); t[:, 0], t[:, 2], t[1:, 3] = y[:13], y[13:26], y[26:38]
    official = pd.read_csv(root/'output/model_estimates.csv').estimate.to_numpy()

    th, dist = m.estimate(t, se, omega, SCALE5, official)
    _, dist1 = theta_one(t, se, omega, official)
    pd.DataFrame([dict(omega=omega, distance=dist, distance_theta1=dist1,
                       **dict(zip(m.PARAMETERS, th)))]).to_csv(out/f'five_city_fit_omega_{omega:g}.csv', index=False)
    print('omega', omega, dict(zip(m.PARAMETERS, np.round(th, 4))), 'distance', round(dist, 2),
          'theta=1', round(dist1, 2), flush=True)

    d = tdc.read_draws(root)
    ys = d[[f'data{i}' for i in range(1, 39)]].to_numpy(float)
    with ProcessPoolExecutor(workers, initializer=tdc._init, initargs=(se, official)) as pool:
        res = list(pool.map(tdc.refit, [(yy, omega, 200) for yy in ys], chunksize=4))
    B = pd.DataFrame(res, columns=m.PARAMETERS+['distance'])
    B.to_csv(out/'five_city_bootstrap_omega014.csv' if abs(omega-.14) < 1e-12
             else out/f'five_city_bootstrap_omega_{omega:g}.csv', index=False)
    print(B.quantile([.05, .95]).round(3).T, flush=True)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    B = B.dropna()
    paths = np.stack([m.model(r[m.PARAMETERS].to_numpy(float), omega, SCALE5) for _, r in B.iterrows()])
    lo, hi = np.quantile(paths, .05, axis=0), np.quantile(paths, .95, axis=0)
    pt = m.model(th, omega, SCALE5)
    h = np.arange(13)
    fig, ax = plt.subplots(figsize=(10.4, 6.0), dpi=300)
    for name, col, j in [('Price', '#C0392B', 0), ('Rent', '#1B6B73', 2)]:
        dd = fit[fit.outcome == name]
        yy, ss = dd.data.to_numpy(), dd.se.to_numpy()
        ax.fill_between(h, yy-1.645*ss, yy+1.645*ss, color=col, alpha=.13, lw=0)
        ax.plot(h, yy, color=col, lw=2.6)
        ax.errorbar(h, pt[:, j], yerr=[pt[:, j]-lo[:, j], hi[:, j]-pt[:, j]], color=col, lw=2.4,
                    ls='--', marker='o', ms=7, capsize=5, label=name)
    ax.axhline(0, color='grey', lw=1)
    ax.set_xticks(h); ax.set_xlabel('Quarters after the innovation', fontsize=17)
    ax.set_ylabel('Log points', fontsize=17); ax.tick_params(labelsize=13)
    ax.grid(color='#e8e8e8', lw=1.5); ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.18), ncol=2, frameon=False, fontsize=15)
    fig.tight_layout(); fig.savefig(out/'fig_model_fit.png', dpi=300)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('repo', type=Path); a.add_argument('output', type=Path)
    a.add_argument('--omega', type=float, default=.14); a.add_argument('--workers', type=int, default=4)
    x = a.parse_args()
    main(x.repo, x.output, x.omega, x.workers)
