"""Held-out new-lease test with omega fixed or estimated; saves the four-city fit.
Usage: OPENBLAS_NUM_THREADS=1 python analysis/run_omega_variants.py [REPO] [OUTPUT] --omega est|0.35|0.16 --draws 399
REPO defaults to the repository root and OUTPUT to results/.
Reuses the functions of run_matched_validation.py and its bootstrap seed, so the
resampled quarters are identical to the archived run."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
import run_matched_validation as m

def main(root, output, omega_arg, draws, workers):
    panel, shock = m.read_panel(root)
    official = pd.read_csv(root/'output/model_estimates.csv').estimate.to_numpy()
    rng = np.random.default_rng(20261209)
    des, dynamic, _, qmap = m.lp_design(panel, pd.Period('2025Q4'))
    counts = np.ones(len(qmap))
    fit = [m.regress(d, counts, shock, True) for d in des]
    point, dpse = (np.stack(p) for p in zip(*fit))
    se = m.moment(dpse)
    omega_hat = 1-m.regress(dynamic, counts, 1)[0]
    fixed = omega_arg != 'est'
    omega = float(omega_arg) if fixed else omega_hat
    paths, omegas = [], []
    for w in m.boot_counts(len(qmap), 8, draws, rng):
        try:
            path = np.stack([m.regress(d, w, shock) for d in des])
            om = 1-m.regress(dynamic, w, 1)[0]
        except ValueError:
            continue
        paths.append(path); omegas.append(om)
    paths = np.stack(paths)
    omegas = np.full(len(paths), omega) if fixed else np.clip(np.array(omegas), 1e-8, 1)
    th, distance = m.estimate(point, se, omega, shock, official)
    pred = m.model(th, omega, shock)
    tag = 'est' if not fixed else omega_arg
    pd.DataFrame({'h': range(13), 'price_obs': point[:,0], 'price_fit': pred[:,0],
                  'cpi_obs': point[:,2], 'cpi_fit': pred[:,2],
                  'credit_obs': point[:,3], 'credit_fit': pred[:,3],
                  'new_obs': point[:,1], 'market_fit': pred[:,1],
                  'price_se': dpse[:,0], 'cpi_se': dpse[:,2], 'credit_se': dpse[:,3], 'new_se': dpse[:,1]}
                 ).to_csv(output/f'fit_four_city_omega_{tag}.csv', index=False)
    print(tag, 'omega', omega, 'theta', dict(zip(m.PARAMETERS, th)), 'distance', distance, flush=True)
    jobs = [(p, se, om, shock, th) for p, om in zip(paths, omegas)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fitted = list(pool.map(m.bootstrap_fit, jobs, chunksize=2))
    ok = np.array([f is not None for f in fitted])
    paths = paths[ok]; fitted = [f for f in fitted if f is not None]
    pars, losses, forecasts = zip(*fitted)
    preds = np.stack(forecasts)
    gap = paths[:, :, 1]-preds
    error = point[:,1]-pred[:,1]
    lo, hi = m.bands(error, gap)
    pl, ph = np.quantile(gap, [.05,.95], axis=0)
    predl, predh = np.quantile(preds, [.05,.95], axis=0)
    pd.DataFrame(dict(new_observed=point[:,1], new_predicted=pred[:,1], prediction_lo=predl,
                      prediction_hi=predh, error=error, error_lo=pl, error_hi=ph,
                      simultaneous_lo=lo, simultaneous_hi=hi,
                      share_zero_prediction=(preds < 1e-6).mean(axis=0))).to_csv(
        output/f'matched_prediction_omega_{tag}.csv', index_label='h')
    d = pd.DataFrame(pars, columns=m.PARAMETERS); d['omega'] = omegas[ok]; d['objective'] = losses
    d.to_csv(output/f'benchmark_bootstrap_omega_{tag}.csv', index=False)
    print(tag, 'fits', len(fitted), 'zero-prediction share at h8', (preds[:,8] < 1e-6).mean(), flush=True)

if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('repo', type=Path, nargs='?', default=Path(__file__).resolve().parents[1]); a.add_argument('output', type=Path, nargs='?', default=Path(__file__).resolve().parents[1]/'results')
    a.add_argument('--omega', default='est'); a.add_argument('--draws', type=int, default=399)
    a.add_argument('--workers', type=int, default=4); x = a.parse_args()
    x.output.mkdir(parents=True, exist_ok=True)
    main(x.repo, x.output, x.omega, x.draws, x.workers)
