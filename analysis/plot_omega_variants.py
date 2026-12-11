"""Plot the four-city fit and the held-out prediction under three repricing rates.
Usage: python analysis/plot_omega_variants.py RESULTS_DIR OUTPUT.png
RESULTS_DIR holds the CSVs of run_omega_variants.py (results/).
The paper prints the PNG (manuscript/fig_heldout_omega.png)."""
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

res, out = Path(sys.argv[1]), sys.argv[2]
fit = pd.read_csv(res/'fit_four_city_omega_est.csv')
z = 1.645
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for col, se, label, colour in [('price', 'price_se', 'Dwelling prices', '#1f4e79'),
                               ('cpi', 'cpi_se', 'CPI rents', '#b55d00')]:
    a.fill_between(fit.h, fit[f'{col}_obs']-z*fit[se], fit[f'{col}_obs']+z*fit[se],
                   color=colour, alpha=.15, lw=0)
    a.plot(fit.h, fit[f'{col}_obs'], color=colour, lw=2, label=f'{label}, projection')
    a.plot(fit.h, fit[f'{col}_fit'], color=colour, lw=1.5, ls='--', marker='o', ms=3,
           label=f'{label}, model')
a.set_title('(a) Four-city fit, estimated $\\omega$ = 0.63')
b.fill_between(fit.h, fit.new_obs-z*fit.new_se, fit.new_obs+z*fit.new_se,
               color='0.5', alpha=.2, lw=0)
b.plot(fit.h, fit.new_obs, color='k', lw=2, label='New-lease rents, projection')
for tag, label, style in [('est', '$\\omega$ = 0.63 (estimated)', '--'),
                          ('0.35', '$\\omega$ = 0.35', '-.'), ('0.16', '$\\omega$ = 0.16', ':')]:
    p = pd.read_csv(res/f'matched_prediction_omega_{tag}.csv')
    b.plot(p.h, p.new_predicted, ls=style, lw=1.8, color='#2e7d32', label=f'Model market rent, {label}')
b.set_title('(b) Held-out new-lease response')
for ax in (a, b):
    ax.axhline(0, color='0.6', lw=.8)
    ax.set_xlabel('Quarters after the innovation')
    ax.set_xticks(range(0, 13, 2))
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    ax.spines[['top', 'right']].set_visible(False)
a.set_ylabel('Cumulative response, log points')
fig.tight_layout()
fig.savefig(out, dpi=300)
