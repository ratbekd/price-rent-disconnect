"""Headline growth figures for the introduction (v47).
Usage: python analysis/intro_growth_figures.py [REPO]   (REPO defaults to the repository root)
Inputs: output/panel_combined.csv (prop_price, rents, wpi)
and clean_rev/new_lease_rents.csv (index_sa). Five- or four-city figures are the
simple average of city log changes, reported as percent changes."""
import csv, math, sys
from pathlib import Path
root = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
P = {(r['city'], r['quarter']): r for r in csv.DictReader(open(f'{root}/output/panel_combined.csv'))}
N = {(r['city'], r['quarter']): r for r in csv.DictReader(open(f'{root}/clean_rev/new_lease_rents.csv'))}
C5 = ['Sydney', 'Melbourne', 'Brisbane', 'Adelaide', 'Perth']
pct = lambda x: round(100 * (math.exp(x) - 1), 1)
def lg(src, c, v, a, b): return math.log(float(src[(c, b)][v]) / float(src[(c, a)][v]))
for v in ['prop_price', 'rents', 'wpi']:
    print('2006Q3-2025Q4, five cities', v, pct(sum(lg(P, c, v, '2006 Q3', '2025 Q4') for c in C5) / 5))
for v in ['prop_price', 'rents', 'wpi']:
    print('2012Q3-2025Q4, four cities', v, pct(sum(lg(P, c, v, '2012 Q3', '2025 Q4') for c in C5[:4]) / 4))
print('2012Q3-2025Q4, four cities new-lease', pct(sum(lg(N, c, 'index_sa', '2012Q3', '2025Q4') for c in C5[:4]) / 4))
