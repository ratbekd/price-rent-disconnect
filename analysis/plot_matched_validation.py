"""Plot the common-control paths and simultaneous gap bands used in the manuscript."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

def plot(data, output):
    p = pd.read_csv(data)
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False,
                         'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(9.1, 3.35), layout='constrained')
    ax, gap = axes
    for col, label, colour, marker in [
        ('price','Dwelling prices','#9c3e32','o'),
        ('new','New-lease rents','#a96408','s'),
        ('cpi','CPI rents','#155c6b','^'),
    ]:
        ax.plot(p.h, p[col], colour, marker=marker, markersize=3, lw=1.7, label=label)
    for col,label,colour in [('price_new','Prices minus new leases','#9c3e32'),
                             ('new_cpi','New leases minus CPI rents','#155c6b')]:
        gap.fill_between(p.h,p[col+'_lo'],p[col+'_hi'],color=colour,alpha=.12)
        gap.plot(p.h,p[col],color=colour,lw=1.7,label=label)
        marked=(p[col+'_lo']>0)|(p[col+'_hi']<0)
        gap.scatter(p.h[marked],p[col][marked],color=colour,s=12,zorder=5)
    for axis,title in zip(axes,['(a) Response paths','(b) Differences between paths']):
        axis.axhline(0,color='.48',lw=.65)
        axis.set(xlabel='Quarters after the innovation',ylabel='Log points',
                 xlim=(0,12),xticks=range(0,13,2),title=title)
        axis.grid(axis='y',color='.91',lw=.6)
        axis.legend(loc='upper center',bbox_to_anchor=(.5,-.23),frameon=False,
                    ncol=2 if axis is gap else 3,fontsize=7.5,columnspacing=.9,handlelength=1.4)
    fig.savefig(output)
    plt.close(fig)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    plot(args.data,args.output)
