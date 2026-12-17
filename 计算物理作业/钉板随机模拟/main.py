#!/usr/bin/env python3
"""等概率左右碰撞的 Galton 钉板：精确二项分布与正态极限。"""
import csv
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.special import ndtr
from scipy.stats import binom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'


def drop_balls(rows,balls,rng):
    """每次碰撞独立取 +/-1；不直接抽取最终二项随机数。"""
    positions=np.zeros(balls,dtype=np.int32)
    paths=np.zeros((min(25,balls),rows+1),dtype=np.int32)
    for row in range(rows):
        positions+=rng.integers(0,2,size=balls,dtype=np.int32)*2-1
        paths[:,row+1]=positions[:len(paths)]
    return positions,paths


def main():
    OUT.mkdir(exist_ok=True);rng=np.random.default_rng(20261213)
    balls=120000;metrics=[]
    fig,axes=plt.subplots(1,3,figsize=(16,4.8))
    for ax,rows in zip(axes,[8,32,128]):
        positions,paths=drop_balls(rows,balls,rng)
        # S=2K-n，仅有与 n 同奇偶的格点能被占据，格距是 2。
        k=np.arange(rows+1);locations=2*k-rows
        counts=np.bincount((positions+rows)//2,minlength=rows+1)
        empirical=counts/balls;exact=binom.pmf(k,rows,.5)
        normal=ndtr((locations+1)/np.sqrt(rows))-ndtr((locations-1)/np.sqrt(rows))
        ax.bar(locations,empirical,width=1.7,alpha=.6,label='Simulation')
        ax.plot(locations,exact,'o-',ms=3,label='Exact binomial')
        ax.plot(locations,normal,'r--',label='Normal, continuity correction')
        ax.set(xlim=(-3.8*np.sqrt(rows),3.8*np.sqrt(rows)),xlabel='Horizontal displacement S',ylabel='Probability per bin',
               title=f'{rows} rows, {balls:,} balls');ax.legend(fontsize=8);ax.grid(alpha=.2)
        mean=float(positions.mean());variance=float(positions.var())
        metrics.append(dict(rows=rows,balls=balls,sample_mean=mean,theoretical_mean=0,sample_variance=variance,
                            theoretical_variance=rows,mean_standard_error=np.sqrt(rows/balls),
                            total_variation_vs_binomial=float(.5*np.sum(abs(empirical-exact))),
                            binomial_normal_L1_error=float(np.sum(abs(exact-normal)))))
        np.savetxt(OUT/f'distribution_{rows}_rows.csv',np.c_[locations,counts,empirical,exact,normal],delimiter=',',
                   header='position,count,empirical_probability,binomial_probability,normal_bin_probability',comments='')
        if rows==32:
            figp,axp=plt.subplots(figsize=(7,6))
            for trajectory in paths:axp.plot(trajectory,np.arange(rows+1),alpha=.5,lw=.9)
            axp.invert_yaxis();axp.set(xlabel='Horizontal position',ylabel='Collision row',title='25 paths from the same starting position')
            figp.tight_layout();figp.savefig(OUT/'ball_paths.png',dpi=160);plt.close(figp)
    fig.tight_layout();fig.savefig(OUT/'galton_distributions.png',dpi=160);plt.close(fig)
    with (OUT/'statistics.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=metrics[0].keys());w.writeheader();w.writerows(metrics)
    checks={'mean_within_5_standard_errors':all(abs(m['sample_mean'])<5*m['mean_standard_error'] for m in metrics),
            'variance_within_2_percent':all(abs(m['sample_variance']/m['rows']-1)<.02 for m in metrics),
            'agrees_with_exact_binomial':all(m['total_variation_vs_binomial']<.025 for m in metrics),
            'normal_approximation_improves_with_rows':metrics[-1]['binomial_normal_L1_error']<metrics[0]['binomial_normal_L1_error']}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    for m in metrics:print(m)
    assert all(checks.values()),checks


if __name__=='__main__':
    main()
