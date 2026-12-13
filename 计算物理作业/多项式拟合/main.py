#!/usr/bin/env python3
"""对指定的 13 个采样点及加 U[0,0.1) 噪声的数据进行最小二乘拟合。"""
import csv
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from numpy.polynomial import Polynomial
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent/'results'


def truth(x):
    return 2*x**5-3*x**3-x**2-9


def main():
    OUT.mkdir(exist_ok=True)
    rng = np.random.default_rng(20261213)
    x = np.linspace(-.2,1,13); y = truth(x)
    noisy = y + .1*rng.random(13)
    grid = np.linspace(-.2,1,501)
    rows=[]
    fig, axes = plt.subplots(1,2,figsize=(12,4.6))
    for ax, target, title in zip(axes,[y,noisy],['Exact samples','Samples + U[0, 0.1) noise']):
        ax.plot(grid,truth(grid),'k--',label='True polynomial')
        ax.scatter(x,target,c='k',s=20,zorder=5,label='Samples')
        for degree in [2,3,5,8,12]:
            poly=Polynomial.fit(x,target,degree)
            train_rmse=float(np.sqrt(np.mean((poly(x)-target)**2)))
            true_rmse=float(np.sqrt(np.mean((poly(grid)-truth(grid))**2)))
            rows.append(dict(data=title,degree=degree,train_rmse=train_rmse,
                             true_rmse=true_rmse,scaled_condition=float(np.linalg.cond(
                                 np.polynomial.polynomial.polyvander((x-.4)/.6,degree))),
                             coefficients_ascending=json.dumps(poly.convert().coef.tolist())))
            ax.plot(grid,poly(grid),label=f'deg={degree}')
        ax.set(xlabel='x',ylabel='y',title=title); ax.legend(fontsize=8); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(OUT/'fits.png',dpi=160); plt.close(fig)
    with (OUT/'fit_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    np.savetxt(OUT/'samples.csv',np.c_[x,y,noisy],delimiter=',',header='x,y_exact,y_noisy',comments='')
    coeff=Polynomial.fit(x,y,5).convert().coef
    checks={'degree_5_recovers_coefficients':bool(np.allclose(coeff,[-9,0,-1,-3,0,2],atol=1e-9)),
            '13_samples_including_endpoints':len(x)==13 and bool(np.isclose(x[-1],1)),
            'noise_in_required_interval':bool(np.all((noisy-y>=0)&(noisy-y<.1)))}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print('Exact degree-5 coefficients (ascending):',coeff)
    for row in rows: print(row['data'],row['degree'],'training RMSE=',row['train_rmse'],'true RMSE=',row['true_rmse'])
    assert all(checks.values()),checks


if __name__=='__main__':
    main()
