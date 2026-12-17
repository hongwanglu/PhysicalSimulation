#!/usr/bin/env python3
"""导入三个独立文件，比较精度和收敛速度。"""
import csv
import json
import math
import time
from decimal import Decimal
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from leibniz import leibniz
from euler import euler
from ramanujan import ramanujan

OUT = Path(__file__).resolve().parent / 'results'
PI = Decimal('3.141592653589793238462643383279502884197169399375105820974944')


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for name, fn, ns in [('Leibniz', leibniz, [10,100,1000,10000,100000,1000000]),
                          ('Euler', euler, [10,100,1000,10000,100000,1000000]),
                          ('Ramanujan', ramanujan, [1,2,3,4,5])]:
        for n in ns:
            start = time.perf_counter()
            value = fn(n)
            elapsed = time.perf_counter()-start
            error = abs(Decimal(str(value))-PI)
            rows.append(dict(method=name, terms=n, value=str(value),
                             absolute_error=str(error), seconds=elapsed))
        print(f'{name}: {value}; error={error}; time={elapsed:.6f}s')
    with (OUT/'convergence.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    fig, axes = plt.subplots(1,2,figsize=(11,4))
    for name in ['Leibniz','Euler','Ramanujan']:
        selected = [r for r in rows if r['method']==name]
        axes[0].loglog([r['terms'] for r in selected], [float(r['absolute_error']) for r in selected], 'o-', label=name)
        axes[1].loglog([r['terms'] for r in selected], [r['seconds'] for r in selected], 'o-', label=name)
    for ax in axes:
        ax.set_xlabel('Number of terms'); ax.legend(); ax.grid(alpha=.3)
    axes[0].set_ylabel('Absolute error'); axes[1].set_ylabel('Elapsed time (s)')
    fig.tight_layout(); fig.savefig(OUT/'convergence.png',dpi=160); plt.close(fig)
    checks = {'leibniz_remainder_bound': abs(leibniz(10000)-math.pi) <= 4/20001,
              'euler_approaches_from_below': euler(1000)<euler(10000)<math.pi,
              'ramanujan_4_terms_error_below_1e-30': abs(ramanujan(4)-PI)<Decimal('1e-30')}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    assert all(checks.values()), checks


if __name__ == '__main__':
    main()
