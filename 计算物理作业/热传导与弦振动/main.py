#!/usr/bin/env python3
"""一维热方程 FTCS 和弦振动中心差分，比较稳定/不稳定与网格收敛。"""
import csv
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'


def initial(x,n,perturbation):
    # 确定性的微小高频扰动，让不稳定格式迅速暴露，不依赖偶然舍入噪声。
    u=np.sin(np.pi*x)+perturbation*np.sin((n-1)*np.pi*x)
    u[[0,-1]]=0
    return u


def heat(n=60, ratio=.4, final_time=.05, steps=None, perturbation=0.):
    """u_t=u_xx, x∈[0,1], 两端 u=0。ratio=dt/dx²，稳定要求 <=1/2。"""
    dx=1/n;x=np.linspace(0,1,n+1)
    if steps is None:
        steps=int(np.ceil(final_time/(ratio*dx*dx)));dt=final_time/steps
    else:dt=ratio*dx*dx
    r=dt/dx**2;u=initial(x,n,perturbation)
    history=[u.copy()]
    for _ in range(steps):
        new=u.copy();new[1:-1]=u[1:-1]+r*(u[2:]-2*u[1:-1]+u[:-2]);u=new
        history.append(u.copy())
    return x,np.arange(steps+1)*dt,np.asarray(history),r


def wave(n=60,courant=.8,final_time=2.,steps=None,perturbation=0.):
    """u_tt=u_xx, 两端固定, u(x,0)=sin(pi*x), u_t(x,0)=0；C=dt/dx <=1。"""
    dx=1/n;x=np.linspace(0,1,n+1)
    if steps is None:
        steps=int(np.ceil(final_time/(courant*dx)));dt=final_time/steps
    else:dt=courant*dx
    c=dt/dx;prev=initial(x,n,perturbation)
    current=prev.copy()
    # Taylor 展开首步，必须有 1/2 系数，且初速度为零。
    current[1:-1]+=.5*c*c*(prev[2:]-2*prev[1:-1]+prev[:-2])
    history=[prev.copy(),current.copy()]
    for _ in range(1,steps):
        new=np.zeros_like(current)
        new[1:-1]=2*current[1:-1]-prev[1:-1]+c*c*(current[2:]-2*current[1:-1]+current[:-2])
        prev,current=current,new;history.append(current.copy())
    return x,np.arange(steps+1)*dt,np.asarray(history),c


def main():
    OUT.mkdir(exist_ok=True)
    xs,ts,hs,r=heat(perturbation=1e-8)
    xu,tu,hu,ru=heat(ratio=.6,steps=120,perturbation=1e-8)
    xw,tw,ws,c=wave(perturbation=1e-8)
    xwu,twu,wu,cu=wave(courant=1.1,steps=120,perturbation=1e-8)
    # 解析解包含相同的高频初始扰动，避免把初始数据差异当作数值误差。
    exact_h=np.sin(np.pi*xs)*np.exp(-np.pi**2*ts[-1])+1e-8*np.sin(59*np.pi*xs)*np.exp(-(59*np.pi)**2*ts[-1])
    exact_w=np.sin(np.pi*xw)*np.cos(np.pi*tw[-1])+1e-8*np.sin(59*np.pi*xw)*np.cos(59*np.pi*tw[-1])
    heat_error=float(np.max(abs(hs[-1]-exact_h)));wave_error=float(np.max(abs(ws[-1]-exact_w)))
    fig,axes=plt.subplots(2,3,figsize=(16,9))
    im=axes[0,0].imshow(hs,origin='lower',aspect='auto',extent=[0,1,0,ts[-1]],cmap='inferno')
    fig.colorbar(im,ax=axes[0,0]);axes[0,0].set(title=f'Heat, stable r={r:.3f}',xlabel='x',ylabel='t')
    axes[0,1].plot(xs,hs[-1],label='FTCS');axes[0,1].plot(xs,exact_h,'--',label='Analytic')
    axes[0,1].set(title='Heat final state',xlabel='x');axes[0,1].legend()
    axes[0,2].semilogy(ts,np.max(abs(hs),axis=1),label=f'Stable r={r:.2f}')
    axes[0,2].semilogy(tu,np.max(abs(hu),axis=1),label=f'Unstable r={ru:.2f}')
    axes[0,2].set(title='Heat stability (same high-frequency seed)',xlabel='t',ylabel='max |u|');axes[0,2].legend()
    im=axes[1,0].imshow(ws,origin='lower',aspect='auto',extent=[0,1,0,tw[-1]],cmap='RdBu_r',vmin=-1,vmax=1)
    fig.colorbar(im,ax=axes[1,0]);axes[1,0].set(title=f'Wave, stable C={c:.3f}',xlabel='x',ylabel='t')
    axes[1,1].plot(xw,ws[-1],label='Central difference');axes[1,1].plot(xw,exact_w,'--',label='Analytic')
    axes[1,1].set(title='Wave final state',xlabel='x');axes[1,1].legend()
    axes[1,2].semilogy(tw,np.max(abs(ws),axis=1),label=f'Stable C={c:.2f}')
    axes[1,2].semilogy(twu,np.max(abs(wu),axis=1),label=f'Unstable C={cu:.2f}')
    axes[1,2].set(title='Wave stability (same high-frequency seed)',xlabel='t',ylabel='max |u|');axes[1,2].legend()
    fig.tight_layout();fig.savefig(OUT/'pde_stability.png',dpi=150);plt.close(fig)
    rows=[]
    for n in [20,40,80,160]:
        for equation,fn,kwargs in [('heat',heat,{'ratio':.4,'final_time':.05}),('wave',wave,{'courant':.8,'final_time':.7})]:
            x,t,u,number=fn(n=n,**kwargs)
            exact=np.sin(np.pi*x)*(np.exp(-np.pi**2*t[-1]) if equation=='heat' else np.cos(np.pi*t[-1]))
            rows.append(dict(equation=equation,intervals=n,dx=1/n,dt=t[1],stability_number=number,
                             max_error=float(np.max(abs(u[-1]-exact)))))
    with (OUT/'grid_convergence.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    fig,ax=plt.subplots(figsize=(7,5))
    for eq in ['heat','wave']:
        selected=[v for v in rows if v['equation']==eq]
        ax.loglog([v['dx'] for v in selected],[v['max_error'] for v in selected],'o-',label=eq)
    xx=np.array([1/160,1/20]);ax.loglog(xx,xx**2,'k--',label='O(dx^2) reference')
    ax.set(xlabel='dx',ylabel='Maximum error',title='Grid convergence (stable schemes)');ax.legend();ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(OUT/'grid_convergence.png',dpi=160);plt.close(fig)
    for name,x,t,u in [('heat_stable',xs,ts,hs),('heat_unstable',xu,tu,hu),
                       ('wave_stable',xw,tw,ws),('wave_unstable',xwu,twu,wu)]:
        np.savez_compressed(OUT/f'{name}.npz',x=x,t=t,u=u)
        np.savetxt(OUT/f'{name}_amplitude.csv',np.c_[t,np.max(abs(u),axis=1)],delimiter=',',header='t,max_abs_u',comments='')
    checks={'heat_matches_analytic':heat_error<3e-4,'wave_matches_analytic':wave_error<1e-4,
            'heat_instability_detected':bool(np.max(abs(hu[-1]))>1e6),
            'wave_instability_detected':bool(np.max(abs(wu[-1]))>1e6),
            'boundaries_remain_zero':all(np.max(abs(u[:,[0,-1]]))==0 for u in [hs,hu,ws,wu]),
            'grid_refinement_reduces_error':all(all(b<a for a,b in zip(
                [r['max_error'] for r in rows if r['equation']==eq],
                [r['max_error'] for r in rows if r['equation']==eq][1:])) for eq in ['heat','wave'])}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print('Heat final max error:',heat_error,'Wave final max error:',wave_error)
    print('Unstable amplitudes:',np.max(abs(hu[-1])),np.max(abs(wu[-1])))
    print('Grid convergence:',rows);assert all(checks.values()),checks


if __name__=='__main__':
    main()
