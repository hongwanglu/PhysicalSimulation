#!/usr/bin/env python3
"""中心万有引力轨道、守恒量及极坐标到笛卡尔坐标的转换。"""
import csv
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'


def integrate(state0, t_end, samples=2401):
    """无量纲 GM0=1、m=1，因此下文能量/角动量也是比能量/比角动量。"""
    def rhs(t,s):
        r=np.hypot(s[0],s[1]);return [s[2],s[3],-s[0]/r**3,-s[1]/r**3]
    t=np.linspace(0,t_end,samples)
    sol=solve_ivp(rhs,(0,t_end),state0,method='DOP853',t_eval=t,rtol=2e-11,atol=2e-13)
    if not sol.success: raise RuntimeError(sol.message)
    x,y,vx,vy=sol.y;r=np.hypot(x,y)
    energy=(vx*vx+vy*vy)/2-1/r;ell=x*vy-y*vx
    return t,sol.y,energy,ell


def conic(energy,ell,theta):
    eccentricity=np.sqrt(max(0.,1+2*energy*ell**2))
    return ell**2/(1+eccentricity*np.cos(theta))


def main():
    OUT.mkdir(exist_ok=True);rows=[];fig,axes=plt.subplots(1,3,figsize=(17,5))
    for label,e0,tf in [('Ellipse',-.25,2*np.pi*2**1.5),('Parabola',0.,9.),('Hyperbola',.5,7.)]:
        v0=np.sqrt(2*(e0+1)); ell0=v0
        t,s,e,ell=integrate([1,0,0,v0],tf)
        axes[0].plot(s[0],s[1],label=f'{label}: E={e0:g}')
        rows.append(dict(case=label,energy=e0,angular_momentum=ell0,
                         max_energy_drift=float(np.max(abs(e-e0))),max_L_drift=float(np.max(abs(ell-ell0))),
                         max_conic_radius_error=float(np.max(abs(np.hypot(s[0],s[1])-conic(e0,ell0,np.arctan2(s[1],s[0])))))))
        np.savetxt(OUT/f'{label.lower()}_trajectory.csv',np.c_[t,s.T,e,ell],delimiter=',',
                   header='t,x,y,vx,vy,energy,angular_momentum',comments='')
    for ell0 in [.35,.6,.85,1.]:
        e0=-.5; eccentricity=np.sqrt(1-ell0**2)
        r_peri=1-eccentricity
        t,s,e,ell=integrate([r_peri,0,0,ell0/r_peri],2*np.pi)
        axes[1].plot(s[0],s[1],label=f'L={ell0:g}, e={eccentricity:.3f}')
        theta=np.linspace(0,np.pi,601);r=conic(e0,ell0,theta)
        # 仅计算上半平面，用关于 x 轴的对称性补全，再旋转坐标系。
        xx=np.r_[r*np.cos(theta),(r*np.cos(theta))[-2::-1]]
        yy=np.r_[r*np.sin(theta),-(r*np.sin(theta))[-2::-1]]
        angle=np.pi/6
        axes[2].plot(xx*np.cos(angle)-yy*np.sin(angle),xx*np.sin(angle)+yy*np.cos(angle),label=f'L={ell0:g}')
        radial_error=float(np.max(abs(np.hypot(s[0],s[1])-conic(e0,ell0,np.arctan2(s[1],s[0])))))
        rows.append(dict(case=f'fixed_energy_L_{ell0}',energy=e0,angular_momentum=ell0,
                         max_energy_drift=float(np.max(abs(e-e0))),max_L_drift=float(np.max(abs(ell-ell0))),
                         max_conic_radius_error=radial_error))
        np.savetxt(OUT/f'fixed_energy_L_{ell0}.csv',np.c_[t,s.T,e,ell],delimiter=',',
                   header='t,x,y,vx,vy,energy,angular_momentum',comments='')
    for ax,title in zip(axes,['Energy changes conic type','Fixed E = -0.5; varying L','Polar conversion, reflection, rotation 30 deg']):
        ax.plot(0,0,'k*',ms=12);ax.set(xlabel='x',ylabel='y',title=title,aspect='equal')
        ax.legend(fontsize=8);ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(OUT/'orbits.png',dpi=160);plt.close(fig)
    with (OUT/'invariants.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    checks={'energy_conservation':max(r['max_energy_drift'] for r in rows)<2e-7,
            'angular_momentum_conservation':max(r['max_L_drift'] for r in rows)<1e-8,
            'trajectories_match_conics':max(r['max_conic_radius_error'] for r in rows)<2e-6}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    for r in rows: print(r)
    assert all(checks.values()),checks


if __name__=='__main__':
    main()
