#!/usr/bin/env python3
"""均匀细圆环的电势、电场；周期中点求积及 scipy.quad 交叉验证。"""
import csv
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'


def ring_field(x, y, z, a=1., q=1., n=256):
    """Q=4*pi*epsilon0*q；V=q/(2pi)∫dtheta/R，E=q/(2pi)∫Rvec/R³。

    使用分块避免大网格内存爆炸；圆环线上积分发散，返回 NaN。
    默认 a=q=1 是无量纲展示，不是把 q 当作总电荷 Q。
    """
    if a<=0 or n<4:
        raise ValueError('a > 0 and n >= 4 required')
    x,y,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float),np.asarray(z,float))
    shape=x.shape; points=np.c_[x.ravel(),y.ravel(),z.ravel()]
    theta=(np.arange(n)+.5)*2*np.pi/n
    sources=np.c_[a*np.cos(theta),a*np.sin(theta),np.zeros(n)]
    result=np.empty((len(points),4))
    for start in range(0,len(points),256):
        p=points[start:start+256]
        d=p[:,None,:]-sources[None,:,:]
        distance=np.linalg.norm(d,axis=2)
        with np.errstate(divide='ignore',invalid='ignore'):
            result[start:start+len(p),0]=q*np.mean(1/distance,axis=1)
            result[start:start+len(p),1:]=q*np.mean(d/distance[:,:,None]**3,axis=1)
        on_wire=(np.abs(np.hypot(p[:,0],p[:,1])-a)<1e-12)&(np.abs(p[:,2])<1e-12)
        result[start:start+len(p)][on_wire]=np.nan
    return tuple(result[:,i].reshape(shape) for i in range(4))


def reference(x,z,a=1.,q=1.):
    def radius(t): return np.sqrt(x*x+a*a-2*a*x*np.cos(t)+z*z)
    return np.array([q/(2*np.pi)*quad(f,0,2*np.pi,epsabs=1e-11,epsrel=1e-11)[0] for f in
                     [lambda t:1/radius(t),lambda t:(x-a*np.cos(t))/radius(t)**3,
                      lambda t:z/radius(t)**3]])


def main():
    OUT.mkdir(exist_ok=True)
    z=np.linspace(-3,3,121)
    v,ex,ey,ez=ring_field(0,0,z)
    axis_v=1/np.sqrt(1+z*z);axis_e=z/(1+z*z)**1.5
    axis_error=float(max(np.max(abs(v-axis_v)),np.max(abs(ez-axis_e))))
    rows=[]
    for n in [8,16,32,64,128,256]:
        errors=[]
        for x0,z0 in [(.3,.4),(1.1,.2),(2.,.7)]:
            vals=ring_field(x0,0,z0,n=n); num=np.array([vals[0],vals[1],vals[3]])
            errors.append(float(np.max(abs(num-reference(x0,z0)))))
        rows.append({'angular_nodes':n,'max_error_vs_quad':max(errors)})
    with (OUT/'quadrature_convergence.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    g=np.linspace(-2.5,2.5,101);X,Z=np.meshgrid(g,g)
    V,EX,EY,EZ=ring_field(X,0,Z)
    # 只在作图时屏蔽导线附近，求积函数不对物理模型做软化。
    wire_distance=np.hypot(abs(X)-1,Z); mask=wire_distance<.13
    V=np.ma.masked_where(mask,V);EX=np.ma.masked_where(mask,EX);EZ=np.ma.masked_where(mask,EZ)
    fig,axes=plt.subplots(1,3,figsize=(16,4.7))
    im=axes[0].contourf(X,Z,V,levels=35,cmap='viridis');fig.colorbar(im,ax=axes[0],label='V / (q/a)')
    axes[0].set_title('Potential in the y=0 plane')
    axes[1].streamplot(g,g,EX,EZ,density=1.1,color=np.log1p(np.hypot(EX,EZ)),cmap='plasma')
    axes[1].plot([-1,1],[0,0],'ro',label='Ring cross-section');axes[1].legend(fontsize=8)
    axes[1].set_title('Electric field streamlines')
    for ax in axes[:2]:ax.set(xlabel='x / a',ylabel='z / a',aspect='equal')
    axes[2].plot(z,v,label='Numerical V');axes[2].plot(z,axis_v,'--',label='Analytic V')
    axes[2].plot(z,ez,label='Numerical Ez');axes[2].plot(z,axis_e,'--',label='Analytic Ez')
    axes[2].set(xlabel='z / a',title='Axis check');axes[2].legend();axes[2].grid(alpha=.3)
    fig.tight_layout();fig.savefig(OUT/'ring_field.png',dpi=160);plt.close(fig)
    fig=plt.figure(figsize=(8,6));ax=fig.add_subplot(111,projection='3d')
    ax.plot_surface(X,Z,V.filled(np.nan),cmap='viridis',rstride=2,cstride=2)
    ax.set(xlabel='x / a',ylabel='z / a',zlabel='V / (q/a)',title='Potential surface; wire excluded')
    fig.tight_layout();fig.savefig(OUT/'potential_surface.png',dpi=160);plt.close(fig)
    np.savez_compressed(OUT/'field_grid.npz',x=X,z=Z,potential=V.filled(np.nan),
                        Ex=EX.filled(np.nan),Ez=EZ.filled(np.nan),mask=mask)
    h=1e-5; x0,z0=.4,.6
    potential_dx=(ring_field(x0+h,0,z0)[0]-ring_field(x0-h,0,z0)[0])/(2*h)
    potential_dz=(ring_field(x0,0,z0+h)[0]-ring_field(x0,0,z0-h)[0])/(2*h)
    val=ring_field(x0,0,z0)
    gradient_error=float(max(abs(potential_dx+val[1]),abs(potential_dz+val[3])))
    checks={'axis_matches_analytic':axis_error<1e-12,
            'quadrature_matches_scipy':rows[-1]['max_error_vs_quad']<1e-9,
            'E_equals_negative_gradient':gradient_error<1e-8,
            'wire_is_singular':bool(np.isnan(ring_field(1,0,0)[0]))}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print('Axis max error:',axis_error,'Gradient max error:',gradient_error)
    print('Quadrature:',rows);assert all(checks.values()),checks


if __name__=='__main__':
    main()
