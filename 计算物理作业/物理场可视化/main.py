#!/usr/bin/env python3
"""Matplotlib 的 1D/2D/3D 标量场、矢量场和动画示例。"""
import json
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

OUT=Path(__file__).resolve().parent/'results'


def main():
    OUT.mkdir(exist_ok=True)
    x=np.linspace(-3,3,121); X,Y=np.meshgrid(x,x)
    phi=np.exp(-(X**2+Y**2)/2)
    Ex,Ey=X*phi,Y*phi  # E=-grad(phi)
    fig=plt.figure(figsize=(12,9),layout='constrained')
    ax=fig.add_subplot(221);ax.plot(x,np.exp(-x*x/2),lw=2)
    ax.set(title='1D scalar field: Gaussian potential',xlabel='x',ylabel='Potential');ax.grid(alpha=.3)
    ax=fig.add_subplot(222)
    im=ax.imshow(phi,extent=[-3,3,-3,3],origin='lower',cmap='viridis')
    ax.contour(X,Y,phi,levels=8,colors='white',linewidths=.5)
    fig.colorbar(im,ax=ax,label='Potential');ax.set(title='2D scalar field (image / contour)',xlabel='x',ylabel='y')
    ax=fig.add_subplot(223)
    speed=np.hypot(Ex,Ey)
    ax.streamplot(x,x,Ex,Ey,color=speed,cmap='plasma',density=.9)
    s=np.s_[::10,::10];ax.quiver(X[s],Y[s],Ex[s],Ey[s],alpha=.6)
    ax.set(title='2D vector field (streamplot / quiver)',xlabel='x',ylabel='y',aspect='equal')
    ax=fig.add_subplot(224,projection='3d')
    ax.plot_surface(X[::3,::3],Y[::3,::3],phi[::3,::3],cmap='viridis')
    ax.set(title='3D surface of scalar field',xlabel='x',ylabel='y',zlabel='Potential')
    fig.savefig(OUT/'physical_fields.png',dpi=160);plt.close(fig)
    g=np.linspace(-1.5,1.5,5); A,B,C=np.meshgrid(g,g,g,indexing='ij')
    envelope=np.exp(-(A*A+B*B+C*C)/2)
    fig=plt.figure(figsize=(7,6)); ax=fig.add_subplot(111,projection='3d')
    ax.quiver(A,B,C,A*envelope,B*envelope,C*envelope,length=.45,normalize=False)
    ax.set(title='3D vector field: -gradient of Gaussian potential',xlabel='x',ylabel='y',zlabel='z')
    fig.tight_layout();fig.savefig(OUT/'vector_field_3d.png',dpi=160);plt.close(fig)
    xx=np.linspace(0,1,201); times=np.linspace(0,2,48,endpoint=False)
    fig,ax=plt.subplots(figsize=(7,4)); line,=ax.plot(xx,np.sin(np.pi*xx))
    ax.set(xlim=(0,1),ylim=(-1.1,1.1),xlabel='x / L',ylabel='Displacement')
    title=ax.set_title('')
    def update(i):
        line.set_ydata(np.sin(np.pi*xx)*np.cos(np.pi*times[i]))
        title.set_text(f'Fixed-end standing wave: t = {times[i]:.3f}')
        return line,title
    animation=FuncAnimation(fig,update,frames=len(times),interval=80,blit=True)
    animation.save(OUT/'standing_wave.gif',writer=PillowWriter(fps=12));plt.close(fig)
    dx=x[1]-x[0]; dpy,dpx=np.gradient(phi,dx,dx,edge_order=2)
    error=float(max(np.max(abs(Ex[2:-2,2:-2]+dpx[2:-2,2:-2])),np.max(abs(Ey[2:-2,2:-2]+dpy[2:-2,2:-2]))))
    checks={'field_equals_negative_gradient':error<.001,'all_values_finite':bool(np.isfinite(phi).all())}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print('Gradient discretization error:',error); print('Saved scalar/vector plots and standing_wave.gif')
    assert all(checks.values()),checks


if __name__=='__main__':
    main()
