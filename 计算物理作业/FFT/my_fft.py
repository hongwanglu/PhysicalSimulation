#!/usr/bin/env python3
"""自行实现 radix-2 Cooley–Tukey FFT；非二次幂长度回退为直接 DFT。"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np


def my_fft(x, trace=None, depth=0):
    x=np.asarray(x,dtype=complex)
    if x.ndim!=1 or len(x)==0: raise ValueError('nonempty 1D input required')
    n=len(x)
    if trace is not None: trace.append(f'{"  "*depth}FFT N={n}, input={x.tolist()}')
    if n==1: return x.copy()
    if n & (n-1):
        out=np.exp(-2j*np.pi*np.outer(np.arange(n),np.arange(n))/n)@x
        if trace is not None: trace.append(f'{"  "*depth}Direct DFT fallback: {out.tolist()}')
        return out
    even=my_fft(x[::2],trace,depth+1); odd=my_fft(x[1::2],trace,depth+1)
    twiddle=np.exp(-2j*np.pi*np.arange(n//2)/n)*odd
    out=np.r_[even+twiddle,even-twiddle]
    if trace is not None: trace.append(f'{"  "*depth}Combine: {out.tolist()}')
    return out


def my_ifft(y):
    y=np.asarray(y,dtype=complex)
    return np.conj(my_fft(np.conj(y)))/len(y)


if __name__=='__main__':
    trace=[];result=my_fft([4,0,3,6,2,9,6,5],trace)
    print('\n'.join(trace));print('Result:',result)
