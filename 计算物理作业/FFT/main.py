#!/usr/bin/env python3
"""FFT/IFFT 及 N 对截断、频率栅格和补零的影响。"""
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
from my_fft import my_fft,my_ifft

OUT=Path(__file__).resolve().parent/'results'


def main():
    OUT.mkdir(exist_ok=True)
    sample=np.array([4,0,3,6,2,9,6,5]);trace=[]
    custom=my_fft(sample,trace);standard=np.fft.fft(sample)
    (OUT/'fft_trace.txt').write_text('\n'.join(trace),encoding='utf-8')
    np.savetxt(OUT/'fft_comparison.csv',np.c_[np.arange(8),custom.real,custom.imag,standard.real,standard.imag],
               delimiter=',',header='k,my_real,my_imag,numpy_real,numpy_imag',comments='')
    x=np.arange(21)*.1; y=np.zeros(21);y[1:11]=.2
    fig,axes=plt.subplots(4,2,figsize=(12,12));rows=[]
    for axrow,n in zip(axes,[16,21,32,64]):
        padded=np.zeros(n);padded[:min(n,len(y))]=y[:min(n,len(y))]
        spectrum=my_fft(padded);reconstructed=my_ifft(spectrum)
        freq=np.fft.fftfreq(n,d=.1);sel=freq>=0
        # 除以原始非补零长度，使 N>=21 时幅值比较不被补零改变。
        scale=min(len(y),n)
        axrow[0].stem(freq[sel],abs(spectrum[sel])/scale,basefmt=' ')
        axrow[0].set(xlabel='Frequency (Hz)',ylabel='|FFT| / original length',title=f'N={n}, df={10/n:.4f} Hz')
        axrow[1].step(x,y,where='mid',label='Original 21 samples')
        axrow[1].plot(np.arange(n)*.1,reconstructed.real,'o-',ms=3,label='IFFT (including padding)')
        axrow[1].set(xlabel='Time (s)',ylabel='Amplitude',title='Truncated' if n<21 else 'Full data / zero padding')
        axrow[1].legend(fontsize=8)
        rows.append(dict(N=n,frequency_spacing=10/n,fft_max_error=float(np.max(abs(spectrum-np.fft.fft(padded)))),
                         ifft_max_error=float(np.max(abs(reconstructed-padded))),data_truncated=n<21))
        np.savetxt(OUT/f'spectrum_N{n}.csv',np.c_[freq,spectrum.real,spectrum.imag,abs(spectrum)],delimiter=',',
                   header='frequency_hz,real,imag,magnitude',comments='')
    for ax in axes.flat:ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(OUT/'square_wave_fft.png',dpi=150);plt.close(fig)
    with (OUT/'length_comparison.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    rng=np.random.default_rng(20261213); errors=[]
    for n in [1,2,7,8,21,32,64]:
        signal=rng.normal(size=n)+1j*rng.normal(size=n)
        errors.append(float(np.max(abs(my_fft(signal)-np.fft.fft(signal)))))
    checks={'given_vector_matches_numpy':bool(np.allclose(custom,standard,atol=1e-12)),
            'complex_inputs_match_numpy':max(errors)<1e-10,
            'ifft_roundtrips':max(r['ifft_max_error'] for r in rows)<1e-12}
    (OUT/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print('Given vector FFT:',custom);print('Max error vs numpy:',max(errors))
    print('Lengths:',rows);assert all(checks.values()),checks


if __name__=='__main__':
    main()
