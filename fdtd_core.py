"""二维 FDTD（TMz 极化）计算内核。

纯 numpy 实现，不依赖 Qt，可以单独自检：::

    python fdtd_core.py --selftest

内部使用无量纲单位：dx = dy = 1，c = 1（真空中光速），eps0 = mu0 = 1。
界面上的物理单位（GHz、mm、格点数每波长）只在显示时换算。
"""

from __future__ import annotations

import numpy as np


class FDTD2D:
    """二维 TMz 麦克斯韦方程组的时域有限差分解算器。

    场量布局遵循 Yee 网格：

    - ``Ez`` 形状 (nx, ny)，位于格点中心
    - ``Hx`` 形状 (nx, ny-1)，位于 Ez[i,j] 与 Ez[i,j+1] 之间
    - ``Hy`` 形状 (nx-1, ny)，位于 Ez[i,j] 与 Ez[i+1,j] 之间
    """

    def __init__(self, nx=400, ny=400, pml=20, cfl=0.95, pml_strength=2.5):
        self.nx = int(nx)
        self.ny = int(ny)
        self.pml = max(0, int(pml))
        self.cfl = float(cfl)
        # c = 1, dx = dy = 1 时二维 CFL 上限是 1/sqrt(2)
        self.dt = np.float32(self.cfl / np.sqrt(2.0))
        self.steps = 0
        self.t = np.float32(0.0)

        self.Ez = np.zeros((self.nx, self.ny), dtype=np.float32)
        self.Hx = np.zeros((self.nx, self.ny - 1), dtype=np.float32)
        self.Hy = np.zeros((self.nx - 1, self.ny), dtype=np.float32)

        self.eps = np.ones((self.nx, self.ny), dtype=np.float32)
        self.ce = np.full((self.nx, self.ny), self.dt, dtype=np.float32)
        self.pec = np.zeros((self.nx, self.ny), dtype=bool)

        # 时间平均的场强，用来显示稳态图案
        self.ema = np.zeros((self.nx, self.ny), dtype=np.float32)

        self.sources = []
        # 两类源的增益：线源还要再除以列长，否则整列同相叠加会比点源强几百倍
        self.source_gain = {"point": 1.0, "line": 1.0}
        self._build_pml(pml_strength)

        # 预分配差分缓冲区：每一步复用，避免反复申请 / 释放 400×400 的临时数组。
        # 这些缓冲只影响速度，不改变任何数值结果。
        nx, ny = self.nx, self.ny
        self._buf_ez_dy = np.empty((nx, ny - 1), dtype=np.float32)
        self._buf_ez_dx = np.empty((nx - 1, ny), dtype=np.float32)
        self._buf_hy_dx = np.empty((nx - 2, ny - 2), dtype=np.float32)
        self._buf_hx_dy = np.empty((nx - 2, ny - 2), dtype=np.float32)
        self._buf_scratch = np.empty((nx - 2, ny - 2), dtype=np.float32)

    # ---------------------------------------------------------------- 吸收层
    def _build_pml(self, strength, order=3.0):
        """构建 CPML（坐标拉伸 + 辅助变量）吸收层。

        ``strength`` 是外边界处的电导率峰值（单位 1/格），经验值 1~2.5。
        CPML 对斜入射和掠入射都比简单的损耗层稳得多，代价是每一步多维护
        四个辅助变量数组。
        """
        nx, ny, p = self.nx, self.ny, self.pml

        self.pml_ax = np.zeros(nx, dtype=np.float32)
        self.pml_bx = np.ones(nx, dtype=np.float32)
        self.pml_ay = np.zeros(ny, dtype=np.float32)
        self.pml_by = np.ones(ny, dtype=np.float32)

        self.psi_hx = np.zeros((nx, ny - 1), dtype=np.float32)
        self.psi_hy = np.zeros((nx - 1, ny), dtype=np.float32)
        self.psi_ex = np.zeros((nx, ny), dtype=np.float32)
        self.psi_ey = np.zeros((nx, ny), dtype=np.float32)

        if p <= 0:
            return

        def build(n):
            sigma = np.zeros(n, dtype=np.float64)
            d = np.arange(p, dtype=np.float64)
            prof = ((p - d) / p) ** order  # 边界处为 1，内边缘趋近 0
            sigma[:p] = strength * prof
            sigma[-p:] = strength * prof[::-1]
            b = np.exp(-sigma * float(self.dt))
            a = np.where(sigma > 0.0, b - 1.0, 0.0)
            return a.astype(np.float32), b.astype(np.float32)

        self.pml_ax, self.pml_bx = build(self.nx)
        self.pml_ay, self.pml_by = build(self.ny)

    def _zero_psi(self):
        self.psi_hx.fill(0.0)
        self.psi_hy.fill(0.0)
        self.psi_ex.fill(0.0)
        self.psi_ey.fill(0.0)

    # ------------------------------------------------------------------ 介质
    def reset_medium(self):
        self.eps.fill(1.0)
        self.ce.fill(self.dt)
        self.pec.fill(False)

    def set_pec_box(self, i0, i1, j0, j1, enabled=True):
        """把一块区域设成理想导体（Ez 强制为零）。

        介质板对电磁波是半透明的（εr=6 也只有 18% 反射），要做"不透光的墙"
        就得用导体。
        """
        self.pec[i0:i1, j0:j1] = bool(enabled)

    def set_eps_slice(self, sl_i, sl_j, value):
        """把一块区域的介电常数设为 value，并刷新局部系数。"""
        value = np.float32(max(float(value), 1.0))
        self.eps[sl_i, sl_j] = value
        self.ce[sl_i, sl_j] = self.dt / value

    def set_eps_box(self, i0, i1, j0, j1, value):
        self.set_eps_slice(slice(i0, i1), slice(j0, j1), value)

    def set_eps_circle(self, ic, jc, radius, value):
        i0, i1 = max(0, int(ic - radius)), min(self.nx, int(ic + radius) + 1)
        j0, j1 = max(0, int(jc - radius)), min(self.ny, int(jc + radius) + 1)
        if i1 <= i0 or j1 <= j0:
            return
        ii, jj = np.ogrid[i0:i1, j0:j1]
        mask = (ii - ic) ** 2 + (jj - jc) ** 2 <= radius**2
        value = np.float32(max(float(value), 1.0))
        sub_eps = self.eps[i0:i1, j0:j1]
        sub_eps[mask] = value
        self.eps[i0:i1, j0:j1] = sub_eps
        sub_ce = self.ce[i0:i1, j0:j1]
        sub_ce[mask] = self.dt / value
        self.ce[i0:i1, j0:j1] = sub_ce

    def paint_eps(self, ic, jc, radius, value):
        self.set_eps_circle(ic, jc, radius, value)

    def set_eps_mask(self, mask, value):
        """按布尔掩膜批量设置介电常数（矩形、圆形、擦除都走这里）。"""
        if not mask.any():
            return
        value = np.float32(max(float(value), 1.0))
        self.eps[mask] = value
        self.ce[mask] = self.dt / value

    def set_pec_mask(self, mask, enabled=True):
        """按布尔掩膜画 / 擦理想导体（墙壁笔刷）。"""
        if not mask.any():
            return
        self.pec[mask] = bool(enabled)

    def restore_eps(self, snapshot):
        """把介电常数整体恢复到某个快照（自由绘制时撤销重画用）。"""
        self.eps[:] = snapshot
        self.ce[:] = self.dt / snapshot

    def set_eps_gradient(self, ic, jc, radius, eps_center, eps_edge=1.0):
        """径向渐变介电常数，用来做 GRIN 透镜。

        均匀介质圆盘只会折射和产生焦散，折射率从中心向外递减的圆盘才能
        把平面波收到一个焦点上。
        """
        i0, i1 = max(0, int(ic - radius)), min(self.nx, int(ic + radius) + 1)
        j0, j1 = max(0, int(jc - radius)), min(self.ny, int(jc + radius) + 1)
        if i1 <= i0 or j1 <= j0:
            return
        ii, jj = np.ogrid[i0:i1, j0:j1]
        r2 = (ii - ic) ** 2 + (jj - jc) ** 2
        mask = r2 <= radius**2
        profile = eps_center + (eps_edge - eps_center) * (r2 / float(radius**2))
        sub_eps = self.eps[i0:i1, j0:j1]
        sub_ce = self.ce[i0:i1, j0:j1]
        sub_eps[mask] = profile[mask].astype(np.float32)
        sub_ce[mask] = (self.dt / profile[mask]).astype(np.float32)
        self.eps[i0:i1, j0:j1] = sub_eps
        self.ce[i0:i1, j0:j1] = sub_ce

    # ------------------------------------------------------------------ 场源
    def add_source(self, mode="point", i=None, j=None, wavelength=100.0,
                   amplitude=1.0, ramp_periods=2.0, n_cycles=0):
        """新增一个激励源。

        mode: ``"point"`` 点源，或 ``"line"`` 竖直线源（近似平面波入射）。
        wavelength: 以格点数计的波长。
        n_cycles: 大于 0 时发一个高斯包络的脉冲，长度按周期数计。

        位置会被限制在吸收层以内的区域，否则源埋在 PML 里，波还没传出去就被
        吸收掉，画面上看起来就是一列不动的竖条纹。
        """
        if i is None:
            i = self.nx // 2
        if j is None:
            j = self.ny // 2
        margin = self.pml + 2
        i = int(np.clip(int(i), margin, self.nx - margin - 1))
        j = int(np.clip(int(j), margin, self.ny - margin - 1))

        wavelength = float(max(wavelength, 6.0))
        period = wavelength  # c = 1，所以周期在数值上等于波长
        sigma = max(float(n_cycles) * period / 2.0, 1.0) if n_cycles else 0.0
        entry = {
            "mode": mode,
            "i": i,
            "j": j,
            "wavelength": wavelength,
            "period": period,
            "omega": np.float32(2.0 * np.pi / period),
            "amplitude": np.float32(amplitude),
            "ramp": np.float32(max(ramp_periods * period, 1.0)),
            "sigma": np.float32(sigma),
            "t0": np.float32(3.0 * sigma),
        }
        self.sources.append(entry)
        return entry

    def set_source(self, mode="point", i=None, j=None, wavelength=100.0,
                   amplitude=1.0, ramp_periods=2.0, n_cycles=0):
        """清空所有源，只留一个（场景初始化用）。"""
        self.sources.clear()
        return self.add_source(mode, i, j, wavelength, amplitude, ramp_periods, n_cycles)

    def clear_sources(self):
        self.sources.clear()

    def remove_source_near(self, i, j, max_dist=60.0):
        """删掉离 (i, j) 最近的那个源，超出 max_dist 就不动。"""
        if not self.sources:
            return False
        distances = [
            (s["i"] - i) ** 2 + (s["j"] - j) ** 2 for s in self.sources
        ]
        k = int(np.argmin(distances))
        if distances[k] > max_dist**2:
            return False
        del self.sources[k]
        return True

    def set_wavelength(self, wavelength):
        """波长滑块变化时，同步更新所有源。"""
        wavelength = float(max(wavelength, 6.0))
        for s in self.sources:
            s["wavelength"] = wavelength
            s["period"] = wavelength
            s["omega"] = np.float32(2.0 * np.pi / wavelength)
            s["ramp"] = np.float32(max(2.0 * wavelength, 1.0))

    def set_source_gain(self, mode, gain):
        """调节某一类源的强弱（界面上的强度滑块）。"""
        self.source_gain[mode] = float(max(gain, 0.0))

    def _apply_source(self):
        if not self.sources:
            return
        t = float(self.t)
        for s in self.sources:
            envelope = min(1.0, t / float(s["ramp"]))
            if float(s["sigma"]) > 0.0:
                u = (t - float(s["t0"])) / float(s["sigma"])
                envelope *= float(np.exp(-u * u))
            amp = float(s["amplitude"]) * float(self.source_gain[s["mode"]])
            if s["mode"] == "line":
                # 整列同相叠加等效于一个 ny 元的相干阵列，不归一化的话
                # 辐射会比单个点源强几百倍，点源在画面上就彻底看不见了
                amp /= float(self.ny)
            value = np.float32(amp) * np.float32(np.sin(float(s["omega"]) * t)) * np.float32(envelope)
            if s["mode"] == "line":
                self.Ez[s["i"], :] += value
            else:
                self.Ez[s["i"], s["j"]] += value

    # ------------------------------------------------------------------ 推进
    def step(self, n=1):
        for _ in range(int(n)):
            self._step_once()
            self.t += self.dt

    def _step_once(self):
        dt = self.dt
        Ez, Hx, Hy = self.Ez, self.Hx, self.Hy
        b1, b2, b3, b4, b5 = (
            self._buf_ez_dy, self._buf_ez_dx,
            self._buf_hy_dx, self._buf_hx_dy, self._buf_scratch,
        )
        phx, phy, pex, pey = self.psi_hx, self.psi_hy, self.psi_ex, self.psi_ey
        p = self.pml

        # ---- 磁场推进半步：旋度作用在 Ez 上 ----
        np.subtract(Ez[:, 1:], Ez[:, :-1], out=b1)   # (nx, ny-1)，与 Hx 对齐
        np.subtract(Ez[1:, :], Ez[:-1, :], out=b2)   # (nx-1, ny)，与 Hy 对齐

        if p:
            # 辅助变量只在吸收层内非零，只更新边界带，中间一大片是白算
            by_e = self.pml_by[None, :-1]
            ay_e = self.pml_ay[None, :-1]
            for cols in (slice(0, p), slice(self.ny - p, self.ny)):
                sub = phx[:, cols]
                sub *= by_e[:, cols]
                sub += b1[:, cols] * ay_e[:, cols]
            bx_e = self.pml_bx[:-1, None]
            ax_e = self.pml_ax[:-1, None]
            for rows in (slice(0, p), slice(self.nx - p, self.nx)):
                sub = phy[rows, :]
                sub *= bx_e[rows, :]
                sub += b2[rows, :] * ax_e[rows, :]

        np.multiply(b1, dt, out=b1)
        Hx -= b1
        np.multiply(b2, dt, out=b2)
        Hy += b2
        if p:
            for cols in (slice(0, p), slice(self.ny - p, self.ny)):
                Hx[:, cols] -= dt * phx[:, cols]
            for rows in (slice(0, p), slice(self.nx - p, self.nx)):
                Hy[rows, :] += dt * phy[rows, :]

        # ---- 电场推进一整步：旋度作用在 H 上 ----
        np.subtract(Hy[1:, 1:-1], Hy[:-1, 1:-1], out=b3)
        np.subtract(Hx[1:-1, 1:], Hx[1:-1, :-1], out=b4)

        if p:
            bx_i = self.pml_bx[1:-1, None]
            ax_i = self.pml_ax[1:-1, None]
            by_i = self.pml_by[None, 1:-1]
            ay_i = self.pml_ay[None, 1:-1]
            for rows in (slice(0, p - 1), slice(self.nx - p - 1, self.nx - 2)):
                sub = pex[1:-1, 1:-1][rows, :]
                sub *= bx_i[rows, :]
                sub += b3[rows, :] * ax_i[rows, :]
            for cols in (slice(0, p - 1), slice(self.ny - p - 1, self.ny - 2)):
                sub = pey[1:-1, 1:-1][:, cols]
                sub *= by_i[:, cols]
                sub += b4[:, cols] * ay_i[:, cols]

        np.add(b3, pex[1:-1, 1:-1], out=b5)
        np.subtract(b5, b4, out=b5)
        np.subtract(b5, pey[1:-1, 1:-1], out=b5)
        np.multiply(b5, self.ce[1:-1, 1:-1], out=b5)
        Ez[1:-1, 1:-1] += b5

        if self.pec.any():
            Ez[self.pec] = 0.0

        self._apply_source()
        self.steps += 1

    def accumulate_ema(self, alpha=0.01):
        """把 |Ez|^2 送进一个指数滑动平均，用来显示稳态强度。"""
        self.ema *= np.float32(1.0 - alpha)
        self.ema += np.float32(alpha) * self.Ez * self.Ez

    def reset_fields(self, keep_medium=True):
        self.Ez.fill(0.0)
        self.Hx.fill(0.0)
        self.Hy.fill(0.0)
        self.ema.fill(0.0)
        self._zero_psi()
        self.steps = 0
        self.t = np.float32(0.0)
        if not keep_medium:
            self.reset_medium()

    # ------------------------------------------------------------------ 诊断
    def total_energy(self, interior_only=False):
        ez = self.Ez.astype(np.float64)
        hx = self.Hx.astype(np.float64)
        hy = self.Hy.astype(np.float64)
        density = self.eps.astype(np.float64) * ez**2
        total = 0.5 * density.sum() + 0.5 * (hx**2).sum() + 0.5 * (hy**2).sum()
        if interior_only and self.pml > 0:
            p = self.pml
            sub = 0.5 * density[p:-p, p:-p].sum()
            sub += 0.5 * (hx[p:-p, p:-p] ** 2).sum() + 0.5 * (hy[p:-p, p:-p] ** 2).sum()
            total = sub
        return float(total)


# --------------------------------------------------------------------- 自检
def _wave_speed(nx=250, ny=60, mx=4, my=2, steps=4000):
    """用矩形谐振腔的本征模式测相速度。

    Ez 在四壁上为零（理想导体），初值取解析模式 :math:`\\sin(k_x i)\\sin(k_y j)`
    时，场会以 :math:`\\omega = c\\sqrt{k_x^2+k_y^2}` 振荡。
    记录一点的时间序列做 FFT 取主频，再算 ``v = omega / k``。
    """
    sim = FDTD2D(nx, ny, pml=0, cfl=0.95)
    kx = mx * np.pi / (nx - 1)
    ky = my * np.pi / (ny - 1)
    ii = np.arange(nx)
    jj = np.arange(ny)
    sim.Ez[:, :] = np.sin(kx * ii)[:, None] * np.sin(ky * jj)[None, :]

    probe = []
    for _ in range(steps):
        sim.step(1)
        probe.append(float(sim.Ez[nx // 3, ny // 3]))
    probe = np.asarray(probe) - np.mean(probe)
    spec = np.abs(np.fft.rfft(probe))
    freqs = np.fft.rfftfreq(len(probe), d=float(sim.dt))
    idx = int(np.argmax(spec[1:]) + 1)
    omega = 2.0 * np.pi * freqs[idx]
    k = float(np.hypot(kx, ky))
    return float(omega / k)


def _energy_drift(steps=1500):
    """封闭无损腔里，蛙跳格式的总能量应当守恒。"""
    sim = FDTD2D(160, 160, pml=0, cfl=0.95)
    sim.Ez[70:90, 70:90] += np.float32(np.exp(
        -((np.arange(20)[:, None] - 10) ** 2 + (np.arange(20)[None, :] - 10) ** 2) / 12.0
    ))
    e0 = sim.total_energy()
    sim.step(steps)
    e1 = sim.total_energy()
    return (e1 - e0) / e0


def _pml_absorption(steps=900):
    """脉冲离开后，内部剩余能量应该衰减到接近零。"""
    sim = FDTD2D(240, 240, pml=20, cfl=0.95, pml_strength=2.5)
    sim.set_source("point", i=120, j=120, wavelength=24.0, amplitude=1.0, ramp_periods=1.0)
    peak = 0.0
    for _ in range(120):
        sim.step(1)
        peak = max(peak, sim.total_energy())
    sim.clear_sources()
    sim.step(steps)
    return sim.total_energy() / max(peak, 1e-12)


def _selftest():
    print("二维 FDTD 自检")
    print("-" * 46)

    v = _wave_speed()
    print(f"波速（真空，理论 1.0）      : {v:.4f}")

    drift = _energy_drift()
    print(f"能量相对漂移（1500 步）      : {drift:+.2%}")

    resid = _pml_absorption()
    print(f"PML 吸收后残余能量占比       : {resid:.2e}")


if __name__ == "__main__":
    import sys

    if "--selftest" in sys.argv:
        _selftest()
    else:
        print(__doc__)
