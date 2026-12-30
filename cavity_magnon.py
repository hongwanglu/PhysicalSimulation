"""腔磁振子 Kerr 稳态响应与双模线性稳定性（占政诚、李俊成，论文第 3 节）。"""

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class KerrModel:
    """采用论文表 1 的无量纲参数。"""

    delta_m: float = -2.0
    kerr: float = 1.0
    g: float = 0.5
    delta_c: float = 2.0
    kappa: float = 0.5
    gamma_m: float = 0.2

    @property
    def coupling(self):
        return self.g**2 / (self.delta_c**2 + (self.kappa / 2)**2)

    @property
    def detuning(self):
        return self.delta_m - self.coupling * self.delta_c

    @property
    def linewidth(self):
        return self.gamma_m + self.coupling * self.kappa

    def response(self, x):
        """以磁子强度 x = |B|² 为参数，直接计算驱动功率 P。"""
        return x * ((self.detuning + 2 * self.kerr * x)**2 + (self.linewidth / 2)**2)

    def turning_points(self):
        """按 x 递增返回折叠点强度，临界合并时仅返回一个。"""
        d, k = self.detuning, self.kerr
        disc = 4 * d**2 - 3 * self.linewidth**2
        if k * d >= 0 or disc < -1e-12:
            return ()
        center = -d / (3 * k)
        if abs(disc) <= 1e-12:
            return (center,)
        offset = sqrt(disc) / (12 * abs(k))
        return center - offset, center + offset

    def roots(self, power):
        """分单调区间求解，折叠处的重根只计一次。"""
        if power < 0:
            raise ValueError("驱动功率不能为负")
        # P >= x Γ_eff²/4，故最后一个区间必有有限上界。
        turns = self.turning_points()
        upper = max(1 + 4 * power / self.linewidth**2, 1 + max(turns, default=0))
        edges = (0.0, *turns, upper)
        result = []
        for left, right in zip(edges, edges[1:]):
            a = self.response(left) - power
            b = self.response(right) - power
            if abs(a) <= 1e-13:
                result.append(left)
            elif abs(b) > 1e-13 and a * b < 0:
                result.append(brentq(lambda x: self.response(x) - power, left, right))
        return np.array(result)

    def growth_rate(self, x):
        """双模 Jacobian 最大本征值实部。两个模同时转相使稳态 B 为实数，
        相似变换保持本征值不变。支持一次计算整条曲线。
        """
        x = np.asarray(x)
        c, m, g = self.delta_c, self.delta_m, self.g
        a, b = -self.kappa / 2, -self.gamma_m / 2
        jac = np.empty(x.shape + (4, 4))
        jac[...] = [[a, c, 0, g], [-c, a, -g, 0],
                    [0, g, b, m], [-g, 0, -m, b]]
        jac[..., 2, 3] += 2 * self.kerr * x
        jac[..., 3, 2] -= 6 * self.kerr * x
        return np.linalg.eigvals(jac).real.max(axis=-1)


if __name__ == "__main__":
    import sys
    from PySide6.QtWidgets import QApplication
    from ui.cavity_magnon_ui import KerrFrame

    app = QApplication(sys.argv)
    frame = KerrFrame()
    frame.resize(960, 650)
    frame.show()
    sys.exit(app.exec())
