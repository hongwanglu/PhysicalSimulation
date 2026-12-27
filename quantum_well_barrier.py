"""一维波包与定态。自然单位 ħ = m = 1。直接运行可启动桌面演示。"""
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh_tridiagonal

# V0、全宽、初始中心、振幅宽度、中心波数
WELLS = {"B  深势阱": (1000, 4, .5, .25, 0),
         "A  浅势阱": (3, 4, .5, .25, 0),
         "C  窄波包": (1000, 4, .5, .05, 0),
         "对照 · 中心初态": (1000, 4, 0, .25, 0)}
BARRIERS = {"03  向右入射": (10, .2, -6, .25, 3),
            "02  零中心动量": (10, .2, -6, .25, 0)}
X = np.linspace(-10, 10, 1000)
DX = X[1] - X[0]


@lru_cache(maxsize=6)
def spectrum(barrier, height, width):
    inside = abs(X) < width / 2
    potential = height * (inside if barrier else ~inside)
    # 同原程序，势阱限于束缚态，势垒限于最低 50 态。用三对角形式求同一矩阵。
    select = dict(select="i", select_range=(0, 49)) if barrier else dict(
        select="v", select_range=(-1., np.nextafter(float(height), -np.inf)))
    energy, phi = eigh_tridiagonal(1 / DX**2 + potential,
                                    np.full(X.size - 1, -.5 / DX**2), **select)
    return energy, np.ascontiguousarray(phi.T / np.sqrt(DX))


class Packet:
    def __init__(self, barrier, height, width, x0, sigma, k0):
        self.barrier, self.height, self.width = barrier, height, width
        self.energy, self.phi = spectrum(barrier, height, width)
        u = np.exp(-.5 * ((X - x0) / sigma)**2 + 1j * k0 * (X - x0))
        u /= np.sqrt(DX * np.vdot(u, u).real)
        self.c = DX * np.einsum("ij,j->i", self.phi, u)
        self.weight = np.vdot(self.c, self.c).real
        self.regions = (X <= -width/2, abs(X) < width/2, X >= width/2)

    def at(self, t):
        return np.einsum("i,ij->j", self.c * np.exp(-1j * self.energy * t), self.phi)

    def stats(self, psi):
        rho = abs(psi)**2
        return [DX * rho[m].sum() for m in self.regions]


@lru_cache(maxsize=2)
def stationary(finite):
    if not finite:
        x = np.linspace(0, 1, 721)
        n = np.arange(1, 7)
        return x, n**2 * np.pi**2 / 2, np.sqrt(2) * np.sin(np.pi * n[:, None] * x)
    # 论文图 7。保留阱外尾部，按 x=0.16 的符号固定各实本征态的相位。
    h = .02
    x = np.arange(-500, 601) * h
    v = np.where((x[1:-1] > 0) & (x[1:-1] < 2), -10., 0.)
    energy, b = eigh_tridiagonal(1/h**2 + v, np.full(len(v)-1, -.5/h**2),
                                 select="i", select_range=(0, 2))
    phi = np.pad(b.T, ((0, 0), (1, 1))) / np.sqrt(h)
    phi *= np.sign(phi[:, 508:509])
    return x, energy, phi


class Modes:
    def __init__(self, finite, weights, phases):
        x, e, phi = stationary(finite)
        self.finite = finite
        w = np.array(weights[:len(e)], float)
        self.ids = np.flatnonzero(w > 0)
        if not len(self.ids):
            raise ValueError("至少选择一个非零分量")
        self.energy = e[self.ids]
        self.period = 5. if finite else 2*np.pi / e[0]
        self.c = np.sqrt(w[self.ids]/w.sum()) * np.exp(1j*np.deg2rad(np.array(phases)[self.ids]))
        # 有限阱只裁剪显示范围，不改变归一化及计算边界。
        view = (x >= -.6) & (x <= 2.6) if finite else slice(None)
        self.x, self.phi = x[view], phi[self.ids][:, view]
        self.bound = np.max(np.sum(abs(self.c[:, None] * self.phi), axis=0))
        self.states = np.minimum(1, abs(self.c))**2

    def at(self, t):
        return (self.c * np.exp(-1j*self.energy*t))[:, None] * self.phi


if __name__ == "__main__":
    import sys
    sys.modules["quantum_well_barrier"] = sys.modules[__name__]
    from ui.quantum_well_barrier_frame import run
    run()
