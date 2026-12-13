# 打包说明（FDTD → Windows exe）

把 `fdtd_frame.py` + `fdtd_core.py` 打成一个免安装的 Windows 程序。

## 产物

```
dist/FDTD电磁波传播/
├── FDTD电磁波传播.exe      ← 双击这个
├── 使用说明.txt
└── _internal/              ← 350 个文件，149 MB，必须跟着 exe 一起走
```

体积 154.6 MB，启动约 0.3 s。实测 400×400 网格、PML 20 层、4 步/帧下约 **97 fps**。

## 重建

```powershell
cd F:\计算物理期末大作业\新建文件夹\PhysicalSimulation
.venv\Scripts\python.exe build_exe\build_exe.py
```

脚本会先删掉旧的 `build/` 和 `dist/FDTD电磁波传播/`，再重新分析、打包。

## 为什么是 onedir 而不是 onefile

| | onedir（当前方案） | onefile |
|---|---|---|
| 启动 | ~0.3 s | 3~8 s（每次都要把 150 MB 解压到临时目录） |
| 分发 | 整个文件夹打包成 zip | 单个 exe |
| 抗误操作 | 少 `_internal` 就静默闪退 | 不存在这个问题 |

选 onedir 是因为做课堂演示时启动快更重要。

## 环境备注（重要）

项目的 `.venv` 里原本**没有** PyInstaller，而 `pip install` 在本机卡在 TLS 握手
（`curl` 报 `schannel: AcquireCredentialsHandle failed: SEC_E_NO_CREDENTIALS`）。
所以是从系统 Python 的用户级 site-packages 离线复制进来的：

- 来源：`%APPDATA%\Python\Python312\site-packages`
- 复制项：`PyInstaller`、`_pyinstaller_hooks_contrib`、`altgraph`、`win32ctypes`、
  `ordlookup`、`packaging`、`setuptools`、`pefile.py` 及对应 `.dist-info`
- 版本：PyInstaller 6.22.0 + hooks-contrib 2026.6，与 `.venv` 的 Python 3.12.6 匹配

如果以后要正常安装，直接：

```powershell
.venv\Scripts\python.exe -m pip install pyinstaller
```

能连通 PyPI 时它会正常覆盖这套手动复制。

## 裁剪了什么

`build_exe.py` 里排除了用不到的 Qt 模块（WebEngine、Quick/QML、3D、Multimedia、
Pdf、Charts、Sql、Test 等）。未裁剪时约 300 MB+，裁剪后 154.6 MB。

## 图标

`icon.ico` 由 `fig/electrodynamics_icon.png`（96×96）生成，用 `make_icon.py` 重做：

```powershell
python build_exe\make_icon.py
```

## 自检

`smoke_test.py` 用 offscreen 模式把界面的所有代码路径跑一遍（5 个场景、3 形状 ×
实心/空心 × 介质/墙壁、撤销、重叠规则、增删源、滑块极值、显示模式），抓 Python 异常：

```powershell
.venv\Scripts\python.exe build_exe\smoke_test.py
```
