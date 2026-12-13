"""把 fdtd_frame.py + fdtd_core.py 打包成 Windows 可执行文件夹。

用法（务必用项目自带的 .venv，里面的 PySide6 / pyqtgraph 版本是配好的）::

    .venv\\Scripts\\python.exe build_exe\\build_exe.py

产物::

    dist\\FDTD电磁波传播\\FDTD电磁波传播.exe

为什么是 --onedir 而不是 --onefile：
  单文件版每次启动都要把 100MB 左右的 Qt 库解压到临时目录，冷启动 3~8 秒；
  文件夹版启动不到 1 秒。分发时把整个 dist\\FDTD电磁波传播 目录压缩成 zip 即可。
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # build_exe/
ROOT = HERE.parent                              # 项目根目录
ENTRY = ROOT / "fdtd_frame.py"
ICON = HERE / "icon.ico"
SPEC_DIR = HERE
BUILD_DIR = ROOT / "build"
DIST_DIR = ROOT / "dist"
APP_NAME = "FDTD电磁波传播"

# 只用到 QtCore / QtGui / QtWidgets + pyqtgraph 的 2D 绘图。
# 下面这些 Qt 模块一个都不会被 import，排除掉能把体积从 300MB+ 压到 100MB 以内。
EXCLUDES = [
    # 浏览器内核，最占地方（~120MB），本项目完全不用
    "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets",
    "PySide6.QtWebEngineQuick", "PySide6.QtWebChannel", "PySide6.QtWebSockets",
    # QML / Quick / 3D
    "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtQuickWidgets",
    "PySide6.QtQuickControls2", "PySide6.QtQuick3D", "PySide6.Qt3DCore",
    "PySide6.Qt3DRender", "PySide6.Qt3DInput", "PySide6.Qt3DLogic",
    "PySide6.Qt3DAnimation", "PySide6.Qt3DExtras",
    "PySide6.QtGraphs", "PySide6.QtGraphsWidgets", "PySide6.QtDataVisualization",
    "PySide6.QtCharts", "PySide6.QtStateMachine",
    # 音视频 / PDF / 蓝牙 / 定位 / 传感器
    "PySide6.QtMultimedia", "PySide6.QtMultimediaWidgets", "PySide6.QtPdf",
    "PySide6.QtPdfWidgets", "PySide6.QtBluetooth", "PySide6.QtNfc",
    "PySide6.QtPositioning", "PySide6.QtLocation", "PySide6.QtSensors",
    "PySide6.QtSerialBus", "PySide6.QtSerialPort", "PySide6.QtRemoteObjects",
    "PySide6.QtScxml", "PySide6.QtTextToSpeech", "PySide6.QtHelp",
    "PySide6.QtDesigner", "PySide6.QtUiTools", "PySide6.QtTest",
    "PySide6.QtSql", "PySide6.QtNetworkAuth", "PySide6.QtHttpServer",
    # 打包时才会用到的工具模块
    "PySide6.scripts", "PySide6.include", "PySide6.typesystems",
    # 其它可能被误拉进来的科学计算 / 绘图栈（本环境里本来也没装）
    "matplotlib", "scipy", "pandas", "PIL", "IPython", "tkinter",
    "notebook", "jupyter", "pytest", "setuptools", "pip",
]


def main() -> int:
    if not ENTRY.is_file():
        print(f"[错误] 找不到入口文件: {ENTRY}")
        return 1
    if not ICON.is_file():
        print(f"[错误] 找不到图标: {ICON}（可先运行 build_exe/make_icon.py）")
        return 1
    if sys.prefix == sys.base_prefix:
        print("[提示] 当前不在虚拟环境里；若报找不到 PySide6，请改用 .venv\\Scripts\\python.exe。")
    try:
        import PyInstaller  # noqa: F401
    except ImportError:
        print("[错误] 当前 Python 没装 PyInstaller：\n"
              f'  "{sys.executable}" -m pip install pyinstaller')
        return 1

    # 每次重建都清干净，避免上次的 DLL 残留造成“新旧混装”式崩溃
    for d in (BUILD_DIR, DIST_DIR / APP_NAME):
        if d.exists():
            print(f"[清理] {d}")
            shutil.rmtree(d, ignore_errors=True)

    cmd = [
        sys.executable, "-m", "PyInstaller",
        "--noconfirm", "--clean",
        "--onedir",
        "--windowed",                      # 不弹控制台窗口
        "--name", APP_NAME,
        "--icon", str(ICON),
        "--distpath", str(DIST_DIR),
        "--workpath", str(BUILD_DIR),
        "--specpath", str(SPEC_DIR),
        "--paths", str(ROOT),              # 保证 import fdtd_core 能找到
        "--hidden-import", "pyqtgraph",
    ]
    for mod in EXCLUDES:
        cmd += ["--exclude-module", mod]
    cmd.append(str(ENTRY))

    print("[执行]", " ".join(f'"{c}"' if " " in c else c for c in cmd))
    proc = subprocess.run(cmd, cwd=str(ROOT))
    if proc.returncode != 0:
        print(f"[失败] PyInstaller 返回 {proc.returncode}")
        return proc.returncode

    exe = DIST_DIR / APP_NAME / f"{APP_NAME}.exe"
    if not exe.is_file():
        print(f"[失败] 没有生成 {exe}")
        return 1

    size_mb = sum(f.stat().st_size for f in exe.parent.rglob("*") if f.is_file()) / 1e6
    print("\n" + "=" * 60)
    print(f"[完成] {exe}")
    print(f"[大小] 整个文件夹 {size_mb:.1f} MB")
    print("[提示] 分发时把该文件夹整个打包成 zip，不要只拷 exe。")
    print("=" * 60)
    return 0


if __name__ == "__main__":
    sys.exit(main())
