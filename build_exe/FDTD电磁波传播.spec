# -*- mode: python ; coding: utf-8 -*-


a = Analysis(
    ['F:/计算物理期末大作业/新建文件夹/PhysicalSimulation/fdtd_frame.py'],
    pathex=['F:/计算物理期末大作业/新建文件夹/PhysicalSimulation'],
    binaries=[],
    datas=[],
    hiddenimports=['pyqtgraph'],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['PySide6.QtWebEngineCore', 'PySide6.QtWebEngineWidgets', 'PySide6.QtWebEngineQuick', 'PySide6.QtWebChannel', 'PySide6.QtWebSockets', 'PySide6.QtQml', 'PySide6.QtQuick', 'PySide6.QtQuickWidgets', 'PySide6.QtQuickControls2', 'PySide6.QtQuick3D', 'PySide6.Qt3DCore', 'PySide6.Qt3DRender', 'PySide6.Qt3DInput', 'PySide6.Qt3DLogic', 'PySide6.Qt3DAnimation', 'PySide6.Qt3DExtras', 'PySide6.QtGraphs', 'PySide6.QtGraphsWidgets', 'PySide6.QtDataVisualization', 'PySide6.QtCharts', 'PySide6.QtStateMachine', 'PySide6.QtMultimedia', 'PySide6.QtMultimediaWidgets', 'PySide6.QtPdf', 'PySide6.QtPdfWidgets', 'PySide6.QtBluetooth', 'PySide6.QtNfc', 'PySide6.QtPositioning', 'PySide6.QtLocation', 'PySide6.QtSensors', 'PySide6.QtSerialBus', 'PySide6.QtSerialPort', 'PySide6.QtRemoteObjects', 'PySide6.QtScxml', 'PySide6.QtTextToSpeech', 'PySide6.QtHelp', 'PySide6.QtDesigner', 'PySide6.QtUiTools', 'PySide6.QtTest', 'PySide6.QtSql', 'PySide6.QtNetworkAuth', 'PySide6.QtHttpServer', 'PySide6.scripts', 'PySide6.include', 'PySide6.typesystems', 'matplotlib', 'scipy', 'pandas', 'PIL', 'IPython', 'tkinter', 'notebook', 'jupyter', 'pytest', 'setuptools', 'pip'],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='FDTD电磁波传播',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon=['F:/计算物理期末大作业/新建文件夹/PhysicalSimulation/build_exe/icon.ico'],
)
coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='FDTD电磁波传播',
)
