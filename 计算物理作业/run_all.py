#!/usr/bin/env python3
"""分别运行 8 份作业并保存日志；任意失败则退出码非零。"""
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from datetime import datetime,timezone
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy
import scipy
import matplotlib
import PIL

ROOT=Path(__file__).resolve().parent
TASKS=['求π','多项式拟合','物理场可视化','带电圆环','万有引力轨道','FFT','热传导与弦振动','钉板随机模拟']


def main():
    env=os.environ.copy();env.update(MPLBACKEND='Agg',PYTHONUTF8='1')
    report={'started_at_utc':datetime.now(timezone.utc).isoformat(),
            'platform':platform.platform(),'system':platform.system(),'python':sys.version,
            'packages':{'numpy':numpy.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__,'Pillow':PIL.__version__},'tasks':[]}
    for task in TASKS:
        folder=ROOT/task;(folder/'results').mkdir(exist_ok=True)
        start=time.perf_counter()
        result=subprocess.run([sys.executable,str(folder/'main.py')],cwd=folder,env=env,
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding='utf-8',errors='replace')
        (folder/'results'/'run.log').write_text(result.stdout,encoding='utf-8')
        standalone=[]
        scripts={'求π':['leibniz.py','euler.py','ramanujan.py'],'FFT':['my_fft.py']}.get(task,[])
        standalone_logs=[]
        for script in scripts:
            run=subprocess.run([sys.executable,str(folder/script)],cwd=folder,env=env,
                               stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding='utf-8',errors='replace')
            standalone.append({'script':script,'exit_code':run.returncode})
            standalone_logs.append(f'=== {script} (exit {run.returncode}) ===\n{run.stdout}')
        if scripts:
            (folder/'results'/'standalone_run.log').write_text('\n'.join(standalone_logs),encoding='utf-8')
        checks_file=folder/'results'/'checks.json'
        checks=json.loads(checks_file.read_text(encoding='utf-8')) if result.returncode==0 and checks_file.exists() else {}
        success=result.returncode==0 and bool(checks) and all(checks.values()) and all(s['exit_code']==0 for s in standalone)
        report['tasks'].append({'folder':task,'exit_code':result.returncode,'seconds':time.perf_counter()-start,'passed':success,'checks':checks,'standalone':standalone})
        print(f'[{"PASS" if success else "FAIL"}] {task} ({report["tasks"][-1]["seconds"]:.2f}s)',flush=True)
        if not success:print(result.stdout,flush=True)
    report['all_passed']=all(t['passed'] for t in report['tasks'])
    # 以操作系统命名，保留 Windows 预检与真实 Linux 运行的区别。
    (ROOT/f'run_report_{platform.system().lower()}.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    return 0 if report['all_passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
