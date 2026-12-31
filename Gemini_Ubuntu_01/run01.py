"""Run the public fixture and a paired alignment check. No ROS, no network."""
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / '07_results'


def store(name, data):
    (OUT / name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def preflight():
    OUT.mkdir(exist_ok=True)
    info = dict(os=platform.system(), arch=platform.machine(), python=platform.python_version(),
                cpu_visible=os.cpu_count(), free_bytes=shutil.disk_usage(ROOT).free,
                ros_noetic_setup=Path('/opt/ros/noetic/setup.bash').is_file(),
                in_path={cmd: bool(shutil.which(cmd)) for cmd in
                         ('bash', 'git', 'cmake', 'g++', 'catkin_make', 'rosbag', 'docker', 'podman')})
    for f in ('/etc/os-release', '/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/cpu.max'):
        if not Path(f).is_file():
            continue
        try:
            raw = Path(f).read_text(encoding='utf-8').strip()
            info[f] = ([s for s in raw.splitlines() if s.startswith(('ID=', 'VERSION_ID='))]
                       if f.endswith('release') else raw[:70])
        except OSError:
            info[f] = 'unreadable'
    for pkg in ('numpy', 'scipy', 'matplotlib'):
        try:
            info[pkg] = __import__(pkg).__version__
        except Exception as e:
            info[pkg] = None
            info[pkg + '_import_error'] = type(e).__name__
    store('environment.json', info)
    print(json.dumps(info, indent=2), flush=True)
    if not __debug__:
        raise RuntimeError('Enable Python assertions. Remove -O and unset PYTHONOPTIMIZE.')
    if not info['numpy'] or not info['scipy']:
        raise SystemExit('Need NumPy and SciPy. See TASK_01.md. No scores computed.')
    for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        want, name = line.split('  ',1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != want:
            raise RuntimeError('File differs from the archive: '+name)


def main():
    preflight()
    import numpy as np
    from scipy.stats import chi2
    sys.path.insert(0, str(ROOT/'06_experiments'))
    import score_fixture as sc
    sc.main()
    inputs = sc.read_inputs()
    est, ref, p, t, R = inputs
    s, u = est[:,0], ref[:,0]
    j = np.searchsorted(u,s)
    gaps = np.minimum(s-u[j-1],u[j]-s)
    use = gaps <= .010
    stamps = s[use][100:]
    if len(stamps) == 0:
        raise ValueError('Empty evaluation set')
    g = np.hstack((R.T, sc.skew(-R.T@t) @ R.T))
    pc = g @ p[use][100:] @ g.T
    sigma = np.sqrt(np.trace(pc,axis1=1,axis2=2))
    out = dict(scope='Saved estimates only. Paired alignment sensitivity, not a sensor replay.',
               estimate_rows=len(s), within_10ms=int(use.sum()),
               dropped_over_10ms=[dict(row_1based=int(i+1),gap_ms=float(gaps[i]*1000))
                                  for i in np.flatnonzero(~use)],
               paired_timestamps_match=True, start_s=float(stamps[0]),end_s=float(stamps[-1]),
               predicted_rms_m=float(np.sqrt(np.mean(sigma**2))), results={})
    cols = dict(stamp_s=stamps, sqrt_trace_P_m=sigma)
    for direct in (True, False):
        for fit in (None,100):
            label = ('position' if direct else 'pose_log') + ('_all' if fit is None else '_prefix100')
            _, data, q, b = sc.score(*inputs,fit_count=fit,direct=direct)
            if fit is None:
                data = {k:v[100:] for k,v in data.items()}
            np.testing.assert_array_equal(stamps,data['timestamp'])
            err, d, nll = data['position_error_m'], data['nees'], data['log_score_translation']
            hits = d <= chi2.ppf(.90,3)
            out['results'][label] = dict(n=len(d), fit_count=int(use.sum()) if fit is None else fit,
                rmse_m=float(np.sqrt(np.mean(err**2))), median_nees=float(np.median(d)),
                k=float(np.median(d)/chi2.ppf(.5,3)), hits90=int(hits.sum()),
                cov90=float(hits.mean()), mean_LogS_nats=float(nll.mean()),
                R=q.tolist(), t_m=b.tolist())
            if direct:
                cols[label+'_err_m'] = err
            cols[label+'_nees'] = d
            cols[label+'_logS_nats'] = nll
    store('paired.json',out)
    with (OUT/'paired.csv').open('w',newline='',encoding='utf-8') as f:
        wr = csv.writer(f)
        wr.writerow(list(cols))
        wr.writerows(zip(*cols.values()))
    print('01_BASELINE_OK',out['within_10ms'],'matched;',len(stamps),'paired')


if __name__ == '__main__':
    main()
