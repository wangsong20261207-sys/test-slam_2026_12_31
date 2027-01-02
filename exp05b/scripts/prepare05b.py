"""Recover exactly the archived exp05a probe input, with no changes to the git checkout."""
from pathlib import Path
from urllib.request import Request, urlopen
import argparse, hashlib, os, subprocess, tempfile, zipfile
BASE=Path(__file__).resolve().parent
DEST=BASE/'inputs'/'probe_inputs.zip'
REV='2809d1bbd442a63f5cbfd27cb541abbf3facc6ff'
REPO='wangsong20261207-sys/test-slam_2026_12_31'
KEY='exp05a/results/probe_inputs.zip'
SIZE=13615297
SHA='3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0'
def valid(b):
    return len(b)==SIZE and hashlib.sha256(b).hexdigest()==SHA
def read_file(path):
    with Path(path).open('rb') as f:
        return f.read(SIZE+1)
def from_archive(path):
    with zipfile.ZipFile(path) as z:
        names=[x for x in z.infolist() if (x.filename==KEY or x.filename.endswith('/'+KEY)) and x.file_size==SIZE]
        if len(names)!=1:raise ValueError('missing or ambiguous archive entry')
        return z.read(names[0])
def git(repo):
    return subprocess.run(['git','-C',str(repo),'cat-file','blob',REV+':'+KEY],
            check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=60).stdout
def web(url,accept):
    req=Request(url,headers={'User-Agent':'exp05b-input-loader','Accept':accept})
    with urlopen(req,timeout=60) as f:return f.read(SIZE+1)
def candidates(a):
    if a.probe:yield 'previous-run file',lambda:read_file(a.probe)
    if a.archive:yield 'exp05a archive',lambda:from_archive(a.archive)
    if a.repo:
        yield 'local git '+REV[:7],lambda:git(a.repo)
        yield 'local exp05a results',lambda:read_file(Path(a.repo)/KEY)
    if not a.offline:
        yield 'pinned GitHub API',lambda:web('https://api.github.com/repos/'+REPO+'/contents/'+KEY+'?ref='+REV,'application/vnd.github.raw+json')
        yield 'pinned GitHub raw',lambda:web('https://raw.githubusercontent.com/'+REPO+'/'+REV+'/'+KEY,'application/octet-stream')
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--probe',default=os.getenv('EXP05A_PROBE'),help='path to exp05a traced/probe_inputs.zip')
    ap.add_argument('--repo',default=os.getenv('EXP05A_REPO'),help='existing repository root, read only')
    ap.add_argument('--archive',help='GitHub archive or exp05a results ZIP')
    ap.add_argument('--offline',action='store_true',help='no network access')
    a=ap.parse_args()
    if DEST.exists():
        if valid(read_file(DEST)):
            print('READY already verified',SHA);return
        raise SystemExit('Existing inputs/probe_inputs.zip has a different hash. Preserved it. Use a fresh task directory.')
    for label,load in candidates(a):
        try:
            data=load()
        except (OSError,subprocess.SubprocessError,ValueError,zipfile.BadZipFile) as exc:
            print('UNAVAILABLE',label,type(exc).__name__,flush=True);continue
        if not valid(data):
            print('REJECTED',label,'unexpected size or SHA-256',flush=True);continue
        with tempfile.NamedTemporaryFile(dir=DEST.parent,delete=False) as f:
            tmp=Path(f.name)
            f.write(data)
        try:
            if not valid(read_file(tmp)):raise RuntimeError('staging verification failed')
            os.replace(tmp,DEST)
        finally:
            if tmp.exists():tmp.unlink()
        print('READY',label,SIZE,SHA);return
    raise SystemExit('No verified input. Retry with --repo /path/to/checkout or --probe /path/to/exp05a_run/traced/probe_inputs.zip. Do not bypass the hash check.')
if __name__=='__main__':main()
