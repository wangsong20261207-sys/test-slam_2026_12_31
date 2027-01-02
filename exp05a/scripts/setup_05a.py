"""Prepare a fresh, isolated exp04a tree with read-only history tracing."""
import difflib,hashlib,zipfile,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
def run(base):
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    bundle=HERE/'inputs/Gemini_Ubuntu_04A_snapshot.zip'
    assert sha(bundle.read_bytes())=="c4dc9d5433d13ad898910b26432c854e89e34b1328ddaaa27f541a63950d6861"
    base.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(bundle) as z:z.extractall(base)
    subprocess.run([sys.executable,'-B','prepare_exp03.py'],cwd=base,check=True)
    src=base/'prepared/catkin_ws/src/FAST_LIO'
    patch=HERE/'inputs/exp04a_first_lin_snapshot.patch'
    for args in (['--check'],[],['--reverse','--check']):
        subprocess.run(['git','-c','core.autocrlf=false','apply',*args,str(patch)],cwd=src,check=True)
    rows=(HERE/'inputs/exp04a_post_patch.sha256').read_text().splitlines()
    for k in rows:assert sha((src/k[66:]).read_bytes())==k[:64],k
    origin=src/'src/laserMapping.cpp'
    old=origin.read_bytes().decode()
    t=old
    edits=[
    ('void map_incremental()', '#include "history05.hpp"\n\nvoid map_incremental()'),
    ('    add_point_size = ikdtree.Add_Points(PointToAdd, true);',
    '    exp05::offered(2, processed_scan_seq, PointToAdd);\n    exp05::offered(3, processed_scan_seq, PointNoNeedDownsample);\n    add_point_size = ikdtree.Add_Points(PointToAdd, true);'),
    ('    if (effct_feat_num < 1)','    exp05::capture(processed_scan_seq, ekfom_data.row_down_idx, feats_down_world->points, Nearest_Points);\n    if (effct_feat_num < 1)'),
    ('        kf.last_first_lin_snap.capture_enabled = true;', '        kf.last_first_lin_snap.capture_enabled = true;\n        exp05::open_trace(snapshot_bin_path);'),
    ('                    ikdtree.Build(feats_down_world->points);','                    exp05::offered(1, processed_scan_seq, feats_down_world->points);\n                    ikdtree.Build(feats_down_world->points);'),
    ('            kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);','            exp05::pending = exp05::sink.is_open();\n            kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);'),
    ('    if (fout_snap.is_open()) { fout_snap.flush(); fout_snap.close(); }','    if (fout_snap.is_open()) { fout_snap.flush(); fout_snap.close(); }\n    if (exp05::sink.is_open()) exp05::sink.close();')]
    for k,v in edits:
        assert t.count(k)==1,k
        t=t.replace(k,v)
    header=(HERE/'history05.hpp').read_bytes()
    (src/'src/history05.hpp').write_bytes(header)
    origin.write_bytes(t.encode())
    changes=''.join(difflib.unified_diff(old.splitlines(True),t.splitlines(True),'a/src/laserMapping.cpp','b/src/laserMapping.cpp'))
    changes+=''.join(difflib.unified_diff([],header.decode().splitlines(True),'/dev/null','b/src/history05.hpp'))
    wd=base/'work_diag'
    wd.mkdir(exist_ok=True)
    (wd/'exp05a_trace.patch').write_bytes(changes.encode())
    subprocess.run(['git','-c','core.autocrlf=false','apply','--check','--reverse',str(wd/'exp05a_trace.patch')],cwd=src,check=True)
    paths=[k[66:] for k in rows]+['src/history05.hpp']
    report=''.join(sha((src/k).read_bytes())+'  '+k+'\n' for k in paths)
    (wd/'exp05a_post_patch.sha256').write_bytes(report.encode())
    for name in ['build.sh','replay.sh','make_smoke_bag.py']:
        (base/name).write_bytes((HERE/'inputs'/name).read_bytes())
    print('PATCH_CHECK_OK',report)
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
