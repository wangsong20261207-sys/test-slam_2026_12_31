"""Score three actual exp03 replays or check the frozen baseline with --self-test.
Does not run the estimator. Metres, fixed first-LiDAR time, base-origin position residual.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"
PRE = json.loads((IN/"pre_registration.json").read_text())
T0 = PRE["input_selection"]["t_lidar_first_header_s"]
TI = np.array(json.loads((IN/"frames.json").read_text())["T_IB"])
GT = np.loadtxt(IN/"gt-tum.txt")
MED,HI = chi2.ppf([.5,.9],3)


def read_run(path, archived=False):
    def get(n):
        return gzip.decompress((path/(n+".gz")).read_bytes()) if archived else (path/n).read_bytes()
    meta=json.loads((path/"replay_meta.json").read_text())
    assert meta["fastlio_exit_code"] == meta["bag_to_square_rc"] == 0
    for name, key in [("telemetry.csv","telemetry_csv"),("traj.SQUARE","square"),("belief_odom.csv","belief_odom_csv")]:
        assert hashlib.sha256(get(name)).hexdigest() == meta[key+"_sha256"], name
    def rows(n):
        return list(csv.DictReader(io.StringIO(get(n).decode())))
    tel=rows("telemetry.csv")
    assert len(tel)==meta["scans_sent"]==meta["ack_count"]==3123 and meta["imu_sent"]==124651
    assert all(int(row["scan_seq"])==i for i,row in enumerate(tel))
    pub=[v for v in tel if int(v["published"])]
    pairs=rows("belief_odom.csv")
    data=np.loadtxt(io.BytesIO(get("traj.SQUARE")))
    assert len(pub)==len(data)==len(pairs)
    ns=np.array([int(r["stamp_ns"]) for r in pairs],dtype=np.int64)
    assert np.all(np.diff(ns)>0)
    np.testing.assert_allclose(ns/1e9, data[:,0], rtol=0,atol=5e-7)
    np.testing.assert_allclose(ns/1e9,[float(v["lidar_end_time_s"]) for v in pub],rtol=0,atol=5e-7)
    success=np.array([r["updated_ok"]=="1" and r["status"]=="OK" for r in pub])
    m={int(ns[i]):i for i in np.flatnonzero(success)}
    lat=np.array([float(r["t_total_node_ms"]) for r in pub])
    total=lat+np.array([float(r["t_preprocess_ms"]) for r in pub])
    summary=dict(sent=len(tel),published=len(pub),valid=len(m),
         no_writeback=sum(v["status"].startswith("UPDATE_FAILED") for v in tel),
         at_limit=sum(v["updated_ok"]=="1" and v["converged"]=="0" for v in pub),
         node_ms_p50_p95=np.percentile(lat,[50,95]).tolist(),
         pre_plus_node_ms_p50_p95=np.percentile(total,[50,95]).tolist(),
         wall_s=meta["wall_replay_s"], matching_archived_square=meta["square_sha256"]==
         "4c046ec11a4ce88e2dba155090cf7592d42afb8e612cfde07ef9b02464f2e2bd")
    return meta, data, tel, pub, m, summary


def transformed(data):
    U=Rotation.from_quat(data[:,4:8]).as_matrix()
    t=TI[:3,3]
    x=data[:,1:4]+U@t
    P=np.empty((len(data),6,6))
    i,j=np.tril_indices(6)
    P[:,i,j]=P[:,j,i]=data[:,8:]
    np.linalg.cholesky(P)
    H=np.concatenate((U,U@np.cross(np.eye(3),t).T),axis=2)
    return x,H@P@H.transpose(0,2,1)


def align(x,y):
    u,v=x.mean(0),y.mean(0)
    q=Rotation.align_vectors(y-v,x-u)[0].as_matrix()
    return q,v-q@u


def run(inputs, out=None):
    common=sorted(set.intersection(*(set(r[4]) for r in inputs.values())))
    t=np.array(common,dtype=np.int64)*1e-9
    i=np.clip(GT[:,0].searchsorted(t),1,len(GT)-1)
    inside=(t>=GT[0,0]) & (t<=GT[-1,0])
    dt=GT[i,0]-GT[i-1,0]
    j=np.where(t-GT[i-1,0]<=GT[i,0]-t,i-1,i)
    nn=inside&(abs(t-GT[j,0])<=.01)
    y=GT[i-1,1:4]+((t-GT[i-1,0])/dt)[:,None]*(GT[i,1:4]-GT[i-1,1:4])
    cases={"bracket60":(inside&(dt<=.060),y), "nearest10":(nn,GT[j,1:4]), "linear_same10":(nn,y)}
    tables=[]
    points={}
    for label,(_,data,tel,pub,m,diag) in inputs.items():
        ids=np.array([m[ns] for ns in common],dtype=int)
        x,C=transformed(data[ids])
        n=np.array([int(pub[k]["final_eff_pts"]) for k in ids])
        assert min(n)>0
        for name,(keep,ref) in cases.items():
            fit=keep&(t>T0+5)&(t<=T0+65)
            test=keep&(t>T0+65)
            assert fit.sum()>3 and test.sum()>0
            Q,b=align(x[fit],ref[fit])
            e=(ref[test]-b)@Q-x[test]
            p=C[test]
            err=np.linalg.norm(e,axis=1)*1000
            sigma=np.sqrt(np.trace(p,axis1=1,axis2=2))*1000
            d=np.einsum("ij,ij->i",e,np.linalg.solve(p,e[...,None])[...,0])
            ls=.5*(d+np.linalg.slogdet(p)[1]+3*np.log(2*np.pi))
            rmse=float(np.sqrt(np.mean(err**2)))
            pred=float(np.sqrt(np.mean(sigma**2)))
            tables.append(dict(label=label,protocol=name,n_fit=int(fit.sum()),n_eval=int(test.sum()),
                effective_median=float(np.median(n[test])),rmse_mm=rmse,pred_mm=pred,ratio=rmse/pred,
                k=float(np.median(d)/MED),hits90=int(sum(d<=HI)),mean_LogS_nats=float(ls.mean())))
            if name=="bracket60":
                for k,g in enumerate(np.flatnonzero(test)):
                    item=points.setdefault(common[g],dict(stamp_ns=common[g],time_s=t[g]-T0))
                    for f,v in zip(["eff_pts","err_mm","pred_mm","nees","logS"],[n[g],err[k],sigma[k],d[k],ls[k]]):
                        item[label+"_"+f]=v
    if out:
        out.mkdir(exist_ok=False)
        for file, rows in [("comparison.csv",tables),("paired.csv",list(points.values()))]:
            with (out/file).open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
        info=dict(common_valid=len(t), common_inside_gt=int(inside.sum()),common_post65=int(sum(t>T0+65)),
                  excluded_gt_gap_after65=int(sum(inside&(t>T0+65)&(dt>.060))),
                  runs={name:r[-1] for name,r in inputs.items()})
        (out/"counts.json").write_text(json.dumps(info,indent=2)+"\n")
    return tables


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--runs",type=Path,default=ROOT/"runs")
    p.add_argument("--out",type=Path,default=ROOT/"comparison")
    args=p.parse_args()
    ref=read_run(ROOT/"reference",True)
    if args.self_test:
        row=run({"archive_only":ref})[0]
        assert row["n_fit"]==593 and row["n_eval"]==2461 and row["hits90"]==6
        np.testing.assert_allclose([row["rmse_mm"],row["pred_mm"],row["k"]],[22.226165798,2.468871085,81.385567066],rtol=1e-7)
        print("SELF_TEST_OK: archived v050 scores only. No new LiDAR replay.")
    else:
        inputs={}
        for name,vox in [("v050",0.5),("v025",0.25),("v100",1.)]:
            r=read_run(args.runs/name)
            cfg=dict(ref[0]["params"],filter_size_surf=vox)
            assert r[0]["params"]==cfg, name+" effective parameters differ"
            assert r[0]["max_in_flight"]==ref[0]["max_in_flight"]
            assert r[0]["config_sha256"]==hashlib.sha256((ROOT/"prepared"/(name+".yaml")).read_bytes()).hexdigest()
            inputs[name]=r
        assert len({v[0]["binary_sha256"] for v in inputs.values()})==1
        for r in inputs.values():
            for field in ["scan_seq","raw_header_stamp_s","raw_pts","valid_finite_pts","pre_surf_pts","raw_scan_end_s","pre_last_pt_t_s","lidar_end_time_s","imu_count_in_meas"]:
                assert [z[field] for z in r[2]]==[z[field] for z in inputs["v050"][2]], field
        summary=run(inputs,args.out)
        print(json.dumps(summary,indent=2))
