"""Frozen gain diagnostics for exp04b. All lengths in metres except fields labelled mm.
Run without flags for the 8-frame replay check. --bin must be the specific exp04a cache.
"""
import argparse, csv, gzip, hashlib, json, struct
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
AUTH="401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d"
SAMPLE="1fbb2ffbc64a02a34c56c7a751996edbc6ca6ad98506e716704449a0762bfdfc"
HEADER=struct.Struct("<IiQdiiiiiiiiiiii")
SEEDS=(4101,4102,4103,4104,4105)

def filehash(path):
    h=hashlib.sha256()
    with open(path,'rb') as file:
        for chunk in iter(lambda:file.read(1048576),b""): h.update(chunk)
    return h.hexdigest()

def samples(path):
    assert filehash(path)==SAMPLE
    with np.load(path,allow_pickle=False) as z:
        for i in range(int(z['n_frames'])):
            prefix=f"f{i}_"
            yield {k[len(prefix):]:z[k] for k in z.files if k.startswith(prefix)}

def binary(path):
    with open(path,'rb') as f:
        assert f.read(12)==b"EXP04A01\x01\x00\x00\x00"
        while True:
            record=f.read(HEADER.size)
            if not record: break
            magic,seq,ns,stamp,n0,ext,ok,nf,it,cv,att,valid,dof,sp,branch,n=HEADER.unpack(record)
            assert magic==0x46524D31 and 96<=n<=n0 and ext==sp==0
            assert att==valid==branch==ok==1 and dof==23 and abs(stamp-ns/1e9)<5e-7
            v=np.frombuffer(f.read(816),dtype="<f8")
            assert len(v)==102 and np.isfinite(v).all()
            F=np.frombuffer(f.read(n*96),dtype="<f8").reshape(n,12)
            h=np.frombuffer(f.read(n*8),dtype="<f8")
            idx=np.frombuffer(f.read(n*4),dtype="<i4")
            assert len(idx)==len(h)==n and idx[0]>=0 and idx[-1]<n0 and np.all(np.diff(idx)>0)
            yield dict(scan_seq=seq,stamp_ns=ns,R_var=v[0],dx_new_inf_norm=v[1],
                       prior_pos=v[2:5],prior_R_WI=v[9:18].reshape(3,3),P6_prior=v[24:60].reshape(6,6),
                       dx6_ref=v[60:66],P6_post_ref=v[66:102].reshape(6,6),
                       H_12=F,h_vec=h,row_down_idx=idx)

def checked(s,arm):
    H=s['H_12']
    F=H[:,:6]
    h=s["h_vec"]
    v=float(s["R_var"])
    P=s['P6_prior']
    R=s['prior_R_WI']
    assert H.shape==(len(h),12) and len(h)>=96 and not np.any(H[:,6:])
    assert np.isfinite(F).all() and np.isfinite(h).all() and v==.001
    assert np.all(np.diff(s["row_down_idx"])>0) and float(s['dx_new_inf_norm'])<=1e-9
    assert np.allclose(R.T@R,np.eye(3),atol=1e-9,rtol=0) and np.linalg.det(R)>0
    assert np.allclose(P,P.T,atol=1e-11,rtol=1e-9)
    P=.5*(P+P.T)
    np.linalg.cholesky(P)
    t0,t1,t2=arm
    A=np.column_stack((np.eye(3),-R@np.array([[0.,-t2,t1],[t2,0.,-t0],[-t1,t0,0.]])))
    return P,F,h,A,v

def gain_from_qr(P,F,v):
    # Augmented linear least squares in the original tangent. No n-by-n matrices.
    W=np.linalg.solve(np.linalg.cholesky(P),np.eye(6))
    r=np.linalg.qr(np.vstack([W,F/np.sqrt(v)]),mode='r')
    r_inv=np.linalg.solve(r,np.eye(6))
    post=r_inv@r_inv.T
    return post@F.T/v,post

def parts(D,F,h,P,v):
    # Column i of D multiplies innovation h_i. No independence is assumed for observed values.
    m=D@F
    prior=float(np.sum((m@P)*m))
    w=np.sum(D**2,axis=0)
    single=float(v*w.sum())
    diag_prior=float(w@np.sum((F@P)*F,axis=1))
    obs=float((D@h)@(D@h))
    obs_d=float(w@(h*h))
    return dict(obs=obs,model=prior+single,model_prior=prior,model_noise=single,
                obs_diag=obs_d,model_diag=diag_prior+single,model_prior_diag=diag_prior,
                obs_cross=obs-obs_d,model_cross=prior-diag_prior)

def draws(s,arm,seeds=SEEDS):
    P,F,h,A,v=checked(s,arm)
    seq,ns=int(s["scan_seq"]),int(s["stamp_ns"])
    K,C=gain_from_qr(P,F,v)
    np.testing.assert_allclose(C,s['P6_post_ref'],atol=1e-11,rtol=1e-6)
    np.testing.assert_allclose(K@h,s['dx6_ref'],atol=1e-8,rtol=1e-6)
    for seed in seeds:
        order=np.random.Generator(np.random.PCG64([seed,seq])).permutation(len(h))
        for pct in (25,50):
            sub=order[:len(h)*pct//100]
            Ks,Cs=gain_from_qr(P,F[sub],v)
            D=-(A@K)
            D[:,sub]+=A@Ks
            delta=parts(D,F,h,P,v)
            V=A@(Cs-C)@A.T
            assert np.linalg.eigvalsh(V)[0]>-1.e-12 and delta["model"]>1.e-15
            np.testing.assert_allclose(V,(D@F)@P@(D@F).T+v*(D@D.T),rtol=1e-7,atol=1e-14)
            yield dict(seq=seq,stamp_ns=ns,seed=seed,pct=pct,n=len(h),**delta)

def summary(rows):
    def total(k):return sum(r[k] for r in rows)
    a,b=total("obs"),total("model")
    d,e=total("obs_diag"),total("model_diag")
    out=dict(n=len(rows),Q=float(np.sqrt(a/b)),Q2_minus_1=a/b-1,diagonal_excess=(d-e)/b,
             cross_excess=(total('obs_cross')-total('model_cross'))/b,
             diag_observed=d/b,diag_nominal=e/b,cross_observed=(a-d)/b,cross_nominal=(b-e)/b,
             prior_fraction=total('model_prior')/b,noise_fraction=total('model_noise')/b)
    np.testing.assert_allclose(out["diagonal_excess"]+out["cross_excess"],out["Q2_minus_1"],atol=1.e-10)
    return out

def selftest():
    rng=np.random.default_rng(5321)
    P=np.diag([2.e-6,7.e-6,1.e-6,1.e-5,2.e-5,8.e-6])
    F=rng.normal(size=(97,6))
    h=rng.normal(size=97)
    D=rng.normal(size=(3,97))
    v=.001
    a=parts(D,F,h,P,v)
    S=F@P@F.T+v*np.eye(97)
    for X,k in [(S,"model"),(np.outer(h,h),"obs")]:
        M=(D.T@D)*X
        np.testing.assert_allclose([a[k],a[k+"_diag"],a[k+"_cross"]],[M.sum(),np.trace(M),M.sum()-np.trace(M)],atol=1e-10)
    K,C=gain_from_qr(P,F,v)
    np.testing.assert_allclose(K,np.linalg.solve(S,F@P).T,atol=1e-12)
    print("Dense toy check passed.")

def run(data,arm,csv_path,cache=None,rebuilt=False):
    with gzip.open(csv_path,'rt') as g: rows=list(csv.DictReader(g))
    paired={int(r["scan_seq"]):r for r in rows}
    assert len(paired)==2473
    full=cache is not None
    if full:
        actual=filehash(cache)
        print("Snapshot SHA-256",actual)
        if actual!=AUTH and not rebuilt:
            raise ValueError("File differs from the cache. For a documented new replay use --rebuilt after the exp04a audit.")
        src=binary(cache)
    else: src=samples(data)
    out=[]
    seen=set()
    n_total=0
    for s in src:
        seq=int(s["scan_seq"])
        if full: assert seq==n_total+3
        n_total+=1
        if seq not in paired:
            assert full and seq<650
            continue
        ref=paired[seq]
        assert seq not in seen and int(ref['stamp_ns'])==int(s['stamp_ns']) and len(s['h_vec'])==int(ref['m_rows'])
        seen.add(seq)
        r=list(draws(s,arm))
        for p in (25,50):
            v=[x for x in r if x["pct"]==p]
            for k,c in [("obs","d2"),("model","exp_d2")]:
                vals=[x[k] for x in v]
                np.testing.assert_allclose([vals[0],np.mean(vals)],
                  [float(ref[f'{c}_{p}_{tag}_m2']) for tag in ('s4101','mean5')],rtol=2e-7,atol=1e-15)
        out.extend(r)
    if full: assert n_total==3120 and seen==set(paired)
    else: assert len(seen)==8
    return out

if __name__=="__main__":
    if not __debug__: raise ValueError("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--bin",type=Path)
    cli.add_argument("--rebuilt",action="store_true",help="Documented fresh replay only, still checked against stored timestamps and statistics.")
    cli.add_argument("--out",type=Path,required=True)
    opt=cli.parse_args()
    selftest()
    inputs=HERE/'inputs'
    arm=np.asarray(json.loads((inputs/'frames.json').read_bytes())['T_IB'])[:3,3]
    if opt.rebuilt and not opt.bin: cli.error("--rebuilt requires --bin")
    values=run(inputs/'sample_snapshots.npz',arm,inputs/'per_frame_summary.csv.gz',opt.bin,opt.rebuilt)
    if opt.bin:
        with (inputs/'analysis_B_summary.csv').open() as f: original=list(csv.DictReader(f))
        assert len(original)==10
        for r in original:
            p=int(r['subset'].split('pct')[0])
            records=[v for v in values if v["pct"]==p and v["seed"]==int(r["seed"])]
            assert len(records)==2473
            for col,key in [("sum_delta2_m2","obs"),("sum_expected_delta2_m2","model")]:
                np.testing.assert_allclose(sum(v[key] for v in records),float(r[col]),rtol=2e-7,atol=1e-12)
            np.testing.assert_allclose(summary(records)['Q'],float(r['Q']),rtol=2e-7,atol=1e-12)
    output={str(p):summary([x for x in values if x['pct']==p]) for p in (25,50)}
    output['mode']=('rebuilt' if opt.rebuilt else 'full') if opt.bin else 'eight_samples'
    if opt.bin: output['bin_sha256']=filehash(opt.bin)
    opt.out.mkdir(exist_ok=False,parents=True)
    with gzip.open(opt.out/"moments.csv.gz","wt",newline='') as f:
        w=csv.DictWriter(f,fieldnames=values[0])
        w.writeheader()
        w.writerows(values)
    (opt.out/"summary.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n",encoding='utf8')
    print(json.dumps(output,indent=2))
