"""exp04c. Test a PSD prior split with frozen gains. No estimator feedback.
The default input is the published 8-frame NPZ. Full analysis requires the exp04a binary.
"""
import argparse
import csv
import json
import gzip
from pathlib import Path
import numpy as np
import moments as m

HERE=Path(__file__).resolve().parent
IN=HERE/"inputs"
SEEDS=tuple(range(4101,4106))
FIELDS=("obs","obs_diag","model","model_diag","model_noise","T","Td","R","Rd","T_rev","Td_rev","R_rev","Rd_rev")

def conditional(P):
    # P = T + R. T = residual position covariance conditional on local angle.
    # R carries all rotation variance, the original cross block,
    # and the position uncertainty explained by the angle.
    def explained(sl):
        C=P[:,sl]@np.linalg.solve(P[sl,sl],P[sl,:])
        return (C+C.T)/2
    R=explained(slice(3,6))
    T=P-R
    Tv=explained(slice(0,3))
    Rv=P-Tv
    for C in (T,R,Tv,Rv):
        assert np.linalg.eigvalsh(C)[0]>=-1e-13
    np.testing.assert_allclose(T[:,3:],0,atol=1.e-13)
    np.testing.assert_allclose(Rv[:,:3],0,atol=1.e-13)
    return np.stack([T,R,Tv,Rv])

def frame(s,arm,seeds):
    P,H,h,A,v=m.checked(s,arm)
    seq=int(s["scan_seq"])
    n=len(h)
    cov=conditional(P)
    Kf,Cf=m.gain_from_qr(P,H,v)
    np.testing.assert_allclose(Cf,s["P6_post_ref"],rtol=1e-6,atol=1e-11)
    np.testing.assert_allclose(Kf@h,s["dx6_ref"],rtol=1e-6,atol=1e-8)
    for seed in seeds:
        perm=np.random.default_rng([seed,seq]).permutation(n)
        for pct in (25,50):
            idx=perm[:n*pct//100]
            Ks,Cs=m.gain_from_qr(P,H[idx],v)
            D=-(A@Kf)
            D[:,idx]+=A@Ks
            B=D@H
            weights=np.sum(D*D,axis=0)
            total=np.einsum("ij,kij->k",B.T@B,cov)
            diag=np.einsum("ij,kij->k",H.T@(weights[:,None]*H),cov)
            meas=v*weights.sum()
            pred=np.trace(A@(Cs-Cf)@A.T)
            diag0=weights@(np.sum((H@P)*H,axis=1)+v)
            np.testing.assert_allclose(total.reshape(2,2).sum(1)+meas,pred,rtol=1.e-7,atol=1.e-14)
            np.testing.assert_allclose(diag.reshape(2,2).sum(1)+meas,diag0,rtol=1.e-7,atol=1.e-14)
            sh=D@h
            yield dict(seq=seq,stamp_ns=int(s['stamp_ns']),n=n,pct=pct,seed=seed,
                obs=float(sh@sh),obs_diag=float(weights@(h*h)),model=float(pred),model_diag=float(diag0),
                model_noise=float(meas),T=total[0],Td=diag[0],R=total[1],Rd=diag[1],
                T_rev=total[2],Td_rev=diag[2],R_rev=total[3],Rd_rev=diag[3])

def aggregate(rows):
    sums={k:float(sum(r[k] for r in rows)) for k in FIELDS}
    M=sums["model"]
    d={k:v/M for k,v in sums.items()}
    u=d['T']-d['Td']
    v=d['R']-d['Rd']
    return dict(n=len(rows),**sums,Q=np.sqrt(d["obs"]),obs_cross_norm=d["obs"]-d["obs_diag"],
        T_cross_norm=u,R_cross_norm=v,nominal_cross_norm=u+v,
        threshold_T_over_R=(-v/u if u>0 and v<0 else None),
        example_8_1_1_cross=8*u+v,example_8_1_1_total=8*d["T"]+d["R"]+d["model_noise"],
        example_8_1_1_diag=8*d["Td"]+d["Rd"]+d["model_noise"],
        T_cross_reverse=d["T_rev"]-d["Td_rev"],R_cross_reverse=d["R_rev"]-d["Rd_rev"])

def toy():
    # Independent dense test of the low-rank expression with correlated position and angle.
    rng=np.random.default_rng(2914)
    B=rng.normal(size=(6,6))
    P=1e-5*(B@B.T+np.eye(6))
    T,R,Tr,Rr=conditional(P)
    H=rng.normal(size=(103,6))
    D=rng.normal(size=(3,len(H)))
    w=(D*D).sum(0)
    for m1,m2 in [(T,R),(Tr,Rr)]:
        for x,y in [(1.,1.),(8.,1.),(.12,5.)]:
            C=x*m1+y*m2
            assert np.linalg.eigvalsh(C)[0]>0
            S=H@C@H.T+.001*np.eye(len(H))
            observed=np.array([np.trace(D@S@D.T),w@np.diag(S)])
            expected=np.array([np.trace((D@H)@C@(D@H).T),np.sum((H.T@(w[:,None]*H))*C)])+.001*w.sum()
            np.testing.assert_allclose(observed,expected,atol=1e-13,rtol=1e-12)

def compute(inputs,cache=None,extra=False,rebuilt=False):
    arm=np.asarray(json.loads((inputs/"frames.json").read_bytes())['T_IB'])[:3,3]
    if cache:
        if extra: raise ValueError("Use --extra only with the eight NPZ examples")
        digest=m.filehash(cache)
        if digest!=m.AUTH and not rebuilt: raise ValueError("Unexpected binary. Diagnose it before using a verified replay.")
        snaps=m.binary(cache)
    else:
        digest=m.filehash(inputs/"sample_snapshots.npz")
        snaps=m.samples(inputs/"sample_snapshots.npz")
    with gzip.open(inputs/"full_moments.csv.gz","rt") as f: original=list(csv.DictReader(f))
    tab={(int(r['seq']),int(r['pct']),int(r['seed'])):r for r in original}
    assert len(tab)==len(original)==24730
    mask={k[0] for k in tab}
    assert mask==set(range(650,3123))
    seen=set()
    rows=[]
    n=0
    for s in snaps:
        seq=int(s['scan_seq'])
        if cache: assert seq==3+n
        n+=1
        if seq not in mask: continue
        assert seq not in seen
        seen.add(seq)
        for row in frame(s,arm,range(8101,8229) if extra else SEEDS):
            if not extra:
                r=tab[seq,row['pct'],row['seed']]
                assert int(r['stamp_ns'])==row['stamp_ns'] and int(r['n'])==row['n']
                k=('obs','obs_diag','model','model_diag','model_noise')
                np.testing.assert_allclose([row[j] for j in k],[float(r[j]) for j in k],rtol=2.e-7,atol=1e-15)
            rows.append(row)
    if cache: assert n==3120 and seen==mask and len(rows)==24730
    else: assert len(seen)==8 and len(rows)==(2048 if extra else 80)
    return rows,dict(mode=('verified_replay' if rebuilt else 'canonical_cache') if cache else 'eight_only',
              seeds='8101-8228' if extra else '4101-4105',sha256=digest,frames=len(seen),records=len(rows),
              pooled={str(p):aggregate([r for r in rows if r['pct']==p]) for p in (25,50)})

def main():
    if not __debug__: raise RuntimeError("Assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--extra',action='store_true')
    ap.add_argument('--bin',type=Path)
    ap.add_argument('--rebuilt',action='store_true')
    args=ap.parse_args()
    if args.rebuilt and not args.bin: ap.error('--rebuilt requires --bin')
    toy()
    rows,summary=compute(IN,args.bin,args.extra,args.rebuilt)
    args.out.mkdir(exist_ok=False,parents=True)
    with gzip.open(args.out/'split.csv.gz','wt',newline='') as out:
        w=csv.DictWriter(out,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(summary['mode'],summary['seeds'],summary['frames'],summary['records'])
    for p,d in summary["pooled"].items():
        print(p,{k:round(d[k],6) for k in ('Q','T_cross_norm','R_cross_norm','nominal_cross_norm','example_8_1_1_cross')})

if __name__=='__main__':
    main()
