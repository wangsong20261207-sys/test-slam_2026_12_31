"""Integration check on synthetic neighborhoods. No ROS/data needed; not a new sequence."""
from pathlib import Path
import numpy as np, tempfile
import trace05,probe05,moments
from refit05b import compute,KEYS,evaluate,test

def main():
    test()
    rng=np.random.default_rng(71)
    n=200
    seq=111
    q=rng.uniform(0,5,(n,3))
    q[:,2]=3.
    X=q[:,None,:]+rng.normal(0,.25,(n,5,3))
    X[:,:,2]=3+rng.normal(0,.007,(n,5))
    X=X.astype('<f4')
    q=q.astype('<f4')
    q[:,2]+=rng.normal(0,.02,n)
    s=np.unique(np.arange(n*5))%103+3
    lookup={k.tobytes():int(v) for k,v in zip(trace05.xyzkeys(X),s)}
    rec=np.zeros(n,trace05.ROW)
    rec['idx']=np.arange(n);rec['q']=q;rec['nb']=X
    vtx,pidx,src=trace05.trace(lookup,X,seq)
    axis=np.array([np.linalg.lstsq(x.astype(float),-np.ones(5),rcond=None)[0] for x in X])
    normal=axis/np.linalg.norm(axis,axis=1)[:,None]
    h=-((q*axis).sum(axis=1)+1)/np.linalg.norm(axis,axis=1)
    F=np.c_[normal,np.cross(q,normal)]
    P=np.diag([1.e-4]*3+[1.e-5]*3)
    K,C=moments.gain_from_qr(P,F,.001)
    a=dict(P6_prior=P,R_var=.001,scan_seq=seq,prior_R_WI=np.eye(3),row_down_idx=rec['idx'],h_vec=h,
           H_12=np.c_[F,np.zeros((n,6))],dx_new_inf_norm=0.,dx6_ref=K@h,P6_post_ref=C)
    d=probe05.make(seq,q.astype(float),normal,h,h-F@a['dx6_ref'],vtx,pidx,src)
    stat,M,bank=compute(a,rec,lookup,d,np.zeros(3))
    assert stat['max_h_mm']<1e-6 and 0<stat['shared']<len(d['i'])
    assert stat['10um_rms']<1e-5
    assert np.isfinite(M).all() and np.isfinite(bank).all()
    with tempfile.TemporaryDirectory() as dest:
        dst=Path(dest)
        np.savez(dst/'stats.npz',grams=np.repeat(M[None],240,axis=0),bank=np.repeat(bank[None],240,axis=0),columns=np.array(KEYS))
        evaluate(dst/'stats.npz',dst)
        assert len((dst/'fits.csv').read_text().splitlines())==1001
        assert len((dst/'weighted_contrasts.csv').read_text().splitlines())==109
    print('PASS synthetic frame, 64+64 shuffles, two gains, sufficient statistics, tables',stat['pairs'],stat['10um_rms'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    main()
