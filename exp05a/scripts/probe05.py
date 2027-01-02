"""Fixed row pairs, labels permuted on UNIQUE points. No estimation or writeback."""
from pathlib import Path
import io,csv,json,sys,zipfile
import numpy as np
from scipy.spatial import cKDTree

def make(frame,q,norm,h0,h1,vertices,pidx,src):
    # The same physical point has the same index across all rows in this scan.
    axes=norm/np.linalg.norm(norm,axis=1)[:,None]
    i,j=cKDTree(q).query_pairs(2.,output_type='ndarray').T
    dot=np.einsum('ij,ij->i',axes[i],axes[j])
    ok=(np.abs(dot)>=np.cos(np.deg2rad(10))) & (np.linalg.norm(q[i]-q[j],axis=1)>=.5)
    i,j,dot=i[ok],j[ok],dot[ok]
    good=np.ones(len(i),dtype=bool)
    for col in range(5):
        good &= (pidx[i,col,None]!=pidx[j]).all(axis=1)
    i,j,dot=i[good],j[good],dot[good]
    # Pairs are unoriented. Flipping one row's normal and innovation must cancel out.
    products=np.asarray([np.sign(dot)*h[i]*h[j]*1e6 for h in (h0,h1)],dtype='<f4').T
    # Keep the time, spatial cell, age bin and frequency of each source within a bin.
    strata=np.c_[np.floor(vertices/2).astype(np.int64),np.searchsorted([10,50,200],frame-src)]
    group=np.unique(strata,axis=0,return_inverse=True)[1].ravel()
    return dict(seq=np.int32(frame),pidx=pidx.astype('<i4'),src=src.astype('<i4'),group=group.astype('<i4'),
                i=i.astype('<i4'),j=j.astype('<i4'),products=products)

def score(d,draws=64):
    u,v=d['i'],d['j']
    y=d['products'].astype(float)
    group=d['group'];src=d['src'];r=d['pidx']
    seq=int(d['seq'])
    assert np.all(src>=3) and np.all(src<seq) and len(src)==len(group)
    rng=np.random.default_rng([5105,seq])
    # Stable sort a random order by group, independently for every draw.
    order=np.argsort(group,kind='stable')
    labels=np.tile(src,(draws+1,1))
    for b in range(1,draws+1):
        p=rng.permutation(len(src))
        ix=p[np.argsort(group[p],kind='stable')]
        assert np.array_equal(group[ix],group[order])
        labels[b,order]=src[ix]
    moved=float(np.mean(labels[1:]!=src)) if len(src) else 0.
    s=np.zeros((draws+1,len(u)),bool)
    # Bounded memory even for dense frames.
    for k in range(0,len(u),2048):
        t=slice(k,k+2048)
        a=labels[:,r[u[t]]];b=labels[:,r[v[t]]]
        for j in range(5):s[:,t] |= (a[:,:,j,None]==b).any(axis=2)
    if not len(u):
        return dict(seq=seq,pairs=0,moved=moved,shared=0.,switch=0.,null_fraction=0.),None
    rate=s.mean(axis=1)
    # Equal frame weight. A constant feature within a frame gives zero covariance.
    cov=s@(y-y.mean(axis=0))/len(y)
    switched=np.mean(s[1:]!=s[0])
    return dict(seq=seq,pairs=len(u),moved=moved,shared=rate[0],switch=switched,
                null_fraction=rate[1:].mean()),cov

def table(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def evaluate(arc,out):
    out.mkdir(exist_ok=False,parents=True)
    entries=[]; mats=[]; ids=[]
    with zipfile.ZipFile(arc) as z:
        for k in sorted(z.namelist()):
            with np.load(io.BytesIO(z.read(k)),allow_pickle=False) as f:d=dict(f)
            rec,cov=score(d)
            rec['block']=int(Path(k).stem)//10
            for j,key in enumerate(('pre','post')):
                rec[key+'_obs']=None if cov is None else cov[0,j]
                rec[key+'_null']=None if cov is None else cov[1:,j].mean()
            entries.append(rec)
            if cov is not None:
                ids.append(rec['block']);mats.append(cov)
    assert len(entries)==240
    table(out/'probe_frames.csv',entries)
    if not mats:
        (out/'unsupported.txt').write_text('No eligible row pairs. No evidence about history effects.')
        return
    ids=np.array(ids);mats=np.array(mats)
    np.savez_compressed(out/'contrasts.npz',block=ids,cov=mats)
    results=[]
    keys=[(str(j),ids==j) for j in range(24)]+[('early',ids<12),('late',ids>=12),('all',ids>=0)]
    for name,mask in keys:
        for j,col in enumerate(['pre','post']):
            a=mats[mask,:,j]
            row=dict(block=name,residual=col,frames=len(a),observed=None,null=None,null_p05=None,null_p95=None,excess=None)
            if len(a):
                c=a.mean(axis=0)
                row.update(observed=c[0],null=c[1:].mean(),null_p05=np.quantile(c[1:],.05),
                           null_p95=np.quantile(c[1:],.95),excess=c[0]-c[1:].mean())
            results.append(row)
    table(out/'probe_blocks.csv',results)
    print(json.dumps(results[-6:],indent=2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    evaluate(Path(sys.argv[1]),Path(sys.argv[2]))
