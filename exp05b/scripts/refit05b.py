"""Exp05b fixed-neighborhood response. Arrays are in metres; Y is in mm^2.
Run the self-test before using the locked pair archive and exp05a sidecar.
"""
from pathlib import Path
import argparse,csv,io,json,zipfile,hashlib
import numpy as np
import trace05 as trace
import moments as m

HERE=Path(__file__).resolve().parent
LINEAGE='30cab8a5fc1cf2ec7a017d2d6ee8f958b19673a9f3e54231ba2082ec1e3d02f5'
PROBE='3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0'
KEYS=['dist_m','cosine','age','lag10','shared','sens10','sens0','y_pre','y_post']
def plane(points,q,ref=None):
    """Double precision least-squares surrogate for the specified fixed 5 points.
    h=-(q dot a+1)/norm(a), a minimizes norm(Xa+1); gradient w.r.t. each row of X.
    Derivative comes from differentiating X.T (Xa+1)=0. Never form normal equations.
    """
    X=np.asarray(points,float)
    U,s,Vt=np.linalg.svd(X,full_matrices=False)
    if np.any(s[:,-1]<=1e-12*s[:,0]):raise ValueError('rank issue; diagnose before using any score')
    a=-np.einsum('nkj,nk->nj',Vt,U.sum(axis=1)/s)
    L=np.linalg.norm(a,axis=1)
    n=a/L[:,None]
    h=-(np.sum(q*a,axis=1)+1)/L
    p=-(q+h[:,None]*n)/L[:,None]
    w=np.einsum('nkj,nk->nj',Vt,np.einsum('nkj,nj->nk',Vt,p)/(s*s))
    residual=np.einsum('nkj,nj->nk',X,a)+1.
    g=-(residual[:,:,None]*w[:,None,:]+np.einsum('nkj,nj->nk',X,w)[:,:,None]*a[:,None,:])
    sign=np.ones_like(h) if ref is None else np.where(np.sum(n*ref,axis=1)<0,-1.,1.)
    return h*sign,n*sign[:,None],g*sign[:,None,None],s[:,2]/s[:,0],sign
def finite(X,q,ref,delta,g,step):
    hp,np1,*_=plane(X+step*delta,q,ref)
    hm,nm1,*_=plane(X-step*delta,q,ref)
    pred=(delta*g).sum(axis=(1,2))
    err=(hp-hm)/(2*step)-pred
    return np.sqrt(np.mean(err**2)),np.max(np.abs(err)),np.sqrt(np.mean(pred**2)),int(((np1*nm1).sum(axis=1)<0).sum())
def sensitivity(labels,ix,i,j,weight,smooth=False):
    lag=np.abs(labels[ix[i,:,None]]-labels[ix[j,None,:]])
    return np.sum(weight*(np.exp(-lag/10.) if smooth else (lag==0)),axis=(1,2))
def feature(g,ix,src,i,j,cos,q,seq,products):
    # Match the normal orientation of the observed products.
    cross=np.einsum('pkd,pld->pkl',g[i],g[j])*np.sign(cos)[:,None,None]
    labels=src[ix]
    lag=np.abs(labels[i,:,None]-labels[j,None,:])
    lag10=np.exp(-lag/10.)
    dist=np.linalg.norm(q[i]-q[j],axis=1)
    age=np.log1p(seq-labels).mean(axis=1)
    age=(age[i]+age[j])*.5
    shared=(lag==0).any(axis=(1,2))
    gs=(cross*lag10).sum(axis=(1,2))
    gz=(cross*(lag==0)).sum(axis=(1,2))
    return np.column_stack([dist,abs(cos),age,lag10.mean(axis=(1,2)),shared,gs,gz,products]),cross
def gram(F):
    centered=F-F.mean(axis=0)
    return centered.T@centered/len(F)
def permutations(seq,src,group):
    # Exactly the same label draw order as exp05a. Reuse every physical point.
    rng=np.random.default_rng([5105,seq])
    order=np.argsort(group,kind='stable')
    for draw in range(64):
        ix=rng.permutation(len(src))
        fr=ix[np.argsort(group[ix],kind='stable')]
        assert np.all(group[fr]==group[order])
        labels=src.copy()
        labels[order]=src[fr]
        yield labels
def placebo(seq,src,ix,i,j,y,group,cross):
    out=[]
    for lab in permutations(seq,src,group):
        g=sensitivity(lab,ix,i,j,cross)
        out.append([*np.mean(g[:,None]*(y-y.mean(axis=0)),axis=0),np.mean(g*g)])
    return np.array(out)
def power(D,g,labels):
    # Sum contributions to 3-vector update per latent 3-vector then take Frobenius norm.
    # Unit per-axis variance. For injected 1 mm std, the numeric result is in mm^2.
    ix=np.unique(labels,return_inverse=True)[1].ravel()
    B=np.einsum('dn,nkj->nkdj',D,g).reshape(-1,9)
    return sum(np.sum(np.bincount(ix,weights=col)**2) for col in B.T)
def test():
    rng=np.random.default_rng(52177)
    X=rng.normal(size=(72,5,3))
    X[:,:,2]=4+.02*X[:,:,2]
    q=X.mean(axis=1)+rng.normal(0,.01,(72,3))
    h,n,g,_,_=plane(X,q)
    ix=np.arange(360).reshape(-1,5)
    src=rng.integers(0,19,len(ix.ravel()))
    delta=rng.normal(size=(19,3))[src[ix]]
    rms,mx,_,_=finite(X,q,n,delta,g,1e-6)
    assert rms<1e-7 and mx<1e-6,(rms,mx)
    D=rng.normal(size=(3,len(g)))
    B=np.array([((src[ix]==k)[:,:,None]*g).sum(axis=1) for k in range(19)])
    i,j=np.arange(0,70,2),np.arange(1,71,2)
    cos=np.sum(n[i]*n[j],axis=1)
    F,W=feature(g,ix,src,i,j,cos,q,30,np.ones((len(i),2)))
    full=np.einsum('fik,fjk->ij',B,B)
    np.testing.assert_allclose(F[:,6],full[i,j]*np.sign(cos),atol=1.e-12)
    np.testing.assert_allclose(power(D,g,src[ix]),np.trace(D@full@D.T),rtol=1.e-12)
    corr=np.exp(-np.abs(np.arange(19)[:,None]-np.arange(19))/10)
    smooth=np.einsum('fik,fl,ljk->ij',B,corr,B)
    np.testing.assert_allclose(F[:,5],smooth[i,j]*np.sign(cos),atol=1.e-12)
    np.testing.assert_allclose(F[:,6],sensitivity(src,ix,i,j,W),atol=1.e-12)
    # The derivative for a translating noiseless plane projected at q is its normal.
    clean=X.copy();clean[:,:,2]=4.
    _,u,v,_,_=plane(clean,q)
    np.testing.assert_allclose(v.sum(axis=1),u,atol=1e-10)
    print('PASS signed gradient / source clusters / dense temporal check / frozen gain',rms,mx)

def compute(s,rec,lookup,d,arm,run_perm=True):
    P,H,h,A,v=m.checked(s,arm)
    seq=int(s['scan_seq']); assert int(d['seq'])==seq
    assert np.array_equal(rec['idx'],s['row_down_idx'])
    xyz,pidx,source=trace.trace(lookup,rec['nb'],seq)
    idx=(source[pidx]>=3).all(axis=1)&(np.diff(np.sort(pidx,axis=1),axis=1)>0).all(axis=1)
    sub,inv=np.unique(pidx[idx],return_inverse=True)
    ix=inv.reshape(-1,5);src=source[sub]
    assert np.array_equal(ix,d['pidx']) and np.array_equal(src,d['src'])
    group=d['group']
    strata=np.c_[np.floor(xyz[sub]/2).astype(np.int64),np.searchsorted([10,50,200],seq-src)]
    assert np.array_equal(np.unique(strata,axis=0,return_inverse=True)[1].ravel(),group)
    X=rec['nb'][idx].astype(float);q=rec['q'][idx].astype(float)
    norm=H[idx,:3]; i=d['i']; j=d['j']; y=d['products'].astype(float)
    cos=np.einsum('ij,ij->i',norm[i],norm[j])/np.linalg.norm(norm[i],axis=1)/np.linalg.norm(norm[j],axis=1)
    real=np.stack([h[idx],(h-H@s['dx6_ref'])[idx]],axis=1)
    np.testing.assert_allclose((real[i]*real[j]*np.sign(cos)[:,None]*1e6).astype('<f4'),y,rtol=1e-6,atol=1e-7)
    r,n,g,ratio,sign=plane(X,q,norm)
    F,W=feature(g,ix,src,i,j,cos,q,seq,y)
    assert np.all(np.isfinite(F))
    stat=dict(seq=seq,n=len(h),used=len(g),pairs=len(y),flips=int(sum(sign<0)),
              max_h_mm=max(abs(h[idx]-r))*1000,p99_h_mm=np.quantile(abs(h[idx]-r),.99)*1000,
              max_normal_norm=max(np.linalg.norm(n-norm,axis=1)),min_sv_ratio=min(ratio),
              n_ratio_lt_1e4=int(sum(ratio<1.e-4)),max_g_norm=np.linalg.norm(g,axis=2).max(),
              near_zero_g=int(sum(abs(F[:,6])<1e-10)),negative_g=int(sum(F[:,6]<0)),shared=int(sum(F[:,4])))
    motion=np.random.default_rng([5160,seq]).choice([-1.,1.],size=(seq,3))[src[ix]]
    # Translate all 5 actual neighbors by their own historical-source vector and refit.
    for eps,unit in [(1e-5,'10um'),(1e-4,'100um'),(.001,'1mm')]:
        rms,worst,scale,cross=finite(X,q,norm,motion,g,eps)
        for label,value in zip(['rms','max','scale','nflip'],[rms,worst,scale,cross]):stat[unit+'_'+label]=value
    K,C=m.gain_from_qr(P,H,v)
    np.testing.assert_allclose(C,s['P6_post_ref'],rtol=1e-6,atol=1e-11)
    np.testing.assert_allclose(K@h,s['dx6_ref'],rtol=1e-6,atol=1e-8)
    # Original full and nested gains, including excluded rows. Only inject into eligible rows.
    order=np.random.default_rng([4101,seq]).permutation(len(h))
    for pct in (25,50):
        subset=order[:len(h)*pct//100]
        Ks,Cs=m.gain_from_qr(P,H[subset],v)
        D=-A@K
        D[:,subset]+=A@Ks
        prefix=str(pct)+'_'
        stat[prefix+'nom_mm2']=np.trace(A@(Cs-C)@A.T)*1e6
        stat[prefix+'obs_mm2']=np.sum((D@h)**2)*1e6
        stat[prefix+'point']=power(D[:,idx],g,ix)
        stat[prefix+'source']=power(D[:,idx],g,src[ix])
    grams=[gram(F)]
    keep=ratio>=1.e-4
    ok=keep[i]&keep[j]
    stat['n_sv_pairs']=int(ok.sum())
    grams.append(gram(F[ok]) if ok.any() else np.full_like(grams[0],np.nan))
    if not run_perm:return stat,np.stack(grams),None
    groups=[group,group.astype(np.int64)*500+(seq-src-1)//10]
    bank=np.stack([placebo(seq,src,ix,i,j,y,G,W) for G in groups])
    return stat,np.stack(grams),bank

def write(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run(snap,out):
    assert m.filehash(snap)==m.AUTH
    side=Path(str(snap)+'.lineage')
    assert m.filehash(side)==LINEAGE
    arc=HERE/'inputs/probe_inputs.zip'
    assert m.filehash(arc)==PROBE
    arm=np.asarray(json.loads((HERE/'inputs/frames.json').read_bytes())['T_IB'])[:3,3]
    import gzip
    with gzip.open(HERE/'inputs/per_frame_summary.csv.gz','rt') as buf:
        base={int(a['scan_seq']):a for a in csv.DictReader(buf)}
    out.mkdir(exist_ok=False,parents=True)
    records=iter(trace.read(side))
    kind,seq,xyz=next(records)
    assert kind==1 and seq==2
    lookup={};trace.register(lookup,xyz,seq)
    stats=[];grams=[];banks=[]
    with zipfile.ZipFile(arc) as z:
        ids={};seen=0
        for k in sorted(z.namelist()):
            with np.load(io.BytesIO(z.read(k)),allow_pickle=False) as d:ids[int(d['seq'])]=k
        assert len(ids)==240
        for s in m.binary(snap):
            kind,seq,rec=next(records)
            assert kind==4 and seq==int(s['scan_seq'])==seen+3
            seen+=1
            if seq in ids:
                name=ids[seq]; assert int(Path(name).stem)==len(stats)
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as tmp:d=dict(tmp)
                stat,M,W=compute(s,rec,lookup,d,arm)
                for p in ('25','50'):
                    for key,field in [('nom','exp_d2'),('obs','d2')]:
                        np.testing.assert_allclose(stat[p+'_'+key+'_mm2'],float(base[seq][field+'_'+p+'_s4101_m2'])*1e6,rtol=1e-6,atol=1e-8)
                stats.append(stat);grams.append(M);banks.append(W)
                if len(stats)%20==0:print('verified',len(stats),seq,flush=True)
            for expected in (2,3):
                k,t,xyz=next(records)
                assert (k,t)==(expected,seq)
                trace.register(lookup,xyz,seq)
    assert next(records,None) is None and seen==3120 and len(stats)==240
    write(out/'frames.csv',stats)
    np.savez_compressed(out/'statistics.npz',grams=np.array(grams),bank=np.array(banks),columns=np.array(KEYS),sequences=np.array([x['seq'] for x in stats]))
    evaluate(out/'statistics.npz',out)
def evaluate(path,out):
    pack=np.load(path,allow_pickle=False)
    assert list(pack['columns'])==KEYS
    grams=pack['grams'];bank=pack['bank']
    assert grams.shape==(240,2,9,9) and bank.shape==(240,2,64,3)
    out.mkdir(exist_ok=True,parents=True)
    rows=[];tests=[];bl=np.arange(240)//10
    for k,col in enumerate([7,8]):
        for f,label in [(0,'all'),(1,'sv_ratio_ge_1e-4')]:
            G=grams[:,f]
            ok=np.isfinite(G).all(axis=(1,2))
            for rev in (False,True):
                train=(bl>=12) if rev else (bl<12)
                avg=G[train&ok].mean(axis=0)
                for name,ids in [('geometry_age',[0,1,2,3]),('binary',[0,1,2,3,4]),('binary_exact',[0,1,2,3,4,6]),
                                 ('binary_time',[0,1,2,3,4,5]),('both',[0,1,2,3,4,5,6])]:
                    Q=avg[np.ix_(ids,ids)]
                    vals,vec=np.linalg.eigh(Q)
                    coef=np.zeros(9)
                    coef[ids]=np.linalg.lstsq(Q,avg[ids,col],rcond=1e-11)[0]
                    err=coef.copy();err[col]=-1
                    e=np.einsum('j,ijk,k->i',err,G,err)
                    for b in list(range(24))+[-1]:
                        target=ok&((~train) if b<0 else (bl==b))
                        rows.append(dict(study=label,y=KEYS[col],reverse=int(rev),model=name,block=b,
                            evaluation=int(b<0 or not train[b*10]),n=int(target.sum()),
                            mse=float(e[target].mean()) if target.any() else None,svmin_gram=min(vals),svmax_gram=max(vals),
                            **{KEYS[i]:coef[i] for i in range(7)}))
        obs=grams[:,0,6,col]
        for f,group in enumerate(('main','fine10')):
            controls=bank[:,f,:,k]
            for b in list(range(24))+['all','early','late']:
                mask=(bl==b) if isinstance(b,int) else {'all':bl>=0,'early':bl<12,'late':bl>=12}[b]
                ref=controls[mask].mean(axis=0)
                tests.append(dict(y=KEYS[col],strata=group,block=b,observed=obs[mask].mean(),
                    null=ref.mean(),excess=obs[mask].mean()-ref.mean(),q05=np.quantile(ref,.05),q95=np.quantile(ref,.95)))
    write(out/'fits.csv',rows);write(out/'weighted_contrasts.csv',tests)
    for r in rows:
        if r['study']=='all' and r['y']=='y_pre' and r['block']==-1:print(r)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--bin',type=Path);ap.add_argument('--out',type=Path)
    ap.add_argument('--evaluate',type=Path)
    opt=ap.parse_args()
    test()
    if opt.bin:run(opt.bin,opt.out)
    elif opt.evaluate:evaluate(opt.evaluate,opt.out)
