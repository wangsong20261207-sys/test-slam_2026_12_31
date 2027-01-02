"""exp06a. Fixed trajectories and frozen-split output covariance diagnostics.
Use numpy/scipy. All coordinates and likelihoods use metres, except labelled mm.
"""
from pathlib import Path
import argparse, csv, gzip, io, json, hashlib
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

HERE=Path(__file__).resolve().parent
ROOT=HERE/'inputs'
DIM=3
DENSITIES=('v100','v050','v025')
MODELS=('raw','scalar','fixed','shape','scale','count','travel','both')
Q=chi2.ppf([.50,.90,.95],3)
def check(a,b,atol=1e-8,rtol=2e-9):
    np.testing.assert_allclose(a,b,atol=atol,rtol=rtol,equal_nan=False)
def read_csv(name):
    with gzip.open(ROOT/name,'rt',encoding='utf8') as f:
        return list(csv.DictReader(f))
def values(tab,k,dtype=float):
    return np.asarray([row[k] for row in tab],dtype=dtype)
def write(name,rows):
    with name.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def base_metrics(e,P):
    # LogS = negative log density of 3D position in m, smaller is better.
    L=np.linalg.cholesky(P)
    v=np.linalg.solve(L,e[:,:,None])[:,:,0]
    z=(v*v).sum(1)
    ls=.5*(z+DIM*np.log(2*np.pi))+np.log(L.diagonal(axis1=1,axis2=2)).sum(1)
    return z,ls,np.trace(P,axis1=1,axis2=2)

def load(key):
    data=read_csv(key+'_belief_odom.csv.gz')
    paired=read_csv('paired.csv.gz')
    cfg=json.loads((ROOT/'frames.json').read_bytes())
    head=json.loads((ROOT/'pre_registration.json').read_bytes())['input_selection']['t_lidar_first_header_s']
    arm=np.asarray(cfg['T_IB'])[:3,3]
    ns=values(data,'stamp_ns',np.int64)
    t=ns*1.e-9
    dt=t-head
    assert len(data)==3120 and np.all(np.diff(ns)>0)
    def mat(labels):
        return np.column_stack([values(data,k) for k in labels])
    R=Rotation.from_quat(mat(['qx','qy','qz','qw'])).as_matrix()
    pos=mat(['tx','ty','tz'])+R@arm
    path=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(pos,axis=0),axis=1))]
    B=mat([f'belief_c{i}{j}' for i in range(6) for j in range(6)]).reshape(-1,6,6)
    check(B,B.transpose(0,2,1),atol=1e-11,rtol=0)
    B=(B+B.transpose(0,2,1))/2
    np.linalg.cholesky(B)
    J=np.zeros((len(ns),3,6))
    J[:,:,:3]=np.eye(3)
    for j,axis in enumerate(np.eye(3)):
        J[:,:,3+j]=R@np.cross(axis,arm)
    P=J@B@J.transpose(0,2,1)
    gt=np.loadtxt(ROOT/'gt-tum.txt')
    assert len(gt)==7969 and np.all(np.diff(gt[:,0])>0)
    ix=gt[:,0].searchsorted(t)
    assert ix.min()>0 and ix.max()<len(gt)
    ok=gt[ix,0]-gt[ix-1,0]<=.060
    y=np.column_stack([np.interp(t,gt[:,0],gt[:,j]) for j in [1,2,3]])
    align=ok&(dt>5)&(dt<=65)
    # Fit exactly one rigid alignment per density solely on the original alignment window.
    xc=pos[align].mean(0)
    yc=y[align].mean(0)
    U,_,Vt=np.linalg.svd((pos[align]-xc).T@(y[align]-yc))
    A=U@np.diag([1,1,np.sign(np.linalg.det(U@Vt))])@Vt
    b=yc-xc@A
    e=pos-(y-b)@A.T
    use=ok&(dt>65)
    assert (align.sum(),use.sum(),((~ok)&(dt>65)).sum())==(593,2461,12)
    assert np.array_equal(ns[use],values(paired,'stamp_ns',np.int64))
    check(dt[use],values(paired,'time_s'),atol=5e-7,rtol=0)
    e,P=e[use],P[use]
    z,ls,tr=base_metrics(e,P)
    for k,v in [('err_mm',1000*np.linalg.norm(e,axis=1)),('pred_mm',1000*np.sqrt(tr)),('nees',z),('logS',ls)]:
        check(v,values(paired,key+'_'+k),atol=2e-6,rtol=1e-8)
    n=values(paired,key+'_eff_pts',int)
    assert n.min()>0
    blocks=np.floor((dt[use]-65)/10.).astype(int)
    assert set(blocks)==set(range(25))
    print('INPUT_OK',key,len(e),np.bincount(blocks).tolist(),'max_logS_delta',max(abs(ls-values(paired,key+'_logS'))))
    return dict(ns=ns[use],dt=dt[use],e=e,P=P,n=n,dist=path[use],block=blocks)

def fit(z,X):
    # Profile out the positive scalar exactly, minimize the resulting convex function.
    n=len(z)
    assert n>=3 and np.isfinite(z).all() and np.all(z>=0) and z.sum()>0
    mu=X.mean(0)
    centered=X-mu
    assert np.linalg.matrix_rank(np.c_[np.ones(n),centered])==1+X.shape[1]
    logz=np.full(n,-np.inf)
    np.log(z,out=logz,where=z>0)
    def fun(b):
        a=logz-centered@b
        norm=logsumexp(a)
        w=np.exp(a-norm)
        return norm,-w@centered
    coef=np.zeros(X.shape[1])
    if coef.size:
        opt=minimize(fun,coef,method='BFGS',jac=True,options={'gtol':1e-10,'maxiter':300})
        coef=opt.x
        assert np.max(abs(fun(coef)[1]))<2e-7,(opt.message,opt.jac)
    alpha=logsumexp(logz-X@coef)-np.log(n*DIM)
    check(np.mean(z*np.exp(-alpha-X@coef)),DIM,atol=2e-8)
    return alpha,coef

def predict(d,name,training):
    P=d['P']
    tr=np.trace(P,axis1=1,axis2=2)
    if name=='shape': P=P/tr[:,None,None]
    if name=='fixed': P=np.broadcast_to(np.eye(3)/3,P.shape)
    if name=='scale': P=np.eye(3)[None,:,:]*(tr/3)[:,None,None]
    idx={'count':[0],'travel':[1],'both':[0,1]}.get(name,[])
    X=np.c_[np.log(d['n']/1000.),np.log1p(d['dist'])][:,idx]
    beta=np.zeros(2)
    if name=='raw':return P,0.,beta
    z,_,_=base_metrics(d['e'][training],P[training])
    alpha,coef=fit(z,X[training])
    beta[idx]=coef
    return P*np.exp(alpha+X@coef)[:,None,None],alpha,beta

def stats(error,z,ls,tr,mask):
    return dict(frames=int(mask.sum()),mean_LogS=float(ls[mask].mean()),
        rmse_mm=1000*np.sqrt(error[mask].mean()),pred_mm=1000*np.sqrt(tr[mask].mean()),
        mean_NEES=z[mask].mean(),**{f'cover{q}':(z[mask]<=threshold).mean() for q,threshold in zip([50,90,95],Q)})
def selftest():
    rng=np.random.default_rng(6061)
    n=60
    X=rng.normal(size=(n,2))
    z=DIM*np.exp(.2+X@np.array([.7,-.4]))
    a,b=fit(z,X)
    check([a,*b],[.2,.7,-.4],atol=1e-6)
    check(np.exp(fit(z,X[:,:0])[0]),z.mean()/3)
    W=rng.normal(size=(n,3,3))
    d=dict(e=rng.normal(size=(n,3)),P=W@W.transpose(0,2,1)+np.eye(3),n=rng.integers(90,1000,n),dist=np.arange(n))
    train=np.arange(n)<35
    changed=dict(d,e=d['e'].copy())
    changed['e'][~train]*=1e4
    for name in MODELS:
        p,a,b=predict(d,name,train)
        p2,a2,b2=predict(changed,name,train)
        check(p,p2)
        check([a,*b],[a2,*b2])
        z,ls,tr=base_metrics(d['e'],p)
        check(ls,.5*(z+np.linalg.slogdet(p)[1]+3*np.log(2*np.pi)))
        if name!='raw':check(z[train].mean(),3)
        if name in ('shape','fixed'):check(tr,tr.mean())
    print('PASS scalar optimum / synthetic slopes / frozen test labels / log score / trace controls')

def run(arrays,out):
    out.mkdir(exist_ok=False,parents=True)
    pars=[];summary=[];blocks=[];checks=[]
    for key,d in arrays.items():
        error=(d['e']**2).sum(1)
        bl=d['block']
        for rev in [0,1]:
            train=((bl>=12)&(bl<24)) if rev else bl<12
            test=(~train)&(bl<24)
            means={}
            for name in MODELS:
                ident=dict(density=key,reverse=rev,model=name)
                S,alpha,beta=predict(d,name,train)
                z,ls,tr=base_metrics(d['e'],S)
                assert np.isfinite(ls).all()
                if name!='raw':check(z[train].mean(),3)
                pars.append({**ident,'n_train':int(train.sum()),'alpha':alpha,'beta_N':beta[0],'beta_L':beta[1]})
                for phase,m in [('train',train),('test',test),('tail',bl==24)]:
                    summary.append({**ident,'set':phase,**stats(error,z,ls,tr,m)})
                for block in range(25):
                    m=bl==block
                    blocks.append({**ident,'block':block,'set':('train' if train[m][0] else 'test' if test[m][0] else 'tail'),
                                   **stats(error,z,ls,tr,m)})
                means[name]=ls
            for ref,new in [('fixed','scalar'),('shape','scalar'),('scale','scalar'),('scalar','count'),
                            ('scalar','travel'),('scalar','both'),('travel','both'),('fixed','both'),('shape','both')]:
                gain=means[ref]-means[new]
                ids=np.unique(bl[test])
                wins=[gain[bl==j].mean() for j in ids]
                omit=[gain[test&(bl!=j)].mean() for j in ids]
                checks.append(dict(density=key,reverse=rev,baseline=ref,candidate=new,gain_nats=gain[test].mean(),
                                   wins=int((np.array(wins)>0).sum()),blocks=len(ids),worst_omit=min(omit),best_omit=max(omit),
                                   min_block=min(wins),max_block=max(wins)))
    for name,tab in [('parameters',pars),('summary',summary),('blocks',blocks),('contrasts',checks)]:
        write(out/(name+'.csv'),tab)
    print('SCORE_OK',len(pars),len(summary),len(blocks),len(checks))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable Python assertions')
    cli=argparse.ArgumentParser()
    mode=cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check',action='store_true')
    mode.add_argument('--out',type=Path)
    mode.add_argument('--synthetic',action='store_true')
    arg=cli.parse_args()
    selftest()
    if not arg.synthetic:
        for line in (HERE/'SHA256SUMS').read_text(encoding='utf8').splitlines():
            h,s=line.split('  ',1)
            assert hashlib.sha256((HERE/s).read_bytes()).hexdigest()==h,s
        arrays={k:load(k) for k in DENSITIES}
        assert all(np.array_equal(d['ns'],arrays['v050']['ns']) for d in arrays.values())
        if arg.out is not None:run(arrays,arg.out)
