"""exp04a: one frozen FIRST linearization. No ROS. No state or map feedback.

P is the marginal 6x6 block at the point at which FAST-LIO forms the gain.
It must correspond to world position followed by a local right angle.
H is the original 12-column dense Jacobian, with the last 6 columns ZERO.
h is already signed, just like dyn_share.h. variance is in square metres.
Returns linearized pose increments and covariances in ONE common tangent.
"""
import numpy as np

VAR = 0.001
SEEDS = (4101,4102,4103,4104,4105)


def _sym(M):
    return 0.5*(M+M.T)


def _check(P,H,h,variance):
    P,H,h=[np.array(a,dtype=np.float64) for a in (P,H,h)]
    if P.shape!=(6,6) or H.ndim!=2 or H.shape[1]!=12 or h.shape!=(len(H),):
        raise ValueError("Expected 6x6, n x 12 and n")
    if not all(np.isfinite(a).all() for a in (P,H,h)) or not (0.<variance<np.inf):
        raise ValueError("Check variance or non-finite inputs")
    if np.any(H[:,6:]!=0):
        raise ValueError("Active extrinsics require a different estimator")
    if not np.allclose(P,P.T,rtol=1e-9,atol=1e-11):
        raise ValueError("Asymmetric prior")
    return np.linalg.cholesky(_sym(P)),H[:,:6],h


def _solve(L,H,h,variance):
    # delta=L z. Prior in z is identity. No inversion of H.T @ H.
    M=H@L
    S=np.eye(6)+M.T@M/variance
    sol=np.linalg.solve(S,np.column_stack([M.T@h/variance,L.T]))
    return L@sol[:,0],_sym(L@sol[:,1:])


def base_jacobian(R_WI,t_IB):
    R,t=np.asarray(R_WI,dtype=float),np.asarray(t_IB,dtype=float)
    if R.shape!=(3,3) or t.shape!=(3,) or not np.isfinite(t).all() or not np.allclose(
       R.T@R,np.eye(3),atol=1e-9,rtol=0) or np.linalg.det(R)<=0:
        raise ValueError("Expected a proper rotation and a finite IMU-to-base lever arm")
    return np.column_stack([np.eye(3),R@np.cross(np.eye(3),t).T])


def step(P,H,h,variance=VAR):
    return _solve(*_check(P,H,h,variance),variance)


def nested(P,H,h,R_WI,t_IB,scan_seq,seed=SEEDS[0],variance=VAR):
    """The two subsets share one permutation. The full set uses original order."""
    L,F,y=_check(P,H,h,variance)
    A=base_jacobian(R_WI,t_IB)
    n=len(F)
    if n<96:
        raise ValueError("Short frame, report separately. Do not pad with repeated rows.")
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed),int(scan_seq)])))
    order=rng.permutation(n)
    out={}
    for pct,idx in [(25,order[:n//4]),(50,order[:n//2]),(100,np.arange(n))]:
        delta,cov=_solve(L,F[idx],y[idx],variance)
        cov_b=_sym(A@cov@A.T)
        np.linalg.cholesky(cov_b)
        out[pct]=dict(rows=idx,dx6=delta,P6=cov,base_shift=A@delta,base_cov=cov_b,
            pred2_m2=float(np.trace(cov_b)),normal_eigen=np.linalg.eigvalsh(
            F[idx,:3].T@F[idx,:3]/len(idx)),median_abs_residual=float(np.median(np.abs(y[idx]))))
    for pct in (25,50):
        p=out[pct]
        d=p["base_shift"]-out[100]["base_shift"]
        V=_sym(p["base_cov"]-out[100]["base_cov"])
        eig=np.linalg.eigvalsh(V)
        if eig[0]<-1e-12 or np.trace(V)<=1e-15:
            raise ArithmeticError("Degenerate nested difference, report and inspect")
        p.update(delta2_m2=float(d@d),expected_delta2_m2=float(np.trace(V)),diff_cov=V,min_eigen=float(eig[0]))
    return out


def self_test():
    if not __debug__:
        raise ValueError("Enable assertions")
    rng=np.random.default_rng(4001)
    n=160
    M=rng.normal(size=(23,23))
    P=(M@M.T+2*np.eye(23))*1e-5
    H=np.zeros((n,12))
    H[:,:6]=rng.normal(size=(n,6))
    H[:,:3]/=np.linalg.norm(H[:,:3],axis=1)[:,None]
    h=rng.normal(size=n)*.02
    fullH=np.pad(H,[(0,0),(0,11)])
    # Independent 23-state gain from the innovation covariance, dense only in this toy test.
    K=np.linalg.solve(fullH@P@fullH.T+VAR*np.eye(n),fullH@P).T
    posterior=P-K@fullH@P
    Q=P[:6,:6]
    R=np.array([[0.,-1,0],[1,0,0],[0,0,1]])
    t=np.array([.1,-.02,-.04])
    A=base_jacobian(R,t)
    got=nested(Q,H,h,R,t,17)
    np.testing.assert_allclose(got[100]["dx6"],(K@h)[:6],rtol=1e-9,atol=1.e-12)
    np.testing.assert_allclose(got[100]["P6"],posterior[:6,:6],rtol=1e-9,atol=1.e-12)
    np.testing.assert_array_equal(got[25]["rows"],got[50]["rows"][:n//4])
    np.testing.assert_array_equal(got[25]["rows"],nested(Q,H,h,R,t,17)[25]["rows"])
    assert got[25]["pred2_m2"]>=got[50]["pred2_m2"]>=got[100]["pred2_m2"]
    # General identity for fixed nested linear Kalman updates, no ground truth used.
    F=H[:,:6]
    i=got[25]["rows"]
    Kf=got[100]["P6"]@F.T/VAR
    Ks=np.zeros_like(Kf)
    Ks[:,i]=got[25]["P6"]@F[i].T/VAR
    S=F@Q@F.T+VAR*np.eye(n)
    D=A@(Ks-Kf)
    np.testing.assert_allclose(D@S@D.T,got[25]["diff_cov"],rtol=1e-8,atol=1e-13)
    # A shared prior and shared noise for rows retained by both estimates.
    Y=np.linalg.cholesky(S)@rng.normal(size=(n,6000))
    ratio=np.sqrt(np.mean(np.sum((D@Y)**2,axis=0))/got[25]["expected_delta2_m2"])
    assert .94<ratio<1.06
    # True duplicated rows and rank-deficient geometry must remain solvable.
    G=np.tile(H[0],(n,1))
    g=step(Q,G,h)
    np.linalg.cholesky(g[1])
    bad=H.copy()
    bad[0,7]=1.
    try:
        step(Q,bad,h)
    except ValueError:
        pass
    else:
        raise AssertionError("An active extrinsic column was not caught")
    print(f"PASS: synthetic only, 23-state gain, nested identity, rank checks, Monte Carlo ratio={ratio:.5f}")


if __name__=="__main__":
    self_test()
