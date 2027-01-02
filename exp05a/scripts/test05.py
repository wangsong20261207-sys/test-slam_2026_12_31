"""Local controls. Does not require ROS or any raw survey data."""
from pathlib import Path
import sys,subprocess,tempfile
import numpy as np
import trace05 as tr
import probe05 as pr

stub=r'''
#include <string>
#include <vector>
#define NUM_MATCH_POINTS 5
#include "history05.hpp"
int main() {
    using XYZ=exp05::XYZ;
    std::vector<XYZ> a{{0,1,2},{1,2,3},{2,3,4},{3,4,5},{4,5,6},{5,6,7}};
    std::vector<std::vector<XYZ>> nb(6,std::vector<XYZ>(a.begin(),a.begin()+5));
    std::vector<int> j{1,3};
    exp05::open_trace("test");
    exp05::offered(1,2,a);
    exp05::pending=true;
    exp05::capture(3,j,a,nb);
    exp05::capture(3,j,a,nb);
    exp05::offered(2,3,a);
    exp05::offered(3,3,std::vector<XYZ>{});
    exp05::sink.close();
}
'''
def cpp():
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)
        (d/'probe.cpp').write_text(stub)
        exe=d/('example.exe' if sys.platform=='win32' else 'example')
        subprocess.run(['g++','-std=c++14','-I',str(Path(__file__).resolve().parent),'probe.cpp','-o',str(exe)],cwd=d,check=True)
        subprocess.run([str(exe)],cwd=d,check=True)
        rec=list(tr.read(d/'test.lineage'))
        assert [(k,s,len(a)) for k,s,a in rec]==[(1,2,6),(4,3,2),(2,3,6),(3,3,0)]
        r=rec[1][2]
        assert r[0]['idx']==1 and np.all(r[0]['q']==[1,2,3]) and np.all(r[1]['nb']==rec[0][2][:5])
def core():
    L={};pts=np.arange(15,dtype='<f4').reshape(5,3)
    tr.register(L,pts[:3],5);tr.register(L,pts[:3],5);tr.register(L,pts[2:4],6)
    _,i,s=tr.trace(L,pts[None],7)
    assert list(s[i[0]])==[5,5,-2,6,-1]
    rng=np.random.default_rng(180)
    n=180
    q=rng.uniform(.1,1.9,(n,3));q[:,2]=1
    normals=np.tile([0.,0.,1.],(n,1))
    a=rng.choice([-1.,1.],n)
    sid=np.repeat(np.arange(21,39),10)
    h=(sid-sid.mean())*.0006
    pidx=np.arange(5*n).reshape(n,5)
    pidx[1,0]=pidx[0,0]
    q[1]=q[0]+[1.,0.,0.]
    v=np.repeat(q,5,axis=0)
    v[5:10]=v[:5]
    frame=100
    def make(s):
        return pr.make(frame,q,normals*s[:,None],h*s,h*s,v,pidx,np.repeat(sid,5))
    d=make(a);d2=make(np.ones(n))
    assert not ((d['i']==0)&(d['j']==1)).any()
    rec,cov=pr.score(d)
    assert rec['switch']>0 and cov[0,0]>np.max(cov[1:,0])
    np.testing.assert_array_equal(cov,pr.score(d2)[1])
    d['group']=np.arange(len(d['src']))
    rec,cov=pr.score(d)
    assert rec['switch']==rec['moved']==0 and np.max(np.ptp(cov,axis=0))<1e-10
    d['i']=d['i'][:0];d['j']=d['j'][:0];d['products']=d['products'][:0]
    assert pr.score(d)[1] is None
    empty=pr.make(frame,q[:0],normals[:0],h[:0],h[:0],v[:0],pidx[:0],sid[:0])
    assert pr.score(empty)[1] is None
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    core()
    if '--cpp' in sys.argv:cpp()
    print('PASS: exact/ambiguous/missing, shared points excluded, sign invariance, planted association, no shuffle support, empty sets, C++ writer tested =', '--cpp' in sys.argv)
