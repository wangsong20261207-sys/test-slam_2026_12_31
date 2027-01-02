"""Trace exact xyz bytes of previous candidates. This is not an accepted insertion log."""
from pathlib import Path
import argparse,io,json,csv,struct,gzip,zipfile
import numpy as np
import moments as m
import probe05 as probe

HERE=Path(__file__).resolve().parent
ROW=np.dtype([('idx','<i4'),('q','<f4',(3,)),('nb','<f4',(5,3))])
assert ROW.itemsize==76
def xyzkeys(arr):
    v=np.ascontiguousarray(arr,dtype='<f4').reshape(-1,3)
    assert np.isfinite(v).all()
    return v.view('V12').ravel()
def register(lookup,xyz,seq):
    for k in xyzkeys(xyz):
        b=k.tobytes()
        if lookup.setdefault(b,seq)!=seq:lookup[b]=-2
def trace(lookup,nb,seq):
    keys,idx=np.unique(xyzkeys(nb),return_inverse=True)
    src=np.array([lookup.get(k.tobytes(),-1) for k in keys],dtype=int)
    assert np.all(src<seq)
    return keys.view('<f4').reshape(-1,3),idx.reshape(-1,5),src
def read(path):
    with path.open('rb') as f:
        assert f.read(8)==b'EXP05A01'
        while True:
            buf=f.read(12)
            if not buf:break
            kind,seq,n=struct.unpack('<iii',buf)
            assert kind in (1,2,3,4) and 0<=n<500000 and 0<=seq<4000
            k=76 if kind==4 else 12
            raw=f.read(n*k)
            assert len(raw)==n*k
            arr=np.frombuffer(raw,ROW) if kind==4 else np.frombuffer(raw,'<f4').reshape(-1,3)
            yield kind,seq,arr

def main(path,out,mode):
    full=mode!='smoke'
    fhash=m.filehash(path)
    if mode=='full':assert fhash==m.AUTH, 'Wrong snapshot. Compare the main chain and snapshots first.'
    side=Path(str(path)+'.lineage')
    out.mkdir(parents=True,exist_ok=False)
    with gzip.open(HERE/'inputs/per_frame_summary.csv.gz','rt') as f:
        times={int(r['scan_seq']):float(r['time_s']) for r in csv.DictReader(f)}
    bins={}
    for seq,t in sorted(times.items()):
        if 65<=t<305:bins.setdefault(int(t-65),seq)
    assert set(bins)==set(range(240))
    select={s:i for i,s in bins.items()}
    arm=np.asarray(json.loads((HERE/'inputs/frames.json').read_bytes())['T_IB'])[:3,3]
    saved=0; lookup={};metrics=[]
    snaps=iter(m.binary(path));records=iter(read(side))
    kind,init,points=next(records)
    assert kind==1 and init==2 and len(points)>5
    register(lookup,points,init)
    init_n=len(points)
    expected=147 if not full else 3120
    with zipfile.ZipFile(out/'probe_inputs.zip','x',compression=zipfile.ZIP_DEFLATED) as archive:
        for kind,seq,rec in records:
            s=next(snaps)
            assert kind==4 and seq==s['scan_seq']==3+len(metrics)
            assert np.array_equal(rec['idx'],s['row_down_idx'])
            P,H,h,A,v=m.checked(s,arm)
            n=len(h)
            if seq in times:
                assert abs(s['stamp_ns']/1e9-1710755132.960197-times[seq])<1e-6
            norms=H[:,:3]
            assert np.isfinite(rec['q']).all()
            assert np.max(np.abs(np.linalg.norm(norms,axis=1)-1))<1e-5
            # The original d in n·p+d is not archived; reconstruct d from the query.
            # Each of the five neighbors must then pass the locked 0.1 m plane test.
            gap=np.abs(np.einsum('ikj,ij->ik',rec['nb'].astype(float)-rec['q'][:,None,:],norms)-h[:,None])
            if gap.max()>.1001:raise ValueError((seq,'plane gate mismatch',gap.max()))
            vertices,ix,src=trace(lookup,rec['nb'],seq)
            origins=src[ix]
            unique=(origins>=0).all(axis=1)
            valid=unique&(origins>=3).all(axis=1)
            distinct=np.all(np.diff(np.sort(ix,axis=1),axis=1)>0,axis=1)
            eligible=valid&distinct
            ns=1+np.count_nonzero(np.diff(np.sort(origins[eligible],axis=1),axis=1),axis=1)
            row=dict(seq=seq,stamp_ns=s['stamp_ns'],n=n,neighbor_refs=5*n,
                unknown=int((origins==-1).sum()),ambiguous=int((origins==-2).sum()),
                initial=int((origins==init).sum()),unique_rows=int(unique.sum()),
                duplicate_point_rows=int((~distinct).sum()),eligible_rows=int(eligible.sum()),
                selected=int(seq in select),max_plane_m=float(gap.max()))
            row.update({'sources_'+str(k):int((ns==k).sum()) for k in range(1,6)})
            if seq in select:
                sub,ids=np.unique(ix[eligible],return_inverse=True)
                d=probe.make(seq,rec['q'][eligible].astype(float),norms[eligible],
                  h[eligible],(h-H@s['dx6_ref'])[eligible],vertices[sub],ids.reshape(-1,5),src[sub])
                buf=io.BytesIO();np.savez(buf,**d)
                archive.writestr(zipfile.ZipInfo('%03d.npz'%select[seq],date_time=(2027,1,2,0,0,0)),buf.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
                saved+=1
            for tag in (2,3):
                kind,i,xyz=next(records)
                assert kind==tag and i==seq
                register(lookup,xyz,seq)
                row['offered_'+str(tag)]=len(xyz)
            metrics.append(row)
    assert next(snaps,None) is None and len(metrics)==expected and saved==(240 if full else 0)
    probe.table(out/'history_frames.csv',metrics)
    summary=dict(mode=mode,snapshot_sha=fhash,lineage_sha=m.filehash(side),initial_build=init_n,
        snapshots=len(metrics),probe_frames=saved,keys=len(lookup),collisions=sum(s==-2 for s in lookup.values()))
    for label,subset in [('all',metrics),('after65',[r for r in metrics if r['seq'] in times])]:
        if not subset:continue
        counts={k:sum(r[k] for r in subset) for k in subset[0] if k not in ('seq','stamp_ns','max_plane_m')}
        counts.update(max_plane_m=max(r['max_plane_m'] for r in subset),frames=len(subset))
        summary[label]=counts
    (out/'lineage.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    p=argparse.ArgumentParser()
    p.add_argument('snap',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--mode',choices=['smoke','full','diagnostic'],required=True)
    a=p.parse_args();main(a.snap,a.out,a.mode)
