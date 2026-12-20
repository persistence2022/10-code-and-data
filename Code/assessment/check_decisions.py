from pathlib import Path
import sys,csv
import numpy as np
from scipy.io import loadmat
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
A=D/'project/analysis'
W=Path(__file__).resolve().parent
with (A/'mechanics/archive_aggregation/aggregation_manifest.csv').open(encoding='utf-8-sig') as h:
    manifest=list(csv.DictReader(h))
groups={}
for p in sorted((A/'results/evaluation/multilevel54').glob('*/test_selected_m3.csv')):
    with p.open(encoding='utf-8-sig') as h:
        for row in csv.DictReader(h):
            if row['method']=='response_POD':
                groups[(row['record_id'],row['summary'])]=(row['group_id'],int(row['rank']))
def score(u,l,y,v,p,r):
    L=l.max()
    assert L>0 and y[p]==y.max()
    BF=max(0.,((y-l)/L).max(),((u-y)/np.maximum(u,L)).max())
    er=np.abs(y-v).max()/v.max()
    ec=1-v[p]/v.max()
    assert er<=BF+1.e-8 and ec<=r[p]+1.e-8
    return (BF,r[p],er,ec)
def run(u,l,orig,v):
    L=l.max()
    U=u.max()
    assert U>=L>0 and (u>=l).all()
    M=np.maximum(u,L)
    j=u.argmax()
    R=np.full_like(u,U)
    R[j]=np.partition(u,-2)[-2]
    bc=np.zeros_like(u)
    pos=R>0
    bc[pos]=np.maximum(0.,1-l[pos]/R[pos])
    p=orig.argmax()
    yield 'original',score(u,l,orig,v,p,bc),False

    z=(M*l+L*u)/(M+L)
    tf=((u-l)/(M+L)).max()
    b=score(u,l,z,v,z.argmax(),bc)
    assert abs(tf-b[0])<1.e-10
    yield 'balanced_first_max',b,z.argmax()!=p


    cand=np.flatnonzero(bc==bc.min())
    i=cand[l[cand].argmax()]
    t=max(tf,bc[i])


    cap=min(z.max(),l[i]+t*L)
    x=np.minimum(z,cap)
    x[i]=cap
    assert cap+1e-11*U >= (1-t)*U
    b=score(u,l,x,v,i,bc)
    assert abs(max(b[:2])-t)<1e-10
    yield 'joint_explicit_tie',b,i!=p
data={}
for r in manifest:
    if r['is_diagnostic']=='True':
        continue
    k=r['record_id']
    s=loadmat(A/'cache/cases/evaluation/multilevel54'/r['validation_block']/'test'/(k+'.mat'),simplify_cells=True)['result']
    v=loadmat(A/'cache/truth/multilevel54'/(k+'.mat'),simplify_cells=True)['full']
    assert v['record_id']==s['record_id']==k
    for j,label in enumerate(['axis','joint8','axis_anchor16','joint8_anchor16']):
        f=s['selected_fields'][1,j]
        group,rank=groups[(k,label)]
        assert f.rank==rank<54
        for q,m in enumerate([3,5]):
            for policy,measures,changed in run(f.upper[:,q],f.lower[:,q],f.predJ[:,q],v['J'][:,q]):
                data.setdefault((label,m,policy),[]).append((group,*measures,changed))
with (W/'decisions.csv').open('w',encoding='utf-8-sig',newline='') as h:
    out=csv.writer(h)
    out.writerow(['summary','m','policy','groups_certified','records_certified','groups_actual_pass','changed_site_n','max_actual_field_pct','max_actual_deficit_pct'])
    for (label,m,p),rows in data.items():
        assert len(rows)==336
        gids=np.array([r[0] for r in rows])
        assert len(set(gids))==102
        X=np.array([r[1:] for r in rows])
        cert=(X[:,:2]<=.05).all(axis=1)
        acc=(X[:,2:4]<=.05).all(axis=1)
        count=lambda mask: sum(int(mask[gids==g].all()) for g in set(gids))
        fields=[label,m,p,count(cert),cert.sum(),count(acc),int(X[:,-1].sum()),*np.round(100*X[:,2:4].max(axis=0),6)]
        out.writerow(fields)
        print(*fields)
