from pathlib import Path
import sys
import pandas as pd
import numpy as np

D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
A=D/'project/analysis'
W=Path(__file__).resolve().parent
files=sorted((A/'results/evaluation').glob('*/*/test_metrics.csv'))
T=pd.concat((pd.read_csv(p) for p in files),ignore_index=True)
keys=['record_id','model','method','summary','rank','m']
assert len(files)==34 and len(T)==118272 and not T.duplicated(keys).any()
assert T.record_id.nunique()==336 and T.group_id.nunique()==102 and T.validation_block.nunique()==17
assert (T[['max_interval_violation','bound_violation','set_violation']].max().max() <=1e-8)
assert ((T.field_error-T.field_bound).max()<=1e-8 and (T.control_deficit-T.control_bound).max()<=1e-8)
print('files rows records groups blocks',len(files),len(T),T.record_id.nunique(),T.group_id.nunique(),T.validation_block.nunique())
def save(df,name):
    df.to_csv(W/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.9f')
    print(df.round(5).to_string(index=False))
def wt(X):

    n=X.groupby('group_id').record_id.transform('size').to_numpy()
    assert set(n).issubset({3,4}) and not X.record_id.duplicated().any()
    return 12//n
def quant(v,w,q=.50):
    idx=np.argsort(np.asarray(v))
    return np.asarray(v)[idx][np.searchsorted(np.cumsum(w[idx]),q*sum(w))]
def ok(t):
    return (t.field_bound<=.05)&(t.control_bound<=.05)
def first(t,which):
    x=t[which].sort_values(['record_id','rank']).drop_duplicates('record_id').set_index('record_id',drop=False)
    assert len(x)==336
    return x
def lookup(t,r):
    return t.set_index(['record_id','rank'],drop=False).loc[list(zip(r.index,r.to_numpy()))].reset_index(drop=True).set_index('record_id',drop=False)
def ng(x,passed):
    return int((passed & (x['rank']<x.dimension)).groupby(x.group_id).all().sum())
def ratio(x):
    return (x.package_bytes+x.public_basis_amortized_bytes)/x.full_package_bytes
def describe(x):
    w=wt(x)
    return [np.average(x['rank'],weights=w),100*quant(ratio(x),w),100*quant(ratio(x),w,.95),100*np.average(ratio(x),weights=w),
            ng(x,ok(x)),int((x['rank']==x.dimension).sum())]
prim=[]
for (model,method,summary),t in T[T.m==3].groupby(['model','method','summary']):
    x=first(t,ok(t))
    if model=='multilevel54':
        prim.append([method,summary]+describe(x))
    else:
        print('Single-interface certified groups',method,summary,ng(x,ok(x)))
save(pd.DataFrame(prim,columns=['basis','summary','mean_k','p50_pct','p95_pct','mean_pct','groups','full']),'primary')
P=T[(T.model=='multilevel54')&(T.method=='response_POD')]
A3=P[(P.summary=='axis')&(P.m==3)]
J3=P[(P.summary=='joint8_anchor16')&(P.m==3)]
a=first(A3,ok(A3))
j=first(J3,ok(J3))
A5=P[(P.summary=='axis')&(P.m==5)]
J5=P[(P.summary=='joint8_anchor16')&(P.m==5)]
aa,aj,ja,jj=lookup(A5,a['rank']),lookup(A5,j['rank']),lookup(J5,a['rank']),lookup(J5,j['rank'])
assert (a['rank']>=j['rank']).all()
lost=ok(ja)&~ok(jj)
print('Rank reduced',(a['rank']>j['rank']).sum(),'lost',lost.sum(),'max errors pct',100*jj.loc[lost,['field_error','control_deficit']].max())
print('Failed bounds in lost cases',jj.loc[lost,['field_bound','control_bound']].gt(.05).value_counts())
fam=[]
for f in ['1.2','2.4','6.4','all']:
    xs=[x if f=='all' else x[x.family.astype(str)==f] for x in [aa,ja,jj,first(J5,ok(J5))]]
    fam.append([f,xs[0].group_id.nunique()]+[ng(x,ok(x)) for x in xs]+[ng(xs[2],(xs[2].field_error<=.05)&(xs[2].control_deficit<=.05))])
save(pd.DataFrame(fam,columns=['family','groups','A_kA3','Jplus_kA3','Jplus_kJplus3','Jplus_kJplus5','actual_Jplus_kJplus3']),'transfer')
rows=[]
for met in ['field_bound','control_bound']:
    val=lambda x: 100*np.average(x[met],weights=wt(x))
    for name,i,r in [('summary_first',val(ja)-val(aa),val(jj)-val(ja)),('rank_first',val(jj)-val(aj),val(aj)-val(aa))]:
        rows.append([met,name,i,r,i+r])
save(pd.DataFrame(rows,columns=['bound','order','info_pp','rank_pp','net_pp']),'attribution')
rows=[]
for name,sel in [('both',ok(A3)),('field_only',A3.field_bound<=.05),('location_only',A3.control_bound<=.05),('oracle_observed',(A3.field_error<=.05)&(A3.control_deficit<=.05))]:
    x=first(A3,sel)
    rows.append([name,*describe(x)[:3],(x['rank']<a['rank']).sum(),100*x.field_bound.max(),100*x.control_bound.max(),ng(x,(x.field_error<=.05)&(x.control_deficit<=.05))])
save(pd.DataFrame(rows,columns=['rule','mean_k','p50_pct','p95_pct','lower_k_n','max_BF_pct','max_BC_pct','actual_groups']),'ablation')
rows=[]
for s,p in P.groupby('summary'):
    x=p[p.m==3].sort_values(['record_id','rank']).reset_index(drop=True)
    y=p[p.m==5].sort_values(['record_id','rank']).reset_index(drop=True)
    for k in ['record_id','rank','package_bytes','full_package_bytes','public_basis_amortized_bytes']:
        assert x[k].equals(y[k])
    both=first(x,ok(x)&ok(y))
    b5=lookup(y,both['rank'])
    assert ok(both).all() and ok(b5).all()
    only5=first(y,ok(y))
    for name,z in [('m3',first(x,ok(x))),('m5',only5),('both',both)]:
        rows.append([s,name,*describe(z),ng(lookup(x,z['rank']),ok(lookup(x,z['rank']))),ng(lookup(y,z['rank']),ok(lookup(y,z['rank']))),
                     int((z['rank']!=only5['rank']).sum())])
save(pd.DataFrame(rows,columns=['summary','rule','mean_k','p50_pct','p95_pct','mean_pct','groups_at_selected_target','full','pass3','pass5','k_diff_m5_n']),'dual')
E=pd.read_csv(A/'figures_formal/results/evaluation/F06_calibrated_energy_data_history_only_records.csv')
e=E[(E.method=='response_POD')&(E.model=='multilevel54')].set_index('record_id').loc[a.index]
assert (e['rank']==5).all() and (a.full_package_bytes==e.full_package_bytes).all() and (a.group_id==e.group_id).all()
w=wt(a)
costs={'RF_FIELD':a.rf_field_package_bytes,'POD5':e.energy_only_package_bytes+e.public_basis_amortized_bytes,'axis':a.package_bytes+a.public_basis_amortized_bytes}
costs['POD5_plus_RF']=costs['POD5']+costs['RF_FIELD']
rows=[]
for k,v in costs.items():
    r=100*v/a.full_package_bytes
    rows.append([k,quant(r,w),quant(r,w,.95),v.sum(),int((v<costs['axis']).sum())])
save(pd.DataFrame(rows,columns=['file_set','p50_pct','p95_pct','sum_bytes','smaller_than_axis_n']),'hybrid')
R=pd.read_csv(A/'mechanics/archive_aggregation/all_record_recovery_metrics.csv')
rows=[]
for m,r in R.groupby('m'):
    d=r.single_control_deficit_in_multi_field
    rows.append([m,len(r),100*r.single_vs_multi_field_Linf.median(),(r.same_control_member==0).sum(),(d>.05).sum(),((r.same_control_member==1)&(d>.05)).sum(),100*d.max()])
save(pd.DataFrame(rows,columns=['m','n','median_field_pct','changed_member_n','point_over5_n','same_member_over5_n','max_deficit_pct']),'recovery')
