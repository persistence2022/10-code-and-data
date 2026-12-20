from pathlib import Path

def project_source_path(value):

    import re
    current = Path(__file__).resolve()
    project = next(p for p in current.parents if (p / 'code' / 'run_reproduction.m').is_file())
    raw = str(value).replace('\\', '/')
    markers = ('analysis/', 'extensions/', 'partition/', 'pilot/', 'recovery/', 'Submission Materials/')
    for marker in markers:
        if marker in raw:
            path = project / raw[raw.index(marker):]
            if not path.is_file():
                raise FileNotFoundError(path)
            return path
    path = Path(value)
    if not path.resolve().is_relative_to(project):
        raise ValueError('Source is outside the delivered project tree: ' + str(value))
    return path


import json, hashlib, time, platform
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'
BASE=ROOT.parents[1]/'analysis'
RUN='evaluation';start=time.perf_counter()
files=sorted((BASE/'results'/RUN).glob('*/*/test_metrics.csv'))
assert len(files)==34
T=pd.concat([pd.read_csv(p) for p in files],ignore_index=True);assert len(T)==118272
keys=['record_id','model','method','fold_id','rank','m']
interfaces=['axis','joint8','axis_anchor16','joint8_anchor16'];edges=[(0,1),(0,2),(0,3),(1,3),(2,3)]
pred=['field_error','control_deficit','peak_bias','selected_point','true_peak','predicted_peak','response_energy_loss','actual_pass']
checks=[];rows=[];summary=[];expected_points=[]
def leq(x,y):
    return (x<=y+1e-10*np.maximum(1,np.abs(y))) | (np.isinf(x)&np.isinf(y)&(x==y))
def select(V,m):
    A=V[V.m.eq(m)].sort_values(['record_id','rank'])
    A=A[(A.field_bound.le(.05)&A.control_bound.le(.05)&A['rank'].lt(A.dimension))|A['rank'].eq(A.dimension)]
    return A.drop_duplicates('record_id',keep='first').set_index('record_id').sort_index()
def at(V,reference,m):
    X=V[V.m.eq(m)].set_index(['record_id','rank'])
    return X.loc[list(zip(reference.index,reference['rank']))].reset_index().set_index('record_id')
def gr(T,col='certified'):return float(T.groupby('group_id')[col].all().mean())
def gm(T,col='rank'):return float(T.groupby('group_id')[col].mean().mean())
for (model,method),U in T.groupby(['model','method']):
    for a,b in edges:
        X=U[U.summary.eq(interfaces[a])].set_index(keys).sort_index()
        Y=U[U.summary.eq(interfaces[b])].set_index(keys).sort_index()
        assert X.index.equals(Y.index) and X.index.is_unique
        assert (X[pred].to_numpy()==Y[pred].to_numpy()).all()
        for m in [3,5]:
            A=X.xs(m,level='m');B=Y.xs(m,level='m')
            fb=leq(B.field_bound,A.field_bound);cb=leq(B.control_bound,A.control_bound)
            pl=leq(A.peak_lower,B.peak_lower);pu=leq(B.peak_upper,A.peak_upper)
            ss=(B.inner_count>=A.inner_count)&(B.outer_count<=A.outer_count)
            assert (fb&cb&pl&pu&ss).all()
            checks.append(dict(model=model,method=method,**{'from':interfaces[a],'to':interfaces[b]},m=m,matched_rows=len(A),prediction_identical_rows=len(A),field_bound_violations=int((~fb).sum()),control_bound_violations=int((~cb).sum()),peak_interval_violations=int((~(pl&pu)).sum()),set_cardinality_violations=int((~ss).sum()),strict_field_improvement_rows=int((B.field_bound<A.field_bound-1e-10*np.maximum(1,np.abs(A.field_bound))).sum()),strict_control_improvement_rows=int((B.control_bound<A.control_bound-1e-10*np.maximum(1,np.abs(A.control_bound))).sum())))
    axis3=select(U[U.summary.eq('axis')],3); selections={}
    for s in interfaces:
        V=U[U.summary.eq(s)];own3=select(V,3);own5=select(V,5);selections[s]=own3
        fixed5=at(V,axis3,5);self5=at(V,own3,5)
        assert (own3['rank']<=axis3['rank']).all()
        for rec in own3.index:
            a=axis3.loc[rec];b=own3.loc[rec];c=own5.loc[rec];f=fixed5.loc[rec];o=self5.loc[rec]
            rows.append(dict(record_id=rec,model=model,method=method,summary=s,group_id=b.group_id,validation_block=b.validation_block,axis_m3_rank=a['rank'],own_m3_rank=b['rank'],own_m5_rank=c['rank'],m5_fixed_axis_rank_certified=f.certified,m5_own_m3_rank_certified=o.certified,m5_reselected_certified=c.certified,m5_fixed_axis_rank_field_bound=f.field_bound,m5_own_m3_rank_field_bound=o.field_bound,m5_fixed_axis_rank_control_bound=f.control_bound,m5_own_m3_rank_control_bound=o.control_bound,m5_fixed_axis_rank_field_error=f.field_error,m5_own_m3_rank_field_error=o.field_error,rank_reduction=a['rank']-b['rank']))
        summary.append(dict(model=model,method=method,summary=s,records=len(own3),groups=own3.group_id.nunique(),m5_fixed_axis_rank_group_certification=gr(fixed5),m5_own_m3_rank_group_certification=gr(self5),m5_reselected_group_certification=gr(own5),mean_axis_m3_rank=gm(axis3),mean_own_m3_rank=gm(own3),mean_own_m5_rank=gm(own5),records_with_rank_reduction=int((own3['rank']<axis3['rank']).sum()),records_with_certification_lost_after_rank_reduction=int((fixed5.certified.astype(bool)&~self5.certified.astype(bool)).sum()),records_with_certification_gained_after_rank_reduction=int((~fixed5.certified.astype(bool)&self5.certified.astype(bool)).sum())))
    for a,b in edges:
        for rec in selections[interfaces[a]].index:
            if selections[interfaces[a]].loc[rec,'rank']==selections[interfaces[b]].loc[rec,'rank']:
                expected_points.append((rec,model,method,interfaces[a],interfaces[b]))
def compare(name,values,keycols):
    X=pd.read_csv(OUT/name).sort_values(keycols).reset_index(drop=True)
    Y=pd.DataFrame(values).sort_values(keycols).reset_index(drop=True)
    assert set(X)==set(Y) and len(X)==len(Y)
    errors={}
    for c in X:
        if pd.api.types.is_numeric_dtype(X[c]):
            assert np.allclose(X[c],Y[c],rtol=2e-13,atol=2e-13,equal_nan=True),c
            errors[c]=float(np.max(np.abs(X[c]-Y[c])))
        else:assert (X[c]==Y[c]).all(),c
    return {'rows':len(X),'max_absolute_difference':max(errors.values(),default=0),'numeric_columns':len(errors)}
results={
 'same_rank_information_order':compare('same_rank_information_order.csv',checks,['model','method','from','to','m']),
 'exponent_rank_summary':compare('exponent_rank_confound_summary.csv',summary,['model','method','summary']),
 'exponent_rank_records':compare('exponent_rank_confound_records.csv',rows,['record_id','model','method','summary']),
}
P=pd.read_csv(OUT/'saved_pointwise_equal_rank_audit.csv');assert len(P)==len(expected_points)==5905
assert P.prediction_identical.all() and not P.filter(like='violations').to_numpy().any()
assert P.points_exponents.sum()==5905*5376*2
source=pd.read_csv(OUT/'source_sha256.csv');assert len(source)==706
for r in source.itertuples(index=False):assert hashlib.file_digest(open(project_source_path(r.path),'rb'),'sha256').hexdigest()==r.sha256
I=T[['record_id','group_id','validation_block','family','dlc','direction']].drop_duplicates()
assert len(I)==336 and I.group_id.nunique()==102 and I.validation_block.nunique()==17
G=I.groupby('group_id').agg(records=('record_id','size'),blocks=('validation_block','nunique'),dlcs=('dlc','nunique'),directions=('direction','nunique'))
assert G.blocks.eq(1).all();G.to_csv(OUT/'independent_group_structure.csv')
report={'status':'PASS_INDEPENDENT_PYTHON_RECOMPUTATION','python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'comparisons':results,'same_rank_edges':sum(c['matched_rows'] for c in checks),'pointwise_pair_count_independently_matched':len(expected_points),'MATLAB_point_arrays_scope':'MATLAB compared actual saved lower/upper/set arrays; Python independently matched rank eligibility and verified array-audit output and all source hashes, without loading MAT arrays.','sources_sha256_verified':len(source),'record_count':len(I),'groups':len(G),'blocks':17,'group_size_counts':G.records.value_counts().sort_index().to_dict(),'elapsed_seconds':time.perf_counter()-start,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(OUT/'independent_python_verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
