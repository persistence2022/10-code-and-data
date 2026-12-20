from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
P=Path(__file__).resolve().parent/'results';R=pd.read_csv(P/'exponent_rank_confound_records.csv');D=pd.read_csv(P/'paired_information_selection_decomposition_records.csv')
keys=['record_id','model','method'];A=R[R.summary.eq('axis')].set_index(keys);maxdiff=0
assert len(D)==len(R)==5376
for target in ['field','control']:
    fixed=f'm5_fixed_axis_rank_{target}_bound';own=f'm5_own_m3_rank_{target}_bound'
    base=A.loc[pd.MultiIndex.from_frame(R[keys]),fixed].to_numpy()
    expected={f'{target}_baseline_bound':base,f'{target}_information_effect':R[fixed].to_numpy()-base,f'{target}_selection_effect':R[own].to_numpy()-R[fixed].to_numpy(),f'{target}_total_effect':R[own].to_numpy()-base}
    for c,v in expected.items():
        assert np.allclose(D[c],v,atol=1e-14,rtol=1e-13);maxdiff=max(maxdiff,float(np.max(abs(D[c]-v))))
    assert (expected[f'{target}_information_effect']<=1e-10).all()
    resid=expected[f'{target}_total_effect']-expected[f'{target}_information_effect']-expected[f'{target}_selection_effect'];assert np.max(abs(resid))<1e-13
S=pd.read_csv(P/'paired_information_selection_decomposition_summary.csv')
for s in S.itertuples():
    V=D[D.model.eq(s.model)&D.method.eq(s.method)&D.summary.eq(s.summary)]
    for kind in ['information','selection','total']:
        v=V.groupby('group_id')[f'{s.target}_{kind}_effect'].mean().mean();assert abs(v-getattr(s,f'group_equal_mean_{kind}_effect'))<1e-13
    assert (V[f'{s.target}_information_effect']< -1e-10).sum()==s.information_negative_records
    assert (V[f'{s.target}_selection_effect']>1e-10).sum()==s.selection_positive_records
    assert (V[f'{s.target}_selection_effect']< -1e-10).sum()==s.selection_negative_records
    assert (V[f'{s.target}_total_effect']>1e-10).sum()==s.total_positive_records
report={'status':'PASS_INDEPENDENT_DECOMPOSITION','record_interface_rows':len(D),'bound_targets':2,'summary_rows':len(S),'maximum_difference_from_MATLAB':maxdiff,'sources':{f:hashlib.sha256((P/f).read_bytes()).hexdigest() for f in ['exponent_rank_confound_records.csv','paired_information_selection_decomposition_records.csv','paired_information_selection_decomposition_summary.csv']},'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(P/'paired_decomposition_independent_verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
