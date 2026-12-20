from pathlib import Path
import json
import math
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
D=pd.read_csv(out/'circumferential_global_metrics.csv')
E=pd.read_csv(out/'circumferential_end_root_bounds.csv')
M=pd.read_csv(out/'circumferential_member_fields.csv')
P=pd.read_csv(out/'circumferential_probe_reproduction.csv')
assert len(D)==36 and len(E)==16128 and len(M)==8064 and len(P)==6
errors=[]
for r in E.itertuples():
    beta=1/math.cos(math.pi/r.n_circumference)
    root_upper=beta*r.sampled_maximum_root
    rate=r.sampled_maximum_root**r.m/r.duration_s
    rate_upper=root_upper**r.m/r.duration_s
    for a,b in [(root_upper,r.continuous_upper_root),(rate,r.sampled_maximum_rate),(rate_upper,r.continuous_upper_rate)]:
        errors.append(abs(a-b)/max(abs(a),np.finfo(float).tiny))
assert max(errors)<2e-12
for keys,g in D.groupby(['record_id','model','m']):
    g=g.sort_values('n_circumference')
    assert np.all(np.diff(g.peak_rate)>=-1e-10*g.peak_rate.max())
    for r in g.itertuples():
        ends=E[(E.record_id==r.record_id)&(E.model==r.model)&(E.m==r.m)&(E.n_circumference==r.n_circumference)]
        members=M[(M.record_id==r.record_id)&(M.model==r.model)&(M.m==r.m)&(M.n_circumference==r.n_circumference)]
        assert abs(ends.sampled_maximum_rate.max()/r.peak_rate-1)<2e-12
        assert abs(members.sampled_member_maximum.max()/r.peak_rate-1)<2e-12
        fine=E[(E.record_id==r.record_id)&(E.model==r.model)&(E.m==r.m)&(E.n_circumference==48)]
        joined=ends.merge(fine,on=['member','end_id'],suffixes=('_n','_48'),validate='one_to_one')
        assert (joined.sampled_maximum_rate_48<=joined.continuous_upper_rate_n*(1+2e-12)).all()
        assert abs(r.continuous_global_upper_to_sampled_peak_ratio-(1/math.cos(math.pi/r.n_circumference))**r.m)<2e-12
assert D.nested_12_point_maximum_relative_difference.max()<1e-10
assert P[['m3_relative_difference','m5_relative_difference']].to_numpy().max()<1e-10
summary=[]
for (model,m),g in D.groupby(['model','m']):
    a=g[g.n_circumference==48]
    summary.append(dict(model=model,m=int(m),
        peak_increase_12_to_48_min=float((a.peak_ratio_to_12-1).min()),
        peak_increase_12_to_48_max=float((a.peak_ratio_to_12-1).max()),
        peak_increase_24_to_48_max=float(a.peak_increase_from_previous_fraction.max()),
        member_field_12_to_48_max=float(a.maximum_member_field_change_from_12_fraction.max()),
        member_field_24_to_48_max=float(a.maximum_member_field_change_from_previous_fraction.max()),
        control_member_unchanged_all=bool((g.selected_member==g.baseline_selected_member).all()),
        continuous_upper_gap_at_48=float(a.continuous_global_upper_to_sampled_peak_ratio.iloc[0]-1)))
print(json.dumps(dict(field_comparisons=len(errors),maximum_relative_error=float(max(errors)),summary=summary),indent=2))
