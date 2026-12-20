from pathlib import Path
import json
import pandas as pd

out=Path(__file__).resolve().parent
source=out.parents[1]/'environment/confirmed_coordinate_alignment.json'
confirmed=json.loads(source.read_text(encoding='utf-8'))
assert confirmed['primary_alignment_degrees']==0 and confirmed['inflow_angle_d_is_not_coordinate_rotation']
d=pd.read_csv(out/'orientation_metrics.csv')
assert len(d)==36 and d.record_id.nunique()==3 and set(d.angle_deg)=={0,22.5,45}
assert d[['record_id','recovery','angle_deg','m']].duplicated().sum()==0
zero=d[d.angle_deg==0]
assert (zero.relative_Linf_field_change==0).all() and (zero.peak_ratio_to_0deg==1).all()
assert d[['relative_Linf_field_change','peak_ratio_to_0deg']].notna().all().all()
assert (d.relative_Linf_field_change>=0).all() and (d.peak_ratio_to_0deg>0).all()
print(d.groupby(['angle_deg','m'])[['relative_Linf_field_change','peak_ratio_to_0deg']].agg(['min','max']).to_string())
