from collections import Counter
from pathlib import Path
from fractions import Fraction
import csv,sys
a=Path(sys.argv[1])/'analysis'
out=Path(sys.argv[2])
def read(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write(name,records):
    with (out/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)
histories={r['record_id']:r for r in read(a/'energy_only_baseline/results/evaluation/energy_only_records.csv') if r['method']=='response_POD' and r['model']=='multilevel54'}
base={}
for path in (a/'results/evaluation/multilevel54').glob('*/test_selected_m3.csv'):
    for r in read(path):
        if r['method']=='response_POD' and r['summary']=='axis' and r['record_id'] in histories:
            assert r['record_id'] not in base
            base[r['record_id']]=r
assert len(base)==len(histories)==336 and base.keys()==histories.keys()
groups=Counter(r['group_id'] for r in base.values())
assert len(groups)==102
records=[]
for key,b in sorted(base.items()):
    h=histories[key]
    assert h['rank']=='5' and b['fold_id']==h['fold_id'] and b['group_id']==h['group_id']
    full=int(b['full_package_bytes'])
    assert full==int(h['full_package_bytes']) and int(h['public_basis_bytes'])==int(b['public_basis_bytes'])
    alloc=int(h['public_basis_bytes'])/int(h['cohort_records'])
    assert abs(alloc-float(h['public_basis_amortized_bytes']))<1e-7
    fixed=int(b['rf_field_package_bytes'])
    y5=int(h['energy_only_package_bytes'])+alloc
    axis=int(b['package_bytes'])+alloc
    assert abs(y5/full-float(h['energy_only_payload_ratio']))<1e-10 and abs(axis/full-float(b['payload_ratio']))<1e-10
    records.append(dict(record=key,group=b['group_id'],fold=b['fold_id'],full_bytes=full,basis_bytes_per_record=alloc,
                   fixed_bytes=fixed,history5_bytes=y5,hybrid_bytes=fixed+y5,axis_bytes=axis,
                   fixed_ratio=fixed/full,history5_ratio=y5/full,hybrid_ratio=(fixed+y5)/full,axis_ratio=axis/full,
                   hybrid_smaller_than_axis=int(fixed+y5<axis)))
write('paired_transmission_contracts.csv',records)
def median(col):
    c=Fraction(0)
    for r in sorted(records,key=lambda r:r[col]):
        c+=Fraction(1,len(groups)*groups[r['group']])
        if c>=Fraction(1,2):
            return r[col]
ratios=['fixed_ratio','history5_ratio','hybrid_ratio','axis_ratio']
write('transmission_summary.csv',[dict(contract=k,group_equal_median=median(k),group_equal_mean=sum(r[k]/(len(groups)*groups[r['group']]) for r in records)) for k in ratios])
print('group-equal medians',[(k,median(k)) for k in ratios])
print('Hybrid cheaper in',sum(r['hybrid_smaller_than_axis'] for r in records),'records')
if not (out/'hybrid_queries.csv').is_file(): sys.exit(0)
def querykey(r):
    return r['record'],r['m'],r['directions'],r['rotation_deg']
hybrid={querykey(r):r for r in read(out/'hybrid_queries.csv')}
results=read(out/'receiver_queries.csv')
assert len(results)==len(hybrid)==30
for r in results:
    r.update({k:float(v) for k,v in hybrid[querykey(r)].items() if k.startswith('history_')})
    assert float(r['bound_violation'])<=1e-8 and float(r['max_interval_violation'])<=1e-8
    assert float(r['field_error'])<=float(r['field_bound'])+1e-8 and float(r['location_deficit'])<=float(r['location_bound'])+1e-8
    assert int(r['pass_grid'])==int(max(float(r['field_bound']),float(r['location_bound']))<=0.05)
summary=[]
for task in ['resampling','rotation']:
    for m in ['3','5','both']:
        sub=[r for r in results if (m=='both' or r['m']==m) and ((task=='resampling' and int(r['directions'])>12) or (task=='rotation' and float(r['rotation_deg'])>0))]
        assert len(sub)==(12 if m=='both' else 6)
        summary.append(dict(query=task,exponent=m,comparisons=len(sub),
           grid_pass=sum(int(r['pass_grid']) for r in sub),
           continuous_location_pass=sum(int(r['pass_continuous_location']) for r in sub),
           stale_location_losses_above_5pct=sum(float(r['original_point_deficit'])>.05 for r in sub),
           **{'max_'+k:max(float(r[k]) for r in sub) for k in ['field_error','location_deficit','field_bound','location_bound',
                'history_field_error','history_location_deficit','history_mixed_field_error','history_mixed_location_deficit',
                'history_corrected_field_error','history_corrected_location_deficit','original_point_deficit',
                'linear_or_unchanged_field_error','fourier_or_unchanged_field_error','fourier_or_unchanged_location_deficit']}))
write('query_summary.csv',summary)
print('Query summary saved.')
