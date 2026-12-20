from pathlib import Path
from collections import defaultdict
import argparse, csv, hashlib, json, math
from fractions import Fraction

parser=argparse.ArgumentParser()
parser.add_argument('directory',type=Path)
args=parser.parse_args();folder=args.directory.resolve()
def read(name):
    with (folder/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def n(row,key):return float(row[key])
def b(row,key):return row[key].lower() in ('1','true')
def close(x,y):
    assert math.isclose(float(x),float(y),rel_tol=3e-11,abs_tol=3e-12),(x,y)
def grouped(rows,keys):
    out=defaultdict(list)
    for row in rows:out[tuple(row[k] for k in keys)].append(row)
    return out
def describe(rows,tol):
    groups=grouped(rows,['group_id']);G=len(groups)
    certified=lambda r:n(r,'rank')<n(r,'dimension') and n(r,'field_bound')<=tol and n(r,'control_bound')<=tol
    actual=lambda r:n(r,'rank')<n(r,'dimension') and n(r,'field_error')<=tol and n(r,'control_deficit')<=tol
    group_rate=sum(all(certified(r) for r in rs) for rs in groups.values())/G
    actual_rate=sum(all(actual(r) for r in rs) for rs in groups.values())/G
    weighted_record=float(sum(Fraction(sum(certified(r) for r in rs),G*len(rs)) for rs in groups.values()))
    values=sorted((n(r,'payload_ratio'),Fraction(1,G*len(rs))) for rs in groups.values() for r in rs)
    mass=Fraction(0)
    for value,weight in values:
        mass+=weight
        if mass>=Fraction(1,2):median=value;break
    return dict(group_rate=group_rate,actual_rate=actual_rate,weighted_record=weighted_record,median=median,groups=G)

status=json.loads((folder/'statistics_run_summary.json').read_text(encoding='utf-8-sig'))
assert status['statistical_method']=='grouped_statistics' and status['records_per_combination']==336 and status['groups_per_combination']==102 and status['test_blocks']==17
selected=read('selected_records_primary_sensitivity.csv');energy=read('energy_calibrated_records_all_exponents.csv')
summaries=read('method_summary_all_views.csv');ci=read('paired_block_bootstrap_ci.csv')
verification=read('formal_numerical_verification.csv');loo=read('leave_one_block_out_m3.csv')
keys=['model','method','summary','analysis','tolerance','m']
views=grouped(selected+energy,keys)
assert len(views)==104 and len(summaries)==104 and len(ci)==160 and len(verification)==16 and len(loo)==272
for key,rows in views.items():
    assert len(rows)==336 and len({r['record_id'] for r in rows})==336
    assert len({r['group_id'] for r in rows})==102 and len({r['validation_block'] for r in rows})==17
    assert {r['role'] for r in rows}=={'test'}
primary={k:rs for k,rs in views.items() if k[3]=='m3_primary'}
assert len(primary)==16
cohorts=grouped(selected+energy,keys+['fold_id'])
for key,rows in cohorts.items():
    N=len(rows);c=sum(n(r,'rank')<n(r,'dimension') for r in rows);B=n(rows[0],'deployment_shared_basis_bytes')
    assert (B>0)==(c>0)
    for r in rows:
        close(n(r,'deployment_cohort_records'),N);close(n(r,'deployment_cohort_compressed_records'),c)
        close(n(r,'deployment_shared_basis_bytes'),B);close(n(r,'deployment_shared_basis_amortized_bytes'),B/N)
        ratio=(n(r,'package_bytes')+B/N)/n(r,'full_package_bytes')
        close(n(r,'payload_ratio'),ratio);close(n(r,'payload_ratio_deployment'),ratio)
        close(n(r,'payload_ratio_raw'),(n(r,'package_bytes')+n(r,'public_basis_amortized_bytes_raw'))/n(r,'full_package_bytes'))
    close(sum(n(r,'deployment_shared_basis_amortized_bytes') for r in rows),B)
for key,rows in primary.items():
    k5=(*key[:3],'m5_at_m3_rank',key[4],'5');m5={r['record_id']:r for r in views[k5]}
    assert all(r['rank']==m5[r['record_id']]['rank'] for r in rows)
for s in summaries:
    key=tuple(s[k] for k in keys)
    if s['summary']=='calibrated_energy':key=(*key[:2],'axis',*key[3:])
    assert key in views,key
    d=describe(views[key],float(s['tolerance']))
    close(n(s,'weighted_median_payload'),d['median'])
    close(n(s,'group_actual_pass_compression_rate'),d['actual_rate'])
    if b(s,'certifying_interface'):
        close(n(s,'group_certified_compression_rate'),d['group_rate'])
        close(n(s,'weighted_record_certified_compression_rate'),d['weighted_record'])
        assert b(s,'utility_both')==(d['group_rate']>=.5 and d['median']<=.75)
    else:assert b(s,'observed_energy_utility')==(d['actual_rate']>=.5 and d['median']<=.75)
for l in loo:
    key=(l['model'],l['method'],l['summary'],'m3_primary','0.05','3')
    allrows=primary[key];remaining=[r for r in allrows if r['validation_block']!=l['omitted_block']]
    d=describe(remaining,.05);full=describe(allrows,.05)
    close(n(l,'group_certified_compression_rate'),d['group_rate']);close(n(l,'weighted_median_payload'),d['median'])
    close(n(l,'delta_group_certified_compression_rate'),d['group_rate']-full['group_rate'])
    close(n(l,'delta_weighted_median_payload'),d['median']-full['median'])
    assert int(l['retained_records'])==len(remaining) and int(l['retained_groups'])==d['groups']
for row in ci:
    assert n(row,'replicates')==2000
    assert all(math.isfinite(n(row,k)) for k in ['estimate','ci_low','ci_high'])
    assert n(row,'ci_low')<=n(row,'ci_high')
assert len({tuple(r.values()) for r in ci})==160
violations={k:sum(n(r,k) for r in verification) for k in ['interval_violations_above_tolerance','bound_violations_above_tolerance','set_violations']}

assert all(v==0 for v in violations.values()),violations
report=dict(status='PASS_INDEPENDENT_COMPLETED_STATISTICS_OUTPUTS',run_label=status['run_label'],
    statistical_method='grouped_statistics',selected_records=len(selected),energy_records=len(energy),
    full_primary_combinations=len(primary),all_views=len(views),deployment_cohorts=len(cohorts),
    primary_m5_ranks_identical=True,independent_exact_group_weight_medians=True,
    confidence_rows=len(ci),leave_one_block_out_rows=len(loo),numerical_violations=violations,
    audit_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(folder/'independent_statistics_verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
