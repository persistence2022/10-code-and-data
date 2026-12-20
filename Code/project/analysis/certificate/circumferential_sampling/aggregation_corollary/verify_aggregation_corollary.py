from pathlib import Path
import csv
import hashlib
import json
import math
import platform


def damage(v, exponent):
    unique = []
    for x in v:
        if not unique or x != unique[-1]:
            unique.append(x)
    if len(unique) < 2:
        return 0.0
    reversals = [unique[0]] + [unique[i] for i in range(1,len(unique)-1)
        if (unique[i]-unique[i-1])*(unique[i+1]-unique[i]) < 0] + [unique[-1]]
    stack, total = [], 0.0
    for x in reversals:
        stack.append(x)
        while len(stack) >= 3:
            older, newer = abs(stack[-2]-stack[-3]), abs(stack[-1]-stack[-2])
            if older > newer:
                break
            if len(stack) == 3:
                total += .5*older**exponent
                del stack[0]
            else:
                total += older**exponent
                del stack[-3:-1]
    return total+sum(.5*abs(b-a)**exponent for a,b in zip(stack,stack[1:]))


def write_csv(path, rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def scenarios(counts,durations):
    assert all(v>=0 for v in counts) and any(v>0 for v in counts)
    assert all(t>0 for t in durations)
    exposure=sum(c*t for c,t in zip(counts,durations))
    return {
        'A_manufacturer_relative_exposure':[c*t/exposure for c,t in zip(counts,durations)],
        'C_unit_occurrence_counts':[t/sum(durations) for t in durations],
        'B_equal_record_rate':[1/len(durations)]*len(durations),
    }


here=Path(__file__).resolve().parent
parent=here.parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
protected={name:sha(parent/name) for name in ['sharp_sampling_constants.csv','synthetic_validation.csv']}
durations=[2.0,5.0,9.0];counts=[0.0,2.0,7.0];samples=[65,81,97]
weights=scenarios(counts,durations)
metadata=[dict(record=i+1,duration_s=durations[i],samples=samples[i],occurrence_count=counts[i],
               **{name:weight[i] for name,weight in weights.items()}) for i in range(3)]
write_csv(here/'synthetic_record_metadata.csv',metadata)
all_rows=[];signal_rows=[];sharp_rows=[];seminorm_rows=[]
max_peak_excess=max_control_excess=max_representation_error=max_sharp_error=max_triangle_excess=0.0
for n in [4,6,12,24,48]:
    delta=math.pi/n
    for case in ['nonproportional','half_grid_proportional_bending','constant_histories']:
        abc=[]
        for i,(T,N) in enumerate(zip(durations,samples)):
            t=[j*T/(N-1) for j in range(N)]
            f=[math.sin((3+i)*v)+.3*math.cos((8-i)*v) for v in t]
            if case=='nonproportional':
                a=[.3*math.sin((2+i)*v)+.02*v for v in t]
                b=[math.cos((3+i)*v)+.2*math.sin(11*v) for v in t]
                c=[.7*math.sin((5-i/2)*v+i)+.15*math.cos(13*v) for v in t]
            elif case=='half_grid_proportional_bending':
                a=[0.0]*N;b=[v*math.cos(delta) for v in f];c=[v*math.sin(delta) for v in f]
            else:
                a=[float(i)]*N;b=[2.0]*N;c=[-3.0]*N
            abc.append((a,b,c,f))
            for j,v in enumerate(t):
                signal_rows.append(dict(case=case,n=n,record=i+1,sample=j,time=v,a=a[j],b=b[j],c=c[j]))
        for m in [1,3,5]:
            beta=math.cos(delta)**(-m)
            per_record=[]
            for i,(a,b,c,_) in enumerate(abc):
                per_record.append([damage([aa+bb*math.cos(th)+cc*math.sin(th)
                    for aa,bb,cc in zip(a,b,c)],m)/durations[i]
                    for th in [2*math.pi*j/(16*n) for j in range(16*n)]])
            for scenario,alpha in weights.items():
                field=[sum(alpha[i]*per_record[i][j] for i in range(3)) for j in range(16*n)]
                grid=field[::16];S=max(grid);C=max(field)
                peak_excess=(C-beta*S)/max(1,C)
                max_peak_excess=max(max_peak_excess,peak_excess)
                local_control_excess=0.0
                if S>0:
                    for value in grid:
                        local_control_excess=max(local_control_excess,(1-value/C)-(1-(value/S)/beta))
                max_control_excess=max(max_control_excess,local_control_excess)

                direct_root=sum(alpha[i]/durations[i]*damage(abc[i][0],m) for i in range(3))**(1/m)
                rate_root=sum(alpha[i]*(damage(abc[i][0],m)/durations[i]) for i in range(3))**(1/m)
                representation_error=abs(direct_root-rate_root)/max(1,direct_root)
                max_representation_error=max(max_representation_error,representation_error)
                all_rows.append(dict(case=case,n=n,m=m,scenario=scenario,grid_peak=S,dense_probe_peak=C,beta=beta,
                    dense_over_grid=C/S if S else 1.0,normalized_peak_bound_excess=peak_excess,
                    max_controller_bound_excess=local_control_excess,
                    direct_sum_representation_error=representation_error,
                    weighted_sum_of_individual_dense_peaks=sum(alpha[i]*max(per_record[i]) for i in range(3))))
                if case=='half_grid_proportional_bending':
                    true_peak=sum(alpha[i]*damage(abc[i][3],m)/durations[i] for i in range(3))
                    err=abs(true_peak/S-beta);max_sharp_error=max(max_sharp_error,err)
                    sharp_rows.append(dict(n=n,m=m,scenario=scenario,grid_peak=S,
                        analytic_continuous_peak=true_peak,ratio=true_peak/S,beta=beta,absolute_ratio_error=err))
                if n==4 and case=='nonproportional':
                    def joint_root(records):
                        return sum(alpha[i]/durations[i]*damage(records[i],m) for i in range(3))**(1/m)
                    x=[r[0] for r in abc];y=[r[1] for r in abc]
                    lhs=joint_root([[v+w for v,w in zip(xx,yy)] for xx,yy in zip(x,y)])
                    rhs=joint_root(x)+joint_root(y)
                    excess=(lhs-rhs)/max(1,rhs);max_triangle_excess=max(max_triangle_excess,excess)
                    seminorm_rows.append(dict(m=m,scenario=scenario,root_of_sum=lhs,sum_of_roots=rhs,normalized_excess=excess))
write_csv(here/'synthetic_aggregation_validation.csv',all_rows)
write_csv(here/'synthetic_signals.csv',signal_rows)
write_csv(here/'sharpness_attainment.csv',sharp_rows)
write_csv(here/'direct_sum_triangle_checks.csv',seminorm_rows)

stage=here.parents[2]
manifest=stage/'mechanics/archive_aggregation/aggregation_manifest.csv'
with manifest.open(encoding='utf-8-sig',newline='') as f:
    records=list(csv.DictReader(f))
actual_durations=[float(r['duration_s']) for r in records]
actual_counts=[float(r['manufacturer_count_raw']) for r in records]
assert len(records)==342 and all(math.isfinite(t) and t>0 for t in actual_durations)
assert all(math.isfinite(c) and c>=0 for c in actual_counts) and any(c>0 for c in actual_counts)
actual_weights=scenarios(actual_counts,actual_durations)
assert all(all(v>=0 for v in vals) and math.isclose(sum(vals),1,rel_tol=1e-13) for vals in actual_weights.values())
manifest_check=dict(status='PASS_AGGREGATION_INPUT_WEIGHT_CONDITIONS_ONLY',manifest=manifest.relative_to(stage.parent).as_posix(),
    manifest_sha256=sha(manifest),records=len(records),positive_duration_records=sum(t>0 for t in actual_durations),
    nonnegative_count_records=sum(c>=0 for c in actual_counts),positive_count_records=sum(c>0 for c in actual_counts),
    scenarios=list(actual_weights),formal_performance_read=False,absolute_lifetime_assigned=False)
(here/'archive_input_weight_conditions.json').write_text(json.dumps(manifest_check,indent=2),encoding='utf-8')
assert all(sha(parent/name)==value for name,value in protected.items())
tol=3e-12
assert max(max_peak_excess,max_control_excess,max_representation_error,max_sharp_error,max_triangle_excess)<tol
report=dict(status='PASS_INDEPENDENT_POSITIVE_WEIGHT_AGGREGATION_COROLLARY',python_version=platform.python_version(),
    synthetic_records=3,different_durations=durations,different_sample_counts=samples,occurrence_counts=counts,
    zero_weight_record_tested=True,n=[4,6,12,24,48],m=[1,3,5],scenarios=list(weights),
    validation_rows=len(all_rows),sharpness_rows=len(sharp_rows),triangle_checks=len(seminorm_rows),
    max_normalized_peak_bound_excess=max_peak_excess,max_controller_bound_excess=max_control_excess,
    max_direct_sum_representation_error=max_representation_error,max_sharpness_ratio_error=max_sharp_error,
    max_normalized_direct_sum_triangle_excess=max_triangle_excess,comparison_tolerance=tol,
    formal_performance_read=False,matlab_executed=False,frozen_core_modified=False,
    protected_sources_unchanged=protected,script_sha256=sha(Path(__file__)),
    scope='pointwise positive-weight aggregate followed by spatial maximum; dense angular probes are diagnostics and the continuum bound has an algebraic proof')
(here/'validation_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
source_paths=[p for p in sorted(here.iterdir()) if p.is_file() and p.name!='source_manifest.json']
source_paths += [parent/name for name in protected]
source_paths += [manifest,stage/'mechanics/archive_aggregation/aggregate_archive.m']
source_rows=[dict(path=p.relative_to(stage.parent).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in source_paths]
(here/'source_manifest.json').write_text(json.dumps(source_rows,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
print(json.dumps(manifest_check,indent=2))
