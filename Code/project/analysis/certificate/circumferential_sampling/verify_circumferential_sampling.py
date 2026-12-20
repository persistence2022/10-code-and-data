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
    reversals = [unique[0]] + [unique[i] for i in range(1, len(unique)-1)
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
    return total + sum(.5*abs(b-a)**exponent for a, b in zip(stack, stack[1:]))


def write_csv(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


here = Path(__file__).resolve().parent
table = []
for n in [12, 24, 48]:
    for m in [3, 5]:
        beta = math.cos(math.pi/n)**(-m)
        table.append(dict(n=n, m=m, beta=beta, beta_minus_one=beta-1,
            beta_minus_one_percent=100*(beta-1), sampled_control_threshold=.05,
            continuous_control_upper=1-.95/beta,
            continuous_control_upper_percent=100*(1-.95/beta)))
write_csv(here/'sharp_sampling_constants.csv', table)


times = [i/32 for i in range(65)]
f = [-math.cos(2*math.pi*t) for t in times]
z = [0.0]*len(times)
cases = [
    ('zero', z, z, z),
    ('constant_histories', [5.0]*65, [2.0]*65, [-3.0]*65),
    ('axial_only', f, z, z),
    ('nonproportional', [math.sin(3.7*t)+.2*t for t in times],
        [math.cos(5.3*t)+.2*math.sin(19*t) for t in times],
        [math.sin(8.1*t)-.6*math.cos(11.7*t) for t in times]),
]
validation, signals, saturation = [], [], []
max_identity_error = max_control_excess = max_peak_excess = 0.0
max_saturation_error = 0.0
min_first_coefficient = 1.0
for n in [12, 24, 48]:
    delta = math.pi/n
    active_cases = cases + [('half_grid_pure_bending', z,
        [x*math.cos(delta) for x in f], [x*math.sin(delta) for x in f])]
    for label, a, b, c in active_cases:
        for i, t in enumerate(times):
            signals.append(dict(case=label,n=n,sample=i,time=t,a=a[i],b=b[i],c=c[i]))
        stress = lambda theta: [aa+bb*math.cos(theta)+cc*math.sin(theta)
            for aa,bb,cc in zip(a,b,c)]
        sampled = [stress(2*math.pi*j/n) for j in range(n)]
        dense = []
        for j in range(16*n):
            theta = 2*math.pi*j/(16*n)
            left = j//16
            phi = theta-(2*math.pi*left/n+delta)
            c1 = math.sin(delta-phi)/math.sin(2*delta)
            c2 = math.sin(delta+phi)/math.sin(2*delta)
            h = (c1+c2-1)/2
            min_first_coefficient = min(min_first_coefficient, c1-h)
            truth = stress(theta)
            opposite = sampled[(left+n//2)%n]
            recovered = [(c1-h)*x+c2*y-h*zv for x,y,zv in
                zip(sampled[left],sampled[(left+1)%n],opposite)]
            err = max(abs(x-y) for x,y in zip(truth,recovered))
            scale = max(1.0, max(map(abs, truth)))
            max_identity_error = max(max_identity_error, err/scale)
            dense.append(truth)
        for m in [3,5]:
            beta = math.cos(delta)**(-m)

            grid_j = [damage(v,m) for v in sampled]
            dense_j = [damage(v,m) for v in dense]
            grid_peak, dense_peak = max(grid_j), max(dense_j)
            peak_excess = (dense_peak-beta*grid_peak)/max(1.0,dense_peak)
            max_peak_excess = max(max_peak_excess, peak_excess)
            max_local_control_excess = 0.0
            if grid_peak > 0:
                for val in grid_j:
                    c_grid = 1-val/grid_peak
                    c_dense = 1-val/dense_peak
                    max_local_control_excess = max(max_local_control_excess,
                        c_dense-(1-(1-c_grid)/beta))
            max_control_excess = max(max_control_excess,max_local_control_excess)
            validation.append(dict(case=label,n=n,m=m,samples=len(times),
                sampled_angles=n,diagnostic_dense_angles=16*n,grid_peak=grid_peak,
                dense_probe_peak=dense_peak,beta=beta,
                dense_probe_over_grid=dense_peak/grid_peak if grid_peak else 1.0,
                normalized_peak_bound_excess=peak_excess,
                control_bound_excess=max_local_control_excess))
            if label == 'half_grid_pure_bending':


                continuous_peak = damage(f,m)
                ratio = continuous_peak/grid_peak
                residual = abs(ratio-beta)
                max_saturation_error = max(max_saturation_error,residual)
                saturation.append(dict(n=n,m=m,grid_peak=grid_peak,
                    analytic_continuous_peak=continuous_peak,ratio=ratio,
                    sharp_beta=beta,absolute_ratio_error=residual))
write_csv(here/'synthetic_signals.csv',signals)
write_csv(here/'synthetic_validation.csv',validation)
write_csv(here/'sharpness_attainment.csv',saturation)
tolerance = 2e-12
assert max_identity_error < tolerance
assert min_first_coefficient > -tolerance
assert max_control_excess < tolerance
assert max_peak_excess < tolerance
assert max_saturation_error < tolerance
result = dict(status='PASS_INDEPENDENT_SYNTHETIC_CIRCUMFERENTIAL_BOUND',
    python_version=platform.python_version(),date='2026-10-18',
    formal_performance_read=False,matlab_executed_for_this_extension=False,
    frozen_core_modified=False,cases=5,n=[12,24,48],m=[3,5],test_rows=len(validation),
    rainflow='independent complete-half-cycle three-point stack; prior MATLAB comparison in certificate/results/independent_rf_check.json',
    dense_angle_probes_per_n='16*n; diagnostic check only, continuous inequality is proved analytically',
    max_relative_identity_residual=max_identity_error,
    minimum_computed_c1_minus_h=min_first_coefficient,
    max_normalized_peak_bound_excess=max_peak_excess,
    max_control_bound_excess=max_control_excess,
    max_sharpness_ratio_error=max_saturation_error,comparison_tolerance=tolerance,
    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(here/'validation_summary.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
print(json.dumps(table,indent=2))
