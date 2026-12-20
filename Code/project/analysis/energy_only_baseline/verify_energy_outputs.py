from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math


def grouped(rows, keys):
    out = defaultdict(list)
    for row in rows:
        out[tuple(row[k] for k in keys)].append(row)
    return out


def number(row, key):
    return float(row[key])


def boolean(row, key):
    return str(row[key]).lower() in ('1', 'true')


def close(x, y):
    assert math.isclose(float(x), float(y), rel_tol=3e-11, abs_tol=3e-12), (x, y)


def moments(rows, key):
    groups = grouped(rows, ['group_id'])
    values = [(number(r, key), Fraction(1, len(groups)*len(rs)))
              for rs in groups.values() for r in rs if math.isfinite(number(r, key))]
    if not values:
        return dict(median=math.nan, p95=math.nan, mean=math.nan, finite_records=0)
    total = sum(w for _, w in values)
    ordered = sorted(values)
    quantiles = []
    for p in [Fraction(1, 2), Fraction(19, 20)]:
        mass = Fraction(0)
        for value, weight in ordered:
            mass += weight
            if mass >= p*total:
                quantiles.append(value)
                break
    return dict(median=quantiles[0], p95=quantiles[1],
                mean=float(sum(v*float(w) for v,w in values)/float(total)),
                finite_records=len(values))


def check_cohort(rows):
    N = len(rows)
    compressed = sum(number(r, 'rank') < number(r, 'dimension') for r in rows)
    B = number(rows[0], 'public_basis_bytes')
    assert (B > 0) == (compressed > 0)
    for r in rows:
        close(number(r, 'cohort_records'), N)
        close(number(r, 'public_basis_bytes'), B)
        close(number(r, 'public_basis_amortized_bytes'), B/N)
        close(number(r, 'energy_only_payload_ratio'),
              (number(r, 'energy_only_package_bytes')+B/N)/number(r, 'full_package_bytes'))
    close(sum(number(r, 'public_basis_amortized_bytes') for r in rows), B)
    return compressed


def self_test():
    rows = [dict(group_id='a', value=2), dict(group_id='a', value=4),
            dict(group_id='b', value=8)]
    out = moments(rows, 'value')
    close(out['median'], 4); close(out['p95'], 8); close(out['mean'], 5.5)
    rows[1]['value'] = math.nan
    out = moments(rows, 'value')
    close(out['median'], 8); close(out['mean'], 6); assert out['finite_records'] == 2
    rows = [dict(rank=k, dimension=6, public_basis_bytes=200,
                 cohort_records=2, public_basis_amortized_bytes=100,
                 energy_only_package_bytes=pak, full_package_bytes=1000,
                 energy_only_payload_ratio=(pak+100)/1000)
            for k,pak in [(2,400),(6,1000)]]
    assert check_cohort(rows) == 1
    for r in rows:
        r.update(rank=6,public_basis_bytes=0,public_basis_amortized_bytes=0,
                 energy_only_package_bytes=1000,energy_only_payload_ratio=1)
    assert check_cohort(rows) == 0
    return dict(status='PASS_INDEPENDENT_ENERGY_CHECKER_SYNTHETIC_ARITHMETIC',
                formal_performance_read=False,synthetic_checks=4,
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


def validate(folder):
    def read(path):
        with path.open(encoding='utf-8-sig',newline='') as f:
            return list(csv.DictReader(f))
    execution = json.loads((folder/'execution_summary.json').read_text(encoding='utf-8-sig'))
    assert execution['cost_schema'] == 'energy_only'
    assert execution['records'] == 1344 and execution['combinations'] == 4
    run = execution['run_label']
    stage = folder.parents[2]
    stat_folder = stage/'postprocess'/'results'/run
    stat_status = json.loads((stat_folder/'statistics_run_summary.json').read_text(encoding='utf-8-sig'))
    assert stat_status['records_per_combination']==336 and stat_status['groups_per_combination']==102 and stat_status['test_blocks']==17
    assert stat_status['statistical_method'] == 'grouped_statistics' and stat_status['run_label'] == run
    rows = read(folder/'energy_only_records.csv')
    summaries = read(folder/'energy_only_summary.csv')
    pp = read(stat_folder/'energy_calibrated_records_all_exponents.csv')
    lookup = {(r['model'],r['method'],r['record_id'],r['m']):r for r in pp}
    combos = grouped(rows,['model','method'])
    assert len(rows) == 1344 and len(combos) == len(summaries) == 4
    fields = ['energy_only_payload_ratio','axis_original_payload_ratio_deployment',
              'source_transform_seconds','package_write_seconds','package_read_seconds']
    summary_lookup = {(r['model'],r['method']):r for r in summaries}
    for key, rs in combos.items():
        assert len(rs) == 336 and len({r['record_id'] for r in rs}) == 336
        assert len({r['group_id'] for r in rs}) == 102 and len({r['validation_block'] for r in rs}) == 17
        s = summary_lookup[key]
        for name in fields:
            out = moments(rs,name)
            for stat in ['median','p95','mean']:
                actual = number(s,name+'_weighted_'+stat)
                if math.isnan(out[stat]): assert math.isnan(actual)
                else: close(actual,out[stat])
            close(number(s,name+'_measured_records'),out['finite_records'])
        for m in [3,5]:
            for name in ['field_error','control_deficit']:
                close(number(s,f'max_m{m}_{name}'),max(number(r,f'm{m}_{name}') for r in rs))
        close(number(s,'compressed_records'),sum(number(r,'rank')<number(r,'dimension') for r in rs))
        close(number(s,'full_fallbacks'),sum(boolean(r,'full_fallback_reused') for r in rs))
    cohorts = grouped(rows,['model','method','fold_id'])
    assert len(cohorts) == 68
    compressed = sum(check_cohort(rs) for rs in cohorts.values())
    for r in rows:
        key = (r['model'],r['method'],r['record_id'])
        a,b = lookup[(*key,'3')], lookup[(*key,'5')]
        assert a['role'] == b['role'] == 'test'
        close(number(r,'rank'),number(a,'rank')); close(number(r,'rank'),number(b,'rank'))
        close(number(r,'axis_original_package_bytes'),number(a,'package_bytes'))
        close(number(r,'axis_original_payload_ratio_raw'),number(a,'payload_ratio_raw'))
        close(number(r,'axis_original_payload_ratio_deployment'),number(a,'payload_ratio'))
        for m,p in [(3,a),(5,b)]:
            for name in ['field_error','control_deficit']:
                close(number(r,f'm{m}_{name}'),number(p,name))
        full = number(r,'rank') == number(r,'dimension')
        assert boolean(r,'full_fallback_reused') == full
        assert boolean(r,'readback_verified') == (not full)
        assert math.isnan(number(r,'energy_only_receiver_seconds'))
        assert r['prediction_source'] == 'shared_formal_axis_prediction_same_rank'
        if full:
            close(number(r,'energy_only_package_bytes'),number(r,'full_package_bytes'))
            close(number(r,'source_transform_seconds'),0)
            assert math.isnan(number(r,'package_read_seconds'))
        else:
            assert all(math.isfinite(number(r,k)) and number(r,k)>=0 for k in
                       ['source_transform_seconds','package_write_seconds','package_read_seconds'])
    assert compressed == execution['measured_compressed_packets']
    manifest = read(folder/'input_code_sha256.csv')
    def resolve_input(value):
        p = Path(value.replace(chr(92), '/'))
        if not p.is_absolute():
            p = stage.parent / p
        p = p.resolve(strict=True)
        if not p.is_relative_to(stage.parent.resolve()):
            raise ValueError('Input must belong to this calculation directory.')
        return p
    manifest_hashes = {str(resolve_input(item['path'])):item['sha256'].lower() for item in manifest}
    for item in manifest:
        path = resolve_input(item['path'])
        assert path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == item['sha256'].lower(), str(path)
    for row in rows:
        public_path = stage/'results'/run/row['model']/row['fold_id']/('public_'+row['method']+'.mat')
        record_path = stage/'cache'/'records'/(row['record_id']+'.mat')
        assert row['public_basis_sha256'].lower() == manifest_hashes[str(public_path.resolve())]
        assert row['record_cache_sha256'].lower() == manifest_hashes[str(record_path.resolve())]
    return dict(status='PASS_INDEPENDENT_COMPLETED_ENERGY_COST_OUTPUTS',run_label=run,
        records=len(rows),combinations=len(combos),deployment_cohorts=len(cohorts),
        original_axis_costs_preserved=True,errors_match_identical_formal_rank=True,
        common_basis_bytes_counted_once_per_cohort=True,group_equal_summaries_verified=True,
        actual_basis_and_record_file_dependencies_verified=True,cost_schema='energy_only',
        measured_compressed_packets=compressed,full_fallbacks_reused=len(rows)-compressed,
        energy_only_receiver_measured=False,
        measured_records_field_scope='finite values included in summary; FULL transform zero is assigned by identity, FULL write time reuses formal measurement, FULL read time is NaN',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path,nargs='?')
    parser.add_argument('--self-test',action='store_true')
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
        output = Path(__file__).resolve().parent/'independent_checker_synthetic_validation.json'
    else:
        assert args.directory is not None, 'Provide a completed output folder.'
        result = validate(args.directory.resolve())
        output = args.directory/'independent_energy_verification.json'
    output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))
