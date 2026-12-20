from pathlib import Path
import csv
import math
import sys
from collections import defaultdict

def main(source, out):
    out.mkdir(exist_ok=True, parents=True)
    curves = defaultdict(list)
    for path in sorted((source / 'project/analysis/results/evaluation/multilevel54').glob('*/test_metrics.csv')):
        with path.open(encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                if (row['method'], row['summary'], row['m']) != ('response_POD', 'axis', '3'):
                    continue
                f, c = float(row['field_bound']), float(row['control_bound'])
                if c > min(1.0, 2 * f) + 1e-8:
                    raise ArithmeticError(row['record_id'])
                cost = float(row['package_bytes']) + float(row['public_basis_amortized_bytes'])
                curves[row['record_id']].append((int(row['rank']), f, c, cost, row['validation_block']))
    if len(curves) != 336:
        raise ValueError('Expected 336 records')
    rules = [('field_5', .05, 1.0), ('field_2.5', .025, 1.0), ('field_and_location_5', .05, .05)]
    selected = defaultdict(list)
    for name, rows in sorted(curves.items()):
        rows.sort()
        if len(rows) != 16 or len(set(r[0] for r in rows)) != 16:
            raise ValueError(name)
        for label, fmax, cmax in rules:
            rank, f, c, b, block = next(r for r in rows if r[1] <= fmax and r[2] <= cmax)
            if rank >= 54:
                raise ValueError('Basis allocation requires reduced ranks for this comparison')
            selected[label].append((name, block, rank, f, c, b))
    with (out / 'location_ranks.csv').open('w', newline='', encoding='utf-8') as stream:
        w = csv.writer(stream)
        w.writerow(['rule', 'record_id', 'block', 'rank', 'field_bound', 'location_bound', 'allocated_bytes'])
        for label, rows in selected.items():
            w.writerows((label, *r) for r in rows)
    direct = selected['field_and_location_5']
    with (out / 'location_costs.csv').open('w', newline='', encoding='utf-8') as stream:
        w = csv.writer(stream)
        w.writerow(['rule', 'records', 'blocks', 'bytes', 'max_field_pct', 'max_location_pct', 'records_location_above_5pct', 'lower_rank_than_direct', 'higher_rank_than_direct', 'direct_saving_pct'])
        for label, rows in selected.items():
            total = round(math.fsum(r[5] for r in rows))
            net = total - round(math.fsum(r[5] for r in direct))
            w.writerow([label, len(rows), len({r[1] for r in rows}), total, 100 * max(r[3] for r in rows),
                        100 * max(r[4] for r in rows), sum(r[4] > .05 for r in rows),
                        sum(r[2] < d[2] for r, d in zip(rows, direct)),
                        sum(r[2] > d[2] for r, d in zip(rows, direct)), 100 * net / total])

if __name__ == '__main__':
    root = Path(__file__).resolve().parents[1]
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else root,
         Path(sys.argv[2]) if len(sys.argv) > 2 else root / 'assessment')
