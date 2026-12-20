from pathlib import Path
import sys
import numpy as np
import pandas as pd

source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
output = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
output.mkdir(parents=True, exist_ok=True)

def save(tab, filename):
    tab.to_csv(output / (filename + '.csv'), index=False, float_format='%.12g')

def passed(tab):
    return (tab.field_bound <= 0.05) & (tab.control_bound <= 0.05)

def first(tab, mask):
    rows = tab.loc[mask].drop_duplicates('record_id', keep='first')
    assert len(rows) == 336 and (rows['rank'] < rows.dimension).all()
    return rows.set_index('record_id')

def packet(tab):
    return tab.package_bytes + tab.public_basis_amortized_bytes

def lookup(tab, ranks):
    return tab.set_index(['record_id', 'rank']).loc[list(zip(ranks.index, ranks))].reset_index('rank')

paths = sorted((source / 'project/analysis/results/evaluation').glob('*/*/test_metrics.csv'))
data = pd.concat((pd.read_csv(p) for p in paths), ignore_index=True)
data = data.loc[(data.model == 'multilevel54') & (data.method == 'response_POD')].copy()
assert len(data) == 336 * 16 * 2 * 4
assert not data.duplicated(['record_id', 'rank', 'summary', 'm']).any()
assert data.groupby(['summary', 'record_id', 'm']).size().eq(16).all()
assert data.groupby('rank').size().eq(336 * 2 * 4).all()
assert data.groupby('validation_block').group_id.nunique().eq(6).all()

profiles = []
records = []
selected = {}
all_ranks = {}
for label, table in data.groupby('summary'):
    x, y = [table.loc[table.m == m].sort_values(['record_id', 'rank']).reset_index(drop=True) for m in [3, 5]]
    for col in ['record_id', 'group_id', 'validation_block', 'family', 'wind_speed', 'rank', 'package_bytes', 'full_package_bytes', 'public_basis_amortized_bytes']:
        assert x[col].equals(y[col])
    masks = [passed(x), passed(y), passed(x) & passed(y)]
    cubic, quintic, common = [first(x, mask) for mask in masks]
    high = np.maximum(cubic['rank'], quintic['rank'])
    assert (common['rank'] >= high).all()
    assert passed(lookup(y, common['rank'])).all() and passed(common).all()
    selected[label] = common
    all_ranks[label] = x
    rec = common[['group_id', 'validation_block', 'family', 'wind_speed', 'rank']].copy()
    rec['summary'] = label
    rec['cubic_rank'] = cubic['rank']
    rec['quintic_rank'] = quintic['rank']
    rec['max_single_rank'] = high
    for name, mask in zip(['cubic', 'quintic', 'both'], masks):
        rec[name + '_reversal'] = (np.diff(mask.to_numpy(dtype=int).reshape(-1, 16), axis=1) < 0).any(axis=1).astype(int)
    rec['cost_bytes'] = packet(common)
    rec['full_bytes'] = common.full_package_bytes
    rec['ratio_pct'] = 100 * packet(common) / common.full_package_bytes
    records.append(rec.reset_index())
    for m, block in [(3, x), (5, y)]:
        for key in ['field_bound', 'control_bound']:
            bound = block[key].to_numpy().reshape(-1, 16)
            increase = np.diff(bound, axis=1) > 1e-10
            profiles.append([label, m, key, int(increase.any(axis=1).sum()), int(increase.sum()),
                             int((common['rank'] > high).sum()), int(rec['both_reversal'].sum())])
save(pd.concat(records, ignore_index=True), 'dual_selections')
save(pd.DataFrame(profiles, columns=['summary', 'm', 'bound', 'records_with_increase', 'increases',
                                      'above_max_single', 'both_reversals']), 'dual_rank_profiles')

a = selected['axis']
j = selected['joint8_anchor16']
j_at_a = lookup(all_ranks['joint8_anchor16'], a['rank'])
for col in ['group_id', 'validation_block', 'family', 'wind_speed', 'full_package_bytes', 'public_basis_amortized_bytes']:
    assert j[col].equals(a[col])
assert j.index.equals(a.index) and j_at_a.index.equals(a.index)
assert (j['rank'] <= a['rank']).all()
for t in [a, j]:
    basis = t.groupby('validation_block').public_basis_bytes.first()
    assert np.allclose(t.groupby('validation_block').public_basis_amortized_bytes.sum(), basis, rtol=0, atol=1e-6)
full = a.full_package_bytes.to_numpy()
axis = packet(a).to_numpy()
joint = packet(j).to_numpy()
overhead = (j_at_a.package_bytes - a.package_bytes).to_numpy()
rank_change = (j.package_bytes - j_at_a.package_bytes).to_numpy()
delta = (j.package_bytes - a.package_bytes).to_numpy()
assert np.array_equal(overhead + rank_change, delta)
assert np.allclose(joint - axis, delta, rtol=0, atol=1e-7)
n = a.groupby('group_id')['rank'].transform('size').to_numpy()
assert set(n) == {3, 4} and a.group_id.nunique() == 102
weight = 12 // n
family = a.family.astype(str)
block = a.validation_block
blocks = a[['family', 'wind_speed', 'validation_block']].drop_duplicates().sort_values(['family', 'wind_speed']).reset_index(drop=True)
idx = blocks.set_index('validation_block').index.get_indexer(block)
assert (idx >= 0).all()
paired = a[['group_id', 'validation_block', 'family', 'wind_speed']].copy()
paired['axis_rank'] = a['rank']
paired['joint_rank'] = j['rank']
paired['axis_cost_bytes'] = axis
paired['joint_cost_bytes'] = joint
paired['summary_change_bytes'] = overhead
paired['rank_change_bytes'] = rank_change
paired['total_change_bytes'] = delta
paired['change_pp'] = 100 * delta / full
save(paired.reset_index(), 'dual_paired_costs')

def counts(take):
    i = np.asarray(take)
    diff = paired.loc[i].groupby('group_id').total_change_bytes.sum()
    return [int(i.sum()), len(diff), int((delta[i] < 0).sum()), int((diff < 0).sum()),
            int(np.rint(axis[i].sum())), int(np.rint(joint[i].sum())), int(full[i].sum()),
            int(overhead[i].sum()), int(rank_change[i].sum()), int(delta[i].sum()),
            100 * delta[i].sum() / axis[i].sum(), np.average(100 * delta[i] / full[i], weights=weight[i])]

strata = [('all', np.ones(len(a), dtype=bool))]
strata += [(s, family.eq(s)) for s in sorted(family.unique())]
strata += [(b, block.eq(b)) for b in blocks.validation_block]
cols = ['stratum', 'records', 'groups', 'cheaper_records', 'cheaper_groups', 'axis_bytes', 'joint_bytes',
        'full_bytes', 'summary_change_bytes', 'rank_change_bytes', 'total_change_bytes',
        'change_pct_of_axis_total', 'mean_change_pp']
save(pd.DataFrame([[g] + counts(take) for g, take in strata], columns=cols), 'dual_strata')

def weighted_quantile(values, w, q):
    order = np.argsort(values, kind='stable')
    acc = np.cumsum(w[:, order], axis=1)
    threshold = (q * acc[:, -1] + 99) // 100
    k = (acc >= threshold[:, None]).argmax(axis=1)
    return values[order[k]]

def statistics(mult):
    multiplicity = mult[:, idx]
    w = multiplicity * weight
    result = {}
    for name, values in [('rank', (a['rank'].to_numpy(), j['rank'].to_numpy())),
                         ('ratio_pct', (100 * axis / full, 100 * joint / full)),
                         ('allocated_bytes', (axis, joint))]:
        for label, v in zip(['axis', 'joint'], values):
            result[label + '_mean_' + name] = np.average(np.broadcast_to(v, w.shape), axis=1, weights=w)
            for q in [50, 95]:
                result[label + '_p' + str(q) + '_' + name] = weighted_quantile(v, w, q)
        for tag in ['mean', 'p50', 'p95']:
            field = tag + '_' + name
            result['change_' + field] = result['joint_' + field] - result['axis_' + field]
    result['p50_paired_change_pp'] = weighted_quantile(100 * delta / full, w, 50)
    result['p50_paired_change_bytes'] = weighted_quantile(delta, w, 50)
    for label, values in [('total', delta), ('summary', overhead), ('rank', rank_change)]:
        result['change_' + label + '_bytes'] = (values * multiplicity).sum(axis=1)
        result['mean_' + label + '_pp'] = np.average(np.broadcast_to(100 * values / full, w.shape), axis=1, weights=w)
    result['change_pct_of_axis_total'] = 100 * result['change_total_bytes'] / (multiplicity * axis).sum(axis=1)
    return pd.DataFrame(result).mask(lambda x: x.abs() < 1e-10, 0)

weights = np.ones((1, len(blocks)), dtype=np.int64)
point = statistics(weights)
loo = statistics(weights - np.eye(len(blocks), dtype=np.int64))
loo.insert(0, 'omitted', blocks.validation_block)
save(loo, 'dual_block_omissions')
rng = np.random.default_rng(2701)
replicates = 10000
boot = np.zeros((replicates, len(blocks)), dtype=np.int64)
assert list(blocks.groupby('family').size()) == [9, 5, 3]
for _, sub in blocks.groupby('family', sort=True):
    samples = rng.choice(sub.index.to_numpy(), size=(replicates, len(sub)), replace=True)
    for k in sub.index:
        boot[:, k] = (samples == k).sum(axis=1)
assert (boot.sum(axis=1) == 17).all()
sim = pd.concat([statistics(batch) for batch in np.array_split(boot, 20)], ignore_index=True)
effects = pd.DataFrame({'estimate': point.iloc[0], 'lo': sim.quantile(.025, interpolation='linear'),
                        'hi': sim.quantile(.975, interpolation='linear'),
                        'omit_min': loo[point.columns].min(), 'omit_max': loo[point.columns].max()})
save(effects.rename_axis('measure').reset_index(), 'dual_paired_effects')
print(effects.round(6).to_string())
