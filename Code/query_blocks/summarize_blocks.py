from pathlib import Path
import sys
import numpy as np
import pandas as pd

def summarize(root):
    a = pd.read_csv(root/'axis_queries.csv')
    h = pd.read_csv(root/'hybrid_queries.csv')
    keys = ['record', 'directions', 'rotation_deg', 'm']
    frame = a.merge(h.drop(columns='rank'), on=keys, validate='one_to_one')
    assert len(frame) == 560 and frame.record.nunique() == 56
    assert frame.groupby('record').size().eq(10).all()
    assert frame[['bound_violation', 'max_interval_violation']].max().max() < 1e-8
    assert (frame.pass_grid == ((frame.field_bound <= .05) & (frame.location_bound <= .05))).all()
    assert np.allclose(frame.continuous_location_bound, 1 - (1 - frame.location_bound) *
                       np.cos(np.pi / frame.directions)**frame.m, rtol=1e-11, atol=1e-12)
    results = []
    for change, mask in [('rotation', frame.rotation_deg > 0), ('refinement', frame.directions > 12)]:
        q = frame.loc[mask]
        assert len(q) == 224
        for part in ('both', 3, 5):
            v = q if part == 'both' else q.loc[q.m == part]
            for label, prefix in [('Axis',''), ('linear_or_fixed','linear_or_unchanged_'),
                                  ('fourier_or_fixed','fourier_or_unchanged_'),
                                  ('five_histories','history_'), ('hybrid','history_corrected_')]:
                if change == 'rotation' and label in ('fourier_or_fixed', 'hybrid'):
                    continue
                if change == 'rotation':
                    label = {'linear_or_fixed':'unchanged_field'}.get(label,label)
                else:
                    label = {'linear_or_fixed':'linear', 'fourier_or_fixed':'fourier'}.get(label,label)
                fe = v[prefix + 'field_error']
                ld = v[prefix + 'location_deficit']
                datum = dict(change=change, m=part, predictor=label, cases=len(v),
                             max_field_error_pct=100*fe.max(), max_location_deficit_pct=100*ld.max(),
                             observed_both_pass=int(((fe<=.05)&(ld<=.05)).sum()),
                             observed_maximum=int((ld<=1e-10).sum()),
                             deficit_above_5pct=int((ld>.05).sum()))
                if label == 'Axis':
                    datum.update(field_certified=int((v.field_bound<=.05).sum()),
                                 location_certified=int((v.location_bound<=.05).sum()),
                                 both_certified=int(v.pass_grid.sum()),
                                 continuous_location_certified=int(v.pass_continuous_location.sum()),
                                 both_and_continuous=int(v.pass_grid_and_continuous_location.sum()),
                                 continuous_min_pct=100*v.continuous_location_bound.min(),
                                 continuous_max_pct=100*v.continuous_location_bound.max(),
                                 original_point_above_5pct=int((v.original_point_deficit>.05).sum()))
                results.append(datum)
    split = frame[(frame.rotation_deg > 0) | (frame.directions > 12)].groupby(['rotation_deg','directions','m'])
    split.agg(evaluations=('record','size'),both_sampled=('pass_grid','sum'),
              continuous_location=('pass_continuous_location','sum'),
              both_and_continuous=('pass_grid_and_continuous_location','sum')).reset_index().to_csv(
              root/'resolution_effects.csv',index=False)
    pd.DataFrame(results).to_csv(root/'query_outcomes.csv',index=False,float_format='%.12g')

if __name__ == '__main__':
    summarize(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
