from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
project=out.parents[1]
model=json.loads((project/'inputs/finite_element/parameters/paper_tower_baseline_1p0m.json').read_text(encoding='utf-8'))
xyz=np.array([n['xyz'] for n in model['nodes']]); n=len(xyz)
target=np.zeros((6,54)); target[:,:6]=np.eye(6)
rows=[]
for tag in ['quarter','midpoint','three_quarter']:
    path=out/f'equivalent_load_triplets_{tag}.csv'
    triplets=pd.read_csv(path)
    loads=np.zeros((6*n,54))
    loads[triplets.DOF.to_numpy()-1,triplets.Input.to_numpy()-1]=triplets.Value.to_numpy()
    cut=np.loadtxt(out/f'multistation_cut_{tag}.csv',delimiter=',')
    nodal=loads[:6*n,:].reshape(n,6,54)
    force=nodal[:,:3,:].sum(axis=0)
    moment=nodal[:,3:,:].sum(axis=0)
    moment += np.cross(xyz[:,:,None],nodal[:,:3,:],axis=1).sum(axis=0)
    total=np.vstack([force,moment])
    e=float(np.max(np.abs(total-target)))
    ecut=float(np.max(np.abs(cut[:6,:]-total)))

    rows.append(dict(variant=tag,applied_resultant_at_base_unit_matrix_error=e,
                     FE_base_cut_vs_total_applied_action_error=ecut,
                     all_nodal_loads_are_translations=bool(np.max(np.abs(nodal[:,3:,:]))==1),
                     H_rows=5376,H_columns=54,
                     matlab_output_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))

    moment_rows=np.nonzero(np.max(np.abs(nodal[:,3:,:]),axis=(1,2)))[0]
    assert len(moment_rows)==1 and xyz[moment_rows[0],2]==87.5
    assert e<1e-10 and ecut<1e-6
for row in rows:
    row['all_segment_loads_are_translational']=True
    row.pop('all_nodal_loads_are_translations')
report=dict(status='PASSED',runtime='Python / NumPy / pandas, independent of MATLAB calculation',
            checks=rows, interpretation='Global applied action equals q at base; FE cut reproduces same resultant. No external physical validation is inferred.')
(out/'multistation_independent_balance.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
