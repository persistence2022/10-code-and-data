from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent;project=out.parents[1]
source=project/'inputs/finite_element/parameters/paper_tower_baseline_1p0m.json'
obs_source=project/'recovery/candidate_observations_1p0m.csv'
m=json.loads(source.read_text(encoding='utf-8'));nodes={n['id']:np.array(n['xyz'],dtype=float) for n in m['nodes']}
members={p['id']:p for p in m['original_members'] if p['component'].startswith('lattice')}
assert len(members)==224
rows=[]
for member,p in members.items():
    a,b=nodes[p['n1']],nodes[p['n2']]
    rows.append(dict(Member=member,Node_I=p['n1'],Node_J=p['n2'],Component=p['component'],Panel=p['panel'],
                     XI_m=a[0],YI_m=a[1],ZI_m=a[2],XJ_m=b[0],YJ_m=b[1],ZJ_m=b[2],
                     Length_m=float(np.linalg.norm(b-a)),Diameter_I_m=p['D'],Thickness_m=p['t']))
pd.DataFrame(rows).to_csv(out/'physical_member_geometry_224.csv',index=False)
obs=pd.read_csv(obs_source);points=[]
for point,row in enumerate(obs.itertuples(index=False),1):
    p=members[row.Member];element=m['elements'][row.Element-1]
    a,b=nodes[element['n1']],nodes[element['n2']];ex=(b-a)/np.linalg.norm(b-a)
    local_y=np.array(element['local_y'],dtype=float);ey=local_y-ex*np.dot(local_y,ex);ey/=np.linalg.norm(ey);ez=np.cross(ex,ey)
    center=nodes[p['n1'] if row.End_1I_2J==1 else p['n2']]
    theta=np.deg2rad(row.Angle_deg);surface=center+row.Diameter_m/2*(np.cos(theta)*ey+np.sin(theta)*ez)
    points.append(dict(Point=point,Member=row.Member,End_1I_2J=row.End_1I_2J,Angle_deg=row.Angle_deg,Element=row.Element,
                       CenterX_m=center[0],CenterY_m=center[1],CenterZ_m=center[2],X_m=surface[0],Y_m=surface[1],Z_m=surface[2]))
pd.DataFrame(points).to_csv(out/'physical_observation_geometry_5376.csv',index=False)
report=dict(status='EXPORTED_FROM_ARCHIVED_MODEL',physical_members=len(members),observations=len(points),
            model_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),observation_order_sha256=hashlib.sha256(obs_source.read_bytes()).hexdigest(),
            meaning='Member segments use original physical I/J nodes. Surface points use the actual end-element local axes and H observation diameter/angle.',
            source_figures_are_not_used=True)
(out/'physical_geometry_provenance.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
