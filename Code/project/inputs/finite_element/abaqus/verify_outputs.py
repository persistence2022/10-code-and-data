import csv
import hashlib
import json
import math
from pathlib import Path


def cross(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]


def norm(v):
    return math.sqrt(sum(x*x for x in v))


report={'solver':'Abaqus/Standard 2025','units':'m,N,kg,Pa','meshes':{}}
for size,modelname in [('2m','paper_tower_baseline_2p0m.json'),('1m','paper_tower_baseline_1p0m.json')]:
    path=Path('../parameters')/modelname
    model=json.loads(path.read_text(encoding='utf-8-sig'))
    manifest=json.loads(Path('tower_baseline_'+size+'.manifest.json').read_text(encoding='utf8'))
    extraction=json.loads((Path('results_'+size)/'extraction_manifest.json').read_text(encoding='utf8'))
    rows=list(csv.DictReader(open(Path('results_'+size)/'base_resultants.csv',encoding='utf-8-sig')))
    reactions={r['load_case']:r for r in rows}
    nodes={n['id']:n['xyz'] for n in model['nodes']}
    sections={s['id']:s for s in model['sections']}
    masses=[]
    for e in model['elements']:
        a,b=nodes[e['n1']],nodes[e['n2']]
        length=norm([b[i]-a[i] for i in range(3)])
        s=sections[e['section']]
        masses.append((e['component'],s['A']*s['rho']*length,[(a[i]+b[i])/2 for i in range(3)]))
    masses += [(p['component'],p['mass'],nodes[p['node']]) for p in model.get('point_masses',[])]
    checks=[]
    for case in model['load_cases']:
        f,m=[0.0]*3,[0.0]*3
        for node,dof,value in case.get('nodal_loads',[]):
            if dof<=3:
                load=[0.0]*3;load[dof-1]=value
                moment=cross(nodes[node],load)
                f=[f[i]+load[i] for i in range(3)]
                m=[m[i]+moment[i] for i in range(3)]
            else:
                m[dof-4]+=value
        selected=case.get('gravity_components',[])
        g=case.get('gravity',[0,0,0])
        for component,mass,xyz in masses:
            if selected and component not in selected:
                continue
            load=[mass*float(x) for x in g]
            moment=cross(xyz,load)
            f=[f[i]+load[i] for i in range(3)]
            m=[m[i]+moment[i] for i in range(3)]
        row=reactions[case['name']]
        fr=[float(row[k])+f[i] for i,k in enumerate(['Rx','Ry','Rz'])]
        mr=[float(row[k])+m[i] for i,k in enumerate(['Mx_origin','My_origin','Mz_origin'])]
        fr_rel=norm(fr)/max(norm(f),1.0)
        mr_rel=norm(mr)/max(norm(m),1.0)
        checks.append({'case':case['name'],'external_force_N':f,'external_moment_Nm':m,
                       'force_balance_residual_N':fr,'moment_balance_residual_Nm':mr,
                       'force_balance_relative':fr_rel,'moment_balance_relative':mr_rel,
                       'passed':(norm(fr)<0.01 or fr_rel<1e-7) and (norm(mr)<0.1 or mr_rel<1e-7)})
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    msg=Path('tower_baseline_'+size+'.msg').read_text(errors='replace')
    sta=Path('tower_baseline_'+size+'.sta').read_text(errors='replace')
    entry={'model_sha256':sha,'model_hash_matches_generator':sha==manifest['model_sha256'],
           'model_hash_matches_extractor':sha==extraction['model_sha256'],
           'completed':'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in sta,
           'zero_analysis_errors':'0  ERROR MESSAGES' in msg,
           'zero_analysis_warnings':'0  WARNING MESSAGES DURING ANALYSIS' in msg,
           'case_count':len(checks),'mode_count':extraction['counts']['frequency_rows'],
           'mass_kg':sum(mass for _,mass,_ in masses),'balances':checks,
           'all_balances_passed':all(c['passed'] for c in checks)}
    entry['passed']=all(entry[k] for k in ['model_hash_matches_generator','model_hash_matches_extractor','completed','zero_analysis_errors','zero_analysis_warnings','all_balances_passed']) and entry['case_count']==24 and entry['mode_count']==12
    report['meshes'][size]=entry
report['passed']=all(x['passed'] for x in report['meshes'].values())
Path('abaqus_verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({'passed':report['passed'],'meshes':{k:{a:b for a,b in v.items() if a!='balances'} for k,v in report['meshes'].items()}},indent=2))
