import argparse
import csv
import hashlib
import json
import math
import os
from odbAccess import openOdb


def write_csv(path, rows, columns):
    with open(path, 'w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def values(field):
    result = {}
    for v in field.values:
        try:
            data = v.dataDouble
        except Exception:
            data = v.data
        try:
            data = [float(x) for x in data]
        except TypeError:
            data = [float(data)]
        result[(v.instance.name, v.nodeLabel)] = data
    return result


def extract(odb_path, model_path, output_dir):
    os.makedirs(output_dir,exist_ok=True)
    with open(model_path,encoding='utf-8-sig') as stream:
        model = json.load(stream)
    nodes = {int(n['id']): n for n in model['nodes']}
    elements = {int(e['id']): e for e in model['elements']}
    axes = {}
    for label, e in elements.items():
        delta = [nodes[e['n2']]['xyz'][i]-nodes[e['n1']]['xyz'][i] for i in range(3)]
        length = math.sqrt(sum(v*v for v in delta))
        x = [v/length for v in delta]
        y = e['local_y']
        z = [x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]
        axes[label] = [x,y,z]
    odb = openOdb(os.path.abspath(odb_path),readOnly=True)
    static_rows, modal_rows, frequency_rows = [], [], []
    nodal_force_rows, section_rows = [], []
    metadata = {'odb_file':os.path.abspath(odb_path),'model_file':os.path.abspath(model_path),
                'model_sha256':hashlib.sha256(open(model_path,'rb').read()).hexdigest(),
                'steps':{},'force_convention':'CSV *_resisting = -NFORC (global), or -[x;y;z]*NFORC (local), verified as K_e*q_e. Subtract the consistent body-load vector f_e before comparing with physical end actions K_e*q_e-f_e.',
                'section_caveat':'SF2 and SF3 are not available physically for B33; zero ODB placeholders must not be interpreted as zero shear',
                'frequency_source':'EIGFREQ history (higher precision than rounded frame.frequency)'}
    for step_name, step in odb.steps.items():
        is_modal = str(step.domain) == 'MODAL'
        metadata['steps'][step_name] = {'frame_count':len(step.frames),'domain':str(step.domain)}
        case_name = step_name.split('_',1)[1] if step_name.startswith('LC') and '_' in step_name else step_name
        frequencies, eigenvalues, generalized_masses = {}, {}, {}
        if is_modal:
            for region in step.historyRegions.values():
                for key, target in [('EIGFREQ',frequencies),('EIGVAL',eigenvalues),('GM',generalized_masses)]:
                    if key in region.historyOutputs:
                        target.update({int(k):float(v) for k,v in region.historyOutputs[key].data})
        frames = [f for f in step.frames if f.mode > 0] if is_modal else [step.frames[-1]]
        for frame in frames:
            fields = frame.fieldOutputs
            metadata['steps'][step_name]['fields'] = list(fields.keys())
            nodal_fields = {key:values(fields[key]) for key in ['U','UR','RF','RM'] if key in fields}
            identities = sorted(nodal_fields.get('U',{}))
            for instance, node_id in identities:
                if node_id not in nodes:
                    continue
                row = {'load_case':case_name,'step':step_name,'instance':instance,'node_id':node_id,
                       'x':nodes[node_id]['xyz'][0],'y':nodes[node_id]['xyz'][1],'z':nodes[node_id]['xyz'][2]}
                for key, field in nodal_fields.items():
                    for i, value in enumerate(field.get((instance,node_id),[])):
                        row[key+str(i+1)] = value
                if is_modal:
                    row.update({'mode':int(frame.mode),'frequency_hz':frequencies.get(int(frame.mode),float(frame.frequency))})
                    modal_rows.append(row)
                else:
                    static_rows.append(row)
            if is_modal:
                mode = int(frame.mode)
                frequency_rows.append({'mode':mode,'frequency_hz':frequencies.get(mode,float(frame.frequency)),
                                       'eigenvalue':eigenvalues.get(mode,''),'generalized_mass':generalized_masses.get(mode,''),
                                       'rounded_frame_frequency_hz':float(frame.frequency)})
                continue
            merged = {}
            for base in ['NFORC','NFORCSO']:
                for i in range(1,7):
                    key = base+str(i)
                    if key not in fields:
                        continue
                    for value in fields[key].values:
                        eid,nid = value.elementLabel,value.nodeLabel
                        identity = (value.instance.name,eid,nid)
                        row = merged.setdefault(identity,{'load_case':case_name,'step':step_name,'instance':identity[0],
                                                         'element_id':eid,'node_id':nid})
                        try:
                            datum = value.dataDouble
                        except Exception:
                            datum = value.data
                        row[key] = float(datum)
            for row in merged.values():
                eid = row['element_id']
                if eid not in elements:
                    continue
                e = elements[eid]
                row.update({'end':1 if row['node_id']==e['n1'] else 2,'component':e['component'],'parent':e.get('parent','')})
                for block, labels in [(0,['Fx','Fy','Fz']),(3,['Mx','My','Mz'])]:
                    raw = [row.get('NFORC'+str(i+1+block),float('nan')) for i in range(3)]
                    for i,label in enumerate(labels):
                        row[label+'_global_resisting'] = -raw[i]
                        row[label+'_local_resisting'] = -sum(axes[eid][i][j]*raw[j] for j in range(3))
                nodal_force_rows.append(row)
            section_merged = {}
            for key in ['SF','SM']:
                if key not in fields:
                    continue
                field = fields[key]
                for v in field.values:
                    identity = (v.instance.name,v.elementLabel,v.integrationPoint)
                    row = section_merged.setdefault(identity,{'load_case':case_name,'step':step_name,'instance':identity[0],
                                                             'element_id':identity[1],'integration_point':identity[2]})
                    try:
                        data=v.dataDouble
                    except Exception:
                        data=v.data
                    row.update({label:float(value) for label,value in zip(field.componentLabels,data)})
            section_rows.extend(section_merged.values())
    odb.close()
    node_columns = ['load_case','step','instance','node_id','x','y','z'] + [key+str(i) for key in ['U','UR','RF','RM'] for i in range(1,4)]
    write_csv(os.path.join(output_dir,'static_nodes.csv'),static_rows,node_columns)
    write_csv(os.path.join(output_dir,'modes.csv'),modal_rows,['mode','frequency_hz','instance','node_id','x','y','z','U1','U2','U3','UR1','UR2','UR3'])
    write_csv(os.path.join(output_dir,'frequencies.csv'),frequency_rows,['mode','frequency_hz','eigenvalue','generalized_mass','rounded_frame_frequency_hz'])
    force_columns=['load_case','step','instance','element_id','node_id','end','component','parent']
    force_columns += [key+str(i) for key in ['NFORC','NFORCSO'] for i in range(1,7)]
    force_columns += [label+'_'+system+'_resisting' for system in ['global','local'] for label in ['Fx','Fy','Fz','Mx','My','Mz']]
    write_csv(os.path.join(output_dir,'element_end_forces.csv'),nodal_force_rows,force_columns)
    write_csv(os.path.join(output_dir,'section_forces.csv'),section_rows,['load_case','step','instance','element_id','integration_point','SF1','SF2','SF3','SM1','SM2','SM3'])
    reactions=[]
    for case in sorted(set(r['load_case'] for r in static_rows)):
        support_rows=[r for r in static_rows if r['load_case']==case and r['node_id'] in model['fixed_nodes']]
        sums=[sum(r.get(key,0) for r in support_rows) for key in ['RF1','RF2','RF3','RM1','RM2','RM3']]
        for r in support_rows:
            x,y,z=r['x'],r['y'],r['z'];fx,fy,fz=[r.get(k,0) for k in ['RF1','RF2','RF3']]
            sums[3]+=y*fz-z*fy;sums[4]+=z*fx-x*fz;sums[5]+=x*fy-y*fx
        reactions.append(dict(zip(['load_case','Rx','Ry','Rz','Mx_origin','My_origin','Mz_origin'],[case]+sums)))
    write_csv(os.path.join(output_dir,'base_resultants.csv'),reactions,['load_case','Rx','Ry','Rz','Mx_origin','My_origin','Mz_origin'])
    metadata['counts']={'static_node_rows':len(static_rows),'mode_rows':len(modal_rows),'frequency_rows':len(frequency_rows),
                        'element_end_force_rows':len(nodal_force_rows),'section_force_rows':len(section_rows)}
    with open(os.path.join(output_dir,'extraction_manifest.json'),'w',encoding='utf8') as stream:
        json.dump(metadata,stream,ensure_ascii=False,indent=2)
    print(json.dumps(metadata['counts']))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--odb',required=True)
    parser.add_argument('--model',required=True)
    parser.add_argument('--out',required=True)
    args=parser.parse_args()
    extract(args.odb,args.model,args.out)
