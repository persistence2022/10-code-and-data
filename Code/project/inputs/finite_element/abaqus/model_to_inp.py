import argparse
import collections
import hashlib
import json
import math
import re
from pathlib import Path


def number(x):
    x = float(x)
    if not math.isfinite(x):
        raise ValueError('Non-finite input value')
    return '%.16g' % x


def vector(x):
    return ', '.join(number(v) for v in x)


def chunks(values, width=12):
    values = list(values)
    return [', '.join(str(v) for v in values[i:i+width])
            for i in range(0, len(values), width)]


def safe_name(text):
    return re.sub('[^A-Za-z0-9_]', '_', str(text))[:55]


def generate(model_path, output_path):
    model_path, output_path = Path(model_path), Path(output_path)
    model = json.loads(model_path.read_text(encoding='utf-8-sig'))
    nodes = {int(n['id']): n for n in model['nodes']}
    sections = {str(s['id']): s for s in model['sections']}
    elements = model['elements']
    if len(nodes) != len(model['nodes']):
        raise ValueError('Duplicate node IDs')
    if len({int(e['id']) for e in elements}) != len(elements):
        raise ValueError('Duplicate element IDs')
    lines = ['*HEADING', 'Shared SI model: m N kg Pa; B33 Euler-Bernoulli',
             '** Generated from %s' % model_path.name,
             '*PREPRINT,ECHO=NO,MODEL=NO,HISTORY=NO,CONTACT=NO', '*NODE']
    for label, n in sorted(nodes.items()):
        if len(n['xyz']) != 3:
            raise ValueError('Node coordinates must have three entries')
        lines.append('%d, %s' % (label, vector(n['xyz'])))
    lines += ['*ELEMENT,TYPE=B33,ELSET=BEAMS']
    components = collections.defaultdict(list)
    release_lines = []
    for e in elements:
        eid, n1, n2 = int(e['id']), int(e['n1']), int(e['n2'])
        if n1 not in nodes or n2 not in nodes or n1 == n2:
            raise ValueError('Invalid connectivity for element %s' % eid)
        lines.append('%d, %d, %d' % (eid, n1, n2))
        components[str(e['component'])].append(eid)
    total_beam_mass = 0.0
    for e in elements:
        eid = int(e['id'])
        s = sections[str(e['section'])]
        delta = [float(nodes[int(e['n2'])]['xyz'][i])-float(nodes[int(e['n1'])]['xyz'][i]) for i in range(3)]
        length = math.sqrt(sum(v*v for v in delta))
        if length <= 0:
            raise ValueError('Zero-length beam')
        local_y = [float(v) for v in e['local_y']]
        if len(local_y) != 3 or abs(sum(v*v for v in local_y)-1) > 1e-7:
            raise ValueError('local_y must be unit length')
        if abs(sum(delta[i]*local_y[i] for i in range(3))/length) > 1e-7:
            raise ValueError('local_y must be orthogonal to the member')
        for key in ['A', 'Iy', 'Iz', 'J', 'E', 'G', 'rho']:
            if float(s[key]) <= 0:
                raise ValueError('Nonpositive section property %s' % key)
        total_beam_mass += float(s['A'])*float(s['rho'])*length
        name = 'S_E%d' % eid
        lines += ['*ELSET,ELSET='+name, str(eid),
                  '*BEAM GENERAL SECTION,ELSET=%s,SECTION=GENERAL,DENSITY=%s' % (name, number(s['rho'])),
                  vector([s['A'], s['Iy'], 0, s['Iz'], s['J']]),
                  vector(local_y), vector([s['E'], s['G']])]
        release = e.get('release', [False]*12)
        if len(release) != 12:
            raise ValueError('release must contain twelve booleans')
        for offset, end in [(0, 'S1'), (6, 'S2')]:
            if any(release[offset:offset+3]):
                raise ValueError('Translational releases are not supported')
            codes = [code for idx, code in [(offset+4, 'M1'), (offset+5, 'M2'), (offset+3, 'T')] if release[idx]]
            if codes:
                code = 'ALLM' if len(codes) == 3 else '-'.join(codes)
                release_lines.append('%d, %s, %s' % (eid, end, code))
    if release_lines:
        lines += ['*RELEASE'] + release_lines


    masters = {}
    for link in model.get('rigid_links', []):
        slave, master = int(link['slave']), int(link['master'])
        if slave in masters or slave not in nodes or master not in nodes:
            raise ValueError('Invalid/duplicate rigid slave')
        masters[slave] = master
    flattened = []
    for slave, master in masters.items():
        visited = {slave}
        while master in masters:
            if master in visited:
                raise ValueError('Cycle in rigid links')
            visited.add(master)
            master = masters[master]
        flattened.append([slave, master])
    if flattened:
        lines += ['*MPC'] + ['BEAM, %d, %d' % tuple(pair) for pair in flattened]
    next_id = max(int(e['id']) for e in elements)+1
    point_mass_total = 0.0
    for i, pm in enumerate(model.get('point_masses', [])):
        node, mass = int(pm['node']), float(pm['mass'])
        if node not in nodes or mass < 0:
            raise ValueError('Invalid point mass')
        if mass > 0:
            name = 'PM_%d' % i
            lines += ['*ELEMENT,TYPE=MASS,ELSET='+name,
                      '%d, %d' % (next_id, node), '*MASS,ELSET='+name, number(mass)]
            components[str(pm['component'])].append(next_id)
            next_id += 1
            point_mass_total += mass
        inertia = pm.get('inertia', [0, 0, 0])
        if len(inertia) != 3 or min(inertia) < 0:
            raise ValueError('Expected three nonnegative global rotary inertias')
        if any(inertia):
            name = 'RI_%d' % i
            lines += ['*ELEMENT,TYPE=ROTARYI,ELSET='+name,
                      '%d, %d' % (next_id, node), '*ROTARY INERTIA,ELSET='+name,
                      vector(inertia)]
            next_id += 1
    component_sets = {}
    for i, (component, ids) in enumerate(sorted(components.items())):
        name = 'C%d_%s' % (i, safe_name(component))
        component_sets[component] = name
        lines += ['*ELSET,ELSET='+name] + chunks(ids)
    fixed = [int(n) for n in model['fixed_nodes']]
    if any(n not in nodes or n in masters for n in fixed):
        raise ValueError('Fixed nodes must exist and cannot be rigid slaves')
    lines += ['*NSET,NSET=BASE'] + chunks(fixed) + ['*BOUNDARY', 'BASE,1,6']
    n_modes = int(model.get('n_modes', 12))
    if n_modes > 0:
        lines += ['*STEP,NAME=MODES,PERTURBATION',
                  '*FREQUENCY,EIGENSOLVER=LANCZOS,NORMALIZATION=MASS',
                  '%d,' % n_modes, '*OUTPUT,FIELD', '*NODE OUTPUT', 'U,UR', '*END STEP']
    step_map = {}
    for i, case in enumerate(model['load_cases']):
        name = 'LC%03d_%s' % (i+1, safe_name(case['name']))
        step_map[name] = str(case['name'])
        lines += ['*STEP,NAME=%s,PERTURBATION' % name, '*STATIC']
        loads = case.get('nodal_loads', [])
        if loads:
            lines.append('*CLOAD')
            for node, dof, value in loads:
                if int(node) not in nodes or int(dof) not in range(1, 7):
                    raise ValueError('Invalid nodal load')
                lines.append('%d, %d, %s' % (int(node), int(dof), number(value)))
        gravity = [float(v) for v in case.get('gravity', [0, 0, 0])]
        gmag = math.sqrt(sum(v*v for v in gravity))


        gravity_components = case.get('gravity_components', []) or list(component_sets)
        if gmag and gravity_components:
            lines.append('*DLOAD')
            for component in gravity_components:
                if component not in component_sets:
                    raise ValueError('Unknown gravity component: '+str(component))
                lines.append('%s, GRAV, %s, %s' % (component_sets[component], number(gmag), vector(v/gmag for v in gravity)))
        lines += ['*OUTPUT,FIELD', '*NODE OUTPUT', 'U,UR,RF,RM',
                  '*ELEMENT OUTPUT,ELSET=BEAMS', 'SF,SM,NFORC,NFORCSO', '*END STEP']
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text('\n'.join(lines)+'\n', encoding='ascii')
    manifest = {'model_file':str(model_path.resolve()), 'model_sha256':hashlib.sha256(model_path.read_bytes()).hexdigest(),
                'input_file':str(output_path.resolve()), 'input_sha256':hashlib.sha256(output_path.read_bytes()).hexdigest(),
                'node_count':len(nodes), 'beam_element_count':len(elements), 'beam_mass_kg':total_beam_mass,
                'point_mass_kg':point_mass_total, 'release_end_count':len(release_lines),
                'rigid_links_flattened':flattened, 'component_sets':component_sets, 'step_load_case_map':step_map,
                'formulation':'B33; SI; consistent cubic mass; torsional rotary inertia; no bending cross-section rotary inertia',
                'orientation':'Abaqus n1=shared local_y; n2=local_x cross local_y',
                'forces':'NFORC global element nodal values stored raw; -R*NFORC = K_e*q_e in this verified B33 workflow; subtract the consistent body-load vector f_e before comparing with K_e*q_e-f_e physical end actions'}
    output_path.with_suffix('.manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--model',required=True)
    parser.add_argument('--output',required=True)
    args = parser.parse_args()
    print(json.dumps(generate(args.model,args.output),ensure_ascii=False,indent=2))
