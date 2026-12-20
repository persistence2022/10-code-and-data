from pathlib import Path
import json, math, csv, re
import numpy as np


OUT = Path(__file__).resolve().parent
ROOT = OUT.parent

def build(max_length=2.0, variant='baseline', transition_z=84.7, release=True, lattice_factor=1.15):
    name = f'paper_tower_{variant}_{str(max_length).replace(".","p")}m'
    nodes=[]; elements=[]; sections=[]; links=[]; masses=[]; original=[]
    node_lookup={}; section_lookup={}
    def node(xyz,component):
        k=tuple(round(float(v),10) for v in xyz)
        if k in node_lookup:return node_lookup[k]
        i=len(nodes)+1;node_lookup[k]=i
        nodes.append({'id':i,'xyz':list(map(float,xyz)),'component':component})
        return i
    def section(d,t,rho):
        key=(round(d,12),round(t,12),rho)
        if key in section_lookup:return section_lookup[key]
        area=math.pi/4*(d*d-(d-2*t)**2); ii=math.pi/64*(d**4-(d-2*t)**4)
        sid=len(sections)+1;section_lookup[key]=sid
        sections.append({'id':sid,'D':d,'t':t,'A':area,'Iy':ii,'Iz':ii,'J':2*ii,'E':206e9,'G':206e9/2.6,'rho':rho})
        return sid
    def member(n1,n2,d,t,component,panel=0,normal=None,hinge_j=False,top_d=None):
        p=np.array(nodes[n1-1]['xyz']);q=np.array(nodes[n2-1]['xyz']);length=float(np.linalg.norm(q-p))
        ex=(q-p)/length
        if normal is None:
            ref=np.array([0.,1.,0.])
            if abs(ex@ref)>.95:ref=np.array([1.,0.,0.])
            ey=ref-ex*(ref@ex);ey/=np.linalg.norm(ey)
        else:
            ey=np.cross(np.array(normal,float),ex);ey/=np.linalg.norm(ey)
        parent=len(original)+1;original.append({'id':parent,'n1':n1,'n2':n2,'D':d,'top_D':top_d or d,'t':t,'component':component,'panel':panel,'length':length})
        count=math.ceil(length/max_length);prev=n1
        for j in range(count):
            nn=n2 if j==count-1 else node(p+(q-p)*(j+1)/count,component)
            dm=d if top_d is None else d+(top_d-d)*(j+.5)/count
            sid=section(dm,t,7850*lattice_factor if component.startswith('lattice') else 7850)
            rel=[False]*12
            if hinge_j and release and j==count-1:rel[10]=True
            elements.append({'id':len(elements)+1,'n1':prev,'n2':nn,'section':sid,'local_y':ey.tolist(),'release':rel,'component':component,'panel':panel,'parent':parent})
            prev=nn
    radius=8.5
    corners=[np.array([radius*math.cos(math.pi/4+i*math.pi/2),radius*math.sin(math.pi/4+i*math.pi/2),0.]) for i in range(4)]
    rings={}
    for level in range(15):
        rings[level]=[node(c+np.array([0.,0.,level*5.85]),'lattice_leg') for c in corners]
    fixed=rings[0]
    for panel in range(1,8):
        lower=rings[2*(panel-1)];mid=rings[2*panel-1];upper=rings[2*panel]
        thickness=.030 if panel<=2 else (.026 if panel<=4 else .022)
        for i in range(4):
            member(lower[i],mid[i],1.1,thickness,'lattice_leg',panel)
            member(mid[i],upper[i],1.1,thickness,'lattice_leg',panel)
        for i in range(4):
            j=(i+1)%4;pm=(np.array(nodes[mid[i]-1]['xyz'])+np.array(nodes[mid[j]-1]['xyz']))/2
            center=node(pm,'lattice_joint');normal=pm.copy();normal[2]=0;normal/=np.linalg.norm(normal)
            for endpoint in [lower[i],lower[j],upper[i],upper[j]]:
                member(center,endpoint,.325,.009,'lattice_brace',panel,normal,True)
            for endpoint in [mid[i],mid[j]]:
                member(center,endpoint,.203,.006,'lattice_crossbar',panel,normal,True)
    transition_top=node([0,0,87.5],'transition')
    transition_mass=node([0,0,transition_z],'transition')
    for slave in rings[14]+[transition_mass]:
        if slave!=transition_top:links.append({'master':transition_top,'slave':slave})
    masses.append({'node':transition_mass,'mass':110000.,'inertia':[0.,0.,0.],'component':'transition'})
    with (OUT/'parameters/tubular_segments.csv').open(encoding='utf-8',newline='') as handle:
        segment_rows=list(csv.DictReader(handle))
    tubular=[]
    for idx,rr in enumerate(segment_rows,1):
        zb,zt,db,dt,t,h=[float(rr[key]) for key in ['z_bottom_m','z_top_m','D_bottom_m','D_top_m','t_m','length_m']]
        nb=node([0,0,zb],'tubular');nt=node([0,0,zt],'tubular')
        member(nb,nt,db,t,'tubular',idx,top_d=dt)
        tubular.append({'segment':idx,'z_bottom_m':zb,'z_top_m':zt,'D_bottom_m':db,'D_top_m':dt,'t_m':t,'length_m':h})
    tower_top=node([0,0,177.5],'tubular')
    hub=node([0,0,180],'hub');nacelle=node([-.307,0,180],'nacelle');rotor=node([-3.790,0,180],'rotor')
    for slave in [hub,nacelle,rotor]:links.append({'master':tower_top,'slave':slave})
    masses.extend([{'node':nacelle,'mass':120000.,'inertia':[0.,0.,0.],'component':'nacelle'},{'node':rotor,'mass':110800.,'inertia':[0.,0.,0.],'component':'rotor'}])
    loads=[]
    for casename,dof,value in [('HUB_FX',1,1e6),('HUB_FY',2,1e6),('HUB_MZ',6,1e6)]:
        loads.append({'name':casename,'nodal_loads':[[hub,dof,value]],'gravity':[0,0,0],'gravity_components':[],'description':'Independent solver verification load, not a site design load'})
    loads.append({'name':'SELF_WEIGHT','nodal_loads':[],'gravity':[0,0,-9.80665],'gravity_components':[],'description':'All components including equipment and mass allowance'})
    source=json.loads((OUT/'parameters/论文基准参数.json').read_text(encoding='utf-8'))
    rows=source['ultimate_loads']['rows']
    assert len(rows)==16
    lower_components=['lattice_leg','lattice_brace','lattice_crossbar','transition']
    keys=['Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm']
    for idx,row in enumerate(rows,1):
        actions=[[transition_top,dof+1,row[key]*1000] for dof,key in enumerate(keys)]
        loads.append({'name':f'CUT_ULS_{idx:02d}','nodal_loads':actions,'gravity':[0,0,-9.80665*row['safety_factor']],'gravity_components':lower_components,'description':'Appendix A2 signed six-component resultants at 87.5 m plus lower-system gravity; no additional upper gravity and no tower-body wind. Source design case: '+row['design_case']})



    for comb in ['ULS','SLS']:
        for deg,area,wk in [(0,39.07,[.55,.69,.80,.89,.97,1.06,1.14]),(45,42.47,[.61,.77,.90,1.03,1.15,1.27,1.41])]:
            row=rows[8];theta=math.radians(deg);c,s=math.cos(theta),math.sin(theta)
            rot=np.array([[c,-s,0],[s,c,0],[0,0,1]])
            a=np.array([row[k]*1000 for k in keys]);a[:3]=rot@a[:3];a[3:]=rot@a[3:]
            if comb=='SLS':a/=row['safety_factor']
            actions=[[transition_top,dof+1,float(v)] for dof,v in enumerate(a)]
            wind_factor=1.1 if comb=='ULS' else 1.0
            for panel,pressure in enumerate(wk,1):
                ff=wind_factor*area*pressure*1000/4
                for nid in rings[2*panel-1]:actions.extend([[nid,1,ff*c],[nid,2,ff*s]])
            gamma=row['safety_factor'] if comb=='ULS' else 1.0
            loads.append({'name':f'SENS_{comb}_WIND_{deg}','nodal_loads':actions,'gravity':[0,0,-9.80665*gamma],'gravity_components':lower_components,'description':f'Sensitivity reconstruction: A2 row 9, rotated {deg} deg, '+('divided by 1.35, ' if comb=='SLS' else '')+'plus source layer wind resultants equally distributed at four layer-midheight column nodes. TP wind excluded because projected areas unreported. Not exact reproduction of paper Figure 6.22.'})
    model={'name':name,'units':{'length':'m','force':'N','mass':'kg','stress':'Pa'},'nodes':nodes,'elements':elements,'sections':sections,'rigid_links':links,'point_masses':masses,'fixed_nodes':fixed,'load_cases':loads,'n_modes':12,'original_members':original,'tubular_segments':tubular,'observation_nodes':{'transition_top':transition_top,'tower_top':tower_top,'hub':hub,'nacelle':nacelle,'rotor':rotor,'lattice_top':rings[14]},'metadata':{'max_element_length_m':max_length,'lattice_mass_factor':lattice_factor,'transition_mass_z_m':transition_z,'release_mode':'out-of-plane rotation at brace/crossbar-column end only' if release else 'all joints rigid','square_control':'17 m circumscribed diameter; side 12.020815 m','head_offset':'177.5-180 m massless rigid equipment offset; not an invented tube segment','transition_model':'rigid assembly, 110 t equivalent point mass; CG z midpoint assumption','equipment_inertia':'point masses, zero intrinsic inertia; eccentricity effects retained','analysis':'linear static and unstressed free vibration; no geometric stiffness','paper_reference_frequencies_hz':[.2146,.2147,.9223,.9238,2.5570,2.6243]}}
    for e in elements:
        assert e['n1']!=e['n2']
    destination=OUT/'parameters';destination.mkdir(parents=True,exist_ok=True)
    (destination/f'{name}.json').write_text(json.dumps(model,ensure_ascii=False,indent=2),encoding='utf-8')
    totals={}
    for e in elements:
        sec=sections[e['section']-1];a=np.array(nodes[e['n1']-1]['xyz']);b=np.array(nodes[e['n2']-1]['xyz']);mass=sec['A']*sec['rho']*np.linalg.norm(b-a);totals[e['component']]=totals.get(e['component'],0)+float(mass)
    for m in masses:totals[m['component']]=totals.get(m['component'],0)+m['mass']
    summary={'name':name,'nodes':len(nodes),'elements':len(elements),'physical_members':len(original),'sections':len(sections),'mass_kg_by_component':totals,'total_mass_kg':sum(totals.values()),'release_ends':sum(sum(e['release']) for e in elements),'load_cases':len(loads)}
    return model,summary

if __name__=='__main__':
    summaries=[]
    for size in [2.0,1.0]:
        model,summary=build(size);summaries.append(summary)
    for variant,z,release,factor in [('transition_lower',81.9,True,1.15),('transition_upper',87.5,True,1.15),('rigid_joints',84.7,False,1.15),('no_joint_mass',84.7,True,1.0)]:
        model,summary=build(2.0,variant,z,release,factor);summaries.append(summary)
    (OUT/'parameters/model_inventory.json').write_text(json.dumps(summaries,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summaries,ensure_ascii=False,indent=2))
