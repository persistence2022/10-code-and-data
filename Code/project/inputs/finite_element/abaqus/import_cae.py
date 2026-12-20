from abaqus import mdb, session
from abaqusConstants import PNG, OFF
import os
import sys
import json
import collections
import math
import regionToolset

args = sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else sys.argv[-2:]
if len(args) != 2:
    raise RuntimeError('Expected input.inp and output.cae')
input_path=os.path.abspath(args[0])
manifest_path=os.path.splitext(input_path)[0]+'.manifest.json'
canonical_input=input_path
if os.path.exists(manifest_path):
    with open(manifest_path,encoding='utf8') as stream:
        source_manifest=json.load(stream)
        canonical_input=source_manifest['input_file']
with open(input_path,encoding='ascii') as stream:
    original_deck=stream.read().splitlines()



filtered=[]
skip=False
for line in original_deck:
    if line.startswith('*') and not line.startswith('**'):
        upper=line.upper()
        skip=any(upper.startswith(key) for key in ['*RELEASE','*CLOAD','*DLOAD','*ELEMENT OUTPUT'])
    if not skip:
        filtered.append(line)
import_path=os.path.splitext(input_path)[0]+'_cae_import.inp'
with open(import_path,'w',encoding='ascii') as stream:
    stream.write('\n'.join(filtered)+'\n')
model = mdb.ModelFromInputFile(name='SharedTower',inputFileName=import_path)




if 'source_manifest' in globals():
    with open(source_manifest['model_file'],encoding='utf-8-sig') as stream:
        shared=json.load(stream)
    for name in list(model.loads.keys()):
        del model.loads[name]
    instance_name=list(model.rootAssembly.instances.keys())[0]
    inst=model.rootAssembly.instances[instance_name]
    model.rootAssembly.Set(name='VERIFIED_BEAMS',elements=inst.elements.sequenceFromLabels(
                           labels=tuple(int(e['id']) for e in shared['elements'])))
    for case_index,case in enumerate(shared['load_cases']):
        step_name=next(name for name,label in source_manifest['step_load_case_map'].items() if label==case['name'])
        nodal=collections.defaultdict(lambda:[0.0]*6)
        for node,dof,value in case.get('nodal_loads',[]):
            nodal[int(node)][int(dof)-1]+=float(value)
        gravity=case.get('gravity',[0,0,0])
        components=case.get('gravity_components',[]) or list({e['component'] for e in shared['elements']} | {pm['component'] for pm in shared.get('point_masses',[])})
        if any(gravity):
            for pm in shared.get('point_masses',[]):
                if pm['component'] in components:
                    for axis in range(3):
                        nodal[int(pm['node'])][axis]+=float(pm['mass'])*float(gravity[axis])
            beam_labels=tuple(int(e['id']) for e in shared['elements'] if e['component'] in components)
            if beam_labels:
                region=regionToolset.Region(elements=inst.elements.sequenceFromLabels(labels=beam_labels))
                model.Gravity(name='G_%d'%case_index,createStepName=step_name,region=region,
                              comp1=gravity[0],comp2=gravity[1],comp3=gravity[2])
        for node,load in sorted(nodal.items()):
            region=regionToolset.Region(nodes=inst.nodes.sequenceFromLabels(labels=(node,)))
            if any(load[:3]):
                model.ConcentratedForce(name='F_%d_%d'%(case_index,node),createStepName=step_name,
                                        region=region,cf1=load[0],cf2=load[1],cf3=load[2])
            if any(load[3:]):
                model.Moment(name='M_%d_%d'%(case_index,node),createStepName=step_name,
                             region=region,cm1=load[3],cm2=load[4],cm3=load[5])


deck=original_deck
release=[]
in_release=False
for line in deck:
    if line.startswith('*'):
        in_release=line.upper().startswith('*RELEASE')
        continue
    if in_release and line.strip():
        release.append(line)
model.keywordBlock.synchVersions(storeNodesAndElements=True)
blocks=model.keywordBlock.sieBlocks
insertions=[]
if release:
    end_part=next(i for i,b in enumerate(blocks) if b.strip().upper().startswith('*END PART'))
    insertions.append((end_part-1,'*RELEASE\n'+'\n'.join(release)))
static_step=False
instance_name=list(model.rootAssembly.instances.keys())[0]
for index,block in enumerate(blocks):
    upper=block.strip().upper()
    if upper.startswith('*STEP'):
        static_step='LC0' in upper
    if upper.startswith('*END STEP') and static_step:
        insertions.append((index-1,'*OUTPUT,FIELD\n*ELEMENT OUTPUT,ELSET=VERIFIED_BEAMS\nSF,SM,NFORC,NFORCSO'))
for index,block in sorted(insertions,reverse=True):
    model.keywordBlock.insert(index,block)



job_name=os.path.splitext(os.path.basename(args[0]))[0]
mdb.JobFromInputFile(name=job_name,inputFileName=canonical_input)
mdb.Job(name=job_name+'_caecheck',model='SharedTower').writeInput(consistencyChecking=OFF)
mdb.saveAs(pathName=os.path.abspath(args[1]))
try:
    vp=session.viewports[session.currentViewportName]
    vp.setValues(displayedObject=model.rootAssembly)
    vp.setValues(origin=(0,0),width=100,height=145)
    vp.assemblyDisplay.setValues(optimizationTasks=OFF,geometricRestrictions=OFF,stopConditions=OFF)
    vp.view.setValues(cameraPosition=(260,360,150),cameraTarget=(0,0,90),cameraUpVector=(0,0,1))
    vp.view.fitView()
    session.pngOptions.setValues(imageSize=(1400,1800))
    session.printToFile(fileName=os.path.splitext(os.path.abspath(args[1]))[0]+'_model',format=PNG,canvasObjects=(vp,))
except Exception as error:
    print('MODEL_PREVIEW_FAILED '+repr(error))
print('CAE_SAVED '+os.path.abspath(args[1]))
