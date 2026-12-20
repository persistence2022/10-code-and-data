import argparse
import hashlib
import json
import shutil
from pathlib import Path

SUBTREES=(
    'inputs',
    'recovery',
    'partition',
    'pilot',
    'analysis',
    'extensions',
)
EXCLUDED_PREFIXES=tuple('analysis/'+x+'/' for x in ('cache','results','logs','versions'))

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    return h.hexdigest()

def plan(source,destination):
    source=source.resolve(strict=True);destination=destination.resolve()
    if destination.exists():raise ValueError('Destination must be new; no existing file or directory is overwritten.')
    if destination==source or source in destination.parents or destination in source.parents:
        raise ValueError('Choose a separate directory outside the source project and its ancestor directories.')
    required=source/'analysis/run_pipeline.m'
    if not required.is_file():raise ValueError('Source must be the extracted complete project directory.')
    files=[]
    for rel in SUBTREES:
        folder=source/rel
        if not folder.is_dir():raise FileNotFoundError(folder)
        for f in folder.rglob('*'):
            if f.is_symlink():raise ValueError('Symbolic links are not copied: '+str(f))
            if not f.is_file():continue
            rp=f.relative_to(source).as_posix()
            if rp.startswith(EXCLUDED_PREFIXES) or '__pycache__' in f.parts:continue
            files.append((f,rp,f.stat().st_size))
    return source,destination,sorted(files,key=lambda x:x[1])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True)
    ap.add_argument('--destination',type=Path,required=True)
    ap.add_argument('--plan-only',action='store_true')
    args=ap.parse_args();source,destination,files=plan(args.source,args.destination)
    report={'source':str(source),'destination':str(destination),'files':len(files),'bytes':sum(x[2] for x in files),'excluded_from_copy_only':EXCLUDED_PREFIXES,'source_changes':False,'delete_operations':False,'numerical_analysis_executed':False}
    if args.plan_only:
        report['status']='PLAN_CHECKED_NO_COPY';print(json.dumps(report,indent=2));return
    destination.mkdir(parents=True,exist_ok=False)
    records=[]
    for f,rel,size in files:
        out=destination/rel;out.parent.mkdir(parents=True,exist_ok=True)
        before=digest(f);shutil.copy2(f,out);after=digest(out)
        if before!=after:raise RuntimeError('Copy SHA mismatch: '+rel)
        records.append({'path':rel,'bytes':size,'sha256':after})
    report['status']='COPIED_AND_HASH_VERIFIED';report['records']=records
    (destination/'ISOLATED_INPUT_COPY_MANIFEST.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='records'},indent=2))

if __name__=='__main__':main()
