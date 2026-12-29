"""Replay of the interval computations.

    python replay.py            everything (files, first comparison, deadline, second comparison, controls)
    python replay.py first      only what Theorems A, B and C use
    python replay.py --record   write expected/ instead of comparing with it

The exit status is 0 only if every step passes. Needs python-flint 0.9.0 (requirements.txt).
"""
import hashlib,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
ENV=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
         MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
FIRST=[('programs/constants.py',''),('programs/cover.py',''),('programs/edge.py',''),
       ('programs/points.py','first'),('programs/checks.py',''),
       ('independent/witness.py','first'),('independent/transition.py',''),
       ('independent/boxes.py','first')]
SECOND=[('programs/lift.py',''),('programs/points.py','second'),
        ('independent/shell_check.py',''),('independent/witness.py','second'),
        ('independent/boxes.py','second'),('independent/radius.py','')]
# Each control damages one input or formula in a temporary copy. The program must then fail
# with the stated message.
CONTROLS=[
 ('delayed response removed','programs/cover.py','g=2*z.density()/s','g=0*z.density()/s',
  'programs/points.py','first','third step cross-check'),
 ('score at .136 after three steps','programs/points.py',"first=[('.05','.38',4,48,'.008','.03'),",
  "first=[('.136','0',3,58,'.008','.023'),",'programs/points.py','first','gap'),
 ('padding floor lowered to .02','programs/constants.py',"('.03','.04')","('.03','.02')",
  'programs/constants.py','','absorption'),
 ('deadline bracket moved','independent/transition.py',"('.12','.161','.16490','.16492')",
  "('.12','.161','.16493','.16495')",'independent/transition.py','','depth'),
 ('larger rectangle at load .1356','programs/cover.py',"ranges=[\n","ranges=[\n('.1355','.1356','.075','.025','.00799','.000005',12),\n",
  'programs/cover.py','','depth'),
 ('.138 shell improvement overstated','programs/lift.py',"B('.0000213'),'load","B('.0000220'),'load",
  'programs/lift.py','','load .138 shell'),
]
def fail(text):
    print('FAIL',text,flush=True)
    sys.exit(1)
def run(root,script,arg,cwd=None):
    path=root/script
    return subprocess.run([sys.executable,'-B',str(path)]+([arg] if arg else []),
                          cwd=path.parent,env=ENV,capture_output=True,text=True)
def sums():
    n=0
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        p=ROOT/name
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:fail('checksum '+name)
        n+=1
    print('PASS checksums',n,flush=True)
def step(script,arg,record):
    out=run(ROOT,script,arg)
    label=(script+' '+arg).strip()
    if out.returncode:fail(label+'\n'+out.stdout[-2000:]+out.stderr[-2000:])
    if 'PASS' not in out.stdout:fail(label+' printed no PASS line')
    name=ROOT/'expected'/(script.replace('/','-').replace('.py','')+('-'+arg if arg else '')+'.txt')
    if record:name.write_text(out.stdout)
    elif name.read_text()!=out.stdout:fail(label+' output differs from '+name.name)
    print('PASS',label,flush=True)
def control(title,target,old,new,script,arg,message):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)/'copy'
        root.mkdir()
        for d in ('programs','independent'):
            shutil.copytree(ROOT/d,root/d,ignore=shutil.ignore_patterns('__pycache__'))
        p=root/target
        text=p.read_text()
        if text.count(old)!=1:fail('control text not found once: '+title)
        p.write_text(text.replace(old,new))
        out=run(root,script,arg)
        if out.returncode==0:fail('damage accepted: '+title)
        last=out.stderr.strip().splitlines()[-1] if out.stderr.strip() else ''
        if not last.startswith('ArithmeticError') or message not in last:
            fail('control failed for another reason: '+title+'\n'+out.stderr[-1500:])
        print('PASS control rejected:',title,flush=True)
def main():
    args=sys.argv[1:]
    record='--record' in args
    rest=[a for a in args if a!='--record']
    if rest not in ([],['first']):raise SystemExit(__doc__)
    import flint
    if flint.__version__!='0.9.0':fail('python-flint '+flint.__version__+' found, 0.9.0 pinned')
    if record:(ROOT/'expected').mkdir(exist_ok=True)
    else:sums()
    for s in FIRST:step(*s,record)
    print('PASS part one: Theorems A to C (first comparison)',flush=True)
    if not rest:
        for s in SECOND:step(*s,record)
        print('PASS part two: Theorem D (second comparison)',flush=True)
    for c in CONTROLS[:5 if rest else None]:control(*c)
    print('ALL PASS',flush=True)
if __name__=='__main__':main()
