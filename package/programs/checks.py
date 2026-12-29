"""Check analytical identities and rejection of unsupported claims with -O."""
from pathlib import Path
import ast
from cover import *
from edge import Diff,derivative
def rejects(name,fn):
    try:fn()
    except ArithmeticError:
        print('rejected',name);return
    raise ArithmeticError('negative control accepted '+name)
here=Path(__file__).resolve().parent
for p in sorted([*here.glob('*.py'),*(here.parent/'independent').glob('*.py'),*here.parent.glob('*.py')]):
    t=ast.parse(p.read_text())
    require(not any(isinstance(x,ast.Assert) for x in ast.walk(t)),p.name)
    compile(t,str(p),'exec')
print('syntax and absence of assert passed')
for r in map(B,['.02','.4','.92','.999']):
    t=joint(Z,Z,r)
    require(t.contains(ONE/4+r.asin()/(2*PI)),'quadrant')
print('quadrants passed')
for a,d in [('.05','.36'),('.08','.29'),('.10','.238'),('.12','.15'),('.13','.11'),('.1356','.055'),('.138','.03')]:
    a,d=B(a),B(d)
    e,S=solve(Form(a),Form(d),1)
    R=three(a,d,512,65)
    require(R[2][0].overlaps(e) and R[2][1].overlaps(S.box()),'Riemann')
    eq=derivative(Diff(a),Diff(d,ONE))
    require(eq.x.overlaps(e),'AD')
    p=Q((1-2*d)/a.sqrt())
    naive=Q((1-2*p)/a.sqrt())
    require(naive<R[1][0],'memory omission')
    print('sample',float(a),float(d),'step2',bounds(R[1][0]),'naive',bounds(naive),'step3',bounds(e),bounds(S.box()))
rejects('invalid correlation',lambda:joint(Z,Z,ONE))
rejects('radius outside proof',lambda:shells(B('.135'),B('.04')))
rejects('three-step excess damage',lambda:cover('.04999','.05','.37',maxdepth=5))
rejects('excess margin',lambda:cover('.11999','.12','.15',gap='.01',maxdepth=5))
rejects('threshold at d=.17',lambda:require(derivative(Diff(B('.12')),Diff(B('.17'))).x<B('.008'),'edge'))
a=B('.1365')
require(shells(a,B('.023'))>B('1.00251'),'unlifted test')
print('PASS checks')
