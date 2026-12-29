"""Four- and five-step points, each compared with a shell bound.

    python points.py first    nine points, first comparison only
    python points.py second   the point (.1365,.035), two-level comparison
"""
import sys
from cover import Form,solve,shells
from paths import trajectory,B,require
def verify(a,d,T,k,e0,r,bar):
    print('case',a,d,T,k,'radius',r,flush=True)
    res=trajectory(a,d,T,k)
    e,S=res[-1]
    # third step recomputed from the bivariate formulas
    e3,S3=solve(Form(B(a)),Form(B(d)),1)
    require(e3.overlaps(res[2][0]) and S3.box().overlaps(res[2][1]),'third step cross-check')
    require(e<B(e0) and S>bar+B('.000001'),'gap')
    print('PASS',a,d,T,e0,r,(S-bar).str(10),flush=True)
first=[('.05','.38',4,48,'.008','.03'),('.05','.39',5,48,'.008','.03'),
       ('.08','.315',4,48,'.008','.03'),('.10','.26',4,48,'.008','.03'),
       ('.12','.175',4,48,'.008','.03'),('.12','.225',4,48,'.02','.03'),
       ('.13','.17',4,48,'.02','.03'),
       ('.136','0',4,58,'.008','.023'),('.136','.05',4,58,'.008','.023')]
if __name__=='__main__':
    if sys.argv[1:]==['first']:
        for a,d,T,k,e0,r in first:verify(a,d,T,k,e0,r,shells(B(a),B(r)))
    elif sys.argv[1:]==['second']:
        from lift import bound
        a,d,r='.1365','.035','.023'
        bar=bound(a,r,'.994','12.5','1.994')
        require(shells(B(a),B(r))>B('1.00251'),'first comparison')
        verify(a,d,5,58,'.008',r,bar)
    else:raise SystemExit('argument: first or second')
