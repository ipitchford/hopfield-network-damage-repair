"""Independent values at the table corners and points. Argument: first or second (comparison)."""
import sys
from origin import law,A,first,need
def show(a,d,n,r,endpoint,lift=''):
    e0=A(endpoint)
    series=list(law(a,d,n))
    t,e,S=series[-1]
    b=first(a,r)
    B=A(lift) if lift else b
    print(a,d,t,r,'error',e.str(17),'score',S.str(17),'gap1',(S-b).str(12),'compared',(S-B).str(12),flush=True)
    need(e<e0 and S>B+A('.000001'),'entry')
    if a=='.1365':
        S4=series[3][2]
        need(S4<A('1.00247175') and b>A('1.00251') and S<b,'4/5')
        print('step 4',series[3][1].str(17),S4.str(17),flush=True)
if sys.argv[1:]==['first']:
    for a,d,n in [('.05','.38',4),('.05','.39',5),('.08','.315',4),('.1','.26',4),('.12','.175',4),('.12','.225',4),('.13','.17',4),('.136','0',4),('.136','.05',4)]:
        show(a,d,n,'.023' if A(a)>A('.1359') else '.03','.02' if (a,d) in [('.12','.225'),('.13','.17')] else '.008','1.00247225' if a=='.1365' else '')
    for a,strong,weak,r in [('.04','.371','.371','.03'),('.05','.361','.371','.03'),('.08','.293','.313','.03'),('.1','.238','.268','.03'),('.12','.161','.209','.03'),('.13','.11','.16','.03'),('.134','.08','.114','.027'),('.135','.075','.09','.0255'),('.1355','.055','.065','.025'),('.1356','.055','.055','.025')]:
        show(a,strong,3,r,'.00799')
        if weak!=strong: show(a,weak,3,r,'.0202')
    for a,lo,hi in [('.05','.36202','.36203'),('.08','.29508','.29509'),('.1','.23991','.23992'),('.12','.16490','.16492'),('.13','.11132','.11133'),('.134','.08394','.08399'),('.135','.07633','.07634')]:
        r={'.134':'.027','.135':'.0255'}.get(a,'.03')
        for d,sg in [(lo,-1),(hi,1)]:
            _,e,S=list(law(a,d,3))[-1]
            print('edge',a,d,(e-A('.008')).str(12),(S-first(a,r)).str(12),flush=True)
            need(sg*(e-A('.008'))>0 and S>first(a,r),'bracket')
elif sys.argv[1:]==['second']:
    show('.1365','.035',5,'.023','.008','1.00247225')
    for a,l,h,B in [('.13585','0','.055','1.00227304'),('.13595','0','.05','1.00230366'),('.13597','.01','.045','1.00230978'),('.13599','.015','.045','1.00231590'),('.136','.02','.04','1.00231896')]:
        for d in [l,h]:show(a,d,3,'.024','.00799',B)
else:raise SystemExit('argument: first or second')
print('PASS')
