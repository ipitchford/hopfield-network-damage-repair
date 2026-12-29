"""Second subdivision of the rectangles, with margins recorded.

Uses the enclosures of programs/cover.py. The partition and bookkeeping are separate,
the quadrature is not.  Argument: first or second (comparison).
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'programs'))
from cover import B,ctx,Form,solve,shells,val,phi,Q,cheap,F
ctx.prec=144
def need(ok,key):
    if not ok:raise ArithmeticError(key)
def verify(l,h,d0,d1,r,goal,gap,bar=None):
    l,h,d0,d1=map(F,[l,h,d0,d1])
    r=B(r)
    w=2*phi(B(2).sqrt()*(2*r).erfcinv())
    # All retention tests are worst at the smallest reference load.
    shells(val(l if bar is None else h),r)
    queue=[(l,h,d0,d1,0)]
    area=F(0)
    margins=[]
    while queue:
        x,y,i,j,n=queue.pop()
        boxa=Form(val((x+y)/2),val((y-x)/2))
        boxd=Form(val((i+j)/2),B(0),val((j-i)/2))
        accepted=False
        if bar is None and cheap(val(y),val(j),B(goal),B(gap),r):
            # Re-evaluate the upper-corner inequalities for the margin record.
            a,d=val(y),val(j)
            s=a.sqrt(); m=1-2*d
            u=m/s; v=2*phi(u)/s
            sd=s*(1+v); t=(1-2*Q(u)-a*v)/sd
            H=2*phi(t)/sd
            e=Q((1-2*Q(t)-a*H*(1+v))/(s*(1+H*(1+v))))
            g=(1-2*e)**2-shells(a,r)
            need(e<B(goal) and g>B(gap),'cheap')
            accepted=True
        else:
            for mode in ([0,1] if y<F('.125') else [1]):
                try:
                    e,S=solve(boxa,boxd,mode)
                    if bar is not None:g=S.box()-bar
                    elif x>=F('.04'):
                        g=(S-2*boxa.root()*w).box()-(1-2*r)**2-w*w
                    else:g=S.box()-shells(val(y),r)
                    if e<B(goal) and g>B(gap):
                        accepted=True
                        break
                except ArithmeticError:pass
        if accepted:
            area+=(y-x)*(j-i)
            margins.append((g.lower(),(B(goal)-e).lower()))
            continue
        need(n<36,(x,y,i,j))
        if (y-x)*(66 if bar is not None else 6)>j-i:
            mid=(x+y)/2
            queue.extend([(x,mid,i,j,n+1),(mid,y,i,j,n+1)])
        else:
            mid=(i+j)/2
            queue.extend([(x,y,i,mid,n+1),(x,y,mid,j,n+1)])
    need(area==(h-l)*(d1-d0)>0,'area')
    print('verified',l,h,d0,d1,goal,'leaves',len(margins),'score',min(v[0] for v in margins).str(11),'errorSlack',min(v[1] for v in margins).str(11),flush=True)
    return len(margins)
if sys.argv[1:]==['first']:
    total=0
    # Cover strong and weak from zero by disjoint horizontal bands on each load strip.
    a='0'
    for b,d,e,r in [('.03','.371','.371','.03'),('.04','.371','.371','.03'),('.05','.361','.371','.03'),('.08','.293','.313','.03'),('.1','.238','.268','.03'),('.12','.161','.209','.03'),('.13','.11','.16','.03'),('.134','.08','.114','.027'),('.135','.075','.09','.0255'),('.1355','.055','.065','.025'),('.1356','.055','.055','.025')]:
        total+=verify(a,b,'0',d,r,'.00799','.000005' if F(a)>=F('.135') else '.00001')
        if e!=d:total+=verify(a,b,d,e,r,'.0202','.00001')
        a=b
    print('first comparison leaves',total,'PASS')
elif sys.argv[1:]==['second']:
    from lift import bound
    total=0
    a='.1356'
    for b,l,h in [('.13575','0','.055'),('.13585','0','.055'),('.13590','0','.05'),('.13593','0','.05'),('.13595','0','.05'),('.13597','.01','.045'),('.13599','.015','.045'),('.136','.02','.04')]:
        bar=bound(b,'.024','.9935','12','1.975')
        total+=verify(a,b,l,h,'.024','.00799','.000001',bar)
        a=b
    print('second comparison leaves',total,'PASS')
else:raise SystemExit('argument: first or second')
