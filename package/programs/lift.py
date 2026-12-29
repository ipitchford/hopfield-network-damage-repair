"""Second comparison. Fixed rational parameters, certified integral and gaps."""
from cover import *
def bound(a,r,x,c,z,n=8192):
    a,r,x,c,z=map(B,[a,r,x,c,z])
    require(0<x and x<1 and c>0 and z>0,'inputs')
    def residual(d):
        return a*x/(d*d)+a*(1-x)/d/(d+c*(1-x))-1
    l=ONE/8;h=ONE
    for _ in range(72):
        m=(l+h)/2
        if residual(m)>0:l=m
        elif residual(m)<0:h=m
        else:break
    require(residual(l)>0 and residual(h)<0 and h-l<B('1e-17'),'root')
    d=l.union(h); p=a*x/sq(d)
    require(p>0 and p<1,'p')
    v=(1-p).sqrt();s=p.sqrt()
    sphere=(d+p*d+a/c*(1+c*(1-x)/d).log()-c*x*(1-p))/2
    base=c*(1-p)/2+2*s*phi(z/s)+2*z*(r-Q(z/s))
    def corr(t):
        return (Q(-t/v-c*v)+(-2*c*t).exp()*Q(t/v-c*v)).log()/c
    def CDF(t):
        return Q((z-t)/s)-Q((z+t)/s)
    total=Z;prev=Z;left=corr(Z)
    for i in range(1,n+1):
        t=B(i)/n
        curr=CDF(t);right=corr(t)
        total+=(curr-prev)*right.union(left)
        prev=curr;left=right
    A=sphere+base+total+Z.union(left)
    # absorb a retained offset 2tU by the first and third derivative moments
    M=4*phi(B(3).sqrt())/s**3
    H=2*phi(z/s)/s+M/(2*c*c)
    k=B('1.6');u=B('.12')
    require(2-2*H-2*M*u>k and (1-sq(1-2*r))<u and 8*sq(r)*(1/r).log()<u,'retained')
    require(2*k*A-u*k*k>1 and sq(A)>u+B('.01'),'absorb')
    S=sq(1-2*r)+sq(A)-a
    require(S<shells(a,r)-B('.000018'),'improvement')
    print('lift',a.mid(),r.mid(),bounds(p),bounds(S),bounds(shells(a,r)-S),flush=True)
    return S
def test(a0,a1,d0,d1,bar):
    queue=[(tuple(map(F,[a0,a1])),tuple(map(F,[d0,d1])),0)]
    area=0;count=0
    while queue:
        A,D,k=queue.pop()
        a=Form(val(sum(A)/2),val((A[1]-A[0])/2))
        d=Form(val(sum(D)/2),Z,val((D[1]-D[0])/2))
        try:
            e,S=solve(a,d,1)
            if e<B('.00799') and S.box()>bar+B('.000001'):
                area+=(A[1]-A[0])*(D[1]-D[0]);count+=1
                continue
        except ArithmeticError:pass
        require(k<30,(A,D))
        if 80*(A[1]-A[0])>D[1]-D[0]:
            m=sum(A)/2
            queue.extend([((A[0],m),D,k+1),((m,A[1]),D,k+1)])
        else:
            m=sum(D)/2
            queue.extend([(A,(D[0],m),k+1),(A,(m,D[1]),k+1)])
    require(area==(F(a1)-F(a0))*(F(d1)-F(d0)) and area>0,'cover')
    print('PASS lift',a0,a1,d0,d1,count,flush=True)
if __name__=='__main__':
    S=bound('.138','.0167','.99645','16.62','2.125')
    require(S<B('1.00289060') and S<shells(B('.138'),B('.0167'))-B('.0000213'),'load .138 shell')
    bound('.137','.021','.9948','13.5','2.031')
    a0='.1356'
    for a1,d0,d1 in [('.13575','0','.055'),('.13585','0','.055'),('.13590','0','.05'),('.13593','0','.05'),('.13595','0','.05'),('.13597','.01','.045'),('.13599','.015','.045'),('.136','.02','.04')]:
        bar=bound(a1,'.024','.9935','12','1.975')
        test(a0,a1,d0,d1,bar)
        a0=a1
