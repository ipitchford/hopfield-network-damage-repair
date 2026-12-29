"""Independent comparison arithmetic. Integrate a folded-normal correction directly."""
from origin import A,C,first,density,Phi,need,unit
def lift(a,r,x,c,z):
    a,r,x,c,z=map(A,[a,r,x,c,z])
    # Fixed point free bracketing on numerator after multiplying by D^2*(D+c(1-x)).
    h=c*(1-x)
    def poly(t):return (t*t-a*x)*(t+h)-a*(1-x)*t
    l,u=A(0),A(1)
    for _ in range(156):
        mid=(l+u)/2
        if poly(mid)<0:l=mid
        elif poly(mid)>0:u=mid
        else:break
    need(poly(l)<0 and poly(u)>0 and u-l<A('1e-42'),'D')
    D=l.union(u)
    p=a*x/D**2
    need(0<p and p<1,'P')
    s,v=p.sqrt(),(1-p).sqrt()
    Y=(D+h)/2+a/(2*c)*((D+h)/D).log()+a*x/(2*D)
    def integrand(t,analytic):
        left=Phi(c*v+t/v)
        right=(-2*c*t).exp()*Phi(c*v-t/v)
        if not (left+right).real>0:return C('nan')
        return (left+right).log()*(density((t-z)/s)+density((t+z)/s))/(s*c)
    # b(t)<=exp(-2ct)/c, folded density integrates to 1
    corr=C.integral(integrand,0,2,abs_tol=1e-26,rel_tol=1e-26).real+A(0).union((-4*c).exp()/c)
    F=c*(1-p)/2+z*(2*Phi(z/s)-1)+2*s*density(z/s)+corr
    L=F-z*(1-2*r)+Y+c*(x*p-1)/2
    k=A('1.6')
    ub=A('.12')
    M=4*density(A(3).sqrt())/s**3
    H=2*density(z/s)/s+M/(2*c*c)
    need(4*r*(1-r)<ub and 2-2*H-2*M*ub>k and L**2>ub+A('.01') and 2*k*L-ub*k*k>1,'absorb')
    B=(1-2*r)**2+L*L-a
    base=first(a,r)
    need(B.rad()<A('1e-16') and base-B>A('.000018'),'accuracy')
    print(a.str(6),r.str(6),B.str(19),'first',base.str(17),'gain',(base-B).str(11),flush=True)
    return B
if __name__=='__main__':
    for r in map(A,['.03','.027','.0255','.025','.024','.023','.021','.0167']):
        u=8*r*r*(1/r).log()
        z=A(2).sqrt()*(2*r).erfcinv()
        L=A('.2')+2*density(z)
        K=2-4*density(z)-8*u*density(A(3).sqrt())
        test=2*K*L-u*K*K
        need(test>1 and L*L>u+A('.01'),'padding')
        k=A('1.6')
        print('floor',r.str(6),'u',u.str(9),'k',K.str(9),'absorption',test.str(10),'fixed',(2*k*L-A('.026')*k*k).str(9))
    B=lift('.138','.0167','.99645','16.62','2.125')
    need(B<A('1.00289060') and first('.138','.0167')-B>A('.0000213'),'138')
    lift('.137','.021','.9948','13.5','2.031')
    for a in ['.13575','.13585','.13590','.13593','.13595','.13597','.13599','.136']:
        lift(a,'.024','.9935','12','1.975')
    for a in ['.136','.1365']:
        B=lift(a,'.023','.994','12.5','1.994')
    need(A('1.00247175')<B and B<A('1.00247225'),'1365')
    print('PASS')
