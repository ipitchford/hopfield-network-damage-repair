"""Independent interval slope and threshold checks. Shares only origin.py."""
from origin import A,Series as D,phi0,Phi,need,density,Center
from fractions import Fraction as F
def val(q):return A(q.numerator)/q.denominator
def prob(u,v,r):
    # joint lower CDF at (-u,-v) and derivative in an interval of cue rates.
    x,y,p=u[0],v[0],r[0]
    need(abs(p)<1,'rho')
    scale=(1-p*p).sqrt()
    dx=-density(x)*Phi((p*x-y)/scale)
    dy=-density(y)*Phi((p*y-x)/scale)
    dr=density(y)*density((p*y-x)/scale)/scale
    from origin import Mat
    m=p.mid()
    center=Center(Mat([[1,m],[m,1]])).cell([-x.mid(),-y.mid()],(1,1))[0]
    full=center+dx*(x-x.mid())+dy*(y-y.mid())+dr*(p-m)
    return D([full,dx*u[1]+dy*v[1]+dr*r[1]],prec=2)
def prediction(a,d):
    # all signs here are correct-spin indicators in the positive field convention
    m=1-2*d
    z=m/a.sqrt()
    m1=2*Phi(z)-1
    gain=2*density(z)/a.sqrt()
    overlap=m1*m
    norm=(1+gain*(gain+2*overlap)).sqrt()
    tau=norm*a.sqrt()
    rho=(gain+overlap)/norm
    y=[(m1+sg*gain*a)/tau for sg in (1,-1)]
    w=[1-d,d]
    m2=sum(W*(2*Phi(Y)-1) for W,Y in zip(w,y))
    r02=w[0]*(2*Phi(y[0])-1)-w[1]*(2*Phi(y[1])-1)
    gain2=2*sum(W*density(Y) for W,Y in zip(w,y))/tau
    r12=m1+m2-1+4*sum(W*prob(z,Y,rho) for W,Y in zip(w,y))
    tau2=(a+2*a*gain2*(r12+gain*r02)+(gain2*tau)**2).sqrt()
    rho2=(r02+gain2*(overlap+gain))*a.sqrt()/tau2
    # Error split by first spin and cue.
    e=0
    for W,sg in zip(w,(1,-1)):
        bad=(m2+a*gain2*(sg*gain-1))/tau2
        good=(m2+a*gain2*(sg*gain+1))/tau2
        e+=W*(prob(z,bad,rho2)+prob(-z,good,-rho2))
    need(e.prec==2 and e[0].is_finite() and e[1].is_finite(),'jet')
    return e
def check(a,base,lo,hi):
    A0=D([A(a)],prec=2)
    target=A('.008')
    def estimate(l,h):
        return prediction(A0,D([val(l).union(val(h)),1],prec=2))
    def side(l,h,sg,depth=0):
        need(depth<23,'depth')
        mid=(l+h)/2
        try:
            jet=estimate(l,h)
            if sg*(jet[0]-target)>0:return 1
            p=estimate(mid,mid)[0]
            if sg*(p-target)>val(h-mid)*abs(jet[1]):return 1
        except (ArithmeticError,ValueError):pass
        return side(l,mid,sg,depth+1)+side(mid,h,sg,depth+1)
    base,l,h=map(F,(base,lo,hi))
    derivative=estimate(l,h)[1]
    need(derivative>0,'slope')
    counts=side(base,l,-1),side(h,F(1,2),1)
    # root refinement checked at both endpoints
    for _ in range(17):
        m=(l+h)/2
        test=estimate(m,m)[0]
        if test>target:h=m
        elif test<target:l=m
        else:break
    need(estimate(l,l)[0]<target and estimate(h,h)[0]>target,'refine')
    print(a,lo,hi,counts,'slope',derivative.lower().str(10),derivative.upper().str(10),'refined',val(l).str(16),val(h).str(16),flush=True)
if __name__=='__main__':
    for args in [('.05','.361','.36202','.36203'),('.08','.293','.29508','.29509'),('.1','.238','.23991','.23992'),('.12','.161','.16490','.16492'),('.13','.11','.11132','.11133'),('.134','.08','.08394','.08399'),('.135','.075','.07633','.07634')]:
        check(*args)
    print('PASS')
