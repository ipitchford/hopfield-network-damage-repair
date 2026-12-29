"""Validated enclosures for three parallel updates. Run with python-flint."""
from flint import arb as B, ctx
from fractions import Fraction as F
import sys
ctx.prec=96
ctx.threads=1
SQ2=B(2).sqrt()
PI=B.pi()
Z=B(0); ONE=B(1)
def require(test,why):
    if not test: raise ArithmeticError(why)
def val(x):return B(x.numerator)/x.denominator if isinstance(x,F) else B(x)
def span(a,b):return val(a).union(val(b))
def Q(t):return (t/SQ2).erfc()/2
def phi(t):return (-t*t/2).exp()/(2*PI).sqrt()
def pos(t):return t.max(Z)
def sq(t):return abs(t)**2
def both(u,v,r,n):
    # Correlation integral for two positive upper thresholds. Increase n to refine.
    f=Q(u)*Q(v)
    if not r>0 or not r<1:raise ArithmeticError('correlation')
    if n==0:return f.union(Q(u).min(Q(v)))
    p=sq(u+v)/4; q=sq(u-v)/4
    y=Z
    for j in range(n):
        s=r*B(2*j+1,1)/(2*n)
        y+=(-p/(1+s)-q/(1-s)).exp()/(1-s*s).sqrt()
    return (f+y*r/(2*n*PI)).intersection(f.union(Q(u).min(Q(v))))
def shells(a,r):
    z=SQ2*(2*r).erfcinv()
    w=2*phi(z)
    A=a.max(B('.04')).sqrt()+w
    h=B('.026')
    require(8*sq(r)*(1/r).log()<h,'retained tail')
    k=B('1.6')
    require(r>0 and r<B('.0301') and z>0 and h<B('.12'),'radius')
    require(A*A>h+B('.01') and 2-4*phi(z)-8*h*phi(B(3).sqrt())>k and 2*k*A-h*k*k>1,'retained')
    return sq(1-2*r)+sq(w)+2*w*a.max(B('.04')).sqrt()
def cprod(c,m0,m1):return 1-2*(m0+m1-2*c)
def three(a,d,n=0,strip=1):
    # S0=cue, S1,S2,S3. Gaussian coordinates use the negative-field convention.
    m=1-2*d
    s=a.sqrt(); z=m/s
    p=Q(z); m1=1-2*p; g=2*phi(z)/s
    c10=m*m1
    b=1+2*g*c10+g*g
    t=s*b.sqrt()
    r=(c10+g)/b.sqrt()
    w=[1-d,d]; signs=[1,-1]
    y=[(m1+j*a*g)/t for j in signs]
    require(min_positive(y) and r>0 and r<1,'step2')
    q0,q1=map(Q,y)
    q=(1-d)*q0+d*q1
    m2=1-2*q
    h=2*((1-d)*phi(y[0])+d*phi(y[1]))/t
    c20=m-2*((1-d)*q0-d*q1)
    c21=cprod(sum(W*both(z,Y,r,n) for W,Y in zip(w,y)),p,q)
    # V_i = S_i + G_i V; x_i = a E V_i^2
    D=1+2*h*(c21+g*c20)+h*h*b
    score2=sq(m2)+a*(D-1)
    v=s*D.sqrt()
    R=(c20+h*(c10+g))/D.sqrt()
    P=(c21+g*c20+h*b)/(D*b).sqrt()
    require(R>0 and R<1 and P>0 and P<1,'step3 correlations')
    l=(1-sq(R)).sqrt()
    e=H=J=c31raw=c32raw=Z
    delta=2*a*h/v
    errs=[]
    for W,j,Y in zip(w,signs,y):
        u=(m2+a*h*(1+g*j))/v
        o=u-delta
        require(o>0 and delta>0,'step3 thresholds')
        # Probability width times a conditional tail.
        width=(Q(o)-Q(u)).intersection(delta*phi(o.union(u)))
        def tail(x):return Q((z-R*x)/l)
        mass=Z
        for k in range(strip):
            L=o+delta*k/strip; U=o+delta*(k+1)/strip
            size=width if strip==1 else delta/strip*phi(L.union(U))
            mass+=size*tail(L.union(U)).min(ONE).max(Z)
        err=Q(u)+mass
        e+=W*err; errs.append(err)
        H+=W*(phi(u)*(1-tail(u))+phi(o)*tail(o))*2/v
        # derivative through the first sign
        lo=(o-R*z)/l; hi=(u-R*z)/l
        J+=W*g*(Q(lo)-Q(hi)).intersection(delta/l*phi(lo.union(hi)))
        c31raw+=W*(both(z,u,R,n)+mass)
        # ignore the strip in the lower bound for simultaneous errors with S2
        c32raw+=W*(both(Y,u,P,n)+Z.union(mass))
    c30=m-2*((1-d)*errs[0]-d*errs[1])
    c31=cprod(c31raw,p,e)
    c32=cprod(c32raw,q,e)
    E=2*H*(c32+h*(c31+g*c30))+2*J*c30+H*H*D+J*J+2*H*J*(c20+h*(c10+g))
    score3=sq(1-2*e)+a*E
    return [(p,sq(m1)+a*(b-1)),(q,score2),(e,score3)]
def min_positive(y):return all(Y>0 for Y in y)
def bounds(t):return '%.9f..%.9f'%(float(t.lower()),float(t.upper()))
if __name__=='__main__':
    for a,d in [('0.05','.35'),('.05','.36'),('.08','.29'),('.1','.23'),('.12','.15'),('.12','.20'),('.13','.10'),('.134','.06'),('.135','.06'),('.136','.04'),('.137','.04'),('.138','.04')]:
        for n in [0,16,512]:
            try:
                u=three(B(a),B(d),n,1+n//8)
                print(a,d,n,*(bounds(x) for pair in u for x in pair))
            except ArithmeticError as ex:print(ex)
