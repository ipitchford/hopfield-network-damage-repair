"""Closed box verifier for parallel repair. Arithmetic is Arb throughout."""
from three import (B,F,PI,ctx,val,span,Q,phi,sq,ONE,Z,shells,require,bounds,three)
from flint import arb_series as Poly
ctx.cap=30
UNIT=B(0,1)
class Form:
    # c + u*x + v*y, |x|,|y| <= 1. All three coefficients are intervals.
    __slots__=('c','u','v')
    def __init__(self,c,u=Z,v=Z):
        self.c=c
        self.u=u
        self.v=v
    def rad(self):return abs(self.u).upper()+abs(self.v).upper()
    def box(self):return self.c+UNIT*self.rad()
    def __neg__(self):return Form(-self.c,-self.u,-self.v)
    def __add__(self,b):
        if not isinstance(b,Form):return Form(self.c+b,self.u,self.v)
        return Form(self.c+b.c,self.u+b.u,self.v+b.v)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,Form):return Form(self.c*b,self.u*b,self.v*b)
        return Form(self.c*b.c+UNIT*self.rad()*b.rad(),self.c*b.u+self.u*b.c,self.c*b.v+self.v*b.c)
    __rmul__=__mul__
    def unary(self,f,df):return Form(f(self.c),self.u*df,self.v*df)
    def inverse(self):
        x=self.box();require(x>0,'denominator')
        return self.unary(lambda t:1/t,-1/sq(x))
    def __truediv__(self,b):
        if not isinstance(b,Form):return Form(self.c/b,self.u/b,self.v/b)
        return self*b.inverse()
    def root(self):
        x=self.box();require(x>0,'root')
        return self.unary(B.sqrt,1/(2*x.sqrt()))
    def tail(self):return self.unary(Q,-phi(self.box()))
    def density(self):
        x=self.box()
        return self.unary(phi,-x*phi(x))
def joint(x,y,r):
    # Correlation integral at the midpoint plus exact monotone endpoint derivative bounds
    require(r>0 and r<1,'joint correlation')
    a,b,d=x.mid(),y.mid(),r.mid()
    p=sq(a+b)/4; q=sq(a-b)/4
    prob=Q(a)*Q(b)
    left=Z
    while left<d:
        right=d.min((1+left)/2)
        h=(right-left)/2; m=left+h
        # analytic disk radius .9(1-m), even terms through degree 16
        R=9*(1-m)/10
        t=h/R
        require(t<1,'disk')
        u=Poly([m,ONE],prec=18)
        f=(-p/(1+u)-q/(1-u)).exp()/((1-u)*(1+u)).sqrt()
        require(f.prec>=18,'series')
        w=Z
        for i in range(16,-1,-2):w=f[i]/(i+1)+h*h*w
        err=t**18/((1-m-R)*(1-t))
        prob+=h*(w+UNIT*err)/PI
        left=right
    require(left==d,'integration endpoint')
    dx,dy,dr=partials(x,y,r)
    return prob+(x-a)*dx+(y-b)*dy+(r-d)*dr
def partials(x,y,r):
    l=(1-sq(r)).sqrt()
    return (-phi(x)*Q((y-r*x)/l),-phi(y)*Q((x-r*y)/l),
            phi(x)*phi((y-r*x)/l)/l)
def both(X,Y,R,mode):
    x,y,r=X.box(),Y.box(),R.box()
    require(r>0 and r<1,'rho')
    if mode==0:return Form((Q(x)*Q(y)).union(Q(x).min(Q(y))))
    c=joint(X.c,Y.c,R.c)
    a,b,d=partials(x,y,r)
    return Form(c,X.u*a+Y.u*b+R.u*d,X.v*a+Y.v*b+R.v*d)
def solve(a,d,mode):
    m=1-2*d
    s=a.root(); z=m/s
    p=z.tail(); m1=1-2*p; g=2*z.density()/s
    c10=m*m1
    b=1+2*g*c10+g*g
    t=s*b.root()
    r=(c10+g)/b.root()
    w=[1-d,d]; signs=[1,-1]
    y=[(m1+j*a*g)/t for j in signs]
    q0,q1=[Y.tail() for Y in y]
    q=(1-d)*q0+d*q1
    m2=1-2*q
    h=2*((1-d)*y[0].density()+d*y[1].density())/t
    c20=m-2*((1-d)*q0-d*q1)
    c21=1-2*(p+q)+4*sum(W*both(z,Y,r,mode) for W,Y in zip(w,y))
    D=1+2*h*(c21+g*c20)+h*h*b
    v=s*D.root()
    R=(c20+h*(c10+g))/D.root()
    P=(c21+g*c20+h*b)/(D*b).root()
    l=(1-R*R).root()
    e=H=J=c31raw=c32raw=0
    delta=2*a*h/v
    errs=[]
    for W,j,Y in zip(w,signs,y):
        u=(m2+a*h*(1+g*j))/v
        o=u-delta
        # correction is the difference of two joint tails
        if mode:
            b1=both(z,u,R,mode)
            b2=both(z,o,R,mode)
            mass=b2-b1
            c31raw+=W*b2
        else:
            mass=delta*Form(phi(o.box().union(u.box()))*Q(((z-R*(o+delta/2))/l).box().union(((z-R*o)/l).box()).union(((z-R*u)/l).box())))
            c31raw+=W*(both(z,u,R,mode)+mass)
        err=u.tail()+mass
        e+=W*err; errs.append(err)
        H+=W*(u.density()*(1-((z-R*u)/l).tail())+o.density()*((z-R*o)/l).tail())*2/v
        J+=W*g*(((o-R*z)/l).tail()-((u-R*z)/l).tail())
        c32raw+=W*(both(Y,u,P,mode)+Form(Z.union(mass.box())))
    c30=m-2*((1-d)*errs[0]-d*errs[1])
    c31=1-2*(p+e)+4*c31raw
    c32=1-2*(q+e)+4*c32raw
    E=2*H*(c32+h*(c31+g*c30))+2*J*c30+H*H*D+J*J+2*H*J*(c20+h*(c10+g))
    return e.box(),(1-2*e)*(1-2*e)+a*E
def check(A,D,e0,gap,r,mode):
    a=Form(val(sum(A)/2),val((A[1]-A[0])/2))
    d=Form(val(sum(D)/2),Z,val((D[1]-D[0])/2))
    e,S=solve(a,d,mode)
    bar=shells(val(A[1]),r)
    if A[0]>=F('.04'):
        w=2*phi(B(2).sqrt()*(2*r).erfcinv())
        S=S-2*(a.root()-val(A[1]).sqrt())*w
    return e<e0 and (S-bar).box()>gap
def cheap(a,d,e0,gap,r):
    s=a.sqrt()
    m=1-2*d
    if not m>s:return False
    g=2*phi(m/s)/s
    p=Q(m/s)
    t=s*(1+g)
    y=(1-2*p-a*g)/t
    if not y>1:return False
    h=2*phi(y)/t
    q=Q(y)
    z=(1-2*q-a*h*(1+g))/(s*(1+h*(1+g)))
    e=Q(z)
    return e<e0 and p+q+e+d<B('.5') and sq(1-2*e)>shells(a,r)+gap
def cover(amin,amax,dmax,r='.03',e0='.00799',gap='.00001',maxdepth=34):
    l,h,d=map(F,[amin,amax,dmax])
    stack=[((l,h),(F(0),d),0)]; area=0; count=[0,0,0]; depth=0
    while stack:
        A,D,k=stack.pop()
        if cheap(val(A[1]),val(D[1]),B(e0),B(gap),B(r)):
            area+=(A[1]-A[0])*(D[1]-D[0])
            depth=max(depth,k);count[2]+=1
            continue
        for mode in ([0,1] if A[1]<F('.125') else [1]):
            try:
                if check(A,D,B(e0),B(gap),B(r),mode):
                    area+=(A[1]-A[0])*(D[1]-D[0])
                    depth=max(depth,k);count[mode]+=1
                    break
            except ArithmeticError:pass
        else:
            require(k<maxdepth,('depth',A,D))
            if 5*(A[1]-A[0])>D[1]-D[0]:
                m=sum(A)/2
                stack.extend([((A[0],m),D,k+1),((m,A[1]),D,k+1)])
            else:
                m=sum(D)/2
                stack.extend([(A,(D[0],m),k+1),(A,(m,D[1]),k+1)])
    require(area==(h-l)*d and area>0,'area')
    print('PASS',amin,amax,dmax,r,e0,gap,count,depth,flush=True)
ranges=[
('0','.03','.371'),('.03','.04','.371'),('.04','.05','.361'),
('.05','.08','.293'),('.08','.1','.238'),('.10','.12','.161'),
('.12','.13','.11'),('.13','.134','.08','.027'),('.134','.135','.075','.0255'),
('.135','.1356','.055','.025','.00799','.000005'),
('.04','.05','.371','.03','.0202'),('.05','.08','.313','.03','.0202'),
('.08','.1','.268','.03','.0202'),('.1','.12','.209','.03','.0202'),
('.12','.13','.16','.03','.0202'),('.13','.134','.114','.027','.0202'),
('.134','.135','.09','.0255','.0202'),('.135','.1355','.065','.025','.0202')]
if __name__=='__main__':
    for args in ranges:cover(*args)
