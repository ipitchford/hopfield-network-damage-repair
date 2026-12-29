"""Match success and failure for three updates at selected loads."""
import cover
from cover import B,F,Form,ONE,Z,val,span,require,solve,partials,joint,shells,cheap,phi,Q,sq
class Diff:
    def __init__(self,x,y=Z):
        self.x=x;self.y=y
    def __add__(self,b):
        if not isinstance(b,Diff):return Diff(self.x+b,self.y)
        return Diff(self.x+b.x,self.y+b.y)
    __radd__=__add__
    def __neg__(self):return Diff(-self.x,-self.y)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,Diff):return Diff(self.x*b,self.y*b)
        return Diff(self.x*b.x,self.y*b.x+self.x*b.y)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,Diff):return Diff(self.x/b,self.y/b)
        require(b.x>0,'division')
        return Diff(self.x/b.x,(self.y*b.x-self.x*b.y)/sq(b.x))
    def root(self):
        require(self.x>0,'root')
        return Diff(self.x.sqrt(),self.y/(2*self.x.sqrt()))
    def tail(self):return Diff(Q(self.x),-self.y*phi(self.x))
    def density(self):return Diff(phi(self.x),-self.y*self.x*phi(self.x))
def both(X,Y,R):
    x,y,r=X.x,Y.x,R.x
    require(r>0 and r<1,'rho')
    a,b,c=partials(x,y,r)
    return Diff(joint(x,y,r),a*X.y+b*Y.y+c*R.y)
def derivative(a,d):
    m=1-2*d
    s=a.root();z=m/s
    p=z.tail();m1=1-2*p;g=2*z.density()/s;c10=m*m1
    b=1+2*g*c10+g*g
    t=s*b.root(); r=(c10+g)/b.root()
    w=[1-d,d];signs=[1,-1]
    y=[(m1+j*a*g)/t for j in signs]
    q0,q1=[Y.tail() for Y in y]
    q=(1-d)*q0+d*q1
    m2=1-2*q
    h=2*((1-d)*y[0].density()+d*y[1].density())/t
    c20=m-2*((1-d)*q0-d*q1)
    c21=1-2*(p+q)+4*sum(W*both(z,Y,r) for W,Y in zip(w,y))
    D=1+2*h*(c21+g*c20)+h*h*b
    v=s*D.root();R=(c20+h*(c10+g))/D.root()
    e=0
    for W,j in zip(w,signs):
        u=(m2+a*h*(1+g*j))/v
        o=(m2+a*h*(-1+g*j))/v
        e+=W*(u.tail()+both(z,o,R)-both(z,u,R))
    return e
def test(a,base,r):
    a=B(a);r=B(r)
    g=B('.008')
    base=F(base)
    # Locate a bracket by certified evaluations on a 1 in 100000 grid.
    lo=int(base*100000);hi=lo+5000
    while hi-lo>1:
        m=(lo+hi)//2
        e=derivative(Diff(a),Diff(B(m)/100000,ONE)).x
        if e>g:hi=m
        elif e<g:lo=m
        else:break
    lo=F(lo,100000);hi=F(hi,100000)
    require(base<=lo and hi-lo<=F(1,20000),'width')
    require(derivative(Diff(a),Diff(val(lo))).x<g and derivative(Diff(a),Diff(val(hi))).x>g,'signs')
    require(derivative(Diff(a),Diff(span(lo,hi),ONE)).y>0,'slope')
    cells=[]
    for start,stop,which in [(base,lo,0),(lo,hi,1),(hi,F(1,2),2)]:
        count=0; todo=[(start,stop,0)]
        while todo:
            l,h,k=todo.pop()
            try:
                f,S=solve(Form(a),Form(val((l+h)/2),Z,val((h-l)/2)),1)
                if ((which==2 and f>g) or
                    (which<2 and (which==1 or f<g) and S.box()>shells(a,r)+B('.000001'))):
                    count+=1
                    continue
            except ArithmeticError:pass
            require(k<28,(a,l,h,which))
            m=(l+h)/2
            todo.extend([(l,m,k+1),(m,h,k+1)])
        cells.append(count)
    print('PASS',float(a),base,float(lo),float(hi),cells,flush=True)
if __name__=='__main__':
    for a,b,r in [('.05','.361','.03'),('.08','.293','.03'),('.1','.238','.03'),('.12','.161','.03'),('.13','.11','.03'),('.134','.08','.027'),('.135','.075','.0255')]:
        test(a,b,r)
