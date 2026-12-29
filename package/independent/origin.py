"""Independent finite-horizon enclosure from centered orthants. Imports nothing from programs/."""
import itertools as it
from math import prod
import sys
from flint import arb as A, acb as C, arb_mat as Mat, arb_series as Series, arb_poly as Poly, ctx
ctx.prec,ctx.cap,ctx.threads=208,88,1
pi=A.pi()
unit=A(0,1)
phi0=(2*pi).rsqrt()
def need(b,why):
    if not b: raise ArithmeticError(why)
def density(x): return phi0*(-x*x/2).exp()
def Phi(x): return (-x/A(2).sqrt()).erfc()/2
def sub(H,I,J): return Mat([[H[i,j] for j in J] for i in I])
def pd(H):
    for i in range(1,H.nrows()+1):
        need(sub(H,range(i),range(i)).det()>0,'Sylvester')
def centered4(H):
    # Reduce four signs to zero-mean two-sign conditional moments.
    # Move correlation row 0 from zero to its midpoint value linearly.
    # Pay the radius of each off-diagonal separately, by Price's formula.
    I=range(4)
    M=Mat([[1 if i==j else H[min(i,j),max(i,j)].mid() for j in I] for i in I])
    pd(M)
    delta=sum(2/pi*H[i,j].rad()/(1-H[i,j]**2).sqrt() for i,j in it.combinations(I,2))
    ans=A(0)
    for j in (1,2,3):
        a,b=[i for i in (1,2,3) if i!=j]
        r=M[0,j]
        u=M[a,0]-M[a,j]*r
        v=M[b,0]-M[b,j]*r
        f=1-M[a,j]**2
        g=1-M[b,j]**2
        h=M[a,b]-M[a,j]*M[b,j]
        def integrand(t,analytic):
            w=1-r*r*t*t
            if not w.real>0:return C('nan')
            z=t*t/w
            p,q=f-z*u*u,g-z*v*v
            if not (p.real>0 and q.real>0):return C('nan')
            y=(h-z*u*v)/(p.sqrt()*q.sqrt())
            if not abs(y.real)<1:return C('nan')
            return r*y.asin()/w.sqrt()
        ans+=C.integral(integrand,0,1,abs_tol=1e-38,rel_tol=1e-38).real
    val=4*ans/pi**2+unit*delta
    need(val.is_finite() and val.rad()<A('1e-15'),('four signs',val))
    return val
class Center:
    def __init__(self,K):
        pd(K)
        n=K.nrows()
        need(1<=n<=5,'dimension')
        self.K,self.n=K,n
        self.precision=K.inv()
        self.faces=[]
        for k in range(n,0,-1):
            for free in it.combinations(range(n),k):
                fixed=tuple(i for i in range(n) if i not in free)
                V=sub(K,free,free)
                reg=None
                if fixed:
                    reg=sub(K,free,fixed)*sub(K,fixed,fixed).inv()
                    V=V-reg*sub(K,fixed,free)
                pd(V)
                scales=[V[i,i].sqrt() for i in range(k)]
                R=Mat([[V[i,j]/(scales[i]*scales[j]) for j in range(k)] for i in range(k)])
                moments={():A(1)}
                for i,j in it.combinations(range(k),2):
                    moments[free[i],free[j]]=2/pi*R[i,j].asin()
                for quad in it.combinations(range(k),4):
                    moments[tuple(free[i] for i in quad)]=centered4(sub(R,quad,quad))
                self.faces.append((free,fixed,scales,reg,moments))
    def cell(self,b,spins):
        # X < b on +, X > b on -. Homotopy from threshold vector zero to b.
        allidx=tuple(range(self.n))
        col=Mat([b]).transpose()
        Q=(col.transpose()*self.precision*col)[0,0]
        parts=1
        while not Q*16<32*parts**2: parts*=2
        step=A(1)/parts
        order=80
        # Dominate the complex shifted Gaussian by exp(Im(t)^2 Q/2).
        err=(8*step**2*Q).exp()*4/(3*4**order)
        vals={():A(1)}
        coeff=[]
        for free,fixed,sd,reg,moments in reversed(self.faces):
            vals[free]=sum(v*prod(spins[i] for i in ids) for ids,v in moments.items())/(2**len(free))
            edges=[]
            for l,i in enumerate(free):
                u=(b[i]-sum(reg[l,j]*b[jj] for j,jj in enumerate(fixed)))/sd[l]
                edges.append((free[:l]+free[l+1:],spins[i]*u*phi0,-u*u/2))
            coeff.append((free,edges))
        for p in range(parts):
            t=step*p
            work={():Series([1],prec=order)}
            for free,edges in coeff:
                deriv=Series([],prec=order)
                for child,c,rate in edges:
                    deriv+=c*Series([rate*t*t,2*rate*t,rate],prec=order).exp()*work[child]
                sol=deriv.integral()+vals[free]
                need(sol.prec>=order,'order')
                work[free]=sol
                vals[free]=(Poly(sol.coeffs()[:order])(step)+unit*err).intersection(A('.5','.5'))
        faces=[vals[allidx[:j]+allidx[j+1:]] for j in allidx]
        return vals[allidx],faces
def law(a,d,T):
    a,d=A(a),A(d)
    spinmean=[1-2*d]
    corr=Mat([[1]])
    response=Mat([[1]])
    prior={}
    for n in range(1,T+1):
        covariance=a*response*corr*response.transpose()
        cells=Center(covariance)
        total=A(0)
        moment=A(0)
        row=[A(0)]*n
        mixed=[A(0)]*n
        now={}
        for seq in it.product((-1,1),repeat=n+1):
            w=d if seq[0]<0 else 1-d
            if w==0:continue
            b=[spinmean[i]+a*sum(response[i,j]*seq[j] for j in range(i)) for i in range(n)]
            prob,faces=cells.cell(b,seq[1:])
            now[seq]=w*prob
            total+=now[seq]
            moment+=seq[n]*now[seq]
            for j in range(n):
                row[j]+=seq[n]*seq[j]*now[seq]
                sd=covariance[j,j].sqrt()
                mixed[j]+=w*seq[n]*seq[j+1]*density(b[j]/sd)*faces[j]/sd
        need(total.contains(1),('normalization',total))
        for seq,x in prior.items():
            need((now[seq+(-1,)]+now[seq+(1,)]).overlaps(x),'consistency')
        prior=now
        # E[s_n Y^T] via Gaussian first moments then direct regression
        YY=a*corr
        cross=Mat([mixed])*response*YY
        coeff=(cross*YY.inv()).entries()
        corr=Mat([[corr[i,j] for j in range(n)]+[row[i]] for i in range(n)]+[row+[1]])
        response=Mat([[response[i,j] for j in range(n)]+[0] for i in range(n)]+[coeff+[1]])
        spinmean.append(moment)
        pd(corr)
        v=Mat([coeff+[1]])
        score=moment**2+a*((v*corr*v.transpose())[0,0]-1)
        error=(1-moment)/2
        need(error.rad()<A('1e-11') and score.rad()<A('1e-11'),(error,score))
        yield n,error,score
def first(a,r):
    r=A(r)
    z=A(2).sqrt()*(2*r).erfcinv()
    w=2*density(z)
    return (1-2*r)**2+w**2+2*w*A(a).max(A('.04')).sqrt()
if __name__=='__main__':
    for arg in sys.argv[1:]:
        a,d,T,r=arg.split(',')
        for t,e,S in law(a,d,int(T)):
            print(a,d,t,'err',e.str(18),'score',S.str(18),'gap1',r,(S-first(a,r)).str(13),flush=True)
