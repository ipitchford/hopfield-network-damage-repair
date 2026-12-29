"""Validated arbitrary-horizon orthant method. Costs grow exponentially in time."""
from flint import arb as B,arb_mat as Mat, arb_series as S, arb_poly,ctx
from itertools import product
ctx.prec=224
ctx.cap=70
ZERO=B(0);ONE=B(1);U=B(0,1)
NORM=(2*B.pi()).rsqrt()
def require(b,msg):
    if not b:raise ArithmeticError(msg)
def density(x):return NORM*(-x*x/2).exp()
def tail(x):return (x/B(2).sqrt()).erfc()/2
def prepare(cov):
    n=cov.nrows()
    full=(1<<n)-1
    v=[ONE+B(i)/17+B(i*i)/100 for i in range(n)]
    data=[[] for _ in range(full)]
    mx=ONE
    for mask in reversed(range(full)):
        I=[i for i in range(n) if (mask>>i)&1]
        if I: inv=Mat([[cov[i,j] for j in I] for i in I]).inv()
        for j in range(n):
            if j in I:continue
            row=[cov[j,i] for i in I]
            reg=(Mat([row])*inv).entries() if I else []
            var=cov[j,j]-sum(x*y for x,y in zip(row,reg))
            require(var>0,'positive definite')
            s=var.sqrt()
            velocity=(v[j]-sum(x*v[i] for x,i in zip(reg,I)))/s
            require(abs(velocity)>B('1e-9'),'speed')
            mx=mx.max(abs(velocity))
            data[mask].append((mask|(1<<j),j,I,reg,s,velocity))
    return data,mx.upper()
def orthant(pre,b,sign,k):
    data,mx=pre
    full=len(data)
    edges=[[] for _ in data]; T=ONE
    for mask,items in enumerate(data):
        for new,j,I,reg,s,c in items:
            d=(b[j]-sum(x*b[i] for x,i in zip(reg,I)))/s
            edges[mask].append((new,sign[j],d,c))
            T=T.max((15+abs(d))/abs(c))
    # g is the conditional probability of the indicated inequalities
    T=T.upper()
    g=[]
    for row in edges:
        good=True
        for _,sg,d,c in row:
            y=sg*(d+T*c)
            require(abs(y)>14,'tail start')
            if y<0:good=False
        g.append(B(int(good))+U*len(row)*tail(B(14)))
    g.append(ONE)
    norm=NORM
    tiny=ONE/mx
    while T>0:
        h=((T+tiny)/15).min(T).mid()
        if not h<T:h=T
        require(h>0 and h<=T,'step')
        R=4*h
        major=[ONE]*(full+1)
        series=[None]*full+[S([ONE],prec=k)]
        nextg=[ZERO]*full+[ONE]
        for mask in reversed(range(full)):
            sup=ONE
            rhs=S([],prec=k)
            for new,sg,d,c in edges[mask]:
                x=d+T*c; r=abs(c)*R
                exponent=(r*r-(abs(x)-r).max(ZERO)**2)/2
                sup+=R*abs(c)*norm*exponent.exp()*major[new]
                # derivative with respect to distance backwards
                expoly=S([-x*x/2,c*x,-c*c/2],prec=k).exp()
                rhs-=sg*c*norm*expoly*series[new]
            major[mask]=sup.upper()
            p=rhs.integral()+g[mask]
            require(p.prec>=k,'precision')
            series[mask]=p
            rem=major[mask]*4/(3*4**k)
            nextg[mask]=(arb_poly(p.coeffs())(h)+U*rem).intersection(B('0.5','0.5'))
        g=nextg
        # Maintain exact step locations, enclosing any final subtraction rounding
        diff=T-h
        if not diff.is_exact():
            for mask,row in enumerate(edges):
                g[mask]+=U*diff.rad()*sum(abs(c)*norm for _,_,_,c in row)
        T=diff.mid()
    return g[0],[g[1<<j] for j in range(len(b))]
def trajectory(a,d,T,k=54):
    require(k+1<=ctx.cap,'order')
    a,d=B(a),B(d)
    C=Mat([[1]]);R=Mat([[1]])
    m=[1-2*d];res=[]
    for t in range(1,T+1):
        K=a*R*C*R.transpose()
        pre=prepare(K)
        e=ZERO;prods=[ZERO]*t
        G=[ZERO]*t
        for seq in product([1,-1],repeat=t):
            w=(1-d if seq[0]==1 else d)
            if w==0:continue
            signs=seq[1:]+(-1,)
            b=[m[j]+a*sum(R[j,i]*seq[i] for i in range(j)) for j in range(t)]
            prob,faces=orthant(pre,b,signs,k)
            e+=w*prob
            for j in range(t):
                prods[j]+=w*seq[j]*prob
                sd=K[j,j].sqrt()
                G[j]-=2*w*signs[j]*density(b[j]/sd)*faces[j]/sd
        # each path ends with a minus, hence E s_t s_j = m_j - 2 E s_j I_t
        row=[m[j]-2*prods[j] for j in range(t)]
        C=Mat([[C[i,j] for j in range(t)]+[row[i]] for i in range(t)]+[row+[ONE]])
        R=Mat([[R[i,j] for j in range(t)]+[ZERO] for i in range(t)]+[(Mat([G])*R).entries()+[ONE]])
        m.append(1-2*e)
        score=m[-1]**2+(a*R*C*R.transpose())[t,t]-a
        res.append((e,score))
        print('t',t,'e',e.str(16),'score',score.str(16),flush=True)
    return res
if __name__=='__main__':
    import sys
    trajectory(*sys.argv[1:3],*map(int,sys.argv[3:]))
