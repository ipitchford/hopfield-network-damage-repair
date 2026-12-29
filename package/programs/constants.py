"""Constant tests for the shell bound (Proposition 8.1), pair by pair.

For each radius r the lowest reference load is tested. The tests are monotone in the load.
"""
from three import B,ctx,Q,phi,sq,require,shells
ctx.prec=128
def tests(a,r,u,k):
    z=B(2).sqrt()*(2*r).erfcinv()
    L=a.sqrt()+2*phi(z)
    lo=8*sq(r)*(1/r).log()
    require(lo<u,'retained square')
    require(k<2-4*phi(z)-8*u*phi(B(3).sqrt()),'quadratic coefficient')
    require(L>0 and sq(L)>u+B('.01'),'short complement')
    x=2*k*L-u*k*k
    require(x>1,'absorption')
    return lo,L,x
if __name__=='__main__':
    # pairs used by the tables, common constants u=.026, k=1.6
    for r,a in [('.03','.04'),('.027','.13'),('.0255','.134'),('.025','.135'),('.023','.136')]:
        r,a=B(r),B(a)
        lo,L,x=tests(a,r,B('.026'),B('1.6'))
        shells(a,r)
        print('common constants r',r.str(4),'a from',a.str(4),'8r^2log(1/r)',lo.str(8),'L',L.str(8),'absorption',x.str(8))
    # the same constants fail at r=.025 and the lowest load .04
    try:tests(B('.04'),B('.025'),B('.026'),B('1.6'))
    except ArithmeticError as e:print('rejected r .025 a .04 with common constants:',e)
    else:raise ArithmeticError('unsupported pair accepted')
    # constants adapted to the radius reach down to load .04
    for r in ['.03','.027','.0255','.025','.024','.023','.021','.0167']:
        r=B(r)
        u=(8*sq(r)*(1/r).log()).upper()+B('1e-6')
        z=B(2).sqrt()*(2*r).erfcinv()
        k=(2-4*phi(z)-8*u*phi(B(3).sqrt())).lower()-B('1e-6')
        lo,L,x=tests(B('.04'),r,u,k)
        print('adapted constants r',r.str(4),'a from .04 u',u.str(8),'k',k.str(8),'absorption',x.str(8))
    print('PASS constants')
