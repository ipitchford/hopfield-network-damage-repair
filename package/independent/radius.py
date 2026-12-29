"""Lower bounds for the first comparison over all radii between the limiting error and the one used."""
from origin import first,A,density,need
from fractions import Fraction as Q
def exact(t):return A(t.numerator)/t.denominator
def bound(a,lo,hi,target):
    # Each input interval extends the allowable radii downward a little.
    a=A(a)
    pending=[(Q(lo),Q(hi),0)]
    count=0
    bases=[]
    while pending:
        l,h,k=pending.pop()
        need(k<24,'depth')
        m=(l+h)/2
        r=exact(l).union(exact(h))
        z=A(2).sqrt()*(2*r).erfcinv()
        slope=4*(z*(a.sqrt()+2*density(z))-(1-2*r))
        val=first(a,exact(m))-abs(slope)*exact(h-m)
        if val>A(target):
            bases.append(val.lower())
            count+=1
        else:
            pending.extend([(l,m,k+1),(m,h,k+1)])
    print(a.str(7),lo,hi,'lower',min(bases).str(15),'leaves',count)
for case in [('.13585','.005938','.024','1.00232'),('.13595','.005962','.024','1.00234'),('.13597','.006223','.024','1.00235'),('.13599','.006346','.024','1.00236'),('.136','.006466','.024','1.00236'),('.1365','.007789','.023','1.00251')]:
    bound(*case)
print('PASS')
