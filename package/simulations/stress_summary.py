from collections import defaultdict
from statistics import mean,median,stdev
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'independent'))
from origin import first,A,need
data=defaultdict(list)
from itertools import chain
for line in chain(open(HERE/'data/stress.dat'),open(HERE/'data/large.dat')):
    N,K,d,T,r,trial,*row=map(int,line.split())
    need(len(row)==T+7,'record')
    data[N,K,d,T,r].append(row)
print('N K d T n | endpoints % mean SE median | below .008 | inside escapes | aboveB escapes | score mean SE | final% | notQuiet ties')
for (N,K,d,T,r),rows in data.items():
    n=len(rows)
    need(n=={128:12,1000:300,4000:144,12000:64,32000:48,24000:36,64000:64,40000:48}[N],'incomplete')
    errs=[100*row[T]/N for row in rows]
    score=[(row[T+1]-K*N)/N**2 for row in rows]
    inside=escape=better=breach=less=0
    barrier=first(A(K)/N,A(r)/1000)
    if d==3500 and N>1000:barrier=A('1.00247225')
    for row in rows:
        end,q,peak,fin,rounds,nflip,tie=row[T:]
        less+=1000*end<8*N
        if 1000*end<r*N:
            inside+=1
            escape+=1000*peak>=r*N
            if A(q-K*N)/N**2>barrier:
                better+=1
                breach+=1000*peak>=r*N
    print(N,K,d,T,n,'|',*(f'{x:.5f}' for x in [mean(errs),stdev(errs)/n**.5,median(errs)]),'|',less,'|',inside,escape,'|',better,breach,'|',f'{mean(score):.7f}',f'{stdev(score)/n**.5:.7f}','|',f'{mean(row[-4] for row in rows)*100/N:.5f}','|',sum(row[-3]==8 for row in rows),sum(row[-1] for row in rows))
need(len(data)==26,'missing row')
print('PASS records',sum(map(len,data.values())))
