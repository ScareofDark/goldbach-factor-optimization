"""Finite checks only. Python 3.10+ standard library. Run without -O."""
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt,log
from collections import Counter
from itertools import product
from random import Random
if not __debug__: raise RuntimeError("assertions required")
rng=Random(247)
count=0
for J in (37,64,101):
    grids={}
    for q in range(1,33):
        shift=F(rng.randrange(127),127)
        grids[q]=Counter(int(((shift+F(i,q))%1)*J) for i in range(q))
    for q,r in product(grids,repeat=2):
        hits=sum(c*grids[r][i] for i,c in grids[q].items())
        assert hits<=gcd(q,r)+F(2*q*r,J)
        count+=1
print('Grid collision checks',count)
count=0
for d,e,r in product(range(1,34),repeat=3):
    if gcd(d,e)!=1: continue
    s,t=lcm(r,d),lcm(r,e)
    q=t//gcd(s,t)
    assert q==e//gcd(e,r)
    # Exact multiset underlying the Parseval averaging step.
    assert Counter(s*j%t for j in range(t))==Counter({i*(t//q):t//q for i in range(q)})
    count+=1
print('Shift projection checks',count)
def phi(n):return sum(gcd(i,n)==1 for i in range(1,n+1))
def sieve(Y):
    mu=[1]*(Y+1)
    prime=bytearray([1])*(Y+1)
    prime[:2]=bytes(2)
    for p in range(2,Y+1):
        if not prime[p]:continue
        for i in range(p,Y+1,p):mu[i]*=-1
        for i in range(p*p,Y+1,p*p):mu[i]=0
        for i in range(2*p,Y+1,p):prime[i]=0
    return mu,[i for i in range(Y+1) if prime[i]]
mu,pr=sieve(100000)
from functools import lru_cache
phi=lru_cache(None)(phi)
small=pr[:4]
rs=[prod(p for p,b in zip(small,bits) if b) for bits in product([0,1],repeat=4)]
for N,d in product(rs,repeat=2):
    left=sum(F(mu[r],phi(lcm(d,r*r))) for r in rs if gcd(lcm(d,r*r),N)==1)
    right=F(int(gcd(d,N)==1),d)*prod(1-F(1,p*(p-1)) for p in small if (d*N)%p)
    assert left==right
print('Finite Euler factor checks',len(rs)**2)
for X in (500,2000,8000,32000):
    # Deterministic sample of 100 even targets. The infinite product is
    # truncated at 100000. The relative tail is bounded by 1/100000
    # relative to the truncated product, by summing 1/(j*(j-1)).
    ratios=[]
    for N in (X+2*(j*X//200) for j in range(1,101)):
        assert N%2==0 and X<N<=2*X
        c=prod(1-1/(p*(p-1)) for p in pr if N%p)
        sums=Counter()
        for p in pr:
            if p>=N:break
            sums[mu[N-p]]+=log(p)
        ratios.append((sums[1]/(N*c/2),sums[-1]/(N*c/2)))
    print(X,len(ratios),*[round(sum(v)/len(v),6) for v in zip(*ratios)])

count=0
for d,e in product(range(1,65),repeat=2):
    q=e//gcd(d,e)
    assert Counter(d*j%e for j in range(e))==Counter({i*(e//q):e//q for i in range(q)})
    count+=1
print('Unrestricted projections',count)
