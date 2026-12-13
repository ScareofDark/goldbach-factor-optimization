"""Exact checks of the grid argument and balanced endpoint. No external packages."""
from math import gcd
from itertools import product
from collections import Counter
if not __debug__: raise RuntimeError("enable assertions")
tests=0
for a in product((-1,0,1),repeat=6):
    M=len(a)
    corr=[sum(a[k]*a[k+h] for k in range(M-h)) for h in range(M)]
    assert sum(x*x for x in corr)*2-corr[0]**2==sum(
        sum(a[k]*a[t-k] for k in range(M) if 0<=t-k<M)**2 for t in range(2*M-1))
    tau=[sum(h%q==0 for q in range(1,h+1)) for h in range(M)]
    total=0
    for q in range(1,M+2):
        choices=[]
        # Four translations theta=t/4. Gaussian integer coordinates.
        for t in range(4):
            bins=Counter()
            for k,v in enumerate(a):
                r=k*t%4
                bins[k%q,r%2]+=v if r<2 else -v
            direct=q*sum(v*v for v in bins.values())
            predicted=q*(corr[0]+2*sum(corr[h]*(1,0,-1,0)[(h*t)%4]
                                     for h in range(q,M,q)))
            assert direct==predicted
            choices.append(direct)
            tests+=1
        total+=max(choices)
        assert total<=q*(q+1)//2*corr[0]+2*q*sum(t*abs(c) for t,c in zip(tau,corr))
print("Projection identities",tests)
print("Independent four-shift maximum bounds",tests//4)
cnt=0
for z in range(2,31):
    for N in range(z*z+1,z*z+18):
        for d,e in product(range(z//2+1,z+1),repeat=2):
            if gcd(d,e)!=1:continue
            n=d*(1+(N*pow(d,-1,e)-1)%e)
            assert 1<=n<=d*e<N and n%d==0 and (N-n)%e==0
            u=n if d>=e else N-n
            assert (u if d>=e else N-u)==n
            cnt+=1
print("Balanced endpoint witnesses",cnt)
def sf(x):
    return all(x%(j*j) for j in range(2,int(x**0.5)+1))
for W,H in [(40,120),(40,1200),(80,240),(120,360)]:
    X=W*H
    box=lambda y:[j for j in range(3*y//4+1,y+1) if j%2 and sf(j)]
    pairs=[(d,k,d*k) for d,k in product(box(W),box(H)) if gcd(d,k)==1]
    hits=Counter()
    for (d,k,n),(e,l,m) in product(pairs,repeat=2):
        if gcd(n,m)>1:continue
        N=n+m
        assert X<N<=2*X and N%2==0 and gcd(d,e)==1
        hits[N,d,e]+=1
        assert (hits[N,d,e]-1)*d*e<=2*X
    assert hits
    totals=Counter(N for N,d,e in hits)
    assert len(totals)*sum(v*v for v in totals.values())>=len(hits)**2
    print("W H quadruples triples max-multiplicity",W,H,sum(hits.values()),len(hits),max(hits.values()))
