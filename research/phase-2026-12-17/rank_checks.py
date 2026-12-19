"""Finite rational and combinatorial checks for rank.md."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
from math import prod, gcd
import json
if not __debug__:raise RuntimeError('enable assertions')

def sieve():
    checks=0
    for n in range(6,62,2):
        for d0 in [5,11,20,35,70]:
            classes={p:(1 if n%p==0 else 2) for p in [2,3,5,7]}
            factors={prod(ss):ss for k in range(5) for ss in combinations(classes,k)}
            g={d:prod((F(classes[p],p) for p in ss),start=F(1)) for d,ss in factors.items()}
            ds=[d for d in factors if d<=d0]
            h={d:prod((g[p]/(1-g[p]) for p in factors[d]),start=F(1)) for d in ds}
            mass=sum(h.values())
            y={d:(-1)**len(factors[d])*h[d]/mass for d in ds}
            lam={d:sum((-1)**len(factors[t//d])*y[t] for t in ds if t%d==0)/g[d] for d in ds}
            assert lam[1]==1 and all(abs(v)<=d for d,v in lam.items())
            assert all(sum(lam[d]*g[d] for d in ds if d%t==0)==y[t] for t in ds)
            assert sum(lam[d]*lam[e]*g[d*e//gcd(d,e)] for d in ds for e in ds)==1/mass
            for b in [1,11,13]:
                for a in [1,2,3]:
                    real=sum(sum(lam[d] for d in ds if x*(n-x)%d==0)**2 for x in range(a,a+210*b,b))
                    assert real==210/mass
                    checks+=1
    return checks

def walks():
    # Exact counts for every graph on 4 labelled vertices.
    total=0
    for size in range(1,7):
        for edges in combinations(combinations(range(4),2),size):
            ns=[[] for _ in range(4)]
            for i,(u,v) in enumerate(edges):
                ns[u].append((v,i));ns[v].append((u,i))
            k=max(map(len,ns))
            for m in [1,2,3,4]:
                alive=Counter()
                def walk(seq,mask):
                    if len(seq)==2*m+1:
                        if not mask and seq[0]==seq[-1]:
                            order=list(dict.fromkeys(seq))
                            alive[tuple(order.index(i) for i in seq)]+=1
                        return
                    for v,i in ns[seq[-1]]:
                        walk(seq+[v],mask^(1<<i))
                for i in range(4):walk([i],0)
                r=k+m
                for seq,count in alive.items():
                    v=len(set(seq))
                    assert v<=m+1 and count<=4*k**(v-1)
                    assert r*count<=4*prod(range(r-v+1,r+1))
                    total+=1
    return total

def main():print(json.dumps({'sieve':sieve(),'closed_walk_shapes':walks()},indent=2))
if __name__=='__main__':main()
