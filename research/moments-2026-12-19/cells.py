"""Ordered cell tests by exact integer tables and complete residue sums."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd,lcm
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

@cache
def phi(d):
    return sum(gcd(i,d)==1 for i in range(d))

@cache
def mu(d):
    v=1
    p=2
    while p*p<=d:
        if d%p==0:
            d//=p
            if d%p==0:
                return 0
            v=-v
        p+=1
    return v if d==1 else -v

@cache
def ram(q,x):
    return sum(t*mu(q//t) for t in range(1,q+1) if q%t==0 and x%t==0)

def local():
    count=noncoprime=0
    for d,q in product(range(1,17),range(1,31)):
        if mu(q)==0:
            continue
        m=lcm(d,q)
        s=gcd(d,q)
        v=q//s
        for b in range(d):
            if gcd(b,d)>1:continue
            lifts=[u for u in range(b,m,d) if gcd(u,m)==1]
            for n in range(2,47,2):
                if gcd(n-b,d)>1: continue
                lhs=F(mu(q)*sum(ram(q,(u-n)%q) for u in lifts),phi(m)*phi(q))
                rhs=F(ram(v,n%v),phi(d)*phi(s)*phi(v)**2)
                assert lhs==rhs,(d,q,b,n)
                count+=1
                noncoprime+=s>1
    return count,noncoprime

def tables():
    grid=list(product(range(3),repeat=2))
    z=(1,-2,1)
    delta=tuple(z[x]*z[y] for x,y in grid)
    basis=[[x**s*y**(j-s) for x,y in grid] for j in range(4) for s in range(j+1)]
    def moments(w):
        return tuple(sum(u*v for u,v in zip(row,w)) for row in basis)
    assert not any(moments(delta))
    assert sum(x*x*y*y*t for (x,y),t in zip(grid,delta))==4
    groups=defaultdict(set)
    for seq in combinations_with_replacement(range(10),9):
        w=tuple(seq.count(i) for i in range(9))
        groups[moments(w)].add(w)
    total=ties=0
    for family in groups.values():
        w=next(iter(family))
        down=min(w[0],w[2],w[6],w[8],w[4]//4)
        up=min(w[i]//2 for i in (1,3,5,7))
        assert family=={tuple(u+t*v for u,v in zip(w,delta)) for t in range(-down,up+1)}
        total+=len(family)
        ties+=len(family)>1
        for a in family:
            # Real-valued lower endpoint, scaled by 4.
            cut=min(4*a[0],4*a[2],4*a[6],4*a[8],a[4])
            y=tuple(4*u-cut*v for u,v in zip(a,delta))
            assert min(y)==0 and moments(y)==tuple(4*u for u in moments(a))
            assert min(u-v for u,v in zip(y,delta))<0
    # Two nested cells may both admit removal, yet their difference need not.
    left=(0,0,1,0,4,0,1,0,1)
    right=(1,)+left[1:]
    assert min(x-right[0]*v for x,v in zip(right,delta))==0
    assert right[0]-left[0]==1 and sum(right)-sum(left)==1
    assert min(y-x-right[0]*v for x,y,v in zip(left,right,delta))<0
    assert ties>0
    return total,len(groups),ties

def main():
    entries,families,ties=tables()
    tests,overlap=local()
    return dict(tables=entries,groups=families,multiple=ties,
                local_tests=tests,shared_factors=overlap)

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
