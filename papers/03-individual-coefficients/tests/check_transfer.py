"""Exact finite operator and local-factor tests. Python 3.10+ standard library."""
from math import gcd,prod,isqrt
from fractions import Fraction as F
from functools import cache
if not __debug__:raise RuntimeError("Assertions required")
@cache
def factors(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return tuple(out)
def sf(r):return prod(factors(r))==r
@cache
def phi(n):return prod((F(p-1,p) for p in factors(n)),start=F(n))
def ram(r,t):
    assert sf(r)
    return prod(p-1 if t%p==0 else -1 for p in factors(r))
def op(v):
    r=len(v)
    return [sum(v[(j-u)%r] for u in range(r) if gcd(u,r)==1) for j in range(r)]
def inv(v):
    # CRT tensor inverse of the all-ones matrix minus the identity at each prime.
    r=len(v)
    return [sum(v[j]*prod(F(1,p-1)-int((j-i)%p==0) for p in factors(r))
                for j in range(r)) for i in range(r)]
count=0
for r in range(1,37):
    if not sf(r):continue
    for j in range(r):
        v=[int(i==j) for i in range(r)]
        assert inv(op(v))==v
        count+=1
    v=[i*i%17-8 for i in range(r)]
    assert sum(x*x for x in op(v))>=sum(x*x for x in v)
assert op([0,1,0,-1])==[0]*4
print("Basis inversions",count,"and nonsquarefree null vector passed")
count=overlap=0
for k in range(1,27):
    for r in range(1,26):
        if not sf(r):continue
        m=k*r
        for a in range(m):
            ix=[t for t in range(r) if gcd(a-k*t,m)==1]
            raw=sum(ram(r,t) for t in ix)
            ref=(-1)**len(factors(r))*ram(r,a) if gcd(a,k)==gcd(k,r)==1 else 0
            assert raw==ref
            lhs=F(sum(gcd(t,r)==1 for t in ix),1)/(k*phi(r)*phi(m))
            rhs=F(int(gcd(a,k)==1),m)/phi(k)
            for p in factors(r):
                if k%p:
                    rhs*=F(p*(p-2+int(a%p==0)),(p-1)**2)
            assert lhs==rhs
            count+=1
            overlap+=int(gcd(k,r)>1)
print("Forward and reverse class identities",count,"including shared primes",overlap)
# Check the character-conductor multiplicity bound used in the dyadic sieve.
checks=0
for K in [2,3,5,12,30,60]:
    for U in sorted({2,K,max(2,K//4)}):
        ks=[k for k in range(K,2*K) if min(factors(k))>=U]
        for r in range(1,14):
            for d in range(r+1,2*K*r+1):
                n=sum(k*r%d==0 for k in ks)
                assert n*d<=2*K*r and (n==0 or d>=U)
                checks+=1
print("Conductor multiplicity checks",checks)
# Verify the cycles used for Proposition 7, without evaluating cosines.
from math import lcm
orbit_tests=0
for k in range(1,22):
    for ell in [2,3,5,7]:
        b=ell**2
        n=k
        while n%ell==0:
            n//=ell
            b*=ell
        for r in range(1,17):
            if not sf(r):continue
            m=k*r
            h=lcm(b,m)
            assert (h//ell)%m==0
            assert gcd(h//ell,b)*ell==b
            for x in range(h):
                y=(x+h//ell)%h
                assert y%m==x%m and (gcd(y,h)==1)==(gcd(x,h)==1)
                orbit_tests+=1
print("Weighted lifting checks",orbit_tests)
# End-to-end exact comparison for a synthetic first-prime weight.
# Compare direct prime enumeration with the progression-projected count.
Y=160
primes=[t for t in range(2,Y+1) if factors(t)==(t,)]
projections=0
for k in [1,2,3,4,6,10,15,20]:
    for r in [1,2,3,5,6,10]:
        m=k*r
        for z in [17,61,120]:
            lhs=[0]*m
            rhs=[0]*m
            for p in primes:
                if p>z: break
                weight=(p%9)-4
                for q in primes:
                    N=p+k*q
                    if Y//2<N<=Y and gcd(q,r)==1:lhs[N%m]+=weight
                for t in range(r):
                    if gcd(t,r)==1:
                        rhs[(p+k*t)%m]+=weight*sum(q%r==t and Y//2<p+k*q<=Y for q in primes)
            assert lhs==rhs
            projections+=1
print("Exact prime projection comparisons",projections)

# Exact row norm and attaining inputs for the maximal inverse.
nmax=0
for r in range(1,31):
    if not sf(r):continue
    bound=prod(2-F(1,p-1) for p in factors(r))
    assert bound**2<=r
    rows=[inv([int(t==j) for t in range(r)]) for j in range(r)]
    assert all(sum(map(abs,row))==bound for row in rows)
    witnesses=[inv([1 if v>=0 else -1 for v in row]) for row in rows]
    assert all(max(abs(row[i]) for row in witnesses)==bound for i in range(r))
    nmax+=1
print("Exact maximal norm tests",nmax)
