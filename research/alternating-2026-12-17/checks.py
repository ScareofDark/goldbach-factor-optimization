"""Deterministic finite tests. All bounds for I_k use rationals with outward rounding."""
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from functools import cache
from collections import Counter
import json
if not __debug__:raise RuntimeError("enable assertions")
@cache
def factors(n):
    a=[]
    p=2
    while p*p<=n:
        while n%p==0:a.append(p);n//=p
        p+=1
    if n>1:a.append(n)
    return tuple(a)
def mu(n):
    a=factors(n)
    return (-1)**len(a) if len(a)==len(set(a)) else 0
def logI(x):
    assert x>=1
    z=(x-1)/(x+1)
    assert z<1
    # Terms after the last kept odd power have denominator at least 2*m+1.
    m=64
    t=z
    val=F(0)
    for i in range(m):
        val+=2*t/(2*i+1)
        t*=z*z
    hi=val+2*t/((2*m+1)*(1-z*z))
    s=10**22
    return F(int(val*s),s), F(int(hi*s)+1,s)
def density(k,J=64):
    lo=hi=F(0)
    for j in range(J):
        a,b=[F(1,k)+(F(1,3)-F(1,k))*i/J for i in (j,j+1)]
        left,right=logI(b*(1-a)/(a*(1-b)))
        lo+=logI(1/b-2)[0]*left
        hi+=logI(1/a-2)[1]*right
    assert 0<lo<hi
    return [int(lo*10**9),int(hi*10**9)+1]
def sig(h,d):
    if not d%2 or mu(d)==0:return F(0)
    v=F(1)
    for p in factors(d):
        v*=F(1,p-1) if h%p==0 else F(-1,(p-1)**2)
    return v
def gridcheck(stats):
    for r in range(1,121):
        m=2*r
        units=[a for a in range(m) if gcd(a,m)==1]
        for h in range(0,m,2):
            count=sum(gcd(h-u,m)==1 for u in units)
            actual=F(m*count,len(units)**2)
            pred=2*sum(sig(h,d) for d in range(1,r+1,2) if r%d==0)
            assert actual==pred
            stats['local_factors']+=1
    def W(x):
        rem=x%2
        return 1-min(rem,2-rem)/x
    for i in range(1,513):
        for j in [1,3,8,17]:
            x=F(i,j)
            s=2*sum((-1)**(r+1)*(1-r/x) for r in range(1,int(x)+1))
            assert s==W(x) and 0<=s<=1
            stats['triangles']+=1
    for x in [F(1,3),F(3,2),F(18,5),F(67,3),F(100)]:
        for h in range(0,240,2):
            a=2*sum(sig(h,d)*W(x/d) for d in range(1,int(x)+1,2))
            b=4*sum((-1)**(j+1)*(1-j/x)*sum(sig(h,d) for d in range(1,j+1,2) if j%d==0)
                    for j in range(1,int(x)+1))
            assert a==b
            stats['folded_corrections']+=1

def reflected(w,n,q):
    x=[sum(w[j]*(-1)**(j//(2*q)) for j in range(a,n,2*q)) for a in range(2*q)]
    y=[]
    for a in range(2*q):
        b=(n-a)%(2*q)
        c=(n-a-b)//(2*q)
        y.append((1 if c%2==0 else -1)*x[b])
    D=sum(a*a for a in x)
    T=sum(a*b for a,b in zip(x,y))
    assert sum((a-b)**2 for a,b in zip(x,y))==2*(D-T)
    return D,T,sum(x[a]*x[(n-a)%(2*q)] for a in range(2*q))
@cache
def ram(m,h):
    g=gcd(m,h)
    return sum(k*mu(m//k) for k in range(1,g+1) if g%k==0)
def finite(n,w,stats):
    fs=Counter();ds=Counter()
    vals=[(i,v) for i,v in enumerate(w) if v]
    for i,a in vals:
        for j,b in vals:
            fs[i+j-n]+=a*b
            ds[i-j]+=a*b
    results={}
    for q in range(1,n//2+3):
        D,T,bad=reflected(w,n,q)
        results[q]=(D,T)
        assert D==ds[0]+2*sum((-1)**r*ds[2*r*q] for r in range(1,n//(2*q)+1))
        assert T==fs[0]+sum((-1)**r*(fs[2*r*q]+fs[-2*r*q]) for r in range(1,n//(2*q)+1))
        assert D>=abs(T)
        stats["row_identities"]+=1
        stats["omitted_carry_fails"]+=int(T!=bad)
        stats["omitted_shifts_fails"]+=int(T!=fs[0])
        # Direct Ramanujan sums versus odd-divisor Moebius inversion.
        prim=[]
        for j,data in enumerate([ds,fs]):
            P=sum(F(mu(d)*results[q//d][j],d) for d in range(1,q+1,2) if q%d==0)
            v=sum(ram(4*q,h)*b for h,b in data.items())
            assert 2*q*P==v
            prim.append(P)
            stats["primitive_identities"]+=1
        assert prim[0]>=abs(prim[1])
        stats["wrong_normalisation_fails"]+=int(prim[0]!=0 and sum(gcd(a,4*q)==1 for a in range(4*q))!=2*q)
def weights(stats):
    for n in (4,6,10,14,30,42,60,84,96,108,128,168,222,300,420):
        a=[int(len(factors(i))==1) if i>=2 else 0 for i in range(n)]
        x=[(i**2+9*i+7)%17-8 if i else 0 for i in range(n)]
        for w in [a,x,[int(i==n//2) for i in range(n)]]:
            finite(n,w,stats)
    assert min(stats[k] for k in stats if 'fails' in k)>0
def deletion(stats):
    domains={k:[] for k in [8,11,12]}
    for n in range(3,30001,2):
        ps=factors(n)
        if len(ps)==3 and mu(n)==-1:
            for k in domains:
                if ps[0]**k>n:
                    assert ps[1]*ps[2]<ps[0]**(k-1)
                    domains[k].append(n)
    assert set(domains[8])<=set(domains[11])<=set(domains[12])
    # Finite deterministic test of the two mass assignments. Targets in each test are separate.
    for k in [8,12]:
        domain=set(domains[k])
        if k==8:domain.update(i for i in range(3,30001,2) if len(factors(i))==1)
        assert all(mu(n)==(-1)**len(factors(n))==-1 and min(factors(n))**k>n for n in domain)
        stats['allowed_coordinates']+=len(domain)
        for n in [420,660,1260,2310,5040,8190,9240,12012,16380,23520,30000]:
            assert n//2 not in domain
            pairs=[(j,n-j) for j in domain if j<n-j and n-j in domain]
            deleted={j for pair in pairs for j in pair}
            assert len(deleted)==2*len(pairs)
            kept=(domain-deleted)|{pair[i%2] for i,pair in enumerate(pairs)}
            assert not any(n-j in kept for j in kept)
            stats['pairs_removed']+=len(pairs)
            stats['deletion_targets']+=1
    # Exact marginals of every two-point distribution, using rationals as stand-ins.
    for i in range(1,51):
        for j in range(1,51):
            a=F(i,100);b=F(j,100)
            law=[(1,0,a),(0,1,b),(0,0,1-a-b)]
            assert all(t>=0 for u,v,t in law) and sum(t for u,v,t in law)==1
            assert sum(t*u for u,v,t in law)==a and sum(t*v for u,v,t in law)==b
            assert sum(t*u*v for u,v,t in law)==0
            stats['two_point_laws']+=1
def price(stats):
    # Exhaust every binary support on a small interval, with exact increasing integer weights.
    for n in range(4,18,2):
        primes={j for j in range(2,n) if len(factors(j))==1}
        pairs={j for j in primes if n-j in primes}
        g=sum(j*(n-j) for j in pairs)
        best=None
        for mask in range(1<<(n-2)):
            support={j for j in range(2,n) if mask>>(j-2)&1}
            C=sum(support-primes)
            M=sum(primes)-sum(support)
            loss=sum(primes-support)
            b=sum(j*(n-j) for j in support if n-j in support)
            assert M+C==loss
            assert g-b<=2*sum(j*(n-j) for j in pairs-support)<=2*n*loss
            assert b-g<=2*n*C
            if not b:
                best=loss if best is None else min(best,loss)
            stats['price_supports']+=1
        assert best==sum(j for j in pairs if 2*j<=n)
        stats['exact_minimum_costs']+=1
def run():
    bounds={str(k):density(k) for k in [8,11,12]}
    assert bounds['8'][0]>10**9 and bounds['8'][1]<2*10**9
    assert bounds['11'][1]<2*10**9<bounds['12'][0]
    assert logI(F(8))[0]>2
    stats=Counter()
    gridcheck(stats);weights(stats);deletion(stats);price(stats)
    return dict(scale=10**9,density_bounds=bounds,counts=dict(stats))
if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
