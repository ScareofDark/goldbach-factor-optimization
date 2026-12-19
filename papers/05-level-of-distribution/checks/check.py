"""Finite checks of identities in main.tex. Python 3.10+, no dependencies."""
from math import gcd, log, lcm
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import cache

if not __debug__:
    raise RuntimeError("Enable assertions")

@cache
def units(s):
    return [u for u in range(s) if gcd(u,s)==1]

@cache
def mu(s):
    p=2
    ans=1
    while p*p<=s:
        if s%p==0:
            s//=p
            ans=-ans
            if s%p==0:
                return 0
        p+=1
    return ans if s==1 else -ans

@cache
def ram(s,n):
    return sum(h*mu(s//h) for h in range(1,s+1) if s%h==0 and n%h==0)

def run():
    totals=Counter()
    for h in range(1,41):
        for c,d in product(units(h),range(1,41)):
            g=gcd(h,d)
            ts=Counter()
            for b in range(d):
                v=c*(d//g)+b*(h//g)
                t=gcd(v,h*d//g)
                assert d%t==0 and gcd(t,h//g)==1
                assert (F(c,h)+F(b,d)).denominator==h*d//(g*t)
                ts[t]+=1
                totals["rational reductions"]+=1
            assert all(n<=d//t for t,n in ts.items())
    for d,s in product(range(1,23),repeat=2):
        if not mu(s):
            continue
        for a in units(d):
            for n in range(1,18):
                if gcd(n-a,d)!=1:
                    continue
                u=gcd(s,d)
                v=s//u
                lifts=[m for m in range(a,d*s,d) if gcd(m,s)==1]
                left=F(mu(s)*sum(ram(s,n-m) for m in lifts),len(units(s))*len(lifts))
                assert left==F(ram(v,n),len(units(u))*len(units(v))**2)
                totals["adaptive local averages"]+=1
        for a in units(d):
            js=[j for j in range(s) if gcd(a+d*j,s)==1]
            if gcd(s,d)==1:
                assert sorted((j+a*pow(d,-1,s))%s for j in js)==units(s)
            else:
                p=min(z for z in range(2,s+1) if gcd(s,d)%z==0)
                assert sorted((j+s//p)%s for j in js)==js
            totals["unit fibres"]+=1
    for p in range(2,151):
        if len(units(p))!=p-1:
            continue
        for n in range(p):
            ok=any((n-a)%p and (2*a*(n-a)+1)%p for a in units(p))
            assert ok==(p>3 or n==0)
            totals["local admissibility"]+=1
    for k,gamma in [(10,.104),(9,.124)]:
        beta=gamma*.99999
        alpha=gamma/4
        # The integral divided by C is at most this upper bound.
        margin=(log(3)-gamma*log(4)/((k+1)*beta-1))/4
        assert margin>0
        print("k",k,"gamma",gamma,"beta",beta,"normalized margin >=",round(margin,7)-1e-7)
    for title,n in totals.items():
        print(title,n)
    print("Finite checks passed. No asymptotic estimate was tested.")

if __name__=="__main__":
    run()
