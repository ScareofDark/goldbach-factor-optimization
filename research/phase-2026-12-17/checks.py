"""Exact small tests for ingredients of the estimates. No test of a limiting statement."""
from collections import Counter
from itertools import product
from math import gcd, prod
from random import Random
from fractions import Fraction as F
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError('enable assertions')
rng=Random(17122026)

def factor(n):
    d=2
    while d*d<=n:
        while n%d==0:
            yield d
            n//=d
        d+=1
    if n!=1:yield n

def divisors(n):
    a=[1]
    for p,k in Counter(factor(n)).items():
        a=[d*p**i for d in a for i in range(k+1)]
    return sorted(a)

def mu(n):
    a=list(factor(n))
    return 0 if len(a)!=len(set(a)) else (-1)**len(a)

def vaughan():
    # Replace logarithms by formal prime basis vectors. Test every cut below l.
    cases=0
    for n in range(2,901):
        d=divisors(n)
        pp={i:list(set(factor(i))) for i in d}
        logs={i:Counter(factor(i)) for i in d}
        for cut in sorted({1, int(n**.5), n-1, *[i for i in d if i<n]}):
            out=Counter()
            for a in d:
                v=mu(a)
                if not v:continue
                if a<=cut:
                    for p,j in logs[n//a].items():out[p]+=v*j
                for e in d:
                    if n%(a*e) or len(pp[e])!=1:continue
                    out[pp[e][0]]+=v*(int(min(a,e)>cut)-int(max(a,e)<=cut))
            expected=Counter(pp[n]) if len(pp[n])==1 else Counter()
            assert out==expected,(n,cut,out,expected)
            cases+=1
    return cases

def projection():
    # Fourier identities as counts of each root of unity BEFORE evaluating the root.
    tests=0
    for p,l,d in product([3,5,7,11],[3,5,7,11],[1,2,4,5]):
        if p==l or gcd(p*l,d)>1:continue
        q=p*l*d
        for n in [2,14,54,124]:
            if gcd(n,p*l)>1:continue
            left=Counter()
            right=Counter()
            for h in range(q):
                if gcd(h,q)!=1:continue
                left[(h%(l*d),h%(p*d),(-n*h)%q)]+=1
            for k in range(d):
                if gcd(k,d)!=1:continue
                a=next(x for x in range(l*d) if x%d==k)
                for i,j in product(range(1,p),range(1,l)):
                    h1=(a+d*((j-a)*pow(d,-1,l)%l))%(l*d)
                    h2=(a+d*((i-a)*pow(d,-1,p)%p))%(p*d)
                    r=i*l*d*pow(l*d,-1,p)+j*p*d*pow(p*d,-1,l)+k*p*l*pow(p*l,-1,d)
                    right[(h1,h2,(-n*r)%q)]+=1
            assert left==right
            for P in [3,8,27,71]:
                images=Counter(-n*pow(h*d,-1,l)%l for h in range(P+1,2*P+1) if h%l)
                assert max(images.values(), default=0)<=1+P//l
            tests+=1
    return tests

def cross(x,y):
    a,b,c=x
    r,s,t=y
    return b*t-c*s,c*r-a*t,a*s-b*r

def dot(x,y):return sum(a*b for a,b in zip(x,y))

def lattice():
    counts=Counter()
    peaks=Counter()
    # alpha, beta have denominator T. Exact arc and grid tests via integer products.
    for j in range(10000):
        S=rng.randrange(2,23)
        A=rng.randrange(S,1200)
        W=S*A
        T=rng.randrange(W,2*W)
        Q=max(1,int(T**.47)//2)
        x=rng.randrange(T)
        if any(min(x*h%T,-x*h%T)<=Q for h in range(1,Q+1)):continue
        if j%4==0:y=x
        elif j%4==1:y=x*3//4
        else:y=rng.randrange(T)
        D=1<<rng.randrange(A.bit_length())
        pts=[]
        for s,t in product(range(S+1,2*S+1),repeat=2):
            v=s*x-t*y
            n=v//T
            for k in [n,n+1]:
                if abs(v-k*T)*A<=D*T:pts.append((s,t,k))
        if not pts:counts[0]+=1;continue
        normal=next((cross(pts[0],u) for u in pts if any(cross(pts[0],u))),None)
        if not normal:
            rank=1
            u,v,m=tuple(i//gcd(*pts[0]) for i in pts[0])
            assert len(pts)*max(u,v)<=2*S
            assert abs(u*x-v*y-m*T)*A*S<=D*T*max(u,v)
            if all(mu(z)==-1 and len(list(factor(z)))==1 for row in pts for z in row[:2]):
                assert len(pts)==1 or u==v==1
        else:
            rank=3 if any(dot(normal,w) for w in pts) else 2
            if rank==2:
                r,w,h=tuple(i//gcd(*normal) for i in normal)
                # On the scaled plane the normal has coordinates r+h*alpha, w-h*beta, h.
                if h and abs(h)<=Q:assert abs(r*T+h*x)>Q
                if h==0:assert r or w
            ratio=F(len(pts)*W*Q,D*S*S*T)
            peaks[rank]=max(peaks[rank],ratio)
            assert ratio<=100
        counts[rank]+=1
    assert set(counts)=={0,1,2,3}
    return dict(sorted(counts.items())),{i:str(j) for i,j in sorted(peaks.items())}

def rounding():
    def trunc(a,p):return a//p if a>=0 else -((-a)//p)
    n=0
    for p,u,v,R in product(range(1,16),range(-28,29),range(-18,19),[1,2,7,16,1<<45]):
        t=trunc(u*R,p)
        a=t*v//R
        assert abs(u*v-a*p)<p*(2+abs(v)//R)
        assert abs(u*v-p*trunc(u*v,p))<p
        n+=1
    return n

def exponents():
    # Units of .001 in exponents, with exact testing of half units.
    Q=498;K=498
    checks=0
    for w in range(834,1001):
        assert 2*w+1000-Q<=2502
        assert 5*w<=5004
        for a in range(249,w//3+1):
            assert w-a<=751
            assert 2*(1000-Q)+K<=1502
            assert 2*w*2>3*K
            checks+=1
    assert 3000-K==2502
    return checks

def main():
    lc,peaks=lattice()
    output={'rank_counts':lc,'rank_ratios':peaks,'crt':projection(),
            'vaughan_formal_log':vaughan(),'signed_rounding':rounding(),
            'exponent_cases':exponents()}
    print(json.dumps(output,sort_keys=True,indent=2))
if __name__=='__main__':main()
