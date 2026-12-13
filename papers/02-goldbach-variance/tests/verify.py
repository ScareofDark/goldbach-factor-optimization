"""Finite checks for the two variance formulas. Python >=3.10, no dependencies."""
from collections import Counter
from fractions import Fraction as F
from math import gcd, prod, log, isqrt, fsum
from itertools import product
from functools import lru_cache
if not __debug__: raise RuntimeError('assertions required')

def primes(n):
    mask=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if mask[i]:
            for j in range(i*i,n+1,i): mask[j]=0
    return [p for p in range(2,n+1) if mask[p]]

ps=primes(20000)
@lru_cache(None)
def factors(n):
    ans=[]
    for p in ps:
        if p*p>n:break
        if n%p==0:
            ans.append(p)
            while n%p==0:n//=p
    if n>1:ans.append(n)
    return ans

def local(p,n):
    return F(p*(p-2+int(n%p==0)),(p-1)**2)

def classes(q,n):
    size=F(q)*prod(F(p-2+int(n%p==0),p) for p in factors(q))
    assert size.denominator==1
    return int(size)

def check_local():
    for p in ps[:20]:
        u=F(p,p-1)
        mean=lambda f:sum(f(i) for i in range(p))/p
        assert mean(lambda i:local(p,i))==1
        m=1+F(1,(p-1)**3)
        assert mean(lambda i:local(p,i)**2)==m
        assert mean(lambda i:local(p,i)*local(p,p*i))==u
        assert mean(lambda i: u*u*int(i!=0))==u
        assert mean(lambda i:F(p,classes(p,i))*local(p,i)**2 if classes(p,i) else F(0))==u*u
        for a,b in [(1,1),(2,3),(5,7)]:
            if a*b%p==0: continue
            assert sum(local(p,a*x+b*y) for x,y in product(range(1,p),repeat=2))/(p-1)**2==m
    for q in range(1,101):
        for n in range(q):
            assert classes(q,n)==sum(gcd(a*(n-a),q)==1 for a in range(q))
    print("Local factor primes 20, admissible class counts 5050")

def corr(w):
    out=Counter()
    for i,j in product(w,repeat=2):out[i-j]+=w[i]*w[j]
    return out

def check_energy():
    common=scaled=0
    for X in (20,41,80,127,201):
        w={p:1+p%7 for p in ps if X<p<=2*X}
        c=corr(w)
        for q in range(1,X+1):
            counts=Counter()
            r=Counter()
            for i,j in product(w,repeat=2):
                n=i+j
                assert gcd(i*j,q)==1
                counts[n,i%q]+=w[i]*w[j]
                r[n]+=w[i]*w[j]
            energy=sum(v*v for v in counts.values())
            assert energy==sum(v*v for h,v in c.items() if h%q==0)
            # Any surrogate mean tests the algebra exactly, including empty classes.
            direct=F(0)
            expanded=F(energy)
            for n,total in r.items():
                k=classes(q,n)
                target=F(3*n+1,7)
                direct+=sum((counts[n,a]-target/k)**2 for a in range(q) if gcd(a*(n-a),q)==1)
                expanded+=((total-target)**2-total**2)/k
            assert direct==expanded
            common+=1
        for a,b in product(range(1,18),repeat=2):
            if a*b>X or gcd(a,b)!=1:continue
            f={p:2+p%5 for p in ps if X<a*p<=2*X}
            g={p:1+p%7 for p in ps if X<b*p<=2*X}
            r=Counter()
            for p,t in product(f,g):
                n=a*p+b*t
                assert gcd(n,a*b)==1
                if p==2 or t==2:
                    assert min(X/a,X/b)<2
                else:
                    assert n%2==(a+b)%2
                r[n]+=f[p]*g[t]
            u,v=corr(f),corr(g)
            H=X//(a*b)
            assert sum(t*t for t in r.values())==sum(u[b*k]*v[-a*k] for k in range(-H,H+1))
            scaled+=1
    print("Common modulus identities",common,"scaled identities",scaled)

def experiment(X):
    w={p:log(p) for p in ps if X<p<=2*X}
    c=corr(w)
    r=Counter()
    for p,t in product(w,repeat=2):r[p+t]+=w[p]*w[t]
    # Truncate only the baseline twin-prime product, beyond 2X.
    const=2*prod(1-1/(p-1)**2 for p in ps if p!=2)
    rows=[(n,r[n],(X-abs(n-3*X))*const*prod((p-1)/(p-2) for p in factors(n) if p!=2))
          for n in range(2*X+2,4*X+1,2)]
    diag=c[0]**2
    for Q in [max(1,int(X/log(X)**2)),X//4]:
        values=[]
        for q in range(Q,2*Q):
            en=diag+2*fsum(c[h]**2 for h in range(q,X+1,q))
            inv=q**-1*prod(p/(p-1) if p==2 else p/(p-2) for p in factors(q))
            def invA(n):
                return inv*prod((p-2)/(p-1) for p in factors(q) if p!=2 and n%p==0)
            assert all(abs(invA(n)*classes(q,n)-1)<1e-10 for n in range(2,22,2))
            V=en+fsum((m*m-2*m*t)*invA(n) for n,t,m in rows)
            assert V>=-1e-8
            values.append(V/diag)
        print("X Q mean(V/D) mean(abs(V/D-1))",X,Q,round(fsum(values)/Q,6),
              round(fsum(abs(v-1) for v in values)/Q,6))

if __name__=="__main__":
    check_local()
    check_energy()
    for X in (200,800,2400):experiment(X)
