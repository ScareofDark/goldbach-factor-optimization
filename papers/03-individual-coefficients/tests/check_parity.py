"""Independent finite algebra checks. No third-party imports."""
from math import isqrt, prod, lcm, gcd
from fractions import Fraction as F
from itertools import product
if not __debug__: raise RuntimeError("assertions required")
def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))
def mu(n):
    a=1
    for i in range(2,isqrt(n)+1):
        if n%i==0:
            n//=i
            if n%i==0:return 0
            a=-a
    return -a if n>1 else a
for n in range(1,20001):
    terms=[d for d in range(1,isqrt(n)+1) if n%d==0 and mu(n)==-1]
    lhs=prod((F(n,d*d)**mu(d) for d in terms),start=F(1))
    assert lhs==(n if prime(n) else 1)
print("Exact divisor identity checks",n)
ps=[2,3,5,7]
ds=[prod(p for p,b in zip(ps,bits) if b) for bits in product([0,1],repeat=4)]
def phi(n):
    return prod([F(p-1,p) for p in ps if n%p==0],start=F(n))
count=0
for N,k,d in product(ds,ds+[4,8,9,12,18,25,49,98],ds):
    actual=sum(mu(r)/phi(k*lcm(d,r*r)) for r in ds if gcd(N,k*lcm(d,r*r))==1)
    expected=int(gcd(N,k*d)==1)/phi(k)
    for p in ps:
        if N%p==0:continue
        c=1-F(1,p*p if k%p==0 else p*(p-1))
        g=F(1,p+1) if k%p==0 else 1/(p*c)
        expected*=c*(g if d%p==0 else 1)
        assert c*(1-g)*F(p,p-1)==(1 if k%p==0 else 1-F(1,(p-1)**2))
    assert actual==expected
    count+=1
print("Finite density checks",count)
# Encode logarithmic identities as equality of positive rationals.
composites=negative=0
for n in range(1,20001):
    sign=mu(n)
    h=prod((F(n,d*d)**mu(d) for d in range(1,isqrt(n)+1) if n%d==0),start=F(1))
    b=h if sign==1 else F(1)
    assert (F(n) if prime(n) else F(1))/b==h**(-sign)
    if b!=1:
        assert not prime(n) and sign==1
        composites+=1
        negative+=int(b<1)
    if n==210:assert b==F(1,16)
print("Replacement checks 20000, nonzero composite weights",composites,"negative",negative)
