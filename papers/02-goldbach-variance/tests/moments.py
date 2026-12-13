"""Unweighted factorial moment cross-checks. Uses verify.py in the same folder."""
from verify import ps, classes, factors, prod, Counter, log, gcd, F
from itertools import product
if not __debug__: raise RuntimeError("assertions required")
for q in range(1,121):
    lhs=sum(classes(q,2*j) for j in range(1,q+1))
    rhs=q*q*prod(F(1,2) if p==2 else F((p-1)**2,p*p) for p in factors(q))
    assert lhs==rhs
print("Average admissible class identities 120")
for X in (80,200,400,800,1600):
    Q=int(X/log(X)**2)
    primes=[p for p in ps if X<p<=2*X]
    delta=Counter(p-t for p,t in product(primes,repeat=2))
    cells=hits=m1=m2=0
    for q in range(Q,2*Q):
        r=Counter((p+t,p%q) for p,t in product(primes,repeat=2))
        assert all(gcd(a*(n-a),q)==1 for n,a in r)
        n2=sum(k*(k-1) for k in r.values())
        assert n2==2*sum(delta[h]**2 for h in range(q,X+1,q))
        m2+=n2
        m1+=sum(r.values())
        hits+=len(r)
        cells+=sum(classes(q,2*i) for i in range(X+1,2*X+1))
    assert m1==Q*len(primes)**2 and m1*m1<=hits*(m1+m2) and hits<=cells
    print("X Q cells hits E(K) E(K(K-1)) coverage",X,Q,cells,hits,
          *[round(t/cells,6) for t in (m1,m2,hits)])
alpha=prod(1+((0.5 if p==2 else (1-1/p)**2)-1)/p for p in ps)
gamma=prod((1-1/p)*(1+1/(p-1)**3)+p/(p-1)**2 for p in ps)
u=2/(3*alpha)
v=4*gamma*log(2)/(9*alpha)
print("c=1 approximate limits with primes <=20000, then Cauchy lower bound",
      *[round(t,6) for t in (u,v,u*u/(u+v))])
# Rational enclosures for the strict numerical bounds in the manuscript.
cut=2000
a0=prod(1+((F(1,2) if p==2 else F((p-1)**2,p*p))-1)/p for p in ps if p<=cut)
g0=prod((1-F(1,p))*(1+F(1,(p-1)**3))+F(p,(p-1)**2) for p in ps if p<=cut)
alo=a0*(1-F(2,cut))
ghi=g0/(1-F(4,cut))
assert alo>F(513,1000) and a0<F(515,1000) and ghi<F(574,100)
assert sum(F(694,1000)**j/prod(range(1,j+1)) for j in range(7))>2
assert F(3,16)*alo>F(96,1000)
assert 1/(a0*(F(3,2)+ghi*F(694,1000)))>F(35,100)
print("Rational brackets",float(alo),float(a0),float(ghi))
