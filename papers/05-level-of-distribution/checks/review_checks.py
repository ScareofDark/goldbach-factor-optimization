"""Exact checks of the review examples. No analytic inference."""
from fractions import Fraction as F
from math import gcd, lcm
from arc_check import div, mu, phi, ram, square, units

if not __debug__:
    raise RuntimeError("Run without -O")

d, q, Y, N, ell = 2, 3, 4, 6, 1
v = lcm(d,q)
weights = {t:sum(mu(u//t) for u in div(v) if u<=Y and u%t==0) for t in div(v)}
assert weights == {1:-1, 2:1, 3:1, 6:0}
R = sum(ram(q,u-N) for u in units(v) if u%d==ell)
coeff = {t:F(w*gcd(t,d)*mu(q)*R, d*phi(t)*phi(q)) for t,w in weights.items()}
right = sum(x for t,x in coeff.items() if lcm(d,t)==v)
assert right==F(1,4) and sum(coeff.values())==F(3,4)
print("projection with support:",right,"without support:",sum(coeff.values()))

q,d,l,N=8,2,1,8
chi={1:1,3:-1,5:-1,7:1}
assert all(chi[a*b%q]==chi[a]*chi[b] for a in units(q) for b in units(q))
terms=[(a*(u-N)+(4 if chi[a]*chi[u]<0 else 0))%q
       for a in units(q) for u in units(q) if u%d==l]
value=square(q,terms)
h=q//gcd(q,d)
m=gcd(h,d)
assert q*q < value==128 <= q*h*m*gcd(q,N)
print("local modulus square:",value,"false upper bound:",q*q)
q,d,D=5,3,3
r=(F(1,q)+F(1,d)).denominator
assert gcd(q,r)>F(D*q,r) and gcd(q,r)>=F(r,D)
print("gcd counterexample:",gcd(q,r),">",F(D*q,r))
for k,gamma,v,theta,limit in [
    (10,F(13,125),F(99999,100000),F(2081,10000),F(5,24)),
    (7,F(2,13),F(39,40),F(25,78),F(1,3)),
    (6,F(9,50),F(99,100),F(361,1000),F(4,11))]:
    assert 2*gamma < theta < limit
    margin=(k+1)*v-1/gamma
    assert margin >= F(13,10) and 3**13>4**10
    assert 4*gamma*v<1 and 6*gamma*v<2
    print("k:",k,"sieve denominator:",margin,"assumed distribution:",theta)
print("PASS: local algebra and parameter checks only")
