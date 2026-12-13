"""Exact certificate for the four-cut problem. Python 3.10+, no dependencies."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from math import factorial
from functools import lru_cache

def check(b):
    if not b:
        raise ArithmeticError("certificate failed")

@lru_cache(None)
def logq(v):
    # |r| <= 1/3 after reduction. Return an approximation with error < 1e-26.
    if v < 1:
        return -logq(1/v)
    if v > 2:
        return logq(F(2))+logq(v/2)
    r=(v-1)/(v+1)
    return 2*sum(r**i/i for i in range(1,61,2))

cuts=[F(t,1000) for t in (0,272,302,334,364,500)]
cells=[c for c in cwr(range(5),3)
       if sum(cuts[i] for i in c)<1<sum(cuts[i+1] for i in c)]
check(len(cells)==13)
def integral(a,b,c,d,e,f):
    # Integral over a<x<b, c<y<d, e<1-x-y<f, without the factorial.
    points=sorted({a,b}|{1-u-v for u in (c,d) for v in (e,f) if a<1-u-v<b})
    value=F(0)
    for l,h in zip(points,points[1:]):
        m=(l+h)/2
        w=(h-l)/2
        if min(d,1-m-e)<=max(c,1-m-f):
            continue
        if l==0:
            check(d==f==F(1,2) and h<=min(d-c,f-e) and 2*h<=F(1,3))
            # 2 log(1/(1-2x)) / (x(1-x)).
            value+=2*sum((2*h)**i*h**j/(i*(i+j))
                         for i in range(1,37) for j in range(37))
            continue
        def factors(x):
            lo=max(c,1-x-f)
            hi=min(d,1-x-e)
            return hi,1-x-lo,lo,1-x-hi,x,1-x
        z=factors(m)
        ratio=[(u-v)/v for u,v in zip(factors(h),z)]
        check(min(z)>=F(1,10) and max(map(abs,ratio))<=F(1,3))
        def term(i,n):
            return logq(z[i]) if n==0 else -(-ratio[i])**n/n
        num=[term(0,n)+term(1,n)-term(2,n)-term(3,n) for n in range(37)]
        den=[sum((-ratio[i])**n/z[i] for i in (4,5)) for n in range(37)]
        value+=2*w*sum(x*y/(i+j+1) for i,x in enumerate(num)
                       for j,y in enumerate(den) if (i+j)%2==0)
    return value

def mass(C):
    a,b,c=C
    v=integral(cuts[a],cuts[a+1],cuts[b],cuts[b+1],cuts[c],cuts[c+1])
    for i in range(5):
        v/=factorial(C.count(i))
    return v

def rounded(t):
    return F(t*10**14//1,10**14)
mass0=[rounded(mass(C)) for C in cells]
check(all(0<x<1 for x in mass0))
a=sum(mass0)
J=[[C.count(i) for i in range(1,5)] for C in cells]
def dot(x,y):
    return sum(t*u for t,u in zip(x,y))
j=[dot(row,mass0) for row in zip(*J)]
e=[rounded(logq(r*(1-l)/(l*(1-r)))) for l,r in zip(cuts[1:],cuts[2:])]
bins=list(cwr(range(4),2))
rows=list(cwr(range(13),2))
cost=[j[i]*j[k]-e[i]*e[k] for i,k in bins]+[(2*a-1)*v for v in mass0]
def constraint(i,k):
    return [F(J[i][b]*J[k][d]+J[i][d]*J[k][b],2) for b,d in bins]+[
        F(int(i==u)+int(k==u)) for u in range(13)]
A=[constraint(*pair) for pair in rows]
def X(u,v):
    return min(4-u-v,3-u/2-v)
x=[F(t,4) for t in [0,0,1,2,0,2,4,2,6,4]]+[
    X(F(i,2)+k+l+m,F(l,2)+m) for i,k,l,m in J]
check(min(x)>=0 and max(dot(row,x) for row in A)<=4)
S=[0,5,9,13,25,26,36,37,38,46,48,49,50,52,53,54]
B=[i for i,v in enumerate(x) if v]
check(len(S)==len(B)==16 and all(dot(A[i],x)==4 for i in S))
# Invert the transpose of the active submatrix by exact elimination.
n=len(B)
G=[[A[i][b] for i in S]+[F(i==k) for i in range(n)] for k,b in enumerate(B)]
for k in range(n):
    r=next(i for i in range(k,n) if G[i][k])
    G[r],G[k]=G[k],G[r]
    G[k]=[u/G[k][k] for u in G[k]]
    for i in range(n):
        if i!=k:
            G[i]=[u-G[i][k]*v for u,v in zip(G[i],G[k])]
inv=[row[n:] for row in G]
norm=max(sum(map(abs,row)) for row in inv)
Y=[dot(row,[cost[b] for b in B]) for row in inv]
slack=[dot(Y,[A[i][k] for i in S])-cost[k] for k in range(23) if k not in B]
check(4*sum(Y)==dot(cost,x))
check(norm<1000 and min(Y)>F(1,10**6) and min(slack)>F(1,1000))
c0=1-4*a*a+dot(cost,x)
# Error envelope using 2e-14 absolute error per input (13 masses and 4 logs).
err=F(2,10**14)
check(0<a<1 and max(j+e)<3)
dc=300*err
check(norm*dc<F(1,10**6) and (1+16*9*norm)*dc<F(1,1000))
rad=(8*13+1)*err+sum(x)*dc
check(F(".127380149")<c0-rad<c0+rad<F(".127380151"))
print("13 cells, 91 constraints, 23 variables. Primal and dual verified.")
print("Inverse infinity norm:",norm)
print("Display only:",float(c0),float(rad),float(min(Y)),float(min(slack)))
