"""Verify a continuous upper bound using only rational arithmetic."""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

def check(b):
    if not b: raise ArithmeticError("invalid dual certificate")

N=120
weights={}
for line in (Path(__file__).resolve().parents[1] / 'certificates' / 'dual.txt').read_text().splitlines():
    i,j,k,w=map(int,line.split())
    check(0<=i<=j<=k<N//2 and i+j+k in (N-1,N-2) and w>0)
    a,b,c=F(i+1,N),F(j+1,N),F(k+1,N)
    z=F(k,N)
    check(a<=F(1,3)<=z)
    upper=min(F(1,27),a*b*c,a*(1-a)**2/4,z*(1-z)**2/4)
    g=F(w,10**7)
    check(g*upper<=1)
    for p in set(permutations((i,j,k))):
        check(p not in weights)
        weights[p]=g

# Twice the density relative to dt of the marked marginal.
for i in range(N//2):
    mid=F(2*i+1,2*N)
    for t in (F(i,N),F(i+1,N)):
        total=0
        for (r,j,k),g in weights.items():
            if r!=i:continue
            lo=max(F(j,N),1-t-F(k+1,N))
            hi=min(F(j+1,N),1-t-F(k,N))
            total+=g*max(0,hi-lo)
        check(total<=2/mid+2/(1-mid)+(t-mid)*(2/(1-mid)**2-2/mid**2))
mass=sum(weights.values())/(12*N*N)
check(F('.4483235')<mass<F(1,2))
check(1-4*mass**2<F('.196025'))
print("mass",mass,"upper",float(1-4*mass**2),"verified < 0.196025")
