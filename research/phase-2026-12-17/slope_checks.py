"""Enumerate projective slopes and check the determinant cutoff exactly."""
from math import gcd,isqrt
from itertools import product
from test_lift import badrows,prime
import json

def check():
    if not __debug__:raise RuntimeError('enable assertions')
    phi=[0]+[sum(gcd(k,j)==1 for k in range(1,j+1)) for j in range(1,100)]
    count=collisions=0
    for ell in range(3,1000,2):
        if not prime(ell):continue
        end=isqrt((ell-1)//2)
        for n in set((1,2,ell-1,843632,1233482)):
            if n%ell==0:continue
            for h in range(1,end+1):
                rows=badrows(ell,n,h)
                assert len(rows)==4*sum(phi[1:h+1])-1
                assert {0,n%ell}<=rows and {(n-a)%ell for a in rows}==rows
                count+=1
            h=end+1
            if 2*h<ell and len(badrows(ell,n,h))<4*sum(phi[1:h+1])-1:collisions+=1
    assert collisions
    return {'projective_counts':count,'collisions_beyond_cutoff':collisions}
if __name__=='__main__':print(json.dumps(check(),indent=2))
