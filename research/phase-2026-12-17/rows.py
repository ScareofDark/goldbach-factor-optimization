"""Small and medium exact experiments with unweighted primes in the sieved digit model."""
from collections import Counter
from math import isqrt,gcd,lcm
from fractions import Fraction
from pathlib import Path
import json
if not __debug__:raise RuntimeError('assertions required')
def table(n):
    p=bytearray(b'\x01')*(n+1)
    p[0]=p[1]=0
    for f in range(2,isqrt(n)+1):
        if p[f]:p[f*f::f]=bytes((n-f*f)//f+1)
    return p
def mask(n,p,z):
    good=bytearray(b'\x01')*n
    good[0]=0
    for d in range(2,z+1):
        if not p[d]:continue
        for start in {0,n%d}:
            good[start::d]=bytes((n-1-start)//d+1)
    assert good[1:]==good[:0:-1]
    return good
def gf2(vs):
    # Each row is an integer whose t-th bit gives the entry in column t.
    pivots={}
    for v in vs:
        while v:
            k=v.bit_length()
            if k in pivots:v^=pivots[k]
            else:pivots[k]=v;break
    return len(pivots)
def centred(data,domain):
    # Scale a centred row by its own denominator, remove the common gcd, reduce mod 2.
    s=domain.bit_count();m=data.bit_count()
    if not s:return 0
    d=gcd(m,s)
    return (data if s//d%2 else 0)^(domain if m//d%2 else 0)
def frac(x):return [x.numerator,x.denominator]
def run(p,n,z,index=0):
    # If the midpoint is prime, it lies in a=b and has height one.
    # Set its perturbed weight to zero for this finite test only.
    r=isqrt(n)
    candidates=[x for x in range(r+1,isqrt(4*n)+1) if p[x] and n%x]
    l=candidates[index]
    assert l*l>n
    good=mask(n,p,z)
    h=isqrt(r)//4
    removed=set()
    for u in range(-h,h+1):
        for v in range(-h,h+1):
            if (u+v)%l:removed.add(v*n*pow(u+v,-1,l)%l)
    H=[0]*l;P=[0]*l;Pos=[0]*l;Neg=[0]*l
    for a in range(l):
        pos=neg=pr=domain=0
        for t,x in enumerate(range(a,n,l)):
            if not good[x]:continue
            domain|=1<<t
            if not p[x]:continue
            pr|=1<<t
            if p[n-x]:
                if x<n-x:pos|=1<<t
                else:neg|=1<<t
        H[a]=domain;P[a]=pr;Pos[a]=pos;Neg[a]=neg
    assert all(H[a].bit_count()==H[(n-a)%l].bit_count() for a in range(l))
    # Count reflection matches by a second method, using the exact carry and optional wrap.
    m=[b.bit_count() for b in P]
    R=[a for a in range(l) if a not in removed]
    def bc(a):return (n-a)%l
    def prod(a,rows):
        b=bc(a)
        c=(n-a-b)//l
        v=rows[a]
        cnt=0
        while v:
            t=(v&-v).bit_length()-1
            cnt+=rows[b]>>((c-t)%l)&1
            v&=v-1
        return cnt
    all_sum=kept=zero_rows=0
    coarse=after=Fraction(0)
    erased=[e^d for e,d in zip(P,Neg)]
    for a in range(l):
        b=bc(a)
        val=prod(a,P)
        assert val==(Pos[a]|Neg[a]).bit_count()
        assert prod(a,erased)==0
        all_sum+=val
        if a not in removed:
            assert b not in removed
            kept+=val
            d=H[a].bit_count()
            if not d:zero_rows+=1;continue
            coarse+=Fraction(m[a]*m[b],d)
            after+=Fraction((m[a]+Pos[a].bit_count()-Neg[a].bit_count())*
                            (m[b]+Pos[b].bit_count()-Neg[b].bit_count()),d)
    assert all_sum==sum(p[j]*p[n-j] for j in range(z+1,n-z)) if n>2*z+1 else all_sum==0
    assert all_sum==2*sum(b.bit_count() for b in Pos)+p[n//2]*good[n//2]
    if p[n//2]:assert (n//2)%l in removed
    delta=[Pos[a]^Neg[a] for a in range(l)]
    E=[]
    for a in R:
        # Signed perturbation with entries 1 and -1.
        v=delta[a];s=H[a].bit_count(); mass=Pos[a].bit_count()-Neg[a].bit_count()
        if s:
            d=gcd(s,mass)
            E.append((v if (s//d)%2 else 0)^(H[a] if (mass//d)%2 else 0))
    return {'N':n,'ell':l,'z':z,'height':h,'rows':len(R),'empty_rows':zero_rows,'prime_midpoint':p[n//2],
            'sieved_pairs':all_sum,'kept_pairs':kept,'low':frac(coarse),
            'centred':frac(kept-coarse),'after_low':frac(after),'after_centred':frac(-after),
            'mod2_rank':{'support':gf2([delta[a] for a in R]),'centred_perturbation':gf2(E),
                         'centred_true':gf2([centred(P[a],H[a]) for a in R])}}
def main():
    p=table(4194304)
    points=[run(p,n,z,j) for n,z in [(4096,7),(52834,17),(843632,31),(1233482,37),(4194304,41)]
            for j in [0,-1]]
    print(json.dumps(points,indent=2))
if __name__=='__main__':main()
