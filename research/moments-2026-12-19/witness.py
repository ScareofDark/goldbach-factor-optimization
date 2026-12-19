"""One reflection-invariant support, with exact unit-capacity weights."""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import isqrt
import json
if not __debug__:
    raise RuntimeError('Enable assertions')


def label(n):
    primes=[]
    v=n
    for p in range(3,isqrt(n)+1,2):
        if v%p==0:
            v//=p
            if v%p==0:
                return None
            primes.append(p)
        if p*p>v:
            break
    if v>1:
        primes.append(v)
    if len(primes) not in (1,3):
        return None
    return sum(p**3<=n for p in primes)


def main():
    N=30030
    buckets=defaultdict(list)
    for n in range(N//4+1,N//2):
        if n%2==0:
            continue
        i,j=label(n),label(N-n)
        if i is None or j is None:
            continue
        if (i,j)==(0,0) or buckets[0,0]:
            buckets[tuple(sorted((i,j)))].append(n)
    counts={(0,0):1,(0,1):8,(0,2):4,(1,1):16,(1,2):8,(2,2):4}
    lower={}
    original={}
    substitute={}
    for key,needed in counts.items():
        chosen=buckets[key][:needed]
        assert len(chosen)==needed
        lower[''.join(map(str,key))]=chosen
        for n in chosen:
            for u in (n,N-n):
                original[u]=Q(1) if label(u)==0 else Q(1,2)
                substitute[u]=Q(1) if key==(0,1) else (
                    Q(3,4) if key==(1,2) and u==n else
                    Q(1) if key==(1,2) else Q(0))
    assert len(original)==82 and lower['00']==[min(original)]
    def read(weights):
        entries=Counter()
        for n,w in weights.items():
            assert 0<=w<=1 and n%2==1 and N//4<n<3*N//4
            i,j=label(n),label(N-n)
            entries[i,j]+=w*weights[N-n]
        def moment(s,t):
            return sum(x**s*y**t*v for (x,y),v in entries.items())
        return entries,[moment(i,d-i) for d in range(4) for i in range(d+1)],moment(2,2)
    a,m,g=read(original)
    b,w,f=read(substitute)
    assert tuple(a[i,j] for i in range(3) for j in range(3))==(2,4,2,4,8,2,2,2,2)
    assert tuple(b[i,j] for i in range(3) for j in range(3))==(0,8,0,8,0,6,0,6,0)
    z=(1,-2,1)
    assert m==w and a[0,0]==2 and b[0,0]==0 and g-f==8
    for i in range(3):
        for j in range(3):
            assert b[i,j]==a[i,j]-a[0,0]*z[i]*z[j]
    return dict(N=N,small_end=lower,moments=[str(v) for v in m],
                fourth=[str(g),str(f)],ordered_prime_mass=[2,0])


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
