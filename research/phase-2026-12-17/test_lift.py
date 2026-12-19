"""Finite-field Fourier inversion, row masks, prime-pair deletion and negative controls."""
from collections import Counter
from math import isqrt
from functools import cache
import json
from pathlib import Path
if not __debug__:raise RuntimeError("assertions required")

@cache
def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))

@cache
def roots(l):
    for m in range(2,100000,2):
        p=m*l+1
        if not prime(p):continue
        z=next(v for v in (pow(x,m,p) for x in range(2,p)) if v!=1)
        assert pow(z,l,p)==1 and prime(l)
        return p,[pow(z,i,p) for i in range(l)]
    raise RuntimeError

def badrows(l,n,h):
    ans=set()
    for u in range(-h,h+1):
        for v in range(-h,h+1):
            if (u+v)%l:
                a=n*v*pow(u+v,-1,l)%l
                ans.add(a)
    assert len(ans)<=(2*h+1)**2-1
    return ans

def check(n,w,l,h,stats):
    assert n<l*l and n%l and l>2*h
    p,powers=roots(l)
    banned=badrows(l,n,h)
    assert {0,n%l}<=banned
    z=[];row=[]
    for a in range(l):
        vals=w[a:n:l]+[0]*(l-len(w[a:n:l]))
        row.append(vals)
        z.append([sum(v*powers[s*t%l] for t,v in enumerate(vals))%p for s in range(l)])
    M=list(map(sum,row))
    allrows=sum(M[a]*M[(n-a)%l] for a in range(l))
    D=sum((l*m-sum(M))**2 for m in M)
    assert abs(l*allrows-sum(w)**2)*l<=D
    total=coarse=kept=terms=drop=wrong=0
    for a in range(l):
        b=(n-a)%l
        c=(n-a-b)//l
        assert (a in banned)==(b in banned)
        direct=sum(row[a][t]*row[b][(c-t)%l] for t in range(l))
        raw=sum(w[x]*w[n-x] for x in range(a if a else l,n,l))
        assert raw==direct
        total+=raw
        if a in banned:
            drop+=raw;continue
        assert a and b
        kept+=raw
        freq=sum(z[a][s]*z[b][s]*powers[-s*c%l] for s in range(1,l))
        assert (raw*l-M[a]*M[b]-freq)%p==0
        wrong+=sum(z[a][s]*z[b][s] for s in range(1,l))
        coarse+=M[a]*M[b]
        terms+=freq
        stats['rows']+=1
    assert total==sum(w[x]*w[n-x] for x in range(1,n))==kept+drop
    # Begin instead from multiplicative subgroup coordinates i,j.
    reindexed=count=0
    for i in range(1,l):
        for j in range(1,l):
            if (i+j)%l==0:continue
            s=(i+j)*pow(n,-1,l)%l
            a=i*pow(s,-1,l)%l
            b=j*pow(s,-1,l)%l
            assert a==n*i*pow(i+j,-1,l)%l and b==(n-a)%l
            if a in banned:continue
            count+=1
            c=(n-a-b)//l
            reindexed+=z[a][i*pow(a,-1,l)%l]*z[b][j*pow(b,-1,l)%l]*powers[-s*c%l]
    assert reindexed==terms and count==(l-len(banned))*(l-1)
    stats['nonzero_coordinates']+=count
    stats['missing_carry_rejected']+=int((wrong-terms)%p!=0)
    stats['projections']+=1
    if not total:assert (reindexed+coarse)%p==0
    return kept,coarse,l*kept-coarse

def deletion(n,w):
    out=w[:]
    for t in range(1,n//2+1):
        if not w[t]*w[n-t]:continue
        assert t!=n-t
        out[t]=2*w[t]
        out[n-t]=0
    delta=[x-y for x,y in zip(out,w)]
    def conv(x,y):return sum(x[i]*y[n-i] for i in range(1,n))
    assert conv(out,out)==conv(delta,w)==0 and conv(delta,delta)==-conv(w,w)
    return out

def main():
    stats=Counter()
    points=[]
    for n in [12,24,32,50,66,96,128,168,222,256,480,512,812,1024,1536,2048,3072,4096]:
        assert not prime(n//2)
        w=[int(prime(i)) for i in range(n)]
        alt=deletion(n,w)
        f=[(i*i+7*i)%11 if i else 0 for i in range(n)]
        h=max(1,isqrt(isqrt(n))//3)
        base=sum(w[i]*w[n-i] for i in range(1,n))
        misses=Counter()
        for l in range(isqrt(n)+1,isqrt(4*n)+1):
            if not prime(l) or n%l==0:continue
            true=check(n,w,l,h,stats)
            killed=check(n,alt,l,h,stats)
            check(n,f,l,h,stats)
            if n in [128,4096] and l in [13,67]:
                points.append({'N':n,'ell':l,'height':h,'full':base,'prime':true,'deleted':killed})
            for x in range(1,n):
                if w[x]*w[n-x] and x%l in badrows(l,n,h):misses[x]+=1
        assert max(misses.values(),default=0)<=2*((2*h+1)**2-1)
    assert stats['missing_carry_rejected']>100 and len(points)==2
    print(json.dumps({'tests':dict(stats),'two_cases':points},indent=2))
if __name__=='__main__':main()
