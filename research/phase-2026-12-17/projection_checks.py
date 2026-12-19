"""Exact identities on every auxiliary prime, including empty rows and data-dependent tests."""
from fractions import Fraction as Q
from math import isqrt
import json
from rows import table,mask

if not __debug__: raise RuntimeError("enable assertions")

def test(n,z,p,mode):
    good=mask(n,p,z)
    support=[j for j in range(1,n) if good[j]]
    size=len(support)
    assert size and all(good[n-j] for j in support)
    def weight(j):
        if mode=="signed":return (j*j+11*j+5)%23-11
        if mode=="erase" and p[n-j]:return 2*p[j] if 2*j<n else 0
        return p[j]
    x={j:weight(j) for j in support}
    m=sum(x.values())
    u={j:size*x[j]-m for j in support}
    c={j:u[j]*u[n-j] for j in support}
    pair=sum(x[j]*x[n-j] for j in support)
    assert mode!="erase" or pair==0
    assert sum(u.values())==0 and sum(c.values())==size*(size*pair-m*m)
    tau=sum(c.values())
    total_u=total_c=0
    rows=empty=negative=nr_primes=0
    worst=Q(0)
    for ell in range(isqrt(n)+1,isqrt(4*n)+1):
        if not p[ell] or not n%ell:continue
        nr_primes+=1
        groups=[[] for _ in range(ell)]
        for j in support:groups[j%ell].append(j)
        counts=[len(t) for t in groups]
        masses=[sum(x[j] for j in t) for t in groups]
        U=[sum(u[j] for j in t) for t in groups]
        C=[sum(c[j] for j in t) for t in groups]
        en_u=ell*sum(v*v for v in U)
        en_c=ell*sum(v*v for v in C)-tau*tau
        total_u+=en_u;total_c+=en_c
        residual=[];actual=[];corr=Q(0)
        for a,t in enumerate(groups):
            rows+=1
            b=(n-a)%ell
            s=len(t)
            assert s==counts[b]
            if not s:empty+=1
            # A direct sum of products of the two row-centred vectors, scaled by size^2.
            B=Q(size**2*sum((s*x[j]-masses[a])*(s*x[n-j]-masses[b]) for j in t),s*s) if s else Q(0)
            q=Q(U[a]*U[b],s) if s else Q(0)
            assert B==C[a]-q
            if B!=C[a]:negative+=1
            corr+=abs(q)
            residual.append(B-Q(tau,ell))
            actual.append(B)
        assert corr*min(v for v in counts if v)*ell<=en_u
        X=sum(abs(Q(v)-Q(tau,ell)) for v in C)
        Y=sum(map(abs,residual))
        assert X*X<=en_c and Y<=X+corr
        # Worst real sign for the deviation. Its positive subset also gives a zero-sum test.
        sign=[1 if v>=0 else -1 for v in residual]
        assert sum(s*v for s,v in zip(sign,residual))==Y
        zero=[ell*s-sum(sign) for s in sign]
        assert sum(zero)==0
        assert sum(s*v for s,v in zip(zero,actual))==sum(s*v for s,v in zip(zero,residual))
        worst=max(worst,Y/size**2)
    assert nr_primes and total_u<=8*n*sum(t*t for t in u.values())
    assert total_c<=8*n*sum(t*t for t in c.values())
    return dict(N=n,z=z,mode=mode,auxiliary_primes=nr_primes,rows=rows,empty=empty,
                omitted_correction_fails=negative,ordered_product=pair,
                max_deviation=[worst.numerator,worst.denominator],
                sampling_u=total_u,sampling_c=total_c)

def main():
    p=table(843632)
    out=[test(n,z,p,m) for n,z in [(96,5),(222,11),(4096,7),(52834,17),(843632,31)]
         for m in ["prime","erase","signed"]]
    assert sum(t['empty'] for t in out)>0
    print(json.dumps(dict(totals={k:sum(t[k] for t in out) for k in
        ["auxiliary_primes","rows","empty","omitted_correction_fails"]}, cases=out),indent=2))

if __name__=='__main__':main()
