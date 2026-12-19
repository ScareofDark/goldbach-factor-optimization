"""Exact finite tests. Only uses integer operations, including the cube-root cutoff."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt
import json

if not __debug__:
    raise RuntimeError("enable assertions")

classes = list(combinations_with_replacement(range(3), 2))


def bounds(table):
    a, b, c, d, e, h = table
    g = sum(table)
    m = b + 2*c + 2*d + 3*e + 4*h
    t = c + e + 2*h
    v = d + 2*e + 4*h
    r = e + 4*h
    z = g - m + t + v - r
    lo4 = max(0, -4*z, 2*(r-t), 2*r-v)
    hi4 = min(r, m-2*t-2*v+3*r)
    score = 7*(g-m) + 6*(t+v) - 4*r
    assert a == z + h and lo4 <= 4*h <= hi4
    assert 2*(hi4-lo4) <= g
    assert score <= 8*a <= score + g
    assert 8*a-score == a+c+d+h
    assert 4*(g-m) + 3*v <= 4*a
    for k in (lo4, hi4):
        scaled = [4*z+k, 4*(m-2*t-2*v+3*r-k), 4*(t-r)+2*k,
                  4*(v-2*r+k), 4*(r-k), k]
        assert min(scaled) >= 0 and sum(scaled) == 4*g
        for fun, expected in [(lambda x,y:x+y, m), (lambda x,y:(x==2)+(y==2), t),
                              (lambda x,y:x*y, v), (lambda x,y:x*y*(x+y-2)//2, r)]:
            assert sum(w*fun(x,y) for w,(x,y) in zip(scaled,classes)) == 4*expected
    return (g,m,t,v,r), (4*z+lo4, 4*z+hi4)


def factors(n):
    result = []
    for d in range(2, isqrt(n)+1):
        while n % d == 0:
            result.append(d)
            n //= d
    if n > 1:
        result.append(n)
    return result


def label(n):
    ps = factors(n)
    if len(ps)==1:
        return 0
    if len(ps)==3 and len(set(ps))==3 and min(ps)**8>n:
        return sum(p**3<=n for p in ps)
    return None


def witness(N, u):
    groups = defaultdict(list)
    for i in range(3,N//2,2):
        j = N-i
        if None not in (u[i],u[j]):
            groups[tuple(sorted((u[i],u[j])))].append((i,j))
    need = [1,4,2,4,4,1]
    if any(len(groups[k])<n for k,n in zip(classes,need)):
        return None
    edges = {k:groups[k][:n] for k,n in zip(classes,need)}
    cases = []
    for parity in [0,1]:
        pairs = [edge for k in classes if sum(k)%2==parity for edge in edges[k]]
        support = {i for edge in pairs for i in edge}
        assert len(support)==16 and min(support)>=3
        assert all(N-i in support for i in support)
        moments = [sum(u[i]**p*u[N-i]**(degree-p) for i in support)
                   for degree in range(4) for p in range(degree+1)]
        pp = [pair for pair in pairs if all(len(factors(x))==1 for x in pair)]
        fourth = sum(u[i]**2*u[N-i]**2 for i in support)
        cases.append(dict(pairs=pairs,prime_pairs=pp,moments=moments,fourth=fourth))
    assert cases[0]['moments']==cases[1]['moments']
    assert cases[0]['fourth']-cases[1]['fourth']==8
    assert [len(c['prime_pairs']) for c in cases]==[1,0]
    return dict(N=N,cases=cases)


def main():
    for x,y in product(range(3),repeat=2):
        q = (x==0 and y==0)
        assert 4*(1-x-y)+3*x*y <= 4*q
        assert (1-x+x*(x-1)//2)*(1-y+y*(y-1)//2) == q
    assert 100*(1-2-2)+76*2*2 > 0
    data = defaultdict(set)
    total = 0
    for v in combinations_with_replacement(range(7),12):
        tab = [v.count(i) for i in range(6)]
        stats, (lo,hi) = bounds(tab)
        data[stats].add(tab[0])
        total += 1
    for (g,m,t,v,r),values in data.items():
        z = g-m+t+v-r
        first = z+max(0,-z,(r-t+1)//2,(2*r-v+3)//4)
        last = z+min(r//4,(m-2*t-2*v+3*r)//4)
        assert values == set(range(first,last+1))
    limit = 4096
    u = {n:label(n) for n in range(3,limit,2)}
    prime = [False,False] + [True]*(limit-1)
    for p in range(2,isqrt(limit)+1):
        if prime[p]:
            for k in range(p*p,limit+1,p):
                prime[k] = False
    assert all((v==0)==prime[n] for n,v in u.items())
    result = None
    counts = defaultdict(int)
    for N in range(6,limit+1,2):
        if result is None:
            result = witness(N,u)
        tab = [0]*6
        for i in range(3,N-1,2):
            j = N-i
            if None not in (u[i],u[j]):
                tab[classes.index(tuple(sorted((u[i],u[j]))))] += 1
        (g,m,t,v,r),(lo,hi) = bounds(tab)
        assert tab[0]==sum(prime[i] and prime[N-i] for i in range(3,N-1,2))
        a,_,c,d,_,h = tab
        assert lo == 4*a-min(4*a,4*h,2*c,d)
        counts['tested'] += 1
        counts['linear_positive'] += g>m
        counts['quadratic_positive'] += 4*(g-m)+3*v>0
        counts['cubic_score_positive'] += 7*(g-m)+6*(t+v)-4*r>0
        counts['a_minus_h_positive'] += g-m+t+v-r>0
        counts['a_minus_half_c_positive'] += 2*(g-m+v)+t-r>0
        counts['a_minus_quarter_d_positive'] += 4*(g-m+t)+3*v-2*r>0
        counts['cubic_interval_positive'] += lo>0
        counts['exact_positive'] += tab[0]>0
    assert result and result['N']==1872
    return dict(tables=total,moment_classes=len(data),limit=limit,
                full_unit_support=counts,witness=result)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
