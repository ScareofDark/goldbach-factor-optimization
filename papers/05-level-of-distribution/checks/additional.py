"""Exact tests of finite ingredients only. Run with Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd, isqrt, lcm
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions for this check")
counts = Counter()
report = []

def reductions():
    for h, d in product(range(1, 21), repeat=2):
        g = gcd(h, d)
        z = lcm(h, d)
        for c in range(-h, h + 1):
            if gcd(c, h) != 1:
                continue
            groups = defaultdict(list)
            for b in range(d):
                w = Q(c, h) + Q(b, d)
                v = c * (d // g) + b * (h // g)
                t = gcd(v, z)
                assert w.denominator == z // t
                assert d % t == 0 and gcd(t, h // g) == 1
                groups[t].append(b)
                counts["reductions"] += 1
                counts["negative c"] += c < 0
                counts["zero b"] += b == 0
                counts["nonzero nonunit b"] += b != 0 and gcd(b, d) > 1
                # Determine integer u directly from u/r - b/d = c/h.
                for r in range(1, 37):
                    u, rem = divmod(r * (c*d + b*h), h*d)
                    assert (rem == 0) == (r % w.denominator == 0)
                    if rem == 0:
                        assert Q(u, r) - Q(b, d) == Q(c, h)
                        counts["exact tuples"] += 1
                        counts["nonreduced u/r"] += gcd(u, r) > 1
                    counts["divisibility decisions"] += 1
            for t, bs in groups.items():
                assert len(bs) <= d // t
                assert len({b % t for b in bs}) == 1
                counts["gcd fibres"] += 1

def grids():
    # Exact small Dirichlet approximants. Verify the block inclusions before
    # applying the analytic estimates, including tie cases.
    for T, D in product([2**12, 3**12], [1, 4, 13]):
        root = isqrt(T)
        Y = 32 if T == 2**12 else 243
        assert root**2 == T and Y**12 == T**5
        for a, q in [(0,1), (-1,3), (11,37), (31,127), (76,1021)]:
            for sign in [-1, 0, 1]:
                alpha = Q(a,q) + Q(sign,q*q)
                blocks = defaultdict(set)
                for d in range(D,2*D):
                    for b in range(d):
                        x = alpha + Q(b,d)
                        # First r with ||rx|| <= 1/root.
                        for r in range(1,root+1):
                            u = round(r*x)
                            if abs(x*r-u)*root <= 1:
                                break
                        else:
                            raise AssertionError(x)
                        assert gcd(u,r)==1
                        B = max(Q(r), T*abs(r*x-u))
                        assert r <= B <= root
                        counts["grid shifts"] += 1
                        if B > Y:
                            counts["floor branch"] += 1
                            continue
                        U, R = (1 << (int(y).bit_length()-1) for y in (B,r))
                        delta = Q(2*U,R*T)
                        f = Q(u,r)-Q(b,d)
                        h = f.denominator
                        H = 1 << (h.bit_length()-1)
                        assert abs(alpha-f) <= delta <= 1 and h < 4*R*D
                        assert R <= 2*U and R*Y <= 2*T
                        if 4*H < q:
                            assert 2*h*q*delta >= 1
                            counts["small denominator branch"] += 1
                        blocks[U,R,H].add(f)
                for (U,R,H), fs in blocks.items():
                    ordered = sorted(fs)
                    assert all(4*H*H*(v-u) >= 1 for u,v in zip(ordered,ordered[1:]))
                    assert len(fs) <= 1 + 8*H*H*Q(2*U,R*T)
                    counts["spacing blocks"] += 1

def log_interval(n):
    # log(n) = 2 atanh((n-1)/(n+1)), geometrically bounded remainder.
    x = Q(n-1,n+1)
    lo = 2*sum(x**i/i for i in range(1,81,2))
    return lo, lo + 2*x**81/(81*(1-x*x))

def sieve():
    a,b = log_interval(3)
    c,d = log_interval(4)
    for num,den,k,milli in [(5,24,10,104),(1,5,11,99),(1,6,13,83),(1,4,9,124)]:
        cap = Q(num,den)
        gamma = Q(milli,1000)
        beta = gamma * Q(99999,100000)
        assert 2*gamma < cap and gamma/4 < beta < gamma
        assert k > 2/cap - 1 + d/a and k-1 < 2/cap - 1 + c/b
        assert (k+1)*beta > 1
        margin = (a-gamma*d/((k+1)*beta-1))/4
        assert margin > 0
        report.append(f"level < {cap}, k={k}, gamma={gamma}, beta={beta}, margin/C > {int(margin*10**8)}/100000000")
    assert Q(20537801,10**8) < 2/(11-c/b) < 2/(11-d/a) < Q(20537802,10**8)
    report.append("sufficient threshold for k=10 as beta/gamma tends to 1 is in (0.20537801, 0.20537802)")
    # Optimise the actual integral over x = beta/gamma, alpha=gamma/4.
    # log((3**(k+1)+3)/4) = (k+1)*log(3)-log(4)+log(1+3**(-k)).
    for k, lo in [(9,22888043), (10,20537769), (11,18625189), (12,17038471), (13,15700878)]:
        e,f = log_interval(1+Q(1,3**k))
        left = 2*a/((k+1)*b-c+f)
        right = 2*b/((k+1)*a-d+e)
        assert Q(lo,10**8) < left < right < Q(lo+1,10**8)
        report.append(f"optimised level threshold k={k} in ({lo}/10^8, {lo+1}/10^8)")

@cache
def mu(s):
    if s == 1:
        return 1
    return -sum(mu(j) for j in range(1,s) if s%j == 0)

@cache
def ram(s,n):
    return sum(h*mu(s//h) for h in range(1,s+1) if s%h == n%h == 0)

def coefficient():
    for k, s in product(range(1,18),range(1,25)):
        if not mu(s):
            continue
        for n in range(k*s):
            lhs = sum(ram(s,v) for v in range(s) if gcd(n-k*v,k*s)==1)
            rhs = mu(s)*ram(s,n%s) if gcd(n,k)==gcd(s,k)==1 else 0
            assert lhs == rhs
            counts["T04 CRT identities"] += 1
        # Unnormalised Ramanujan convolution is s times an orthogonal projection.
        for u in range(s):
            assert sum(ram(s,v)*ram(s,(u-v)%s) for v in range(s)) == s*ram(s,u)
            counts["T04 kernel identities"] += 1

if __name__ == "__main__":
    reductions()
    grids()
    sieve()
    coefficient()
    assert counts["small denominator branch"] and counts["floor branch"]
    report += [f"{k} = {v}" for k,v in counts.items()]
    report.append("PASS. Counts overlap. Finite identities only, no asymptotic estimate or priority test.")
    result = "\n".join(report) + "\n"
    print(result,end="")
