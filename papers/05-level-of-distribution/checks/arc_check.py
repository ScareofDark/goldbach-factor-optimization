"""Exact finite checks for FF, FM and MM. Python 3.9+, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Run without -O")


@cache
def div(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@cache
def units(n):
    return tuple(a for a in range(n) if gcd(a, n) == 1)


def phi(n):
    return len(units(n))


@cache
def mu(n):
    return 1 if n == 1 else -sum(mu(d) for d in div(n) if d < n)


@cache
def ram(n, a):
    return sum(d * mu(n // d) for d in div(gcd(n, a)))


def zero(n, p):
    """Test sum p[j] e(j/n) = 0 via the trace of its absolute square."""
    terms = [(i, a) for i, a in p.items() if a]
    return sum(a * b * ram(n, i - j) for i, a in terms for j, b in terms) == 0


def square(n, phases):
    """Require a rational square modulus on the particular small test range."""
    p = Counter((a - b) % n for a in phases for b in phases)
    value = sum(v * ram(n, k) for k, v in p.items()) // phi(n)
    p[0] -= value
    assert value >= 0 and zero(n, p), (n, phases, value)
    return value


def ff():
    # Cyclic group, amplitudes with phases e(j/H) and e(2j/H). Clear H^4.
    H = 12
    A = [(3 * j + 2) % 7 - 3 for j in range(H)]
    B = [(j * j + j + 5) % 11 - 4 for j in range(H)]
    diff = Counter()
    for d in range(1, 5):
        scale = H // d
        for l, N in product(range(d), range(H)):
            p, swapped = Counter(), Counter()
            for b, j in product(range(d), range(H)):
                k = (j + b * scale) % H
                p[(k + 2*j - b*scale*l - j*N) % H] += A[k] * B[j]
                swapped[(2*k + j - b*scale*(N-l) - j*N) % H] += B[k] * A[j]
            assert p == swapped
            for i, a in p.items():
                for j, b in p.items():
                    diff[(i-j) % H] += scale**2 * a * b
        for h in range(0, H, d):
            for i, j in product(range(H), repeat=2):
                diff[(h*(j-i)) % H] -= H**2 * A[i]**2 * B[j]**2
    assert zero(H, diff)
    print("FF: cyclic Parseval and swap, H=12, D=4")


def geometry(D=16, P=19):
    X = 2 * D * P**2 + 1
    targets = [(s, c) for s in range(1, P+1) for c in units(s)]
    hits, counts, distinct, same = Counter(), Counter(), 0, 0
    for d in range(1, D+1):
        for q, a in targets:
            Q = 1 << (q.bit_length() - 1)
            for b in range(d):
                k = (a*d + b*q) % (d*q)
                g = gcd(k, d*q)
                r, u = d*q // g, k // g
                hits[Q, r, u] += 1
                counts[d, q, r, u] += 1
                for s, c in targets:
                    z = (k*s - c*d*q) % (d*q*s)
                    delta = min(z, d*q*s-z)
                    if delta:
                        distinct += 1
                        assert X*delta > d*P*(q+s)
                    else:
                        same += 1
                        assert (s, c) == (r, u)
    # Count each preimage independently by a linear congruence modulo q/(d,q).
    groups = defaultdict(list)
    for (Q, r, u), total in hits.items():
        groups[Q, 1 << (r.bit_length() - 1)].append(Fraction(u, r))
        bound = 0
        for d, q in product(range(1, D+1), range(Q, min(2*Q, P+1))):
            v, j = lcm(d, q), q // gcd(d, q)
            n = phi(q) // phi(j) if v % r == 0 and gcd(v // r, j) == 1 else 0
            assert counts[d, q, r, u] == n <= gcd(d, q)
            if v % r == 0:
                bound += gcd(d, q)
        assert total <= bound
    # On the circle any densest closed interval can start at a centre.
    for (Q, R), points in groups.items():
        points.sort()
        circle = points + [p+1 for p in points]
        assert all(4*R**2*(b-a) >= 1 for a, b in zip(points, circle[1:]))
        J = 1
        while Q*J <= P:
            right = 0
            for left, a in enumerate(points):
                while right < len(circle) and X*(circle[right]-a) <= 4*J:
                    right += 1
                assert X*(right-left-1) <= 16*R**2*J
            J *= 2
    # Negative control: distinct centres touch at X=455 and overlap at 454.
    z = (4*5*6 + 3*7*6 - 1*5*7) % (5*7*6)
    assert z == 1 and 454*z < 5*7*(7+6) == 455*z
    print(f"FM/MM: {distinct} distinct, {same} matching, {len(hits)} centre blocks")


@cache
def characters(q):
    """Extend each character of H to <H,g> by every compatible value at g."""
    m = phi(q)
    chars = [{1 % q: 0}]
    for g in units(q):
        if g in chars[0]:
            continue
        powers = [1 % q]
        x = g
        while x not in chars[0]:
            powers.append(x)
            x = x*g % q
        chars = [{a*b % q: (z + i*y) % m for a, z in h.items()
                  for i, b in enumerate(powers)}
                 for h in chars for y in range(m) if len(powers)*y % m == h[x]]
    assert len(chars) == len({tuple(h[a] for a in units(q)) for h in chars}) == m
    out = []
    for h in chars:
        assert all(h[a*b % q] == (h[a]+h[b]) % m for a in h for b in h)
        factors = [d for d in div(q) if all(not z or (a-1) % d for a, z in h.items())]
        f = min(factors)
        assert factors == [d for d in div(q) if d % f == 0]
        out.append((f, h))
    return out


def gauss_and_R(q):
    # Modulo q, h | q. All restrictions mod d reduce to h=(d,q) up to a unit.
    n = lcm(q, phi(q))
    u, v = n // q, n // phi(q)
    nr = 0
    for f, y in characters(q):
        G = [(b*u - y[b]*v) % n for b in y]
        assert square(n, G) == (f if gcd(q//f, f) == 1 and mu(q//f) else 0)
        for a in y:
            assert sorted((a*b*u-y[b]*v) % n for b in y) == sorted((i+y[a]*v) % n for i in G)
        for (r, x), h, N in product(characters(q), div(q), range(q)):
            for l in units(h):
                if gcd(N-l, h) != 1:
                    continue
                ms = [b for b in x if b % h == l]
                R = [(a*(b-N)*u + (y[a]-x[b])*v) % n for a in y for b in ms]
                assert square(n, R) <= q*q*gcd(q, N)
                if r == f == 1:
                    p = Counter(R)
                    p[0] -= mu(q)*ram(q//h, N)
                    assert zero(n, p)
                # Compare G(bar y) R against a double character transform.
                p = Counter((i+j) % n for i in G for j in R)
                for b, c in product(ms, y):
                    p[(-x[b]*v-y[c]*v) % n] -= ram(q, b+c-N)
                assert zero(n, p)
                nr += 1
    return nr


def coefficients(d, q):
    """Direct hard cutoff vs U4 projection, all character pairs modulo v,q."""
    v = lcm(d, q)
    M = phi(v)
    ab = defaultdict(list)
    for a, b in product(units(q), range(d)):
        k = a*(v//q) + b*(v//d)
        ab[v//gcd(v, k)].append((a, b))
    # Multiplying a,b by a common unit preserves each bucket. Average its orbit.
    table = Counter()
    tests = nonreal = 0
    mn = list(product(units(v), units(q)))
    pairs = [(f, h, x, y, [(-x[m]-y[n]*(M//phi(q))) % M for m, n in mn])
             for (f, x), (h, y) in product(characters(v), characters(q))]
    for Y in div(v):
        for i, j in product(range(d), range(q)):
            z = sum(ram(v, i*b*(v//d)+j*a*(v//q)) for a, b in ab[Y])
            assert z % M == 0
            table[i, j] += z // M
        lam = {t: sum(mu(u//t) for u in div(v) if u <= Y and u % t == 0) for t in div(v)}
        for r in div(v):
            assert sum(lam[t] for t in div(v) if t % r == 0) == int(r <= Y)
        weights = Counter()
        for t in div(v):
            g = gcd(t, d)
            B = q
            while (p := gcd(B, q//gcd(q, t))) > 1:
                B //= p
            assert (d % (q//B) == 0) == (lcm(d, t) == v)
            if lcm(d, t) != v:
                continue
            assert lcm(g, B) == t and g*M <= d*phi(t)
            for f in div(t):
                weights[f] += lam[t]*g*(M//phi(t))
        assert all(abs(z) <= d*len(div(v))**2 for z in weights.values())
        for l, N in product(units(d), range(q)):
            if gcd(l-N, gcd(d, q)) != 1:
                continue
            direct = [table[(m-l) % d, (m+n-N) % q] for m, n in mn]
            dual = [ram(q, m+n-N) if m % d == l else 0 for m, n in mn]
            for f, h, x, y, phases in pairs:
                p = Counter()
                w = weights[f]
                for a, b, j in zip(direct, dual, phases):
                    if a != w*b:
                        p[j] += a - w*b
                assert zero(M, p), (d, q, Y, l, N, f, h, x, y)
                if (d, q, Y, N, f) == (1, 5, 5, 2, 1) and y[2] == 1:
                    z = Counter()
                    for a, j in zip(direct, phases):
                        z[j] += a
                    z[1] -= 5
                    assert zero(M, z)
                    nonreal += 1
                tests += 1
    return tests, nonreal


if __name__ == "__main__":
    ff()
    geometry()
    limit = 10
    print("Gauss and R:", sum(gauss_and_R(q) for q in range(1, limit+1)))
    cases = [coefficients(d, q) for d, q in product(range(1, limit+1), repeat=2)]
    assert sum(c[1] for c in cases) == 1
    print("MM: full coefficients:", sum(c[0] for c in cases), "mod 5 control: +5i/16")
    print("PASS: finite identities only")
