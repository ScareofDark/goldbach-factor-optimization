"""Rational enclosures for the one-mark and two-mark constants.
No binary floating-point operations. Run with Python 3.12 or newer.
"""
from fractions import Fraction as F
from functools import cache
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

TERMS = 92
SCALE = 10**18


@cache
def log_small(t):
    """log(t) for 1 <= t <= 2, by the odd-power series with a geometric tail."""
    assert F(1) <= t <= F(2)
    z = (t-1)/(t+1)
    assert isinstance(z, F) and 0 <= z <= F(1, 3)
    y = z
    total = F(0)
    for j in range(1, 2*TERMS, 2):
        total += 2*y/j
        y *= z*z
    return total, total + 2*y/((2*TERMS+1)*(1-z*z))


def log_bounds(t):
    assert t >= 1
    t = F(t)
    n = 0
    while t > 2:
        t /= 2
        n += 1
    a, b = log_small(t)
    c, d = log_small(F(2))
    return a+n*c, b+n*d


def masses(k):
    """Return intervals for alpha, beta, total, alpha's margin 1-alpha^2/4."""
    assert k >= 4
    z = F(k)-1
    lo, hi = log_bounds(z)
    c, d = log_bounds(2)
    l, h = log_bounds(z/2)
    s = t = F(0)
    for j in range(1, TERMS+1):
        delta = (F(1, 2)**j - z**(-j))/(j*j)
        s += delta
        t += (F(1, 2)**j + (-1)**(j+1))*delta
    err = F(1, 2**TERMS * (TERMS+1)**2)
    total = ((lo**2-d**2)/2-s-err, (hi**2-c**2)/2-s)
    one = (c*l-t-2*err, d*h-t+2*err)
    two = (total[0]-one[1], total[1]-one[0])
    assert 0 < one[0] <= one[1] and 0 < two[0] <= two[1]
    return one, two, total, (1-one[1]**2/4, 1-one[0]**2/4)


def outward(bounds):
    lo, hi = bounds
    x, y = (lo*SCALE)//1, -((-hi*SCALE)//1)
    assert x <= lo*SCALE <= hi*SCALE <= y and y-x <= 1
    return [x,y]


def main():
    rows = {}
    for k in [4,8,9,11,12,13,14,16,32,64,99,100,128,1801,1802]:
        a, b, t, m = masses(k)
        score = (1-(1+a[1]**2+2*b[1]+b[1]**2)/8,
                 1-(1+a[0]**2+2*b[0]+b[0]**2)/8)
        rows[k] = dict(one=outward(a), two=outward(b), total=outward(t),
                       margin=outward(m), score=outward(score))
    assert rows[8]["two"][1] < SCALE < rows[9]["two"][0]
    assert rows[11]["total"][1] < 2*SCALE < rows[12]["total"][0]
    assert rows[13]["score"][0] > 0 > rows[14]["score"][1]
    assert rows[99]["one"][1] < 2*SCALE < rows[100]["one"][0]
    assert rows[99]["margin"][0] > 0 > rows[100]["margin"][1]
    assert rows[1801]["one"][1] < 4*SCALE < rows[1802]["one"][0]
    assert rows[1802]["two"][0] > 23*SCALE
    # Locate the real root using two explicitly enclosed rational endpoints.
    low, high = 99*10**10, 100*10**10
    while high-low > 1:
        mid = (low+high)//2
        a, *_ = masses(F(mid,10**10))
        if a[1] < 2:
            low = mid
        else:
            assert a[0] > 2
            high = mid
    assert masses(F(low,10**10))[0][1] < 2 < masses(F(high,10**10))[0][0]
    return dict(terms=TERMS, scale=SCALE, root_scale=10**10,
                root=[low,high], enclosures=rows)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
