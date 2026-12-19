"""Outward integer intervals for the proposed two minima. No external constants."""
from functools import cache
from math import comb, isqrt
from pathlib import Path
from array import array
import json
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent
B=200
ORDER=20
TERMS=200
S=10**64
SCALE=10**30
def up(x,y):return -((-x)//y)
def mul(a,b):
    l,h=a;v,w=b
    assert 0<=l<=h and 0<=v<=w
    return l*v//S,up(h*w,S)
def times(a,p,q):
    l,h=a
    assert 0<=l<=h and p>=0 and q>0
    return l*p//q,up(h*p,q)
def intervalZeta(k):
    # Euler transformation of the alternating zeta sum.
    a=b=0
    row=[(S//(j**k),up(S,j**k)) for j in range(1,TERMS+1)]
    for i in range(TERMS):
        l,h=row[0]
        a+=l//(2**(i+1)); b+=up(h,2**(i+1))
        row=[(x[0]-y[1],x[1]-y[0]) for x,y in zip(row,row[1:])]
    return times((a,b+up(S,2**TERMS)),2**(k-1),2**(k-1)-1)
def base():
    small=[n for n in range(2,B+1) if all(n%d for d in range(2,isqrt(n)+1))]
    c=(2*S,2*S)
    for p in small[1:]:c=times(c,p*(p-2),(p-1)**2)
    coeff={}
    for k in range(2,ORDER+1):
        val=2**k-2-sum(i*v for i,v in coeff.items() if k%i==0)
        assert val>0 and val%k==0
        coeff[k]=val//k
        z=intervalZeta(k)
        for p in small:z=times(z,p**k-1,p**k)
        l,h=z
        assert 0<l<=h and h>=S
        val=(S*S//h,up(S*S,l))
        j=coeff[k]
        while j:
            if j%2:c=mul(c,val)
            val=mul(val,val)
            j//=2
    # For p>B compare log expansions. Both tails are nonpositive.
    # Each is at most twice sum_{m>ORDER} (2/p)^m in absolute value.
    err=up(8*(2**(ORDER+1))*S,ORDER*B**ORDER)
    assert err*10**34<S
    return times(c,S-err,S)[0],times(c,S+2*err,S)[1]
@cache
def series(x,y):
    assert 0<=3*x<=y
    a=b=0
    u=x*S//y
    v=up(x*S,y)
    for k in range(1,151,2):
        a+=2*u//k
        b+=up(2*v,k)
        u=u*x*x//(y*y)
        v=up(v*x*x,y*y)
    assert (3**151)*151*4>9*S
    return a,b+1
@cache
def logprime(p):
    k=p.bit_length()-1
    a,b=series(1,3)
    l,h=series(p-(1<<k),p+(1<<k))
    return k*a+l,k*b+h
def evaluate(n,flips,c):
    least=array('I',range(n+1))
    for p in range(2,isqrt(n)+1):
        if least[p]==p:
            for i in range(p*p,n+1,p):
                if least[i]==i:least[i]=p
    def primes(m):
        while m>1:
            p=least[m];yield p;m//=p
    for p in set(primes(n))-{2}:c=times(c,p-1,p-2)
    x=h=0
    while (x+1)**1000<=n**249:x+=1
    while (h+1)**1000<=n**502:h+=1
    used=set()
    def weight(m):
        if least[m]==m:return (0,0,0)
        ps=list(primes(m))
        if ps[-1]<=x or len(set(ps))!=len(ps):return (0,0,0)
        ds=[1]
        for p in ps:
            if p<=x:ds+=[-p*t for t in ds if abs(p*t)<=x]
        d=sum(1 if t>0 else -1 for t in ds)
        if not d:return (0,0,0)
        low=high=addr=0
        for p in ps:
            if p<=x:continue
            lo,hi=logprime(p)
            if p>h:addr=m//p
            s=-d if p>h and addr in flips else d
            if s>0:low+=s*lo;high+=s*hi
            else:low+=s*hi;high+=s*lo
        return low,high,addr
    lo=hi=0
    for i in range(1,n//2+1):
        a,b,u=weight(i)
        if not (a or b):continue
        x1,y,v=weight(n-i)
        if not (x1 or y):continue
        used.update([u,v])
        vals=(a*x1,a*y,b*x1,b*y)
        f=1 if 2*i==n else 2
        lo+=f*min(vals);hi+=f*max(vals)
    assert lo<=hi<0 and flips<=used
    out=[lo*SCALE//(n*c[0]*S),up(hi*SCALE,n*c[1]*S)]
    assert out[0]<=out[1]<=out[0]+2
    return {'N':n,'flips':len(flips),'variables':len(used-{0}),'interval':out}
def main():
    baseval=base()
    m=json.loads((here.parent/'shared-2026-12-16'/'minima.json').read_text())['rows']
    worst=next(r for r in m if r['N']==843632)
    a=evaluate(843632,set(worst['flips']),baseval)
    b=evaluate(1233482,set(),baseval)
    for entry,key in [(a,worst['minimum']),(b,[-84477425,-84477355])]:
        l,h=entry['interval']
        assert key[0]*SCALE<=l*10**8<h*10**8<=key[1]*SCALE
    print(json.dumps({'scale':SCALE,'singular_base':[baseval[0]*SCALE//S,up(baseval[1]*SCALE,S)],
                      'binary':a,'arithmetic':b},indent=2))
if __name__=='__main__':main()
