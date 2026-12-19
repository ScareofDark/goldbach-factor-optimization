"""Finite-field regression for rounded Fourier nodes. No floating point or external packages."""
from test_lift import prime,roots
from math import isqrt
import json
if not __debug__:raise RuntimeError("enable assertions")

def solve(A,b,p):
    m=len(A)
    a=[r+[v] for r,v in zip(A,b)]
    for j in range(m):
        k=next(i for i in range(j,m) if a[i][j]%p)
        a[j],a[k]=a[k],a[j]
        t=pow(a[j][j],-1,p)
        a[j]=[x*t%p for x in a[j]]
        for i in range(m):
            if i!=j:
                t=a[i][j]
                a[i]=[(x-t*y)%p for x,y in zip(a[i],a[j])]
    return [r[-1] for r in a]

def one(n,l):
    d=(n-2)//l
    m=2*d+1
    assert prime(l) and not n%2 and n%l and l>8*m*m
    p,roots_l=roots(l)
    nodes=[((2*j+1)*l+m)//(2*m) for j in range(m)]
    assert 0<min(nodes) and max(nodes)<l and len(set(nodes))==m
    A=[[roots_l[s*k%l] for s in nodes] for k in range(-d,d+1)]
    w=solve(A,[int(k==0) for k in range(-d,d+1)],p)
    assert all(sum(t*y for t,y in zip(r,w))%p==(i==d) for i,r in enumerate(A))
    x=[0]+[(i*i+i*17+23)%41-20 for i in range(1,n)]
    Z=[[sum(x[i]*roots_l[(i//l)*s%l] for i in range(a,n,l))%p for s in nodes] for a in range(l)]
    wrong=0
    for a in range(l):
        b=(n-a)%l
        c=(n-a-b)//l
        val=sum(x[i]*x[n-i] for i in range(a or l,n,l))%p
        vals=[v*u*roots_l[-s*c%l] for v,u,s in zip(Z[a],Z[b],nodes)]
        assert sum(v*t for v,t in zip(vals,w))%p==val
        wrong+=int(sum(vals)%p!=m*val%p)
    return dict(N=n,ell=l,field=p,frequencies=m,rows=l,uniform_fails=wrong)
def main():
    tests=[]
    for d in [1,2,3,4,5,7,9,11,13]:
        m=2*d+1
        l=next(t for t in range(8*m*m+1,16*m*m) if prime(t))
        n=d*l+l//2
        tests.append(one(n+n%2,l))
    assert all(t["uniform_fails"]>0 for t in tests)
    print(json.dumps(dict(rows=sum(t['rows'] for t in tests),
      uniform_fails=sum(t['uniform_fails'] for t in tests),tests=tests),indent=2))
if __name__=='__main__':main()
