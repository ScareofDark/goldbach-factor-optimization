"""Independent numerical check. Does not import the certificate or LP solver."""
import numpy as np
from itertools import product,combinations_with_replacement
from math import log,pi
def require(test):
    if not test: raise ValueError("audit failed")

# Clip the simplex by the bin bounds. Every vertex has two fixed coordinates.
edges=[0,272,302,334,364,500]
bins=list(zip(edges,edges[1:]))
t,w=np.polynomial.legendre.leggauss(40)
t=(t+1)/2
w=w/2
def area(word):
    limits=[bins[i] for i in word]
    vertices=set()
    for i in range(3):
        for p in product(*limits):
            q=list(p)
            q[i]+=1000-sum(p)
            if limits[i][0]<=q[i]<=limits[i][1]:
                vertices.add(tuple(q))
    if len(vertices)<3: return 0.
    P=np.array(sorted(vertices),float)/1000
    x,y=(P-P.mean(axis=0)).T[:2]
    P=P[np.argsort(np.arctan2(y,x))]
    P=np.roll(P,-np.unravel_index(P.argmin(),P.shape)[0],axis=0)
    # Fan from a smallest coordinate vertex. Radial Jacobian cancels
    # the possible simple pole at the apex.
    a=P[0]
    total=0.
    for b,c in zip(P[1:],P[2:]):
        det=abs(np.linalg.det(np.array([b-a,c-a])[:,:2]))
        radial=(1-t[:,None])*(b-a)+t[:,None]*(c-a)
        points=a+t[:,None,None]*radial
        total+=det*((w*t)@(1/points.prod(axis=2))@w)/6
    return total

mass={}
for word in product(range(5),repeat=3):
    key=tuple(sorted(word))
    mass[key]=mass.get(key,0)+area(word)
words=sorted(k for k,v in mass.items() if v>1e-12)
m=np.array([mass[k] for k in words])
a=pi*pi/12
require(len(m)==13 and abs(m.sum()-a)<1e-12)
pairs=list(combinations_with_replacement(range(1,5),2))
def row(c,f):
    result=np.zeros(23)
    for i,j in product(c,f):
        if i*j:
            result[pairs.index(tuple(sorted((i,j))))]+=1 if i==j else .5
    for v in (c,f): result[10+words.index(v)]+=1
    return result
A=np.array([row(c,f) for c,f in combinations_with_replacement(words,2)])
e={i:log(r*(1000-l)/(l*(1000-r))) for i,(l,r) in enumerate(bins) if i}
j={i:sum(c.count(i)*mass[c] for c in words) for i in e}
d=np.array([j[i]*j[k]-e[i]*e[k] for i,k in pairs]+list((2*a-1)*m))
B=[2,3,5,6,7,8,9,10,11,12,13,15,16,17,19,20]
S=[0,5,9,13,25,26,36,37,38,46,48,49,50,52,53,54]
U=A[np.ix_(S,B)]
z=np.zeros(23)
z[B]=np.linalg.solve(U,np.full(16,4.))
y=np.linalg.solve(U.T,d[B])
slack=A[S].T@y-d
require(z[B].min()>0 and max(A@z)<4+1e-12)
require(y.min()>1e-6 and min(np.delete(slack,B))>.001)
require(abs(4*y.sum()-d@z)<1e-12)
value=1-4*a*a+d@z
require(.127380149<value<.127380151)
print("Triangle check",value,"dual minimum",min(y),"slack",min(np.delete(slack,B)))

# Verify the arithmetic identity on a basis of symmetric pairings.
# Coordinates P,A,H,X,E_i,E_j,J_i,J_j,M_i,M_j, with one generic b.
p,A0,h,x,e1,e2,j1,j2,m1,m2=np.eye(10,dtype=int)
f=2*A0-h
T=p-f
b1,b2=j1+m1,j2+m2
q1,q2=e1+b1,e2+b2
for k,l in combinations_with_replacement(range(10),2):
    def pair(u,v):return u[k]*v[l]+u[l]*v[k]
    for b in (0,1):
        D=pair(h,h)-4*pair(h,A0)+pair(h,x)-b*(pair(j1,m2)+pair(m1,j2)+pair(m1,m2))
        R=pair(T,p+f-x)-b*(pair(q1,e2)-pair(b1,q2))
        W=4*pair(A0,A0)-b*pair(j1,j2)-2*pair(A0,x)
        require(pair(p,p)==b*pair(e1,e2)+pair(p,x)+W+D+R)
print("Centered identity verified on 55 symmetric basis forms for b=0,1.")
