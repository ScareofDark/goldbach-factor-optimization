from math import log,pi
import numpy as np
from itertools import combinations_with_replacement as cwr
def solve(A,c):
 m,n=A.shape
 M=np.zeros((m+1,n+m+1)); M[:m,:n]=A; M[:m,n:-1]=np.eye(m); M[-1,:n]=-c;M[:m,-1]=4
 I=np.arange(n,m+n)
 for k in range(4000):
  j=np.argmin(M[-1,:-1])
  if M[-1,j]>-1e-9:
   y=np.zeros(m+n);y[I]=M[:-1,-1]
   return y[:n],M[-1,n:-1]
  a=M[:m,j];v=np.where(a>1e-9, M[:m,-1]/np.maximum(a,1e-10),1.e10)
  i=np.argmin(v)
  M[i]/=M[i,j]
  t=M[:,j].copy();t[i]=0
  M-=t[:,None]*M[i,:]
  I[i]=j
 raise ValueError
def v(t):
 if t==.5:return (0,0)
 r=1-2*t
 return log((1-t)/t),2*sum(r**(2*i+1)*(-log(r)/(2*i+1)+1/(2*i+1)**2)for i in range(90))
def mass(A,B,C):
 a,b=A;c,d=B;e,f=C
 # marginal x in A integral log(Y/(1-x-Y)) at upper and lower
 def interval(x):
  y0=max(c,1-x-f); y1=min(d,1-x-e)
  if y1<=y0:return 0.
  return log(y1*(1-x-y0)/(y0*(1-x-y1)))/(x*(1-x))
 zz=[a]+sorted({1-y-z for y in (c,d) for z in (e,f) if a+1e-10<1-y-z<b-1e-10})+[b]
 val=0.
 for x,y in zip(zz,zz[1:]):
  for w,g in zip(nodes,weights):val+=g*interval((y+x+(y-x)*w)/2)*(y-x)/2
 return val/(6 if A==B==C else 2 if A==B or B==C else 1)
nodes,weights=np.polynomial.legendre.leggauss(20)
import certificate as C
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,prod
integrate=lru_cache(None)(C.integral)
def compare(ts,expected):
 s=[F(0)]+[F(t,1000) if t else F(1,3) for t in ts]+[F(1,2)]
 cells=[c for c in cwr(range(len(s)-1),3) if sum(s[i] for i in c)<1<sum(s[i+1] for i in c)]
 def exact(c):
  a,b,d=c
  p=[s[a]]+[F(t,20) for t in range(2,10) if s[a]<F(t,20)<s[a+1]]+[s[a+1]]
  return C.rounded(sum(integrate(x,y,s[b],s[b+1],s[d],s[d+1]) for x,y in zip(p,p[1:]))/prod(factorial(c.count(i)) for i in set(c)))
 mm=list(map(exact,cells))
 a=sum(mm)
 n=len(mm)
 C.check(0<a<1 and n<=100 and min(mm)>0)
 J=np.array([[c.count(i) for c in cells] for i in range(1,len(s)-1)],dtype=int)
 j=[C.dot(row.tolist(),mm) for row in J]
 e=[C.rounded(C.logq(r*(1-l)/(l*(1-r)))) for l,r in zip(s[1:],s[2:])]
 C.check(max(e)<2 and max(j)<3)
 # Separate floating quadrature and integrated marginals, diagnostic only.
 p=list(map(float,s))
 q=[mass(*[tuple(p[i:i+2]) for i in c]) for c in cells]
 C.check(max(abs(x-float(y)) for x,y in zip(q,mm))<1e-10)
 C.check(abs(sum(q)-pi*pi/12)<1e-10)
 C.check(max(abs(J@q+np.diff([v(t)[1] for t in p[1:]])))<1e-10)
 pairs=list(cwr(range(len(ts)),2))
 cost=[j[i]*j[r]-e[i]*e[r] for i,r in pairs]+[(2*a-1)*x for x in mm]
 upper=np.triu_indices(n)
 cols=[]
 for i,r in pairs:
  t=np.outer(J[i],J[r]);cols.append((t+t.T)[upper])
 for row in np.eye(n,dtype=int):
  cols.append(2*(row[:,None]+row[None,:])[upper])
 mat=np.array(cols).T
 x,y=solve(mat/2,np.array(cost,dtype=float))
 # From here on, use Python integers and fractions only.
 D=10**12
 def rationalize(arr):return [max(0,round(float(t)*D)) for t in arr]
 X,Y=map(rationalize,(x,y))
 rows=mat.tolist()
 scale=max(8*D,max(C.dot(row,X) for row in rows))
 primal=[F(8*t,scale) for t in X]
 dual=[F(C.dot(col,Y),2*D) for col in zip(*rows)]
 err=F(2,10**14)
 base=1-4*a*a
 lo=base-801*err+C.dot(cost,primal)-2000*err*sum(primal)
 hi=base+801*err+F(4*sum(Y),D)+8*sum(max(0,c+2000*err-u) for c,u in zip(cost,dual))
 print(ts,n,format(float(lo),'.11f'),format(float(hi),'.11f'),flush=True)
 C.check(lo<=hi and hi-lo<F(1,10**7) and lo>F(expected)-F(1,10**7) and hi<F(expected)+F(1,10**7))
for grid,target in [
 ([0],'.07938003'),([272,364],'.11564974'),([272,302,364],'.11564974'),
 ([302,334,364],'.11585994'),([272,302,333,364],'.11564974'),
 ([272,302,334,364],'.12738015'),([272,302,334,364,400],'.12738015'),
 ([260,280,300,320,340,360,380],'.12786878')]:
 compare(grid,target)
