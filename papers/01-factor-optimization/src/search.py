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
   return y[:n],M[-1,-1]
  a=M[:m,j];v=np.where(a>1e-9, M[:m,-1]/np.maximum(a,1e-10),1.e10)
  i=np.argmin(v)
  M[i]/=M[i,j]
  t=M[:,j].copy();t[i]=0
  M-=t[:,None]*M[i,:]
  I[i]=j
 raise ValueError
from math import factorial,prod
def trial(N):
 cells=[c for c in cwr(range(N//2),3) if sum(c) in (N-1,N-2)]
 A=np.zeros((N,len(cells)))
 for k,c in enumerate(cells):
  for i in set(c):
   b=list(c);b.remove(i);j,r=b; 
   
   l=i+(sum(c)==N-2)
   for p in (2*i+int(l!=i),):
    if p<0 or p>=N:continue
    u=(p//2+.5)/N
    t=l/N
    v=2/u+2/(1-u)+(t-u)*(-2/u**2+2/(1-u)**2)
    A[p,k]=(2 if j!=r else 1)/N/v
  x,y,z=[i/N for i in c]
  cap=max(27,1/((x+1/N)*(y+1/N)*(z+1/N)),4/((x+1/N)*(1-x-1/N)**2),4/(z*(1-z)**2))
  if k==0:caps=[]
  caps.append(cap)
 d=np.array([1/(2*N*N*prod(factorial(c.count(i)) for i in set(c))) for c in cells])
 M=np.vstack((A[:N],np.diag(1/np.array(caps))))
 x,_=solve(4*M,d)
 print(N,len(cells),d@x,1-4*(d@x)**2,max(M@x),min(x))
 return cells,x
from pathlib import Path
cells,x=trial(120)
Path('dual.txt').write_text(''.join('%d %d %d %d\n' % (*c,max(0,int(v*10**7)-1)) for c,v in zip(cells,x) if v>1e-6))
