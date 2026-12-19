"""Cross-check the worst case without using the previous Python matrix or logarithm modules."""
import json
from pathlib import Path
from functools import cache
from fractions import Fraction
from math import isqrt
from array import array
if not __debug__:raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
N=843632
ref=next(r for r in json.loads((here/'minima.json').read_text())['rows'] if r['N']==N)
d=next(r['cert']['diagonal'] for r in json.loads((here/'targets.json').read_text())['rows'] if r['cert']['N']==N)
X,H=29,0
while (H+1)**1000<=N**502:H+=1
assert X**1000<=N**249<(X+1)**1000 and N<2**1000
S=10**24
@cache
def series(a,b):
    t=Fraction(a,b)
    assert 0<=3*t<=1
    v=sum(2*t**k/k for k in range(1,61,2))
    return int(v*S),int((v+2*t**61/(61*(1-t*t)))*S)+1
@cache
def logp(p):
    k=p.bit_length()-1
    lo,hi=series(p-2**k,p+2**k)
    a,b=series(1,3)
    return lo+k*a,hi+k*b
sp=array('I',range(N+1))
for p in range(2,isqrt(N)+1):
    if sp[p]==p:
        for n in range(p*p,N+1,p):
            if sp[n]==n:sp[n]=p
real={0:1}
def vec(n):
    if n==sp[n]:return []
    ps=[]
    m=n
    while m>1:
        p=sp[m];m//=p
        if m%p==0:return []
        ps.append(p)
    if ps[-1]<=X:return []
    div=[(1,1)]
    for p in ps:
        if p<=X:div.extend([(t*p,-u) for t,u in div if t*p<=X])
    val=sum(u for t,u in div)
    if not val:return []
    ans=[]
    for p in ps:
        if p<=X:continue
        i=n//p if p>H else 0
        if i:
            assert X<i<p
            assert real.setdefault(i,1 if val>0 else -1)==(1 if val>0 else -1)
        a,b=logp(p)
        ans.append((i,b*(abs(val) if i else val),(b-a)*abs(val)))
    return ans
from collections import Counter
K=Counter();E=0;ids={0}
for n in range(1,N//2+1):
    v=vec(n)
    if not v:continue
    w=vec(N-n)
    for i,x,e in v:
        for j,y,f in w:
            ids.update([i,j])
            K[i,j]+=x*y
            if 2*n!=N:K[j,i]+=x*y
            E+=(1 if 2*n==N else 2)*(abs(x)*f+abs(y)*e+e*f)
index=sorted(ids)
assert len(index)==len(d)==228 and set(ref['flips'])<=ids
d={i:a*10000 for i,a in zip(index,d,strict=True)}
const=sum(K[i,i] for i in index)
for i in index:K[i,i]=d[i]
assert all(K[i,j]==K[j,i] for i in index for j in index)
# Last index first, upper endpoints and opposite rounding for the Schur bound.
A=[[K[i,j] for j in index] for i in index]
for k in reversed(range(len(index))):
    p=A[k][k]
    assert p>0
    for i in range(k):
        for j in range(i+1):A[i][j]+=(-A[k][i]*A[k][j])//p
        A[i][i]-=k
solution=tuple(real[i]*(-1 if i in ref['flips'] else 1) for i in index)
assert solution[0]==1
def cost(s):return sum(s[i]*s[j]*K[a,b] for i,a in enumerate(index) for j,b in enumerate(index))
target=cost(solution)
stack=[((1,),0)]
leaves=[]
pruned=0;nodes=0
while stack:
    prefix,lb=stack.pop()
    nodes+=1
    k=len(prefix)-1
    row=A[k]; p=row[k]
    lb+=sum(row[i]*x for i,x in enumerate(prefix))**2//p
    if lb>target+2*E:
        pruned+=2**(len(index)-len(prefix))
    elif len(prefix)==len(index):
        assert lb<=cost(prefix)
        leaves.append(prefix)
    else:
        stack.extend([(prefix+(s,),lb) for s in (-1,1)])
assert leaves==[solution] and pruned+1==2**227
lo=hi=2*S
for p in range(3,N+1):
    if sp[p]!=p:continue
    a,b=(p,p-1) if N%p==0 else (p*(p-2),(p-1)**2)
    lo=lo*a//b;hi=-(-hi*a//b)
lo=lo*(N-1)//N
opt=target+const-sum(d.values())
assert opt+E<0
bounds=[(opt-E)*10**8//(lo*N*S),-(-(opt+E)*10**8//(hi*N*S))]
assert ref['minimum'][0]<=bounds[0]<=bounds[1]<=ref['minimum'][1]
print('PASS distinct matrix, log intervals, upper endpoints, reverse Schur and prefix tree',
      N,nodes,len(leaves),len(ref['flips']),bounds)
