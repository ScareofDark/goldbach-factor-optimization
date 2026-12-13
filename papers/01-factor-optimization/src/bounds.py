"""Rational checks of scalar error estimates in Sections 2--5."""
from fractions import Fraction as F
import certificate as cert
check=cert.check
r=F(1,3)
tail=2*r**61/(61*(1-r*r))
check(5*tail<F('1e-26'))
eta=r**37/(1-r)
regular=(30*4*(eta/37+F('1e-26'))+17*20*eta)/2
check(regular<F('1e-15'))
h=F('.136')
initial=2*((2*h)**37+2*h*h**37)/((1-2*h)*(1-h))
check(initial<F('1e-17'))
eps=F('2e-14')
check(regular+initial+eps/2<eps)
check(cert.norm==F(13,2))
check(cert.rad<F('8.1e-11'))
tau=F('1e-7')+300*eps
check(cert.norm*tau<F('1e-6') and (1+16*9*cert.norm)*tau<F('.001'))
check(4*(F(27,12)*F('.35')**2)**2/F('2.31')**2>F('.056'))
check(cert.logq(F(10))+F('1e-26')<F('2.31'))
# One cut. Enclose a by the four-cut masses instead of a decimal pi.
from itertools import product
def logbounds(x):
    v=cert.logq(F(x))
    return v-F('1e-26'),v+F('1e-26')
def term(k,v):
    n=2*k+1
    return 2*r**n*(v/n+F(1,n*n))
jlo,jhi=[sum(term(k,v) for k in range(20)) for v in logbounds(3)]
jhi+=F(9,8)*term(20,logbounds(3)[1])
al,ah=cert.a-13*eps,cert.a+13*eps
el,eh=logbounds(2)
zl,zh=2*al-jhi,2*ah-jlo
check(0<zl<zh<al and 2*al>1)
check(jlo**2-eh**2-(2*ah-1)*(zh/2+2*(ah-zl))>F('.5'))
check(1-4*ah**2+jlo**2-eh**2+F(3,2)*(2*al-1)*zl>F('.07937'))
check(1-4*al**2+jhi**2-el**2+F(3,2)*(2*ah-1)*zh<F('.07939'))
print("Series, one-cut bounds, upper bound and stability verified.")
