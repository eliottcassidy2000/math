"""Replays selected arithmetic for the Beal four-twist descent and number audit.
Requires SymPy. Does not verify the imported spectral-height theorem.
"""
from collections import Counter
from fractions import Fraction as Q
import sympy as s

t, r, x, gamma = s.symbols("t r x gamma")
i = s.I
w = (1+t)/(1-t)
v = w.subs(t, i*t)
for expr in (w.subs(t, i*t)-v, v.subs(t, i*t)-1/w,
             w.subs(t, 1/t)+w, v.subs(t, 1/t)+1/v):
    assert s.cancel(expr) == 0
X = ((r-i)/(1-i*r))**4
assert s.cancel(X+1/X-2+64*r*r*(1-r*r)**2/(1+r*r)**4) == 0

f = x**3+21*x-26
R = x+96/(x-3)+256/(x-3)**2
assert s.cancel(f*s.diff(R, x)**2-R**3+459*R+3834) == 0
for sign in (-1, 1):
    u = x+1/x
    assert s.cancel((x**6-6*x**3+1)*(x+sign)**2/x**4
                    -(u**3-3*u-6)*(u+2*sign)) == 0

def point_count(p):
    def frac(a, b):
        return a*pow(b, -1, p)%p if b%p else None
    L = Counter(frac(a**3-1, a**3+1) for a in range(p))
    L[1] += 1
    M = Counter(frac(3*y*y-1, y**3-3*y) for y in range(p))
    M[0] += 1
    return sum(count*M[t] for t, count in L.items())

for p in list(s.primerange(5, 98)):
    a_p = -sum(s.legendre_symbol(a**3+21*a-26, p) for a in range(p))
    factor = (1+s.legendre_symbol(-1,p))*(1+s.legendre_symbol(-3,p))
    assert p+1-point_count(p) == factor*a_p

def F(a):
    return a*s.log(a) if a else 0

def spectral(A, contact, mass):
    C = sum(Q(b*b,2)*(F(h)-F(l)-F(h-l)-(h-l)*gamma) for l,h,b in A)
    for j,(l,h,b) in enumerate(A):
        for ll,hh,bb in A[j+1:]:
            C -= Q(b*bb,2)*(F(hh-l)-F(ll-l)-F(hh-h)+F(ll-h))
    D = sum(Q(b*bb,4)*(F(h+hh)-F(h+ll)-F(l+hh)+F(l+ll))
            for l,h,b in A for ll,hh,bb in A)
    return (C+D+contact)/(2*mass)

l = s.log
phiD = spectral([(Q(1,5),Q(1,2),1),(Q(1,2),Q(1),2)],
                Q(13,20)*l(2)+Q(4,15)*l(3), Q(13,10))
phiX = spectral([(Q(1,4),Q(1),2)], l(2)+Q(1,3)*l(3), Q(3,2))
for a,b in [(156*phiD,132*l(2)-137*l(3)+90*l(5)+21*l(7)-69*gamma),
            (18*phiX,69*l(2)-7*l(3)-15*l(5)-9*gamma)]:
    assert s.simplify(s.expand_log(a-b, force=True)) == 0
g0,g1,G3,G4,z,D0=map(Q, (".12199",".05112",".10009",".10729","1/24",".03120"))
alpha=(2*(g0+g1)-Q(1,3))/D0
beta=(G3-Q(1,12))/z
Gamma=(2*(G4-Q(1,12))+(z-(G4-G3))*alpha)/(2*z)
assert (alpha,beta,Gamma,3/beta,3/Gamma)==(
    Q(1933,4680),Q(5027,12500),Q(4362877,5850000),Q(37500,5027),Q(17550000,4362877))
assert 919**3 == 271**3+9*438**3
assert [sum(a**i for i in range(n)) for a,n in [(3,5),(7,4),(18,3)]] == [121,400,343]
assert [z for z in range(81) if (-(81*z**3+54*z*z+42*z+35))%243==1] == [57]
print("verified the cover identities, every good prime from 5 through 97, and the exact spectral coefficients")
