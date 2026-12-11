"""Replay the tilted count and central/distant split profiles."""
from fractions import Fraction
from math import comb, exp, factorial, log, pi, sqrt

# Integer multinomial versus rational exact de-tilt, with Lx^2 = 1-2x.
for r in range(1, 11):
    for s in range(2, 9):
        L=s*s-1
        x=Fraction(1,1+s)
        for t in range(2*r+1):
            j=t-r
            terms=[(a,b,comb(t,a)*comb(t-a,b))
                   for a in range(max(0,j),t+1)
                   for b in range(max(0,j),t-a+1)]
            exact=sum(m*L**(t-a-b) for a,b,m in terms)
            tilted=sum(m*x**(2*(a+b)-2*j)*(1-2*x)**(t-a-b)
                       for a,b,m in terms)
            assert tilted==x**(2*r)*exact
print("840 exact tilt identities")

# Large fixtures: stable summation in tilted probability rather than enormous counts.
from math import lgamma
def get(r,t,x):
    j=t-r
    acc=0.0
    for k in range(12):
        for l in range(12):
            a,b=j+k,j+l
            if min(a,b,t-a-b)<0:
                continue
            lp=lgamma(t+1)-lgamma(a+1)-lgamma(b+1)-lgamma(t-a-b+1)
            lp+=(a+b+k+l)*log(x)+(t-a-b)*log(1-2*x)
            acc+=exp(lp)
    return 2*pi*r*x*acc
for r in [10_000, 100_000, 1_000_000]:
    for L in [int(r**0.5),r,int(r**1.5)]:
        x=1/(1+sqrt(1+L))
        t0=r/(1-x)
        vals=[get(r,round(t0+w*sqrt(r*x)),x) for w in [0,1,2]]
        print(r,L,*(round(v,6) for v in vals))
print("Window limits: 1, exp(-1), exp(-4).")
