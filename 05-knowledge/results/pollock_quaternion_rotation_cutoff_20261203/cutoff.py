from fractions import Fraction as F
from math import factorial, isqrt

# All verification uses integers/rationals; no floating-point logs.
def atanh_log(y, terms=28):
    z=(y-1)/(y+1)
    low=2*sum((z**(2*k+1)/F(2*k+1) for k in range(terms)),F(0))
    high=low+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return low,high

log2=atanh_log(F(2))
def log(x):
    x=F(x)
    if x<1:
        l,h=log(1/x)
        return -h,-l
    j=0
    while x>=2:
        j+=1; x/=2
    l,h=atanh_log(x)
    return l+j*log2[0],h+j*log2[1]

assert log2[0]>F(69,100)
assert log(300000)[0]>12
n=300000
prime=bytearray(b'\x01')*(n+1)
prime[:2]=b'\x00\x00'
for p in range(2,isqrt(n)+1):
    if prime[p]:
        prime[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
weight=0
scale=10**12
for p in range(3,n+1,2):
    if prime[p]:
        # Upper bound for -log min(1, p^(2eps)*(1-1/p)).
        a=F(2*p-1,2*p*(p-1))-F(69*(p.bit_length()-1),300000000)
        if a>0:
            z=a*scale
            weight+=(z.numerator+z.denominator-1)//z.denominator
assert F(weight,scale)<F(234,100)<log(11)[0]
assert F(299999*12,3000000)>1

P=[p for p in range(2,240) if prime[p]]
alpha=beta=betasum=g4=g8=F(1)
for p0 in P:
    x=F(1,p0)
    alpha*=1-x
    beta*=1+x
    betasum+=log(p0)[1]/(p0+1)
    v=(1+x)/(1-x)**3
    g4*=v*(1-x)**4
    g8*=(2*v-1)*(1-x)**8
assert log(4)[1]+F(128,3)*beta*betasum/alpha<12500
assert g8<F(836,100000) and g4<F(6084,10000)

D=2**49
q=F(562870572103625,D)
wmin=439918779264923
gamma=F(8762,10**8)
assert log(q)[1] + gamma*log(5)[1]<0
assert F(6*1354560*D,wmin)<10500000

L=5951000
tau=F(1,27600)
eps=F(1,6000000)
C=12*eps/(11*F(22,7))
rate=(1-gamma)*(F(1,2)+tau)-F(1,2)+eps
eta=tau-eps-F(1,10**6)
psi=F(1,160)-eps
assert rate<0
assert eta>F(9,L+12500) and psi>F(6,L+12)
assert tau*L>3
assert 23*log(2)[1]+log(6)[1]/2-5*log(3)[0]<F(1135,100)
assert 71*log(2)[1]+log(6)[1]/2-18*log(3)[0]<F(3034,100)
b0=log(10500000/C)[1]+rate*L
p=log(2)[1]+b0
a=b0+log(96/C)[1]+F(7335,100)-log(factorial(8))[0]+log(F(836,100000))[1]+9*log(L+12500)[1]-eta*L
b=b0+log(96/C)[1]+F(7634,100)-log(factorial(4))[0]+log(F(6084,10000))[1]+8*log(L+12500)[1]-eta*L
c=b0+log(96/C)[1]+13667+6*log(L+12)[1]-psi*L
bounds=[F(10),F(36,100),F(126,100),F(100)]
assert all(actual<-bound for actual,bound in zip([p,a,b,c],bounds))
def exp_lower(x):
    return sum((x**j/factorial(j) for j in range(17)),F(0))
assert sum((1/exp_lower(u) for u in bounds),F(0))<1

# Positive-window and scale-mesh checks.
assert 20*F(2,3)>2*log(174)[1]
assert 172**3-(F(2,3)*144**3+3060876)>4+182+48
assert 174**3<4*83**3+3060876
ratio=F(3**212,2**336)
assert F(1008,1000)<ratio<F(174,172)
assert F(1008,1000)**400>16
assert 3**212%5==2**336%5==1
assert F(2,3)*(F(3,2)*L+20)>2*log(174)[1]+2*(4+336*400)*log(2)[1]
for n5 in range(5):
    assert any((n5-3*t-u-8*t*m)%5==0
               for t in (1,-1) for u in (1,-1) for m in (1,-1))

print("prime-product log loss <=",F(weight,scale))
print("log ceilings [tourist,S1,S2,S3] (rounded upward in thousandths):",
      [-((-1000*v.numerator)//v.denominator) for v in (p,a,b,c)])
print("guarantee exponent:",3*L//2+20)
