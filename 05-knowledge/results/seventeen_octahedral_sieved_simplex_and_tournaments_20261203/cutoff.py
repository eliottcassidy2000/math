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

P=(2,3,5,7,11,13,17)
alpha=F(1)
beta=F(1)
betasum=F(1)
g4=g8=F(1)
for p0 in P:
    x=F(1,p0)
    alpha*=1-x
    beta*=1+x
    betasum+=log(p0)[1]/(p0+1)
    v=(1+x)/(1-x)**3
    g4*=v*(1-x)**4
    g8*=(2*v-1)*(1-x)**8
    if p0==13:
        g4_13,g8_13=g4,g8
assert beta*betasum/alpha<49
assert 8*49*F(16,3)+log(4)[1]<2200
assert g8<F(513,50000) and g4<F(77,125)

L=6020000
tau=F(1,26493)
eps=F(1,6000000)
C=12*eps/(11*F(22,7))
gap=(1-F(1,11422))*(F(1,2)+tau)-F(1,2)+eps
eta=tau-eps-F(1,10**6)
psi=F(1,160)-eps
assert gap<0
assert eta>F(9,L+2200) and psi>F(6,L+12)
assert tau*L>3
assert 23*log(2)[1]+log(6)[1]/2-5*log(3)[0]<F(1135,100)
assert 71*log(2)[1]+log(6)[1]/2-18*log(3)[0]<F(3034,100)
p=log(F(15*8127360)/C)[1]+gap*L
a=log(96/C)[1]+F(7335,100)-log(factorial(8))[0]+log(F(513,50000))[1]+9*log(L+2200)[1]-eta*L
b=log(96/C)[1]+F(7634,100)-log(factorial(4))[0]+log(F(77,125))[1]+8*log(L+2200)[1]-eta*L
c=log(96/C)[1]+13667+6*log(L+12)[1]-psi*L
assert p<-F(2,100) and a<-F(31,100) and b<-F(14,10) and c<-10
def exp_lower(x):
    return sum((x**j/factorial(j) for j in range(17)),F(0))
assert 1/exp_lower(F(31,100))+1/exp_lower(F(14,10))+1/exp_lower(F(10))<1
assert sum((F(5)**j/factorial(j) for j in range(10)),F(0))>100
assert F(100,103)+F(1,100)+F(1,10000)<1

a13=log(96/C)[0]+F(7335,100)-log(factorial(8))[1]+log(g8_13)[0]+9*log(L+2200)[0]-eta*L
b13=log(96/C)[0]+F(7634,100)-log(factorial(4))[1]+log(g4_13)[0]+8*log(L+2200)[0]-eta*L
assert -2<a13<0 and -2<b13<0
assert exp_lower(a13)+exp_lower(b13)>1  # Taylor polynomial of odd degree at a negative input
print("cutoff at 13 fails this fixed majorant; cutoff at 17 passes")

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
