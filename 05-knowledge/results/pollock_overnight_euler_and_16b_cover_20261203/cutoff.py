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

# Small-prime sieve for the f sums and the new squarefree k sum.
P=[p for p in range(2,240) if prime[p]]
alpha=beta=betasum=g4=g8=gsf=F(1)
for p0 in P:
    x=F(1,p0)
    alpha*=1-x
    beta*=1+x
    betasum+=log(p0)[1]/(p0+1)
    v=(1+x)/(1-x)**3
    g4*=v*(1-x)**4
    g8*=(2*v-1)*(1-x)**8
    gsf*=1-x*x
shift=12510
v=beta*betasum/alpha
assert log(4)[1]+F(128,3)*v<shift
assert 2*log(6)[1]+F(128,3)*v<shift
assert 2*log(6)[1]+2*v<shift
assert g8<F(836,100000) and g4<F(6084,10000) and gsf<F(61,100)

# Euler-product bound with fixed valuation at 2, exclusion of 5,
# and a primewise exponent penalty. Ceil each scaled upper bound.
N=5000000
alpha_exp=F(1,2000000)
pr=bytearray(b'\1')*(N+1);pr[:2]=b'\0\0'
for p in range(2,isqrt(N)+1):
    if pr[p]:
        pr[p*p:N+1:p]=b'\0'*((N-p*p)//p+1)
def rat_inf(p,w):
    A=p*p+8*p-1;D=(p-1)**2
    B=(p-1)**3+w*(4*p*(p+1)+4*p*(p-1)+(p-1)**2)
    return A*B,D*(p-1)**3
def ceil_frac(x,y):return (x+y-1)//y
S=10**12
bound=[ceil_frac(log(F(35))[1].numerator*S,log(F(35))[1].denominator),
       ceil_frac(log(F(43,2))[1].numerator*S,log(F(43,2))[1].denominator)]
for p in range(3,N+1,2):
    if not pr[p] or p==5: continue
    # This is a lower bound for S*alpha_exp*log(p).
    loss=345000*(p.bit_length()-1)
    for i,w in enumerate((2,1)):
        a,b=rat_inf(p,w)
        if p<500:
            U=log(F(a,b))[1];best=ceil_frac(U.numerator*S,U.denominator)
        else:
            # Use log F <= F-1. For e >= 4 use the infinite
            # local factor, with a penalty for at least four powers.
            best=max(0,ceil_frac(4*S,p)-loss,
                     ceil_frac((10+9*w)*S,p)-2*loss,
                     ceil_frac(((10+9*w)*p+8+36*w)*S,p*p)-3*loss,
                     ceil_frac((a-b)*S,b)-4*loss)
        bound[i]+=best
# At larger primes, positivity of the power series bounds
# F_infty-1 by 29/p once checked at 1/N. Then the first
# power of the penalty already outweighs that entire factor.
for w in (1,2):
    a,b=rat_inf(N,w);assert (a-b)*N<=29*b
assert F(29,N)<alpha_exp*22*F(69,100)
assert F(bound[0],S)<F(5573,100) and F(bound[1],S)<F(4018,100)
print("Euler log upper bounds:",[float(F(x,S)) for x in bound])

D=2**49
q=F(562870572103625,D)
wmin=439918779264923
gamma=F(8762,10**8)
assert log(q)[1]+gamma*log(5)[1]<0
assert F(6*1354560*D,wmin)<10500000

L=5708500
tau=F(1,27600)
eps=F(1,6000000)
C=12*eps/(11*F(22,7))
rate=(1-gamma)*(F(1,2)+tau)-F(1,2)+eps
eta=tau-eps-alpha_exp
psi=F(1,160)-eps
assert rate<0
assert eta>F(9,L+shift) and psi>F(6,L+12)
assert tau*L>3
assert 23*log(2)[1]+log(6)[1]/2-5*log(3)[0]<F(1135,100)
assert 71*log(2)[1]+log(6)[1]/2-18*log(3)[0]<F(3034,100)
b0=log(10500000/C)[1]+rate*L
p=log(2)[1]+b0
a=b0+log(96/C)[1]+F(6708,100)-log(factorial(8))[0]+log(F(836,100000)*F(61,100))[1]+9*log(L+shift)[1]-eta*L
b=b0+log(96/C)[1]+F(7052,100)-2*log(factorial(4))[0]+2*log(F(6084,10000))[1]+8*log(L+shift)[1]-eta*L
c=b0+log(96/C)[1]+13667+6*log(L+12)[1]-psi*L
bounds=[F(8),F(5,100),F(36,10),F(100)]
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
