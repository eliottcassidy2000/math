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


# q and min comparison-vector weight check from forms_graph.js.
D=2**49
configs=[
  ((57,77,97),139,141,752640,562808040173489,417764713197128,F(15665,10**8), 3350000),
  ((69,77,109),151,159,1013760,562843247467151,442127377107856,F(11778,10**8), 4530000),
]
tau=F(1,24000)
eps=F(1,5000000)
C=12*eps/(11*F(22,7))
K0=F(16,3)**13
bt=F(3,16)
assert log(16*K0*F(5,2)*bt**8)[1]<13
assert log(8*K0*K0*F(5,2)*(bt**8)/16)[1]<31
# Error prefix for F^2 X^beta (ignore powers <1 for safety).
assert log(2*K0*K0*4*6)[1]<48
# Use the dividend-sum bound exp(13634) M^(1/40) from Brady.
for abc,lo,hi,V,q,wmin,gamma,L in configs:
    assert log(F(q,D))[1]+gamma*log(5)[1]<0
    assert F(6*V*D,wmin)<8000000
    rate=(1-gamma)*(F(1,2)+tau)-F(1,2)+eps
    eta=tau-eps-alpha_exp
    psi=F(1,160)-eps
    assert rate<0 and eta>F(10,L+shift) and psi>F(7,L+12)
    assert tau*L>3
    b0=log(8000000/C)[1]+rate*L
    logs=[log(2)[1]+b0,
          b0+log(96/C)[1]+F(6873,100)-log(factorial(8))[0]+log(F(836,100000)*F(61,100))[1]+10*log(L+shift)[1]-eta*L,
          b0+log(96/C)[1]+F(7118,100)-2*log(factorial(4))[0]+2*log(F(6084,10000))[1]+9*log(L+shift)[1]-eta*L,
          b0+log(96/C)[1]+13682+7*log(L+12)[1]-psi*L]
    print(abc,"log ceilings in thousandths:",[-((-1000*v.numerator)//v.denominator) for v in logs])
    assert all(x < -1 for x in logs)
    # In practice the tourist and error terms are much smaller.
    assert logs[0]<-8 and logs[3]<-8
    assert F(2,1)/(1+1+F(1,2))+F(2,1)/(1+8+32)<1

    r=abc[0]*abc[1]*abc[2]
    K=F(4,3)*sum(a**3 for a in abc)
    assert lo**3>K+F(2,3)*96**3+4+F(2,3)*sum(abc)+32
    assert hi**3<K+4*abc[0]**3
    assert 20*F(2,3)>2*log(hi)[1]
    assert F(2,3)*(F(3,2)*L+20)>2*log(hi)[1]+2*(4+336*400)*log(2)[1]
    ratio=F(3**212,2**336)
    assert F(1008,1000)<ratio<F(hi,lo)
    assert F(1008,1000)**400>16
    assert 3**212%5==2**336%5==1
    O=lambda a:(2*a**3+a)//3
    for n in (range(1,5) if abc[0]==57 else [0]):
        for t in range(1,5):
            allowed=[j for j in range(5) if
                (r*(n-2*sum(O(a*t) for a in abc)-O(48*t*j)))%5 in ((4*t)%5,(-4*t)%5)]
            if not allowed:continue
            if max(y-x for x,y in zip(allowed,allowed[1:]+[allowed[0]+5]))<=2:
                print("residue",n,"T mod 5",t,"allowed",allowed)
                break
        else:raise AssertionError(n)
    print("cutoff exponent",3*L//2+20)
