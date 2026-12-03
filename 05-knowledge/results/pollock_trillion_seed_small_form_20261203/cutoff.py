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



import tailsieve
D=2**49
# Rigorous bound on the level sums, including endpoint 0.
assert F(1,2*12510)+1/(8*log(5)[0])<F(79,1000)
assert F(1,12510)+1/(10*log(5)[0])<F(63,1000)
K0=F(16,3)**13
assert log(2*K0*K0*4*6*F(13,10))[1]<49
assert F(13,10)**2*(1-F(6,16))>1
assert tailsieve.W<3100*tailsieve.J
eps=F(1,5000000)
tau=F(1,24000)
C=12*eps/(11*F(22,7))
configs=[
 ((57,77,97),752640,562808040173489,417764713197128,F(15665,10**8),3285000),
 ((69,77,109),1013760,562843247467151,442127377107856,F(11778,10**8),4445000),
 ((19,23,27),17280,561471198144853,263118330287732,F(16342,10**7),375000),
]
for abc,V,q,wmin,gamma,L in configs:
    assert log(F(q,D))[1]+gamma*log(5)[1]<0
    assert F(6*V*D,wmin)<8000000
    rate=(1-gamma)*(F(1,2)+tau)-F(1,2)+eps
    eta=tau-eps-alpha_exp
    psi=F(17,256)-F(29,500)-eps
    assert rate<0 and eta>F(10,L+shift) and psi>F(7,L+12)
    assert tau*L>3
    b0=log(8000000/C)[1]+rate*L
    logs=[log(2)[1]+b0,
          b0+log(96/C)[1]+F(6873,100)-log(factorial(8))[0]+log(F(836,100000)*F(61,100)*F(79,1000))[1]+10*log(L+shift)[1]-eta*L,
          b0+log(96/C)[1]+F(7118,100)-2*log(factorial(4))[0]+log(F(63,1000))[1]+2*log(F(6084,10000))[1]+9*log(L+shift)[1]-eta*L,
          b0+log(96/C)[1]+3149+7*log(L+12)[1]-psi*L]
    print(abc, "log ceilings (thousandths)",[-((-1000*v.numerator)//v.denominator) for v in logs],"exponent",3*L//2+20)
    bd=(F(8),F(1,2),F(3),F(8))
    assert all(l<=-v for l,v in zip(logs,bd))
    assert sum(F(1,sum(v**j/factorial(j) for j in range(7))) for v in bd)<1

O=lambda x:(2*x*x*x+x)//3
R=19*23*27
G=4*(19**3+23**3+27**3)//3
lo,hi=73519,79047
assert lo>F(4,3)*(19**3+23**3+27**3)+F(2,3)*32**3+4+F(2,3)*(19+23+27)+F(32,3)
assert hi<F(4,3)*(19**3+23**3+27**3)+4*19**3
assert F(40,3)>F(2,3)*log(hi)[1]
for n,t in enumerate((2,2,4,1,3)):
    J=[j for j in range(5) if (R*(n-2*sum(O(a*t) for a in (19,23,27))-O(16*t*j)))%5 in ((4*t)%5,(-4*t)%5)]
    assert J and max(y-x for x,y in zip(J,J[1:]+[J[0]+5]))<=2
    print(n,t,J)
meshes=[(7,31,87,143),(13,40,148,228),(17,149,609,126),(19,105,446,124),
        (29,7,34,682),(37,172,896,154),(41,56,300,175),(47,101,561,297),
        (53,22,126,281),(59,34,200,406),(71,67,412,122),(89,143,926,134)]
bad=F(1)
mod=5; z=0
for p,x,y,K in meshes:
    assert p>=7 and all(p%d for d in range(2,isqrt(p)+1))
    ratio=F(p**x,2**y)
    assert 1<ratio and ratio**3<F(hi,lo)
    assert K*(x*log(p)[0]-y*log2[1])>4*log2[1]
    assert pow(p,x,5)==pow(2,y,5)
    assert F(562520,3)-F(1,3)*log(lo)[1]>(y*K+4)*log2[1]
    A={O(t)%p for t in range(p) if (6*t*t+1)%p!=0}
    print(p,len(A))
    bad*=F(p-len(A),p)
    r0=min(set(range(p))-A)
    z+=mod*((r0-z)*pow(mod,-1,p)%p);mod*=p
print("relative density not covered by fast branch",bad, float(bad))
print("explicit blind 0-mod-5 rail",z,mod)
