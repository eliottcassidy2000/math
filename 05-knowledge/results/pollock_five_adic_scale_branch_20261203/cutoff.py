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
 ((29,33,49),80640,562275976961159,401008394157673,F(7443,10**7),643000),
 ((33,37,41),76608,562242945414665,394518708825769,F(7808,10**7),612000),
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


for abc,lo,hi,x,y,K,L,residue in [
 ((29,33,49),311123,334856,28,65,72,643000,[0]),
 ((33,37,41),281171,351096,22,51,13,612000,[1,4])
]:
 a,b,c=abc
 r=a*b*c
 assert r%5!=0
 assert 3*lo>4*sum(i**3 for i in abc)+2*48**3+2*sum(abc)+48+12
 assert 3*hi<=4*sum(i**3 for i in abc)+12*a**3
 q=F(5**x,2**y)
 assert q>1 and q**3*lo<hi and q**K>2
 assert F(3,2)*L+20>log(hi)[1]+3*(log(5)[1]+(K*y+1)*log2[1])
 assert log(hi)[1]<20
 for u in residue:
    assert (2*u**3+u)*pow(3,-1,5)%5==u
    s=(-4*r*pow(3,-1,5)*(6*u*u+1))%5
    assert s in [1,4]
    for M in range(5):
        assert any((M+j*s)%5 in [1,4] for j in range(3))
 print(abc,"scale, slope, windows confirmed")
