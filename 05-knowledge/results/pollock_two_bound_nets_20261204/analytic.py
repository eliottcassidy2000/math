
from fractions import Fraction as F
from math import factorial,isqrt

# Directed interval bounds, using only rational arithmetic.
def near_log(x):
    z=(x-1)/(x+1)
    l=2*sum(z**(2*j+1)/F(2*j+1) for j in range(28))
    return l,l+2*z**57/(57*(1-z*z))

log2=near_log(F(2))
def log(x):
    x=F(x)
    if x<1:
        l,u=log(1/x)
        return -u,-l
    j=0
    while x>=2:
        j+=1
        x/=2
    l,u=near_log(x)
    return l+j*log2[0],u+j*log2[1]

def high(x):return log(x)[1]
def low(x):return log(x)[0]
def ceil(x): return -(-x.numerator//x.denominator)

def prime_product(eps):
    # -log(1-1/p) <= (2p-1)/(2p(p-1)).
    # Up to the bound, round each positive contribution outward.
    n=100000;S=10**12
    prime=bytearray(b'\1')*(n+1);prime[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if prime[p]:prime[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    l2=F(69,100)
    assert log2[0]>l2
    assert F(2*n-1,2*n*(n-1))<2*eps*l2*(n.bit_length()-1)
    w=sum(max(0,ceil(S*(F(2*p-1,2*p*(p-1))-2*eps*l2*(p.bit_length()-1))))
          for p in range(3,n+1,2) if prime[p])
    assert F(w,S)<low(9)

D=2**49
tau=F(1,24000)
for xyz,V,q,w,gamma,L,eps in [
  ((29,33,49),80640,562275976961159,401008394157673,F(7443,10**7),625700,F(16,10**7)),
  ((33,37,41),76608,562242945414665,394518708825769,F(7808,10**7),595000,F(16,10**7)),
  ((19,23,31),15360,561305660849314,241476142923451,F(18174,10**7),350600,F(26,10**7)),
]:
    prime_product(eps)
    C=12*eps/(9*F(22,7))
    assert high(F(q,D))+gamma*high(5)<0
    bSlope=(1-gamma)*(F(1,2)+tau)-F(1,2)+eps
    eta=tau-eps-F(1,2000000)
    psi=F(17,256)-F(293,5000)-eps
    assert bSlope<0 and eta>F(10,L+12510) and psi>F(7,L+12)
    # Brady's Lemma 9: M^tau>8 sqrt(3)/3 (because tau L>3).
    assert tau*L>3
    b=high(F(6*V*D,w)/C)+bSlope*L
    A=high(96/C)
    terms=[
        high(2)+b,
        b+A+F(6873,100)-low(factorial(8))+high(F(836,100000)*F(61,100)*F(79,1000))+10*high(L+12510)-eta*L,
        b+A+F(7118,100)-2*low(factorial(4))+high(F(63,1000))+2*high(F(6084,10000))+9*high(L+12510)-eta*L,
        b+A+2901+7*high(L+12)-psi*L
    ]
    # When l<0, e^l < 1/(truncated Taylor for e^(-l)).
    assert all(x<0 for x in terms)
    assert sum(1/sum((-x)**j/factorial(j) for j in range(9)) for x in terms)<1
    print(xyz,'quaternion log cutoff',L,'octahedral log cutoff',3*L//2+20,
          'upper log terms (millis)',[ceil(1000*x) for x in terms])
