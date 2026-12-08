from fractions import Fraction as Q
from itertools import product
from math import comb

F=[0,1]
for _ in range(40):F.append(F[-1]+F[-2])
codes=('00','010','10')
for n in range(3,17):
    words=[''.join(p) for p in product('01',repeat=n) if '11' not in ''.join(p)]
    assert [sum(w.startswith(c) for w in words) for c in codes]==[F[n],F[n-1],F[n]]
    def val(w): return sum(F[n+1-j] for j,b in enumerate(w) if b=='1')
    assert [val(w) for w in words]==list(range(F[n+2]))
    for w in words:
        z=w
        while (c:=next((b for b in codes if z.startswith(b)),None)) is not None:z=z[len(c):]
        assert z in ('','0','1','01')
def dyad(x):
    assert x>0
    k=Q(1)
    while x<k:k/=4
    while x>=4*k:k*=4
    return x-Q(2,3)*k if x<=2*k else Q(4,3)*k
for i in range(1,200):
    x=Q(i,43)
    assert dyad(x)+dyad(2*x)/2==x
    assert dyad(4*x)==4*dyad(x)
# Rational, all-order exact identities for the conductance transducer.
for m in range(3,31):
    r=Q(F[m],F[m-1])
    a,b=Q(F[m],F[m+2]),Q(F[m-1],F[m+2])
    assert 2*a+b==1
    w=-1/(2/a+1/b)
    assert a*b*a + a*b*w + a*a*w + b*a*w==0
    N=Q(1,2)*(2/a+1/b)-3
    assert N==r+1/r-Q(1,2)
    assert N!=4
# Formal golden-field check: phi²=phi+1.
def M(u,v):
    a,b=u;c,d=v
    return a*c+b*d,a*d+b*c+b*d
assert M((-1,1),(-1,1))==(2,-1) # phi^-2
assert M((2,-1),(-1,1))==(-3,2) # phi^-3
A,B=(2,-1),(-3,2)
assert (2*A[0]+B[0],2*A[1]+B[1])==(1,0)
assert M((3,4),(7,-4))==(5,0) # exact golden parent correction
print("Verified all marked finite Zeckendorf blocks through width 16 and dyadic and fruit identities.")

def unit(n):
    ans=0
    for i in range(18,1,-1):
        if F[i]<=n:n-=F[i]; ans|=(i==2)
    return ans
u=[unit(n) for n in range(F[15])]
assert all(not (x and y) for x,y in zip(u,u[1:]))
assert [n for n in range(2,40) if not(u[n-1] or u[n-2])][:6]==[4,9,12,17,22,25]
for m in range(2,13):
    assert sum(u[:F[m+2]])==F[m]
print("Verified the zero-slot event sequence and its Fibonacci prefix counts.")
