
from fractions import Fraction as F
p0=10**11
assert F(9,64)-F(2,p0)>F(14,100)
assert F(99,100)*F(14,100)**2>F(1,52)
assert 2*316228+10<p0//100 # p - 2sqrt(p) - 10 >= .99p at p0 and above
assert 9<316227
assert 316227>52*7*28**2
assert F(101,100)**3<F(8,7)
assert F(1,25*25**2)<F(1,100)
# ln(p0)<26 (by exp(26/11)>10), and sqrt(p0)>316227.
from math import factorial
assert sum(F(26,11)**i/factorial(i) for i in range(11))>10
assert sum(F(25,11)**i/factorial(i) for i in range(17))+F(1,10000)<10
assert F(25,11)**17/factorial(17)/(1-F(25,11*18))<F(1,10000)
assert 316227**2<p0<316228**2
# Positivity and upper residual protection for both shape counts.
assert (F(7,8)-F(1,2)-F(4,3)*F(5,8)**3)*p0**2>F(5,2)+F(4,6)*F(5,8)
assert F(7,32)>F(1,8)+F(1,3)*F(5,8)**3
assert F(1,3)*(F(1,16)**3*p0**2-F(1,16))>F(1,4)
assert F(1,12)+F(1,32)+F(18,17)**3/48<F(1,6)

def T(x): return (x**3-x)//6
def O(x): return (2*x**3+x)//3
def C(x): return x**3
def D(x): return x*(x+1)//2
for p in range(5,201,2):
 for x in range((p-1)//2):
  i=(p-1)//2-x
  assert T(i)+T(p-i)==(p**3-p)//24+p*D(x)
  assert O(i)+O(p-i)==(p**3+5*p)//6+4*p*D(x)
for L in [(1,19,23),(3,15,25)]:
 print(L,[sum(x**j for x in L) for j in range(1,4)],
       [(sign,sum(T((3*x+sign)//2) for x in L),sum(O((3*x+sign)//2) for x in L)) for sign in (+1,-1)])
for p in (17,19,23,29,31,37,41,43,47,53):
 if pow(13,(p-1)//2,p)!=p-1:continue
 u=(p+1)//2;N=(p**3-p)//12+T(u)+5*p
 if 5*32>=p*p: continue
 assert [s for s in range(1,p+1) if (T(s)-T(u))%p==0]==[u]
 assert N<T(p+1)
 assert all(D(a)+D(b)!=5 for a in range(5) for b in range(5))
 print("five-term equal-prime-wallet misses",p,N)
