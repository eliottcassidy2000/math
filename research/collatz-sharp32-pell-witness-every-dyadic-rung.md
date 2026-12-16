# The sharp 32-step square joins work at every dyadic rung

The [sharp 32-step paired witness](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md) is not tied to k=7. **For every k≥7 there are infinitely many m≡1 mod 8 on which those same two words give both actual fresh square joins.** This does not extend to all m.

Use the affine chart and route replay in [the independent certificate](https://github.com/eliottcassidy2000/math/blob/e0abd939548e2763c7e5e361e63943fd8831bd82/research/collatz-shared-seed-square-joins-length32-exact-pell-witness.md): W=13404763112+13947137604 u, x²=2pu+C with p=14755320499 and C=28363034976. The second raw sum is a square whenever 3x²−2y²=10. Start the Pell recurrence at (x,y)=(2,−1) and use T(x,y)=(5x+4y,6x+5y).

## Dyadic orbit is onto the required branch

Write T²=I+M with M=[[48,40],[60,48]]. For r≥1,

    T^(2^r) − I = 2^(r−1) M U_r,   U_r ≡ I mod 2.

In fact U_1=I. Induct by squaring: U_(r+1)=U_r(I+2^(r−2) M U_r), an integral matrix congruent to I mod 2 even at r=1, because M is divisible by 4. The first row M/8 is (6,5). Every orbit state has x even and y odd; so a step of exponent 2^r changes x with exact valuation r+2. The same holds for an odd number of these jumps by summing, since each normalized change is odd. Consequently the even-exponent subsequence x_(2j) runs bijectively over x≡2 mod 8 modulo 2^a as j runs modulo 2^(a−3).

## Glue to the odd residue

The condition W≡2^(3k) mod 2^(3k+3) specifies u≡U_k modulo 2^(3k+1), since W's increment has valuation exactly 2. All k≥7 give U_k≡6 mod 16. Therefore R_k=C+2p U_k satisfies R_k≡4 mod 32. An odd square root of R_k/4 exists modulo every required power of 2, and one of its signs is 1 mod 4. Multiplying by 2 gives a desired x≡2 mod 8 for x²≡R_k mod 2^(3k+2). The bijective even orbit therefore selects an even exponent class modulo a power of 2.

The verified exponent E=5534265760547432 gives x≡12894582897 and y≡14723678896 mod p, so p divides x²−C. The Pell unit is the identity modulo p at exponent p−1, as checked by powering, and p−1 has valuation exactly one. Thus E mod (p−1) and the even dyadic exponent class always agree modulo their gcd of two, so CRT joins them on an infinite progression. Large positive exponents give u>1, where both smaller rivals and first-meeting conditions were verified in the earlier certificate. No bound on decimal size and no unproved distribution input is needed.

The recurrence also supplies a direct construction using one bit of exponent lift at a time; the following code checks all rungs 7 through 64. In particular the exponents it returns at k=7 and k=8 are 5534265760547432 and 63071044467884648.

```python
from math import gcd
p=14755320499; C=28363034976
W0=13404763112;Q=13947137604
P=p-1; E=5534265760547432
def mul(a,b,m):
 return ((a[0]*b[0]+6*a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
def normunit(e,m):
 a=(5,2);r=(1,0)
 while e:
  if e&1:r=mul(r,a,m)
  a=mul(a,a,m);e//=2
 return r
def xy(e,m):
 a,b=normunit(e,m)
 return ((2*a-2*b)%m,(6*b-a)%m)
assert normunit(P,p)==(1,0) and P%4==2
assert xy(E,p)==(12894582897,14723678896)
for k in range(7,65):
 t=3*k+3;M=2**(t-2)
 U=((2**(3*k-2)-W0//4)*pow(Q//4,-1,M))%M
 R=C+2*p*U
 assert R%32==4
 # Lift a root constrained to 1 mod 4; start with all roots mod 8 of that type.
 roots={1,5}
 for j in range(4,t-2):
  roots={v for a in roots for v in [a,a+2**(j-1)] if (v*v-R//4)%2**j==0}
 a=t-2; target=2*min(roots)  # only x mod 2^(t-2) is needed.
 n=0
 for j in range(4,a+1):
  if xy(n,2**j)[0]!=target%2**j:n+=2**(j-3)
  assert xy(n,2**j)[0]==target%2**j
 D=2**(a-2)
 assert gcd(P,D)==2 and n%2==0
 v=(n-E)//2*pow(P//2,-1,D//2)%(D//2); exponent=E+P*v
 assert exponent%D==n
 x,y=xy(exponent,2**(t-1))
 assert (x*x-C-2*p*U)%2**(t-1)==0
 assert xy(exponent,p)==xy(E,p)
 if k in (7,8,64):print(k,exponent)

```
