# The sextic's (4,8) gap shape never kills a septic

The [width-4096 proof](https://github.com/eliottcassidy2000/math/blob/c2065b057417893a674bb513803911fdeee1fd51/research/gilbreath-four-missing-blocks-exact-sextic-onset-4096.md) finds the residue 256 or 768 for all surviving candidates. For the four-missing-block shape {a,a+4,a+8,a+12} this obstruction is **independent of width**, whenever the number b of full-bank pair slots is divisible by 16. This includes the shape in the known sextic witness and all the width-4096 sextic candidates, but not all shapes that may become possible at greater widths.

Use q=−2a−12 and the doubled centered coordinates of that proof. Let a=2h+e, b=16n. The four excluded pair indices are h,h+2,h+4,h+6 and the four lone partners have coordinates −10−4e+8j (j=0,1,2,3), directly from c(i)=2i+q. Their signs have two plus and two minus. For clarity the pair of plus indices is encoded by its bit mask m in {3,5,6,9,10,12}.

The first three signed moment equations force r,S,Q as in the cited proof. After these are substituted, the numerator K of 1024 times the required cubic index sum is a polynomial in h,n of total degree at most four with rational coefficients. If the quartic moment vanished, K would be divisible by 1024. Direct substitution has the following stronger obstruction:
- m=5 or 10: 2Q is odd, impossible already at the sextic.
- m=3,6,9,12: K≡256+512e mod 1024, impossible at the septic.

Here is a short exact certificate of the symbolic congruences; it needs only the 15 sample points in a degree-four Newton simplex for each mask and parity. A rational polynomial of total degree at most four has finite Newton expansion in binom(h,i)binom(n,j), i+j≤4. If all its values on the nonnegative simplex h+n≤4 are multiples of an integer M, the finite differences forming its Newton coefficients are likewise multiples of M. This proves the congruence on the entire integer lattice, not just a residue scan.

```python
from fractions import Fraction as F
def ledger(h,n,e,m):
 a=2*h+e; b=16*n
 q=-2*a-12; c=lambda i: 2*i+q
 Z=[a,a+4,a+8,a+12]; E=[h,h+2,h+4,h+6]
 lone=[i^1 for i in Z]
 L=lambda k:sum((1 if m>>j&1 else -1)*c(i)**k for j,i in enumerate(lone))
 t=b-4
 s=b*(b-1)//2-sum(E)
 w=b*(b-1)*(2*b-1)//6-sum(j*j for j in E)
 v=(b*(b-1)//2)**2-sum(j**3 for j in E)
 d2=4*q+4; d3=6*q*q+12*q+8
 d4=8*q**3+24*q*q+32*q+16; e4=96*q*q+192*q+128
 G2=16*s+d2*t
 G3=96*w+48*(q+1)*s+d3*t
 G4=512*v+384*(q+1)*w+e4*s+d4*t
 goal=sum(sign*c(i)**4 for sign,i in zip((1,-1,-1,1),Z))+64
 r=F(2*t+L(1)-512,4)
 S=F(G2+L(2)-2*d2*r,32)
 Q=F(G3+L(3)-goal-2*d3*r-96*(q+1)*S,192)
 K=G4+L(4)-768*(q+1)*Q-2*e4*S-2*d4*r
 return 2*Q,K
for e in (0,1):
 for m in (3,5,6,9,10,12):
  for h in range(5):
   for n in range(5-h):
    Q2,K=ledger(h,n,e,m)
    if m in (5,10): assert Q2%2==1
    else: assert K%1024==256+512*e
```

The value at n=0 is just a polynomial evaluation, not a physical row, and all integer-rung values with the four blocks inside the board are covered by the certificate. The obstruction is for frozen polynomial probes only.
