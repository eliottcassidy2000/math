# Twenty odd shortcuts: the sharp second-cooling double-square rival takes 29 inverses

Use the positive shortcut map at x=2^20u−1 with u≡1 mod4, and name the second cooling landing y=(3^20u−1)/4. The [forward factor criterion](https://github.com/eliottcassidy2000/math/blob/3918393c913f846595de0e002d14ca3f5ebdcd5f/research/collatz-second-cooling-square-chord-factor-criterion-and-density.md) certifies infinitely many square-chord lifts: D=2^22+3^20=3,490,978,705=5·9109·76649. Both the chord and proposed square rival in what follows use **the same u**.

**The sharp minimum is 29 inverses.** No smaller square source can freshly enter y in at most 28 inverses, but an explicit 29-step word works on infinitely many lifts. This is the next chord-eligible even run length after the [sharp 14-odd example](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md), not a statement about other landings. An ordinary smaller source still exists on every one of these lifts.

## Complete exclusion through 28

Freshness forces O first. In shifted height w=z+1, O acts by 2w/3 and E by 2w−1. After that first O, E is forced if the word continues, leaving w=3^19u. The one-move word is taller than x and cannot be the rival. If a suffix of length at most 26 uses b additional E moves, move all E to the end and pad with O to get the lower bound
```
 2^26·3^19 u / 3^(26−b) − (2^b−1).
```
These moves lower the formal endpoint; the padded O tail preserves positivity, and E followed by O gives a larger value than O followed by E. At b=4 this already exceeds 2^20u for all u≥1. The lower bound is increasing with b for 4≤b≤26 (successive difference is 2 times its positive linear term minus 2^b, and is positive already at b=4). So search b≤3. A suffix with no E is either too high or gives source 7 mod8 and hence cannot be square.

Write the shifted endpoint of a remaining word as (Au+C)/Q. Integrality demands gcd(A,Q)|C. To be smaller one needs Au+C<2^20 Q u; a nonnegative comparison at u=1 with nonnegative slope is impossible thereafter. Exactly 124 mixed words remain under these necessary screens. Eliminate u between 4c²=Du−5 and Q(z²+1)=Au+C. The two square roots c,z then satisfy
```
 4A c² − DQ z² = D(Q−C)−5A.
```
A fixed square-residue bank and the even valuation condition at any inert odd prime leave ten norms, at lengths 24, 26, 27 and 28. The exact generalized Pell solver finds nine empty. The sole remaining word is the length-27 `O E O^20 E O O E O`, with
```
 X² − 6,981,957,410 Y² = 1,277,362,661,710,
 X=16384c,  Y=9z.
```
This norm is not empty, but its two representatives reduce to (52,33) and (24,53) mod72. The norm-one unit reduces to (3,50). Allowing both signs of the second coordinate and an overall sign covers the full rays; each resulting orbit modulo72 has period12. On none are X≡0 mod8 and Y≡0 mod9 true simultaneously. In particular the needed 16384|X and 9|Y cannot occur. Testing the norm alone, or either of these small congruences separately, is insufficient for that word.

The [actual cooling Pell census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-live-cooling-square-rival-exhaustive-pell-orbit.md) motivates using all reduced rays; [short Pell reflection checks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) distinguish phase failure from norm failure; [capped fold boundary summaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-difference-word-boundary-summaries.md) remind why the bound is attached to this landing and this budget.

```python
from math import gcd,isqrt,prod
from sympy import factorint,primerange
from sympy.solvers.diophantine.diophantine import diop_DN
m,H=20,28
E,A0=2**m,3**(m-1)
D=4*E+3*A0
cap=max(b for b in range(H-1) if 2**(H-2)*A0 < (E+2**b-1)*3**(H-2-b))
assert cap==3
primes=list(primerange(5,252))
mods=[64,256,81,243,*primes,49,121,169,289,361,529,841,2809]
S={p:{i*i%p for i in range(p)} for p in mods}
count=0
norms=[]
def audit(A,C,Q,h,b):
 global count
 if C%gcd(A,Q):return
 if b and (A<E*Q or A+C<E*Q):
  count+=1
  a,d,n=4*A,D*Q,D*(Q-C)-5*A
  g=gcd(gcd(a,d),n);a,d,n=a//g,d//g,n//g
  for p in mods:
   if {(a*x)%p for x in S[p]}.isdisjoint({(n+d*y)%p for y in S[p]}):break
  else:
   for p in primes:
    if n%p or not a%p or not d%p:continue
    z,v=n,0
    while z%p==0:z//=p;v+=1
    if v%2 and d*pow(a,-1,p)%p not in S[p]:break
   else:
    t=1 if isqrt(a)**2==a else 2
    assert isqrt(t*a)**2==t*a
    K=int(prod(p**(j%2) for p,j in factorint(t*d).items()))
    norms.append((h+2,K,t*n,isqrt(t*a),isqrt(t*d//K)))
 if h==H-2:return
 audit(2*A,2*C,3*Q,h+1,b)
 if b<cap:audit(2*A,2*C-Q,Q,h+1,b+1)
audit(A0,0,1,0,0)
assert count==124 and len(norms)==10
live=[]
for h,K,N,a,b in sorted(norms):
 rows=diop_DN(K,N)
 if not rows:continue
 live.append((h,K,N))
 assert (h,K,N,a,b)==(27,6981957410,1277362661710,16384,9)
 U,V=map(int,diop_DN(K,1)[0])
 assert (U%72,V%72)==(3,50)
 assert {(int(x)%72,int(y)%72) for x,y in rows}=={(52,33),(24,53)}
 for x,y in rows:
  for sign in (1,-1):
   x0,y0=int(x)%72,(sign*int(y))%72
   z,u=x0,y0
   for j in range(12):
    assert z%8 or u%9
    z,u=(U*z+K*V*u)%72,(V*z+U*u)%72
   assert (z,u)==(x0,y0)
assert live==[(27,6981957410,1277362661710)]

```

## Attainment at 29

Read the reverse word `O E O^20 E E O O O E O`. It gives
```
 z² = (2^27 u−693)/243.
```
Its affine slope is strictly smaller than 2^20. Coupling it to the same chord gives
```
 X² − 20,945,872,230 Y² = 4,837,154,307,850,
 X=32768c, Y=9z.
```
Use the norm representative reducing to (211240,245109) modulo 294912 and multiply by the positive fundamental norm-one unit. That unit reduces to (279035,261042); the reduced ray has period 24576 and both divisibilities hold at exponent 494 mod 24576. Pick the simultaneous sign of the two coordinates so that X is positive. All sufficiently large exponents in that progression make both coordinates positive and give the required integer u=(4c²+5)/D, because the norm equation modulo D forces D|(4c²+5). As D≡1 mod4, u≡1 mod4 too. The rival equation comes from the very same u. All intermediate inverse divisions are legal: after j odd inverses the denominator is 3^j, and the next numerator is twice its old value plus a multiple of 3^j. A failed divisibility cannot be repaired by later steps. The first inverse is odd, unlike the original incoming cooling edge. No uniqueness claim about other length-29 words is needed for sharpness.

```python
K,N=20945872230,4837154307850
M=294912
U,V=map(int,diop_DN(K,1)[0])
assert (U%M,V%M)==(279035,261042)
X,Y=next((int(x),int(y)) for x,y in diop_DN(K,N)
         if (int(x)%M,int(y)%M)==(211240,245109))
x,y=X%M,Y%M
Z=[]
for j in range(24576):
 if x%32768==y%9==0:Z.append(j)
 x,y=(U*x+K*V*y)%M,(V*x+U*y)%M
assert (x,y)==(X%M,Y%M) and Z==[494]
```

## Exact cooling length and a checked full trajectory

On the same marked Pell ray, refine the modulus to 589824. Its representative still has residue (211240,245109), the unit reduces to (279035,555954), and the refined ray period is 49152. The phase 494 gives c odd and 25070 gives c even. Because 3^20 and D are both 1 mod16, the chord identity gives u≡9 mod16 when c is odd, and u≡5 mod8 when c is even. Thus the first phase has exactly three cooling halvings and the second **exactly two**. The sharp 29-step arm in this note enters the second cooling landing on both classes, in particular infinitely often at the terminal odd landing itself.

An exact integer replay on exponent 494 verified all 22 forward moves, the distinct incoming edges, the square chord and square rival, and every inverse step. Its positive seed is 18,967,239 bits long. The phase proof does not require printing this integer or approximating it by a decimal.

```python
M=589824
assert (X%M,Y%M)==(211240,245109)
assert (U%M,V%M)==(279035,555954)
x,y=X%M,Y%M
good=[]
for j in range(49152):
 if x%65536==y%9==0:good.append(j)
 x,y=((U%M)*x+K*(V%M)*y)%M,((V%M)*x+(U%M)*y)%M
assert (x,y)==(X%M,Y%M) and good==[25070]
```

## A four-state replacement for the mod-72 rejection

The length-27 candidate of norm (X²-6,981,957,410Y²=1,277,362,661,710) is already killed on its actual Pell rays by the **weaker requirement** (8|X, 3|Y). The norm-one unit coordinates are (3,2) mod24. The two reduced representatives are (4,9) and (0,5) mod24; taking the conjugate changes only the sign of the second coordinate. On either ray, modulo8 the transition preserves odd Y and toggles X between 4 and 0, since X advances to 3X+4Y. Modulo3 the transition swaps which coordinate is divisible by 3: X advances to Y and Y advances to 2X. There is exactly one divisible coordinate, by the norm congruence (X²+Y²=1) mod3. Both representatives start with (X=0) mod8 precisely when (Y) is a unit mod3, and the synchronous toggles preserve that opposite pairing. Conjugation and overall sign do not affect it. The period modulo24 is four instead of twelve modulo72 (and far below the full divisibility period).

This shrinks the **phase test after finding the reduced representatives**, not the norm classification or the bounded reverse-word search. In fact the bare norm passes even the original joint congruence: (X,Y)=(65536,5661) modulo147456 solves it with (16384|X, 9|Y). Thus replacing the marked orbit by the unmarked local norm would lose the obstruction.
