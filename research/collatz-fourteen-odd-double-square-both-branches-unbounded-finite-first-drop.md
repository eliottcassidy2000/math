# Both cooling branches on the 14-odd double-square ray have unbounded finite first drops

On the [22-step square-rival ray](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md), the same seed carries a square chord at the second cooling and a smaller square rival there. [Littlewood's shadow](https://github.com/eliottcassidy2000/math/blob/66a86e5f81bde9781522497bac3a6fbe015a93e1/research/littlewood-collatz-fourteen-odd-pell-unbounded-first-drop-wait.md) gives unbounded waiting in the three-halving branch. The waiting is unbounded **in each of the two exact cooling branches separately**, and we can prescribe an eventual, finite first drop, including its residue modulo any specified power of two. This does not say that an arbitrary lift converges, or that its first drop is an actual square.

## Two bridges to the same 2-adic shadow

Write D=4848505 and c for the chord root, so u=(4c²+5)/D, seed n=2^14u−1. At the end of r initial cooling halvings the terminal height is t=(3^14u−1)/2^r. Solving for the chord root gives, 2-adically,
```
c² = 2^(r−2)(D/3^14)t + 2^14/3^14 − 1 .
```
The exact Pell phase allows every 2-adic residue of c modulo every finite power of two. For clarity, in the norm coordinates U=2048c, V=9 times the rival root, V is odd. The unit ε=a+b√14545515 in the original witness has v₂(a)=1 and b odd. On the allowed stride P=9216, the sqrt coefficient of ε^(P·2^j) has valuation 11+j (one first doubling adds two, and each subsequent doubling adds one; raising to the odd factor has no further effect). Its real coefficient is 1 mod four and differs from 1 by valuation 21+2j, by the norm-one identity. Hence applying that stride changes the j-th bit of c and preserves the lower bits, while retaining all original Pell phase conditions. Induction gives the asserted 2-adic freedom.

We use separate bridges, according to the desired terminal cooling length:
```
r   target t    shortcut bridge              end
2   -59         100010000                    -1
3    -3         100                          -1
```
For r=2 the right side of the chord equation at t=−59 has 2-adic valuation two and odd part 1 mod8: since D/3^14=1 mod2^16, it is congruent to −60 mod32. The same is true for every t≡−59 mod32. For r=3 the right side at t=−3 is 1 mod8, as it is for every t≡−3 mod4. These are sufficient conditions for a square root at every finite binary precision. The terminal vertices are odd, enforcing exactly r initial cooling halvings. The negative integers specify parity addresses only: the Pell lifts used in the theorem have positive seeds and positive forward heights.

For each bridge of length h with s odds, all its actual prefixes have leading ratio to n at least 3^(14+s)/2^(14+r+h)>1. This minimum is at the end: for r=2 the total is 3^16/2^25, and for r=3 it is 3^15/2^20. The initial run and cooling are likewise above n. Since the bridge maps its dyadic cylinder bijectively onto the full 2-adic line (odd slope numerator), after keeping enough of its negative shadow to preserve chord solvability we may append any prescribed finite parity word. In particular K odd steps after the bridge agree with the −1 shadow but come from positive heights and increase those heights.

## Prescribing a finite first drop

After the chosen K odd steps append J even steps, where J is the first positive integer satisfying
```
3^(14+s+K) < 2^(14+r+h+K+J).
```
The inequality before each preceding halving is strictly reversed (powers of 2 and 3 cannot be equal here). The cleared actual heights are affine functions of u with these leading signs. Taking a sufficiently large positive lift in the same Pell exponent class realizes the first drop at exactly **14+r+h+K+J**, not merely a lower bound on waiting. For K=10 this gives steps 42 and 40 in the two- and three-halving branches, respectively; for K=30 it gives 73 and 72. For K=0 the bridges allow steps 26 and 24, respectively. The root-selection conditions persist at the low precisions above: with the r=2 bridge its nine parity bits already pin the needed t mod32, and with r=3 the three bits pin t mod4.

More strongly, fix any residue R mod2^b for the first drop. The complete prescribed prefix (including the J halvings) maps its dyadic cylinder bijectively onto the line, so a refinement of t forces the drop to be R mod2^b. This refinement leaves the low-bit square-solvability gate intact. Choose a chord-root residue, then lift it along the same marked Pell progression to arbitrarily large exponents. No fixed finite dyadic nonsquare veto can therefore hold for first drops on this ray, even on either cooling branch separately. That does not rule out odd-prime obstructions or establish an actual square drop.

```python
from fractions import Fraction
T=lambda n: (3*n+1)//2 if n%2 else n//2
for r,t,w,examples in [(2,-59,"100010000",[26,42,73]),(3,-3,"100",[24,40,72])]:
    h=len(w); s=w.count("1")
    z=t; ratio=Fraction(3**14,2**(14+r)); low=ratio
    for bit in w:
        assert z%2==int(bit)
        z=T(z); ratio*=Fraction(3 if bit=="1" else 1,2)
        low=min(low,ratio)
    assert z==-1 and low==ratio and low>1
    for K,answer in zip([0,10,30],examples):
        J=1
        while 3**(14+s+K)>=2**(14+r+h+K+J):J+=1
        assert 14+r+h+K+J==answer
```

The distinction between a negative parity shadow and a positive orbit height is also used in the [negative-shadow odd budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/negative-shadow-odd-budget-and-aliquot-factor-order.md). Compare [first-join versus first-drop frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) and [Pell unit reflection constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md); both marks are retained at the same seed, without transferring a residue measured on the wrong side of the join.
