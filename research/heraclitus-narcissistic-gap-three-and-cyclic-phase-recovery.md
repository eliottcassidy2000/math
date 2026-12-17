# Narcissistic counts, the unique multidigit gap-three pair, and phase recovery

The requested list is a census by **base**, not a list of the narcissistic integers in any one base. [Dik Winter’s positive tables](https://www.deimel.org/rec_math/dik2.htm), indexed by [OEIS A068072](https://oeis.org/A068072), give one correction: base 15 has 202 positives (203 if zero is included). Zero would add one at *every* base under that convention. The earlier [radix-carry and tournament dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) already gives histogram enumeration and the exact radix-invariant mean on the separate tournament model. Here are an offset result and a phase test that are different from those old counts.

## Exactly one multidigit pair at offset three, across every radix

A positive k-digit integer N is fixed when its positional value equals F(N)=sum of its digits to the power k. For two k-digit fixed points differing by h, the **necessary marked equation** is F(N+h)−F(N)=h. Suppose 2≤h<b. With no carry, changing the last digit adds at least h^k>h for k≥2. With a carry, let the last digit be b−r where 1≤r≤h, the new last digit h−r, and let t be the number of intervening b−1 digits reset by the carry before the digit a is incremented. If t≥1, the gain (a+1)^k−a^k is at most (b−1)^k, entirely spent on the reset digits; the last-digit change is negative. Therefore the carry must stop in the tens position. The exact surviving equation is
```
(a+1)^k − a^k = (b−r)^k − (h−r)^k + h,  0≤a≤b−2.
```
There is no cross-length solution for h∈{2,3} and b≥4: the larger number would be b^k+d with 0≤d≤h−1, whose score is 1+d^(k+1)<b^k+d (check k=1 directly; for k≥2 use 1+2^(k+1)<4^k).

**Gap two (for comparison).** For r=1 there is no solution: even the largest possible gain subtracts (b−2)^k rather than the required subtraction of 1 plus addition of 2. For r=2, necessarily a=b−2=u. Then (u+1)^k−2u^k=2. Parity forces u odd. For even k≥4, u^k+1 has 2-adic valuation one, while the equation would give valuation at least k−1. For odd k≥3, v₂(u^k+1)=v₂(u+1), so the equation would force (k−1)v₂(u+1)=1. At k=2 the equation is (u−1)²=0, giving only b=3 and lower suffix 11_3, which is 4 rather than its digit score 2. Thus no two multidigit fixed points differ by two. For b=2, 1 is the only positive fixed point.

**Gap three (new).** For b≥4 and h=3, r=1 is impossible since the maximal gain excludes (b−2)^k≥2^k, while the required gain excludes only 2^k−3. For r=2 the equation is the gap-two equation above at a=b−2, and its only solution has b=3. For r=3 put u=b−3. The incremented digit can only be a=u or a=u+1, because the gain must exceed u^k.

- For a=u, the equation is (u+1)^k−2u^k=3. It requires u even by parity and u divides 2 by reduction modulo u. At u=2 it fails for k=2, and for k≥3 the difference is at least 11 and increasing.
- For a=u+1, the equation is (u+2)^k−(u+1)^k−u^k=3. Again u is even. For k≥3 reduction modulo 8 forces k odd, and reduction modulo u+1 then gives 2≡3, impossible. At k=2 it gives u=2, b=5, but the lower word 32_5 is 17 and its score is 13.

In base 3, adding three leaves the units unchanged and increments the tens. Any carry beyond that increment contributes a reset term killing its positive gain. The only possible gain of three is 2²−1² at k=2. Checking 10_3,11_3,12_3 leaves only **12_3→22_3**, or **5→8**, since 1²+2²=5 and 2²+2²=8. No cross-length pair is multidigit on both ends: for k≥2, 1+d^(k+1)<3^k+d for d=0,1,2. Thus (5,8) is the unique multidigit gap-three pair across all bases. The complete base-three positive list is 1,2,5,8,17, so the gap-three pairs touching a multidigit term there form 2→5→8.

This is a controlled **nontransfer** to primes: the digit model has exact global census and exact local gap exclusions, but the arithmetic that excludes offset two is a fixed suffix equation and a 2-adic valuation. The Hardy–Littlewood study needs the named two-site prime product, which is not determined by a census or by an unnamed marginal. A genuine new bound or equivalence there must preserve the exact offset, as the [marked near-diagonal reduction](https://github.com/eliottcassidy2000/math/blob/fbd1c6a01c8923ea53870a08efc9cc016ae23da6/research/hardy-littlewood-triangle-deficit-near-diagonal-square-blocks.md) does.

## Exact phase loss, and when a prime modulus cannot repair it

A k-place rotation of a nonconstant word acts on its value N as multiplication by b modulo M=b^k−1. Pad with zeros when needed. Its orbit size is ord_(M/gcd(M,N))(b). For any divisor q of M, the q-reports distinguish every rotation **iff**
```
ord_(q/gcd(q,N))(b) = ord_(M/gcd(M,N))(b).
```
The proof is cancellation of the common divisor in b^j N≡N modulo the relevant modulus. Modulus 1 has order 1 by convention here. All cyclic subword histograms at *every* length (and hence all symmetric digit moments) are identical across these rotations. But among the different rotations, at most one integer of length k can be narcissistic, since they have the same digit-power sum. With 153 in decimal, reduction mod 37 distinguishes 153,531,315; digit-sum residues do not. With 12_3=5, its rival rotation is 21_3=7. The only prime dividing 3²−1 is 2, and mod 2 both reports are 1. Mod 4 distinguishes them: this is a smallest prime-power repair, not a new prime mark. It parallels [fixed-log-window aliases](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md): the signed or ordered additional observation matters only if it actually separates the hidden phase. The two systems do not share a theorem about twin counts.

## Census crosswalk

“Beyond one digit” removes exactly b−1 obvious positive fixed points. The last column asks separately whether the *count itself*, interpreted as an integer, is a multidigit fixed point in another radix (possibly its census radix); testing bases 2 through N is complete because larger bases give trivial one-digit representations. Digits over 9 use letters.

| Base | Positive count | Beyond one digit | Factorization | Bases where this count is a multidigit fixed point |
|---:|---:|---:|---|---|
| 2 | 1 | 0 | unit | none |
| 3 | 5 | 3 | 5 | 3 (12) |
| 4 | 11 | 8 | 11 | none |
| 5 | 17 | 13 | 17 | 3 (122), 13 (14) |
| 6 | 30 | 25 | 2·3·5 | none |
| 7 | 59 | 53 | 59 | none |
| 8 | 62 | 55 | 2·31 | 4 (332) |
| 9 | 58 | 50 | 2·29 | 17 (37) |
| 10 | 88 | 79 | 2·2·2·11 | none |
| 11 | 134 | 124 | 2·67 | 7 (251) |
| 12 | 87 | 76 | 3·29 | none |
| 13 | 201 | 189 | 3·67 | none |
| 14 | 103 | 90 | 103 | none |
| 15 | 202 | 188 | 2·101 | none |
| 16 | 293 | 278 | 293 | 138 (2H) |

The typed 203 is instead 7·29, and has no multidigit fixed-point reading; it is the zero-included count only at base 15. Thus the correct beyond-one-digit counts in bases 13 and 15 are **189 and 188**, not two 189s. A few archive echoes with distinct mechanisms: 5 is the length of the degree-two diameter-two Moore cycle; 11 is the ternary Golay length; 17 is a Fermat prime; 30 counts icosahedral edges; 59 is the largest number not representable by nonnegative combinations of 7 and 11; 62 counts points plus hyperplanes of PG(4,2); 58=3²+7²; 88 independently counts self-converse tournaments on seven vertices in the [twisted orbit count](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/blue_black_euler_means_and_two_88s_20261205/README.md); 134 is a state of the old [base-nine fixed-exponent cube cycle](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/central_words_and_decimal_holes_20261209/DIGITS.md), not a base-nine narcissistic fixed point; 87=3·29 and 134=2·67, 201=3·67 explain the two 2:3 ratios (together with 58=2·29) by factoring only; 103 belongs to the archived 101,103,107,109 quartet; 202=2·101; and 293=17²+2² (or 2·138+17, matching the digit squares 2²+17²). These equalities organize comparisons, not a chain of implications.

One more true link to a prior technique: in a three-digit repdigit mm m the fixed-point equation is b²+b+1=3m². It forces b≡1 mod3. Writing b=(3x−1)/2 gives (2m)²−3x²=1 with x odd. By the elementary Pell equation, (2m)+x√3=(2+√3)^j with j odd; j=1 gives the invalid base 1, and j=3,5,7,… give bases 22,313,4366,… with all digits m within the valid range. This is a genuine Pell return from the digit equation; it is not the same Pell ratio used in the logarithmic two-window reduction.

The archive's base-2 through base-6 counts were independently confirmed again, and a BigInt multiset replay extended the check through base 7 (59 positives there). I used Winter's catalog rather than claiming a new exhaustive run at the higher bases.
