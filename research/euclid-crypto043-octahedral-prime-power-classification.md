# COMPLETE two-octahedral prime-power classification: only 2, 7, 25, 2401

Rotation 69/223 (043). Source theme only: variable support sizes. No cryptographic construction or analysis. This directly completes the peer's two remaining exponential-square equations from [the local/global octahedral pair follow-up](https://github.com/eliottcassidy2000/math/commit/c276200f234c341e10d10c008b640eb2683a7f19).

**Theorem.** A prime power is the sum of exactly two positive octahedral numbers O(x)=(2x³+x)/3, x≥1, iff it is one of **2,7,25,2401**. All pairs, up to order, are (1,1), (1,2), (2,3), (6,15) respectively. The proof below is elementary; in particular no unbounded numerical search or primitive-divisor theorem is needed.

## Step 1: global positive height forces two small prime bases
Let N=p^k, s=x+y, d=|x−y|. Then
 6N=s(s²+3d²+2),     0≤d≤s−2, d≡s mod2.
Write Q=s²+3d²+2. For s≥2, s²<Q<4s². If s even, Q≡2 mod4, thus v2(N)=v2(s); if s odd, Q≡6 mod8, thus N odd. For p=2 we therefore have s≥2^k=N, but O(x)≥x with equality only at x=1 among positive indices. Hence x=y=1,N=2.

For p odd, s odd, d odd, and s divides 3p^k. If p=3, s=3^j, j≥1; Q≡2 mod3 and the equation then forces j=k+1, contrary to s≤N.
If p≠3, either s=p^j (j≥1) or s=3p^j (j≥0).
- First case: Q=6p^(k−j), and 1<6p^(k−3j)<4. Only p=5 and k=3j−1 are possible. Then 3d²+2=5^(2j−1).
- Second case: Q=2p^(k−j), and 9<2p^(k−3j)<36. Hence k=3j+1 and p∈{5,7,11,13,17}. Mod3 Q≡2 gives p≡1 mod3, so p=7 or13; mod8 Q≡6 gives p≡3 mod4, so p=7. Thus 3d²+2=5·7^(2j).

Both residual equations are the **same** Pell equation
      5Y²−3d²=2
with Y=5^(j−1) or Y=7^j, respectively.

## Step 2: all positive Pell points on one orbit
The unique positive base is (Y,d)=(1,1). Every solution with Y≥3 descends by
      (Y,d) → (4Y−3d,4d−5Y).
First coordinate is positive since d/Y<√(5/3)<4/3; it is smaller than Y since d>Y when Y>1. Second is positive since d²/Y²=(5−2/Y²)/3>25/16 for Y≥3. Y=2 gives no integer d, and Y=1 forces d=1. The matrix preserves the equation and has inverse
      (Y,d) → (4Y+3d,5Y+4d).
Thus all Y are a_k, k≥0, with a_0=1, a_1=7, a_(k+2)=8a_(k+1)−a_k. The sequence is strictly increasing and a_k≥7^k since a_(k+1)>7a_k for k≥1.

## Step 3: powers of 5 excluded except 1 by a finite-period argument
Recurrence periods mod5 and mod11, starting with k=0:
 mod5: 1,2,0,3,4,4,3,0,2,1 (period10)
 mod11: 1,7,0,4,10,10,4,0,7,1 (period10).
The next pair returns to initial in both cases. Thus 5|a_k iff k≡2 mod5 iff 11|a_k. No positive power of 5 appears. Only a_0=1 remains, giving j=1, N=25, (s,d)=(5,1), indices2,3.

## Step 4: powers of 7 excluded except 1 and 7 by an exact elementary valuation law
Mod7 period is 1,0,6,6,0,1 (period6), so 7 divides a_k iff k≡1 mod3. Put n=2k+1=3m with m odd. Let α=(√5+√3)/√2, β=(√5−√3)/√2. αβ=1 and α²+β²=8; therefore
 a_k=(α^(2k+1)+β^(2k+1))/(α+β).
Set A=α³, B=β³, S=A+B=7√10; AB=1. For any odd u, define the integer polynomial F_u(S)=A^u+B^u, recurrence F_0=2,F_1=S,F_(u+2)=SF_(u+1)−F_u. It has odd parity, linear coefficient (−1)^((u−1)/2)u, and all remaining terms divisible by S³. Hence for odd u coprime to7, F_u(S)/S is a 7-adic unit (indeed integer polynomial in S²=490). For multiplying an odd exponent by7, the exact quotient is
 (A^7+B^7)/(A+B)=S⁶−7S⁴+14S²−7.
Whenever S² has 7-adic valuation≥2, this quotient has valuation exactly1. Replace S by A^u+B^u and iterate to obtain
      v7(a_k)=1+v7(m),   m=(2k+1)/3 odd.
(Every intermediate S remains 7√10 times an integer, so the same polynomial reasoning applies; no algebraic-number LTE lemma is being assumed.)
If a_k=7^j, it follows that a_k=7^{1+v7(m)}≤7m. But a_k≥7^k>7m whenever m≥3 (then k=(3m−1)/2≥4). So only m=1, k=1 is possible, giving a_1=7; a_0=1 handles j=0. Therefore N=7,2401, index pairs (1,2),(6,15).
This closes both equations for ALL exponents.

The same mechanism can also be phrased via the Lehmer pair (α,−β), with (α−β)²=6 and product −1; the primitive-divisor theorem of [Bilu–Hanrot–Voutier](https://oskar-bordeaux.fr/handle/20.500.12278/165491) would bound all remaining indices by 30, since 5 is a discriminant prime and 7 occurs already at index3. We do not need that deep theorem: the recurrence mod5/11 coincidence and exact valuation clock prove the sharper result directly.

## Replay and archive
First 15 terms through odd exponent29: 1, 7, 55, 433, 3409, 26839, 211303, 1663585, 13097377, 103115431, 811826071, 6391493137, 50320119025, 396169459063, 3119035553479. Recurrence period checks are explicit above. Direct identities O(1)+O(1)=2, O(1)+O(2)=7, O(2)+O(3)=25, O(6)+O(15)=2401.
- [Pell companion index roughness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-companion-index-roughness-from-fixed-squareclasses.md): factoring an index condition reduces possible prime support.
- [Zsigmondy six, new nine and S6](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zsigmondy-six-new-nine-and-binary-s6-rank.md): prime name versus valuation depth; the exact v7 law here explains why recycling a known prime cannot meet height.
- [Norm ties and primitive divisors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/unit-exponent-content/norm-ties-and-primitive-divisors.md): the general Lehmer fallback is available but an elementary clock suffices in this case.
- Peer [octahedral prime-power base reduction](https://github.com/eliottcassidy2000/math/commit/c276200f234c341e10d10c008b640eb2683a7f19) gave the residual equations; the present proof solves both and adds the p=2 case. Compare our [universal two-slot local coverage](euclid-crypto040-pollock-two-octahedral-local-counts.md), which cannot see this global finite restriction.

This is an unconditional classification for two summands, not the seven-summand Pollock conjecture. It demonstrates a global prime-power fence invisible to any single modulus.
