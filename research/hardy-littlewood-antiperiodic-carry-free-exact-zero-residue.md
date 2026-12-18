# Exact present and missing twin marks on the antiperiodic wheel

Let m=b^L+1, with b≥3 and 1≤R≤b−1. Take a length-2RL upper word using only digits 0 and 1, with exactly h ones. This is a complete-power-scale analogue of the [two-block repunit complement](https://github.com/eliottcassidy2000/abstract-structures/commit/290920d6a17c483d9b9136aedc2b5b0e6c239bff), but the test is equality of two column counts, not complementarity.

## Exact enumeration for every histogram

Partition the positions by their index mod 2L. Put x_j=# ones in the R copies of position j, and y_j=# ones in the R copies of j+L, for 0≤j<L. The upper block U is congruent to sum b^j(x_j−y_j) modulo m. Its absolute value is bounded by R(b^L−1)/(b−1)<m. Thus U≡0 iff this signed sum is zero as an integer. Reducing successively at the lowest digit, |x_j−y_j|≤R<b forces every x_j=y_j; no signed carry can fake a match.

The exact number of marked words is
```
[z^h] (sum_(i=0)^R binom(R,i)^2 z^(2i))^L.
```
In particular **every odd h misses the marked residue**. For even b, m is coprime to b−1 and this is not explained by the forced digit-sum coset. At central even weight h=RL, as L tends to infinity with R fixed, its probability under the fixed histogram is
```
(1+o(1)) sqrt(2(2R−1)/R) · (binom(2R,R)/4^R)^L.
```
To see this, each column-pair contributes a hypergeometric count i with weights binom(R,i)^2/binom(2R,R), mean R/2 and variance R^2/[4(2R−1)]. The lattice local central limit theorem at the center for L independent columns and Stirling for binom(2RL,RL) give the formula. For even b≥4 the ratio to the uniform marked probability 1/m grows exponentially: Cauchy gives binom(2R,R)/4^R≥1/(R+1), strict for R≥2; for R=1 the factor is 1/2.

## The same zero test is available with a fixed twin suffix

For base b divisible by 6, set t=L+2 and suffix S=6m−1. Take n=b^t U+S. Then n≡5 mod 6 and S+2<b^t, so the +2 operation leaves the upper word unchanged of necessity. Also m divides n+1 exactly when m divides U. Thus the even/odd histogram contrast survives on actual twin-candidate integers with both the +2 carry and the mod-6 wheel correct. The modulus m need not be prime, and neither marked integer n nor n+2 is certified prime. This is a precise integer obstruction for power-sized moduli, not a twin-prime estimate.

Compare the [antiperiodic Fourier and total-variation bound](https://github.com/eliottcassidy2000/math/commit/846a4ccd4bf7408f5fad1d007b92b21b4ba364f9), which lets R grow and uses no exact residue formula; compare also [three-block Mersenne central mixing](https://github.com/eliottcassidy2000/math/commit/fdcd18ba523eaf96c59b147b6d93878e8e44812d), where a different carry geometry removes the two-block zero defect.

## Two complementary wheels retain the complete folded histogram

Assume b is even, so m_+=b^L+1 and m_−=b^L−1 are coprime, and their product is M=b^(2L)−1. Keeping both residues is exactly keeping the full folded vector: let c_j be the number of ones at positions j mod 2L, for j=0,...,2L−1. Then
```
U mod M = sum c_j b^j mod M,    0≤c_j≤R<b.
```
The right side is a base-b expansion with no carries. At any nonextreme histogram 0<h<2RL it is strictly between 0 and M, so there is a bijection between realized CRT pairs and the c-vectors summing to h. Each vector has multiplicity product_j binom(R,c_j). In particular the exact support size is [z^h](1+z+...+z^R)^(2L) and the joint zero report never occurs, even at typical h where the one-wheel zero report can be exponentially overweighted.

These *two* zero tests can be placed on the actual mark offsets n+1 and n+3 with a fixed +2 suffix. If b is divisible by 6, choose S in [0,6M) by CRT with S≡−1 mod m_+, S≡−3 mod m_− and S≡5 mod 6. For t=2L+2, put n=b^t U+S. The carry is confined because S+2<b^t, and n≡5 mod 6. The two original mark conditions then read U≡0 at the two complementary wheels. This is an explicit joint hole not forced by the single-digit-sum coset. The full wheels in this construction are generally composite. At b=6 and L=1 they are the prime radices 7 and 5; this small fixture does not imply an asymptotic obstruction at prime radices. 

In particular choose b divisible by 6, L even, R=b/2 and h=(b−1)L. The two zero reports are each attainable on this **same** exact histogram. For the plus wheel, choose x_j=y_j with their common sum h/2; for the minus wheel, take x_j=R,y_j=R−1 at every j, giving total weighted sum b^L−1. Joint attainment is impossible by the folded-vector argument. This separates the two individual readouts from their merger, rather than merely repeating a one-wheel hole. [Exact single-wheel and suffix replay](hardy_littlewood_antiperiodic_zero_residue_check.js).

## A finite example with actual twin primes and two distinct prime-power radices

This joint-hole construction also has a small prime-specific instance with 9 and 7, not just two full composite wheels. Fix the 15-bit suffix S=23217 and use a six-bit variable upper field U with exactly three ones. Put n=32768 U+23217, so +2 never touches U. The equations 9∣n+1 and 7∣n+3 become U≡7 mod 9 and U≡6 mod 7, respectively. The joint CRT class is U=34 in [0,63], whose binary weight is **two**, not three. This rules out the joint report before asking about primality.

Each marginal is nevertheless attained by an actual twin pair in this same fiber:
```
U=25:  (842417,842419),   v_3(842418)=2.
U=13:  (449201,449203),   v_7(449204)=1.
```
All four prime assertions can be checked by trial division up to the square roots. In particular the example uses original valuation weights at two genuinely distinct primes, rather than a composite wheel renamed as a radix.

Ordinary Dickson would give arbitrarily large examples with this common suffix and this six-bit histogram: prepend the **same** binary prefix T to both, with T a multiple of 27·49, i.e. add 2^21·27·49·j to all four numbers. Both valuation gates and the missing CRT class are unchanged. The four linear forms are admissible: at 2, 3 and 7 their fixed constants are units; no other prime can be covered by four roots. For each j the two resulting starts have the same entire binary histogram as each other. The joint exclusion holds within the field/marked-prefix fiber just described, not for arbitrary permutations that are allowed to alter that common prefix.
