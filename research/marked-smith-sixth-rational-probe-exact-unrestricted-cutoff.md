# The sixth rational-probe threshold is 14 at probe 2, without symmetry

Let two equal-rank integer spectra agree in power sums of degrees 0 through 5 and have equal full reads at a reduced positive rational probe A/B≠1. Reflect exponents if necessary to make A>B>0. Write the translated nonzero difference as P=(Bx−A)Q. As in the [mass and sign-run bound](https://github.com/eliottcassidy2000/math/blob/e4e767a75d9b201edd42c4eee2410cb07b49ef9b/research/marked-smith-rational-probe-with-known-moments-sharp-rank.md), Q has a zero of order at least six at 1, its positive and negative coefficient masses both equal T≥6, and
```
unmatched rank ≥ (A−B)T + B Σ |q_j|,
```
where the sum is over the last position of each contiguous nonzero constant-sign run. There are at least seven runs. I show that T=6 with exactly seven runs ending in unit coefficients is impossible. Therefore the rank is at least
```
6A + B + min(A−B,B).
```
The [rank witness with a reciprocal quotient](https://github.com/eliottcassidy2000/math/blob/cdbe8b0d19447b9d0053c782def239cd1ff7d0b1/research/marked_smith_known_moments_symmetric_quotient_sixth_cutoff_20261215.md) has rank 6A+2B. Consequently the unrestricted cutoff is 6A+2B whenever A≥2B, in particular **14 at probe 2**.

## Seven runs force five adjacent pairs

If T=6, the two sides of Q are disjoint multisets of six integers matching their first five power sums. The two monic sextics F and G with these roots differ by a nonzero constant, by Newton identities. Their common derivative has five simple real roots. Indeed by Rolle with multiplicities its ordered roots interlace either ordered sextuple, and consecutive equal derivative roots would force the intervening root in both sextuples, contradicting disjointness.

On each of the six monotonic branches of F there is one root of each level, counting a root at the common boundary of two branches on both branches. The two level roots reverse order from branch to branch. Concatenating these branch pairs, the signs, up to negating them, are therefore
```
+ | -- | ++ | -- | ++ | -- | + .
```
This accounts for multiplicities even at critical points: a repeated root is a doubled entry in a two-entry block. If there are exactly seven contiguous sign runs on the integer coefficient positions, each double block must occupy either one doubled position or two adjacent positions. The doubled case would end its run with coefficient of magnitude two, so under unit-end saturation all five double blocks are consecutive pairs.

## The consecutive pairs force a Pell obstruction

Write the three negative pairs as c_i,c_i+1 and the two positive inner pairs as alpha,alpha+1 and beta,beta+1. Set f(z)=∏(z−c_i), so G(z)=f(z)f(z−1). At a positive pair start z, the constancy of G on roots of F gives G(z)=G(z+1). Disjointness makes f(z) nonzero, so f(z−1)=f(z+1). Expanding the cubic gives
```
3z² − 2(c_1+c_2+c_3)z + (c_1c_2+c_1c_3+c_2c_3) + 1 = 0.
```
Its distinct roots are alpha and beta. Vieta implies that 3 divides the sum of the c_i. Translate all positions by their integral mean, so the two pair starts are now ±t with t a positive integer. In the new coordinates,
```
f(z) = z³ − (3t²+1)z − C.
```
In particular f(t)=−C−U, f(t−1)=−C−U+3t, f(−t)=−C+U, and f(−t−1)=−C+U−3t, where U=2t³+t. Both t and −t are roots of F. Hence
```
0 = G(t)−G(−t) = 2Ct(4t²−1),
```
and C=0. The three negative starts are now −s,0,s, with s²−3t²=1.

The negative sextic is invariant under z↦1−z, so F=G+constant is also invariant. The known positive pairs ±t,±t+1 (meaning each start ±t with its successor) are exchanged by reflection. Thus the two remaining positive roots are u,1−u for an integer u. Comparing second moments centered at 1/2 gives
```
(u−1/2)² + 2t² + 1/2 = 2s² + 3/4,
(2u−1)² = 16t² + 9.
```
For t≥2, the last expression is strictly between the squares of 4t and 4t+1. For t=1, Pell forces s=2, and the positive inner pairs overlap the negative roots. Both are impossible. This excludes the minimum without requiring either Q or P to have been symmetric.

## Sharp example at 2

As positive quotient exponents take {-11,-6,-5,5,6,11}, and as negative take {-10,-9,-1,1,9,10}. Their common second and fourth moments are 364 and 33124, and odd moments vanish. Multiplying their difference by x−2 gives positive and negative masses both 14. Translation removes negative exponents if desired. The threshold concerns one exact numerical spectrum read with known moments and does not identify a marked order or the actual Project 11 quotient.
