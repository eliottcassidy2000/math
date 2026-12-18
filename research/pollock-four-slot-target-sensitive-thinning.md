# A four-index cubic bank can thin to density above two thirds away from the opposite-pair targets

Fix a rational cubic with nonzero leading coefficient. At permitted primes depress it and use the prescribed first moment to subtract its linear/constant contributions. Write the resulting targets as S,J for the sums of indices and cubes. For every fixed density rho>2/3, there is a prime bound depending on rho such that a periodic bank of density at least rho represents both marked targets with four distinct positive indices modulo any product of powers of primes above that bound, **provided** that at each prime p of the target modulus,
```
C = {c mod p : c³+(S−c)³=J}
```
is empty. The condition is on the mod-p targets. If S is nonzero mod p it is equivalent to (4J−S³)/(3S) being a nonsquare, by writing c and S−c as (S±z)/2. If S=0 mod p it holds just when J is nonzero mod p. Apply this in the translated coordinate, also translating the bank, which does not change its density. No fixed positive-index window is asserted.

## Retain the two observed indices in the local law

Use the [optimal four-slot law](https://github.com/eliottcassidy2000/math/blob/53c4ebb648995c4ea0922e0f5cd1dca844cac968/research/pollock-four-slot-first-moment-optimal-crt-opposite-pair-repair.md). Under the no-opposite-pair hypothesis its donor is empty. The proof gives the full pair density operator K on normalized L² at distance O(p^−1/4) from the constant projection P: this is the quadratic-character Gram estimate, plus a uniformly O(p^−1/2) bounded reweighting and the rank-defect deletion. Exact uniform marginals make K fix constants and preserve mean-zero functions.

Pinning *two* coordinates in a lift leaves a full rank two-column minor unless the two unpinned coordinates u,v have u²=v² mod p. Since C is empty no solution contains an opposite pair: its complement would be a distinguished pair. Thus the exceptional case has u=v (including zero). For any first pin x, the second pin equals S−x−2u, and the cube equation is
```
x³ + (S−x−2u)³ + 2u³ = J.
```
The leading coefficient in u is −6. Hence at most three such ordered pairs of unpinned values occur, uniformly in x and the targets. The base solution law is bounded by a constant times p^−2 per tuple, so these cases have conditional mass O(1/p) in every pinned row and column. The one-pinned rank test in the original proof still gives uniform individual lifts for these exceptional tuples.

On all other tuples, the full rank on u,v lets both observed coordinates lift independently and uniformly. Thus the operator on the lifts differs from the independently lifted base pair operator by O(1/p) in L²: the two symmetric nonnegative kernels on the exceptional mass have the same row sums O(1/p), so the Schur bound applies. The uniform bound O(p^−1/4) on the centered operator survives every prime-power lift. Across CRT it is bounded by the **maximum** epsilon of the local centered norms, by decomposing the product into constant and mean-zero tensor blocks. Additional CRT/bank-period lifts can be independent, as in the original construction.

## A two-port read of the bank

Let b be the complement density; W is the count of missing slots. Then EW=4b. If all tuples miss the bank, 1≤W≤4 and binom(W,2)≤2(W−1). But the pair bound gives
```
6[b²−epsilon b(1−b)] <= E binom(W,2) <= 8b−2.
```
This is impossible when b<1/[3(1+epsilon)], since the difference between the outer expressions is 2(1−b)(1−3b−3epsilon b). Taking the prime bound sufficiently large proves the claim. Distinct positive representatives are obtained in separate common period blocks.

The same reasoning cannot just treat the donor as microscopic for an unlimited number of primes. At a prime with two distinct distinguished inputs c,d, the normalized odd function supported at c,d takes opposite signs there. In the constructed donor-plus-regular law the total of the test over all four slots is identically zero: a regular tuple avoids c,d, and a donor tuple contains c,d once each. By exchangeability, let h be this test and condition on the first slot. Then h(x)+3Kh(x)=0 at every x. Its exact pair eigenvalue is therefore −1/3, regardless of how large p is. An all-target bound needs to track, rather than smooth away, those marked pairs. This is the same first-hit separation principle as the [two-amplitude Gilbreath front](https://github.com/eliottcassidy2000/math/blob/6c2a364ed004273df964362576f72ffc105d0344/research/gilbreath-three-one-pascal-normal-form-proof.md), not a prime-gap estimate.
