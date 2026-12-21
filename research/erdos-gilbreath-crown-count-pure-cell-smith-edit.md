# Monochromatic cell edits in the crown count matrix

[Single-cell edits of anonymous Boolean support](https://github.com/eliottcassidy2000/math/blob/b4a1ab4b030cfd07cdc24b68d00cd33ea3307fbe/research/weil-gilbreath-crown-single-cell-smith-trichotomy.md) change the one exceptional factor there. The analogous edit of the [strict representative-prefix inventory count](https://github.com/eliottcassidy2000/math/blob/553627fde3e7bddc3c4debe30300f10cba2395d5/research/hardy-gilbreath-crown-symmetric-inventory-smith.md) instead replaces **only its deepest old factor**, with primary factors sorted independently afterward.

Let B=m−1, let K>=1, and let M be the strict m-color count matrix on K sites. Its old deepest Smith factor B^K occurs once. Add an integer w to a cell whose row and column are both monochromatic. Replace that old factor by
```
abs(B^K + w epsilon),
epsilon = 1                      if the two colors differ,
epsilon = (−(m−2))^K             if the colors agree.
```
Retain every other cyclic summand. Interpret zero as a free summand. This is a presentation by cyclic orders; for actual invariant factors sort the prime-power valuations per prime and combine them. For example, with m=3 and K=8, an off-diagonal +1 edit removes 256 and inserts 257. The second-deepest factor 128 survives; after combining coprime orders the largest invariant factor is 128·257=32,896, not 257. A −1 edit inserts 255, adding 3, 5 and 17 torsion.

## Determinant and primes not dividing B

The local crown is C=J−I and C inverse is −I+J/B. On representative-prefix inventories, the inverse is the action of (C inverse)^tensor K on orbit sums. Between two monochromatic addresses its entry is epsilon/B^K because there is just one word on each shore. The determinant lemma for a one-cell perturbation therefore multiplies the determinant by (B^K+w epsilon)/B^K.

At a prime p not dividing B the unedited matrix is invertible. After multiplying by its inverse, the perturbation is an identity plus a rank-one matrix with a primitive one-coordinate covector. All but one cyclic direction are units, and the remaining order is the determinant multiplier.

## Primes dividing B: why all the smaller directions survive

Work over Z_p and put the old matrix into Smith diagonal form D. Write it as D_0 plus the deepest scalar d, of valuation k=K v_p(B); every entry of D_0 has valuation less than k. The update is w u v^T. Its deepest pair of coordinates u_*,v_* are units: multiply the inverse-entry identity by B^K and reduce mod p. Every smaller Smith coordinate vanishes in that calculation, and epsilon is a unit at p because m−2 is coprime to B.

If s=v_p(w)<k, the updated deepest pivot q=d+w u_*v_* has valuation s. The off-diagonal blocks are divisible by q, allowing integral elimination. The complementary Schur block is D_0 plus a rank-one term of valuation at least k: its coefficient is w d/q. After factoring D_0 it is an identity plus a p-divisible matrix. So the smaller factors do not change and the deepest direction is replaced by valuation s.

If s>=k, eliminate the other way. The updated D_0 block is D_0 times an identity plus a p-divisible matrix, hence right-equivalent to D_0. Column and row elimination of the coupling is integral because it is at least as divisible as w while all original valuations in D_0 are lower. Only the last scalar can change; its valuation is read off from the determinant multiplier, with a zero if the determinant vanishes. This proves the formula at every prime.

## Multiple edits away from the old primes

For a whole m-by-m edit W on the monochromatic block, there is also a small exact primary computation at p not dividing B. The same inverse block is Q/B^K, where Q has diagonal (−(m−2))^K and off-diagonal entries one. The nonunit cokernel is exactly that of I_m+QW/B^K over Z_p. This follows by eliminating the identity block in the elementary block presentation of an identity plus a rank-m update. It is a genuinely different compression from the Boolean marginal trichotomy.

These matrix edits are finite algebraic experiments, not claimed edits to a realizable prime tape.
