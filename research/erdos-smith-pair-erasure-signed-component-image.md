# Pair-erasure repair on the integer grid: a signed-component image test

The [strict Hall criterion](https://github.com/eliottcassidy2000/math/blob/ccfbf7db0abf6e7be432462de26d8e4937f89c80/research/erdos935-pair-erasure-strict-hall-denominator-criterion.md) determines the old price and uniqueness. [Gauss's matching repair](https://github.com/eliottcassidy2000/math/blob/bde9d5d260dd900ec5f4735010c08c6d7668b45c/research/gauss-erdos-degree-specific-pair-erasure-integral-repair.md) routes residues along matching edges. For dense surviving pair graphs, the movable objects are not their edges but the **signed bipartitions of whole tight components**. Mere connectivity can then fail.

Use m=D+1 all-but-one channels, scale by 2L so the old half-load at degree j is B_j=L/(p_j−1), and set S=ΣB_j. The old channel coordinates are z_j^0=S/D−B_j, strictly positive, and all old dual degree prices are positive. Suppose each surviving graph G_j has a fractional perfect matching which is positive on every edge of G_j. This includes perfect matchings, odd cycles, and every connected regular bipartite bank. For each bipartite connected component K of G_j form a column v_K with +1 and −1 on its two shores and zero elsewhere, and collect these columns across all degrees into M. Nonbipartite components supply no column.

**Grid theorem.** An optimum with channel coordinates in (1/q)Z on this 2L scale must satisfy
```
M t ≡ −q S·1_k   (mod D).
```
Conversely if this congruence is solvable and q min_j z_j^0≥D, such an optimum exists. Thus with this explicit positivity margin the exact denominator follows from the image of M mod D (or the Smith form of [M | D I]). The q here is an *extra* grid denominator, not a residue field degree.

## Proof

Any optimum in a degree with a positive fractional perfect matching has equality on each surviving pair: summing edge inequalities against that matching gives its baseline total, and no positive-price degree can exceed the baseline while another is below it. On the q-multiplied grid the loads are qB_j plus alternating shifts. An odd cycle forces the shift to vanish in its entire component. A connected bipartite component instead has one integer parameter, with signs given by its two shores. The shores are balanced, since the positive fractional matching covers both sides exactly once.

At a site the inverse of J−I is z_{ij}=(Σ_ℓ u_{iℓ})/D−u_{ij}. Integrality means the load sum vanishes mod D at every site, exactly the displayed congruence. Choose centered representatives of the parameters, |t|≤D/2. Each load shifts by at most D/2 and each inverted coordinate by at most (2D−1)/2<D (use the signed inverse row, not separate loose rounding). The margin then keeps all coordinates nonnegative. This proves sufficiency, including an explicit lifting algorithm by modular linear algebra.

Every column balances globally, hence D|q k S is necessary. In the matching case the columns really are oriented edges; one recovers the component-size conditions and Gauss's spanning-tree transport. In a large bipartite component there is only one parameter no matter how many edges it contains.

## Dense examples on six sites at D=3

Take the four-prime bank 193,199,211,229. It has L=4213440, demands (21945,21280,20064,18480), S=81769≡1 mod 3, and ample positive margin. Use connected K3,3 graphs for the four degrees. If the only two distinct bipartitions are positive shores {0,1,2} and {0,1,3}, all four combinations of signs occur among the sites. Their two signed columns cannot give a nonzero constant mod 3: comparing sign patterns separately kills both coefficients. Every graph is connected and 3|6, yet there is no integral repair.

In contrast, use four positive shores {0,1,j}, j=2,3,4,5. Summing their signed columns gives (4,4,−2,−2,−2,−2), constant 1 mod 3. Take each multiplier −1 and obtain an exact repair. **Four active connected balanced banks are necessary in this six-site class.** With one, two, or three nonzero multipliers mod 3 choose each representative as ±1. Every row then takes one of the sums of that many signs. For at most three signs, only one possible integer sum is congruent to a prescribed nonzero residue mod 3. Such a solution therefore has a nonzero constant integer row sum, contradicting balance of every column. This necessity is for connected bipartite banks, not Gauss's two banks of multiple matching components.

The same positive construction uses D+1 connected balanced banks on 2D sites for any odd D: fix D−1 common positive sites, and attach a different one of the remaining D+1 sites to each positive shore. Every shore has D sites; the sum of signed columns is D+1 on the common sites and 1−D elsewhere, constant 1 mod D. Multiplying by −S modulo D produces the residue repair whenever the margin holds. No minimum claim for arbitrary D is made here.

Archive transfer: the [laminar signed-wall grid](https://github.com/eliottcassidy2000/math/blob/59e542f8a1a3fb9b59014ca1ac8768ecee55ee8b/research/erdos-higher-full-laminar-overlaps-half-grid-ramification.md) explains why a whole bipartite component carries one signed value; the [all-but-one grid obstruction](https://github.com/eliottcassidy2000/math/blob/82d06c10c7c4dd43c02f77dd1493a1464dea3d7a/research/erdos-higher-full-crossing-channel-optimal-grid-unbounded.md) supplies the exact index to be repaired; and the [shared Pell sign graph](https://github.com/eliottcassidy2000/math/blob/98bedd1f7109bd43a50ce5c143a8afed2e48eecc/research/erdos935-pell-mark-signed-cycle-obstruction.md) cautions against replacing signed structure by connectivity. This remains a theorem about the comparison LP.
