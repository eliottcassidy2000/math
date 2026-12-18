# The first three translation prices come from consecutive exponent runs

In the [physical Mersenne trade metric](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md), fix an odd exponent m=2h+1 and N=2^m−1. The unit of cost is one progression replacement. Translation has a cut word metric. Its cut of a set S has generator Σ_(i∈S)2^i mod N, and each unordered exponent pair at even cyclic gap 2j has weight w_j=4^j−1. Put W=w_h, the cost of the consecutive-exponent edges, and omit the zero translation.

**The translations costing strictly less than 4W are exactly the sums of a single cyclic run of one, two, or three consecutive exponents, up to sign** (truncate the length at h). For each allowed length ℓ, the exact price is
```
C(ℓ)=2 Σ_{j=1}^h (4^j−1) min(ℓ,2j,m−2j).
```
The prices strictly increase within this list, with exactly 2m translations at each price. At 127 sites the three bands cost 162, 198 and 228; at 511 sites they cost 672, 834 and 990. The run of four at 511 costs exactly 1,020, excluded by the strict threshold.

## Why this is an exact word-metric statement

The [singleton minimum](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md) is D=2Σw_j≥2W, so a path shorter than 4W must use exactly one generator. A nonempty cut crossing the consecutive-exponent cycle at least four times already costs 4W; crossing it twice makes its side a cyclic interval. Up to complement take length ℓ≤h. The count of crossing undirected edges of jump ±2j is exactly 2 min(ℓ,2j,m−2j), by subtracting the overlap of two translated circular intervals. The binary expansion of any nonzero residue names its unique cut generator up to the equivalent complement/negative convention, so there is no alternative cheaper generator with the same translation.

For ℓ≤3 put S=Σ_(j<h)w_j. Then C(ℓ)≤2(W+3S)<4W, since W−3S=3h. When ℓ≥4 we necessarily have h≥4. The four largest weights contribute at least
```
2[w_h+3w_(h−1)+4w_(h−2)+2w_(h−3)]
= 4W + 4^(h−2) − 16 ≥ 4W .
```
This proves the cutoff, including equality at h=4, ℓ=4. The length-one to length-two, and length-two to length-three, increases are strict whenever those lengths exist, since there is a supported jump of distance at least the new length. There are m runs of each size and their m complements, all different by binary uniqueness.

This complements the [pinned swap metric](https://github.com/eliottcassidy2000/math/blob/be2137f6188887a17b5167cbbee33efbee29c424/research/riemann-mersenne-marked-swap-metric-and-components.md) and [physical seam components](https://github.com/eliottcassidy2000/math/blob/f18a2fa7525698db5e82b69ead2624a1882401c5/research/littlewood-mersenne-unmarked-seam-holonomy.md). Above the band, several cuts can beat the named binary support; no claim is made that the single-cut formula stays optimal there.
