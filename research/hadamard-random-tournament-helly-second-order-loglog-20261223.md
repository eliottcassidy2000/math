# Lap 110: random tournament Helly order to an additive constant

Cursor 000049; operational source excluded. Independent random graph proof. Roots: [cold-run Bonferroni tail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-run-bonferroni-near-log-tail.md), [Artin fractional cut depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-fractional-cut-depth-tilted-tail.md), [BSD packed anchor cut tail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md).

Upgrade lap109: with probability tending to one, signed-neighborhood Helly order of a uniform n-vertex tournament is
    2 log₂ n − log₂ log₂ n + O(1),
where the O(1) is a deterministic absolute bound with high probability. The lower holds for out-neighborhoods alone. The missing loglog is exactly the named matching/permutation register.

Upper. Count a size-s minimal empty family and private witnesses as in lap109, with d matched overlaps; divide the number of ordered tuples by s!, since simultaneous reordering of the center-witness pairs acts freely. Thus log₂ first-moment bound is
 (2s−d)L −s(s−1)+d(d−1)/2 −log₂(s!) +O(s), L=log₂n.
As function of d before bounded error this is convex, so maximize at endpoints 0,s. They give respectively
 s(2L−s−log₂s+O(1)), s(L−s/2−log₂s+O(1))
using Stirling. For s≥2L−log₂L+C both are negative by at least c s with c large when C fixed sufficiently large; sum over all s,d gives o(1). 

Lower. Split two pools each N=floor(n/2), L'=log₂N. Set s=floor(2L'−log₂L'−C). Count patterns of s distinct rows and s distinct columns, a diagonal reverse arc and every offdiagonal forward arc. As before a pattern probability is 2^-s². In the second moment, let overlap sizes r,c and u=r+c. A randomly chosen ordered tuple in N sites overlaps a fixed s-tuple in r vertices with probability ≤s^(2r)/(r!(N−s)^r) by union bound. Same for columns. Two patterns with these overlap sets have at least max(0,u−s) of the first matching's actual diagonal pairs fully inside the shared submatrix. COMPATIBILITY FORCES the second pairing to include each such pair; otherwise it places a forward arc where the first required reverse. Given the two chosen sets of vertices, the second pairing is uniform, so this costs a probability factor at most 1/(s)_(max(0,u−s)). The remaining overlap advantage is at most 2^(rc). Thus the normalized shared second moment is bounded by
 Σ_(r,c≥1) [s^(2u)2^(rc)/(r!c!(N−s)^u (s)_(max(0,u−s)))].
For u≤s, use rc≤u²/4≤us/4 and ignore factorials: log₂ summand ≤u(2log₂s−L'+s/4+o(1))≤−u L'/3 for large n. For s≤u≤2s, Stirling gives log₂(r!c!)≥u log₂s−O(s) and log₂(s)_(u−s)≥(u−s)log₂s−O(s) uniformly. The latter follows from (s)_j/s^j≥s!/s^s≥e^-s. The log summand is then ≤
    s log₂s −u L'+u²/4 +O(s).
Convexity in u bounds this by the larger endpoint: at u=s it is −Ω(s L'); at u=2s it is s(s−2L'+log₂s+O(1)), ≤−c s for fixed large C. The O(s²) overlap terms all sum to o(1). Nonoverlap independent; hence Z concentrates relative to its expectation. As in lap109 an expected fraction ≤n2^-s=o(1) of these patterns retain any common point outside centers and private witnesses, because corresponding arcs are independent of the specified cross board. Markov and concentration guarantee an actually empty pattern of size s. Conclude the stated two-sided additive constant band.

The named overlap correction is precisely the difference from treating only rc physical common edges: if both endpoints of a marked diagonal survive, its match is forced, paying (s)_j rather than merely a rank. Euclid's latest colex/Zeckendorf ruler similarly requires preserving complete comparisons, not just scalar count. This strengthens the random-tournament comparator for arithmetic quadratic-wheel Helly, but says nothing about whether deterministic Paley follows the same second-order law.
