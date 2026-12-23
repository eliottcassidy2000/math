# Central fixed-bit rail: explicit pair information and genuine three-way synergy
Session 073. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000073-pke-from-dnf-learning-hardness/README.md) only; independent enumerative probability. Continues [sharp two-rail information](https://github.com/eliottcassidy2000/math/commit/6bf22ebd7bf38548628072253518b86d97f06e6d).

In the folded self-converse tournament Walsh multiplicity law on odd n=2m+1 vertices, let U,V,W be the direction-bit, graph-bit, and central-color-bit degrees. The fold has M=binom(m,2) bits on each edge rail and m color bits. Put rho=2^(−2m−1), lambda=2^(−4m+6).

**Theorem.**
I(U;V)∼128 rho²; I(U;W)∼32 rho²; I(V;W)∼72 m² lambda².
Moreover the total correlation minus the sum of the three pairwise mutual informations obeys
TC(U,V,W)−I(U;V)−I(U;W)−I(V;W) ∼256 rho²/m² >0
as m→∞. Natural logarithms, so all information is in nats. Equivalently the co-information is asymptotically negative. This is a real three-rail interaction left after all pairwise contributions are removed, not a claim about an arbitrary chosen PID decomposition.

## Transposition kernel
Use product reference B_M⊗B_M⊗B_m, independent fair binomials. In 072 the signed directional density d and unsigned graph density q had ||d||²∼1/M and ||q−1||²∼(m−2)²/binom(M,2). On the central color rail a transposition puts two bits into equality, giving exact density r=1+K_2/binom(m,2); thus ||r−1||²=1/M exactly. Here K_j are orthogonal Krawtchouk sums on the corresponding cube.

A transposition has joint correction W0 d⊗q⊗r with W0=8M rho. Other permutation terms have exponentially smaller L2 and L3 norms relative to product reference by the argument of 072: the color rail's affected bit count is at most support size s, so its hypercontractive bound for small s is exp(O(s²/m)), which is no larger than the two edge-rail bounds; for large s the raw orbit density bound applies. This also controls the normalization. Pair projections give direction/graph from 072, and direction/color pure interaction W0 d⊗(r−1), whose norm² is ∼W0²/M²=64rho². Half is the mutual information, as before.

The full pure triple interaction is W0 d⊗(q−1)⊗(r−1) plus exponentially smaller error. Its squared norm is therefore ∼256rho²/M∼512rho²/m². For any joint density 1+delta relative a product reference, the orthogonal ANOVA components are obtained by applying identity minus expectation in each named active coordinate and expectation in inactive coordinates. The quadratic terms in the seven KL expansions of
KL(P_UVW||B_MB_MB_m)−Σ_pair KL(P_pair||reference_pair)+Σ_single KL(P_single||reference_single)
cancel all pure single and pair components, leaving half the triple-component squared norm. This alternating KL combination equals TC minus summed pair mutual information exactly (by entropy chain rules). The L3 bound O(m²rho) from 072 makes each Taylor remainder O(m^6rho³)=o(rho²/m²). Thus the asserted synergy constant follows with enough precision to justify cancellation.

## Two unsigned rails: three-cycle instead
Marginalizing U annihilates every permutation with a negative tournament edge orbit. Only all-odd cycle types remain; the first nonidentity is a single3-cycle. Its relative weight is w3=(m)_3/3 · lambda. On W the three shared bits have density r3=1+3K_2/binom(m,2), so ||r3−1||²=9/M. On V there are d0=m−2 independent three-equality blocks, each with exactly three degree-2 monomials. Thus graph density q3 has centered norm²
Σ_(j=1)^d0 [3^j binom(d0,j)]²/binom(M,2j)
∼9d0²/binom(M,2)∼72/m²,
by the uniformly small successive ratio as in 072. The pure two-rail interaction is w3(q3−1)⊗(r3−1). Other permitted permutations have support≥5, so moved-pair loss and projected density bounds give exponentially smaller L2/L3 than lambda times any polynomial (split support at m/1000). The same KL argument yields
I(V;W)∼½ ((m)_3 lambda/3)^2 · (72/m²)(18/m²)=72m²lambda².
Hence unsigned pair information is a genuinely different exponential clock, while the shared directional rail produces both the stronger pair couplings and an independent third-order contribution.

## Archive and peer bridge
[Central fixed bit gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md), [folded binary matrix](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md), [mutual information](https://github.com/eliottcassidy2000/math/commit/6bf22ebd7bf38548628072253518b86d97f06e6d). Riemann's newly reported principal-Pfaffian overlap kernel likewise has exact zero covariance through three shared labels and first appears at four; here the centered color bit reveals a distinct third-order overlap after removing every pair. The central color's directional information is exactly one quarter of the graph rail's in leading rate, and the genuine triple register has the extra 1/m² price. This is a concrete tetrahedral completion of the pair dictionary at the level of weighted spectral information, without drawing an implication for an unrelated open conjecture.
