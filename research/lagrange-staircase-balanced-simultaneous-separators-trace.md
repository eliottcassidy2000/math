# A tied staircase prefix turns all remaining minors into one determinantal derivative

**Proved in the local bulk derivative model.** Fix even r active names. Read their signs. Only on a tie, choose up to q distinct inactive names as a single batch, before seeing any of those signs. For each fixed q≥1, the optimal normalized TV-slope increment is
```
(2q/π²) binom(r,r/2) 2^(−r) (log log r)² (1+o(1)).
```
This matches the sum of q best single-separator contributions at leading order, despite genuine higher minors. For names fixed even before the active signs, the increment is at most (1+o(1)) q/2 times the tie probability. The physical multiplier is the full squared amplitude 2x/(π√(1−x²)) times |λ|/m; take the local derivative limit for fixed names first.

**Inheritance.** The [balanced one-separator atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e004afa074fc4866bbaca01dac6d2a9539053381/abstract-concepts/balanced-staircase-harmonic-separator-scan.md) gives the harmonic scan. [Shannon's six-read tree](https://github.com/eliottcassidy2000/math/blob/1c2f4940fc9ee145af78eea3880a39603f6f1f9e/research/shannon-staircase-six-read-quintic-reuse.md) shows several area terms can act together. [Heraclitus's fixed-bank trace comparison](https://github.com/eliottcassidy2000/math/blob/a3a369e54b9814214cbd94472d2e33dbb5168eea/research/heraclitus-staircase-five-read-fixed-trace-gap.md) bounds the unconditional score; here the rank-one perturbation is a different, sign-dependent one on the inactive bank after a tied active prefix.

## Exact compression

Let x be the active sign vector, X=diag(x), S=Σ x_i. Let B be the active-by-inactive cross matrix with entries (2/π)/(a_i−j). Set v=Bᵀx and U=BᵀXB. The reciprocal matrix has orthonormal rows and columns on the two full parity lattices, as in [Hadamard's mass law](https://github.com/eliottcassidy2000/math/blob/134fba85bfe810a889cf19f7f4a59db4db2324ae/research/hadamard-staircase-reciprocal-minors-cubic-tail.md); restriction gives ||B||≤1, hence −I≤U≤I.

For a subset J of the chosen inactive bank, Euler's signed squared cofactor expansion, summed over active sets of size |J|+1 with their sign products, gives (−1)^|J| times
```
det( [ S     v_Jᵀ ] ) .
     [ v_J   U_J  ]
```
This is signed Cauchy–Binet on [1|B_J]ᵀX[1|B_J]. On S=0 it equals −v_Jᵀ adj(U_J) v_J before the external sign. Thus the entire tied conditional raw score at separator signs z, with Z=diag(z), is exactly
```
d/dt det(I − ZU + t Zvvᵀ) at t=0.
```
No invertibility is required. In particular the two-separator term is a signed Gram determinant, not a product of independent cubic contrasts.

## Sharp trace bound and attainment

On the separator bank, 2^(−q)det(I−ZU+tZvvᵀ) is the probability of the specified sign word in a determinantal law of kernel (I−U+t vvᵀ)/2: expand determinants to get its inclusion-sign moments. If U is strictly inside the contraction interval this holds for sufficiently small t≥0. The finite determinantal domination theorem ([Lyons–Thom, Theorem 2.1](https://arxiv.org/abs/1402.0969)) couples the growing set with the original as nested sets. Their probability of differing is at most their mean cardinality increase t||v||²/2. Taking the derivative bounds the average absolute raw score by ||v||². Replace U by (1−ε)U and use polynomial continuity for singular endpoints. This is a pointwise bound for any tied prefix and any batch chosen from it.

The [one-separator scan](https://github.com/eliottcassidy2000/math/blob/90cab82e75a91cd3fffc2f928e3f7a9fcb8404ba/research/lagrange-staircase-balanced-last-read-loglog-separator.md) therefore gives upper bound q(4/π²)(log log r)² for the conditional mean raw score to leading order. To reach it, use consecutive active names and split the active bank into q consecutive macroscopic sections, each with disjoint blocks of 2L sites where L=floor(log r/(4 log 2)). In each section select a block with the following pattern around its central separator, with K=floor(log log r): set x=+1 at the nearest K sites on each side and x=sgn(a−j) at distances 2K+1 to 2L−1. This prescribes 2L signs, so each section has a successful block with probability 1−exp(−Ω(√r/log r)), before conditioning and hence also with high probability on the tie. Place the trials in the middle half of each section to ensure the selected separators are Ω(r) apart.

The residual sign sums outside every block are O(1) with high probability by the preceding scan bound. Each selected v_j/(2/π) equals log log r+o(log log r), because removing the nearest K terms loses only O(log K). Also U_jj→1 from those forced plus signs. The off-diagonal |U_jk| is bounded by the unweighted absolute reciprocal overlap O(log d/d) at separation d: split at distance d/2 from either column and sum the remaining squared tails. Thus U→I_q. At z all negative the absolute score is vᵀadj(I+U)v; it is negative before absolute value. Since the score averages to zero, that one sign word contributes twice its absolute value times 2^(−q) to a lower bound on mean absolute score. This lower bound is (1+o(1))||v||² as U→I_q. The trace bound is thus attained to leading order. The TV factor 1/2 and the tie probability yield the statement.

For q fixed, prefixed names, the earlier exact tied second moment gives E||v||²≤qr/(r−1). This bounds the increment by (1+o(1)) q/2 times the tie probability, without requiring the trace inequality to be tight. For q=1 the fixed-name asymptotic is exact; the multi-name upper bound suffices for the divergent log-log comparison.

**Replay and scope.** Independently expanded 2,880 sign-leaf polynomials (r=4,6,8 and q=1,…,4) and checked the trace bound for the 384 tied prefix/bank pairs. This does not optimize a tree that chooses the next inactive name after an inactive sign, use untied prefixes, or bound anything for actual consecutive primes.
