# A bank of nearby price kinks charges the whole contamination budget

The [single-kink contamination bound](https://github.com/eliottcassidy2000/abstract-structures/blob/98c65ca9fdf80b2934c9361bdc452df5d6a32076/abstract-concepts/gilbreath-kink-sharp-block-contamination-scale.md) extends to multiple probes at no additional price **in exceptional mass**. To spoof a positive excess at each of m nearby half-integer kinks, an adversary needs order m/k² exceptional sites, rather than k⁻². The leading constant is sharp, using m square-wave slabs.

## One slope budget for all the tests

For a block u of length L, its convex optimal score G_u(x) has slopes in [L−L/(2a),L] throughout any interval [a,b] with a>0: retain all with at most L/2 mismatches, and compare with an optimizer deleting d sites to get dx≤L/2. Let μ_u be the nonnegative second-derivative measure of G_u on that interval. Its total mass, away from the two endpoints (or using one-sided slopes from the interior), is at most L/(2a).

For centers y_j with disjoint interiors of [y_j−δ,y_j+δ] contained in [a,b], the tent tests J_j satisfy
```
Σ_j J_j(G_u)/δ ≤ μ_u([a,b]) ≤ L/(2a),
```
where endpoint atoms, if present, are taken only with their zero tent weight. The first inequality follows because the normalized disjoint tents sum pointwise to at most one. This is substantially better than charging each test its own slope budget.

Suppose two length-N tapes differ within b₀ contiguous blocks of total size M, and normalize scores by N. Summing positive parts of the test changes gives
```
Σ_j [J_j(F_new)−J_j(F_old)]_+
 ≤ δ M/(2aN) + O(m b₀ (b+1)/N).
```
Cut both tapes at the changed-block boundaries. The unchanged pieces cancel, and each changed piece contributes at most its new nonnegative tent values to this sum, even if some changes are negative. The last term is the ordinary bounded seam charge separately for the m probes. If probes are dense, this seam term is a separate requirement, not part of the mass theorem.

## Sharpness over a growing bank

Take centers y_j=k+j+1/2, j=0,…,m−1, with fixed δ∈(0,1/2], and m=o(k). Their fair slope jumps are
```
Δ_j = 108/[(6(k+j)+1)(6(k+j)+7)(6(k+j)+13)].
```
If every test rises by a factor 1+c above a fair benchmark, and the seam error is o(m/k³), the bound forces M/N≥(c+o(1)) m/k². More generally it bounds the sum of positive fractional increases, not just a common factor.

For attainability, let L_j=2y_j. The [odd square wave with run length L_j](https://github.com/eliottcassidy2000/math/blob/54f764ab3eed6fdca911f0304ecd91073d39e1d3/research/gilbreath-periodic-slab-spoofs-same-tape-price-kink.md) gives exactly one kink on the bank's price interval, at y_j with jump 1/L_j. Concatenate a fair benchmark and complete copies of each square-wave slab. Put S=Σ_j L_j Δ_j and choose the total slab fraction f=cS/(1−S), with individual fractions f_j=(c+f)L_j Δ_j. For large k, S=(1+o(1))m/k² and f<1. Then the exact convex combination has each test equal to (1+c) times its fair value, since
```
(1−f) Δ_j + f_j/L_j = (1+c) Δ_j.
```
Take N sufficiently large that complete-period rounding, benchmark sampling, and seam error are negligible at all the probes. This also works with unequal target increments by setting f_j=L_j(c_j+f)Δ_j and solving for f. For bounded c_j, total slab mass is O(m/k²). Every fixed sign-pattern law is unchanged in the limit. The diffusive Hölder tail test of the prior construction remains valid: all slab amplitudes after scaling are O(1) uniformly for m=o(k), so their total contribution is O(fk)=O(m/k)=o(1).

The resulting wide-band signal is harder to spoof than one kink, but still not supplied by weak Brownian convergence on actual prime signs. The result concerns positive contamination; it does not infer a lower bound on the number of admissible primes.

Archive parallels: [Petersen repeated-bank uniqueness](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) keeps one shared cut budget across tests; [Heawood erasure torsion](https://github.com/eliottcassidy2000/math/blob/04a48120501870767e0e8e21ede9d63119e46ec7/research/weil-heawood-erased-graph-syndrome-torsion-all-supports.md) distinguishes the size of an exceptional region from how it breaks into pieces; [fractional information bases](https://github.com/eliottcassidy2000/math/blob/9a5cbddb75e3c9de644d8896f3b3381a14cd6b1f/research/parity-gaussian-local-rate-fractional-information-bases.md) likewise replace separate budgets by a charge whose normalized indicators sum to at most one.
