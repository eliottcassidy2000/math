# Thin-prime edits preserve polynomial-root Erdős #25 density

For a fixed finite list of nonzero integer polynomials and one forbidden polynomial-root class per selected modulus m, with arbitrary activation times T_m≥m, a prime coordinate may be removed whenever the total *local probability* removed is small. This permits unbounded reciprocal-link degree at infinitely many primes, provided the exceptional primes themselves are harmonically thin.

Outside the finite bad primes, choose an arbitrary integer threshold e_p≥1 (or infinity). Discard every row m with v_p(m)≥e_p at one of those primes. Let μ be the largest factor multiplicity across the polynomial list. Then both the upper natural density and Haar mass of the corresponding changed memberships are at most
```
O_F(∑_p p^(−ceil(e_p/μ))).
```
For squarefree polynomials, the cost is simply O_F(∑p^(−e_p)). If the cost can be made arbitrarily small while the resulting row systems satisfy a known density theorem, the original system has natural density equal to its unactivated Haar mass.

Indeed, if an activated row hits n≤X and violates a threshold, then p≤m≤n≤X. At a good prime, the factorization into distinct irreducible polynomial factors has disjoint simple roots on reduction. If p^e divides a listed polynomial value, some factor vanishes modulo p^ceil(e/μ), in merely O_F(1) residue classes. For each p≤X the count is therefore at most O_F(X/p^ceil(e/μ)+1); the aggregate error is O_F(π(X))=o(X). A Haar union bound proves the second assertion without the floor error. Squeeze with the densities of the approximants. The [squarefree-outside-core reduction](https://github.com/eliottcassidy2000/math/blob/4bb14c52979624ca4602bb3612ead808bce3429f/research/erdos25_polynomial_rows_squarefree_outside_core_reduction_20261214.md) is the special case e_p=2 beyond Y for squarefree polynomials; e_p=1 charges a prime anchor itself rather than a repeated exponent.

## An example with infinite reciprocal links and nonsummable row weights

Use roots of x²−2. Choose a sparse infinite sequence of split primes P={p_j} with ∑_j1/p_j<∞, leaving a disjoint set Q of split primes with divergent reciprocal sum. Select the moduli p_j q for all j and all q∈Q. Label every row by an arbitrary root (each has four choices), and allow arbitrary delays. Every p_j has an infinite reciprocal neighbor sum, so removing any fixed core does not give the [reciprocal-link criterion directly](https://github.com/eliottcassidy2000/math/blob/8b43581f152dab66d840098dcd1d401528b0d231/research/erdos25_overlapping_prime_supports_reciprocal_links_20261214.md). The total row reciprocal weight diverges as well.

Discard the rows using p_j for j>J. Their cost is O(∑_{j>J}1/p_j), even though their row weights still diverge. The remaining p_j all fit in the finite core, leaving singleton outside supports; the known criterion applies. Thus the original complete bipartite support family has the expected natural density. The mechanism is not a bound on pairwise intersections of outside supports. It is the fact that every hit on a discarded star had to spend the same rare anchor class. Unrestricted polynomial-root #25 and unrestricted Erdős #25 remain open.

## Exact extremal densities for the thin-anchor complete bipartite family

For the family p_j q above, keep the two root labels at each prime. At anchor p_j call one root sign heavy if the reciprocal q-sum of rows choosing that sign at p_j diverges. Each anchor has at least one heavy sign. In Haar measure, almost surely only finitely many p_j land on either of their two roots, by the first Borel–Cantelli lemma. Condition on the full anchor coordinates. If any occupied anchor sign is heavy, the surviving conditional measure is zero: independent q-coordinates must avoid a nonempty forbidden set at a divergent reciprocal set of q. If no occupied sign is heavy, only finitely many light anchor signs contribute, with a finite combined reciprocal sum, and the exact conditional surviving probability is
```
∏_(q∈Q) (1−s_q/q),
```
where s_q∈{0,1,2} is the number of distinct leaf-root signs selected by those anchors at q. This retains the overlap between differently named anchors at a shared q.

Consequently the exact possible extrema of the natural density over all root-label assignments are
```
minimum ∏_j (1−2/p_j),      maximum ∏_j (1−1/p_j).
```
The lower bound is the event that no anchor is on a root. It is achieved by splitting Q into two sets of divergent reciprocal mass and using the two signs at every p_j on those two sets, so both signs are heavy. For the upper bound, each anchor has at least one heavy sign, and the probability of fleeing all the heavy signs multiplies across independent anchors. Equality is achieved by fixing exactly one anchor sign on every row for that anchor, leaving the other sign entirely unused. Delays do not affect these extrema by the density transfer above. This example has complete bipartite overlap but still has an exact two-sheet selection interpretation.
