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
