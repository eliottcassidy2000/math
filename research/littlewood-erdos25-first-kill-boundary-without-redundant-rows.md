# A first-kill boundary can contain the whole survivor even without redundant rows

This strengthens the limitation of the [first-kill summability criterion](https://github.com/eliottcassidy2000/math/blob/a27b59d77bdeb2b6e5fd2d40e2aacf46edde6767/research/erdos25-first-kill-local-summability-surviving-boundary.md), in the [Erdős #25 delayed sieve model](https://www.ulam.ai/research/erdos25.pdf). For every ε>0 there is a sieve in which:
- every row contributes a nonempty first-kill piece of positive Haar measure;
- every neighborhood of every undelayed survivor meets first-kill pieces with divergent reciprocal-modulus sum;
- nevertheless the natural density of delayed survivors exists, agrees with Haar, and is greater than 1−ε.

Thus removing empty first-kills is not enough. In this example a summable cover of the *clusters* of first-kills gives the estimate that summing the individual rows loses.

## Construction

Choose disjoint 2-adic cylinders J_j, of moduli d_j=2^(e_j) with distinct increasing e_j, with dense union and with sum 1/d_j<ε. Enumerate basic cylinders; each time a listed cylinder has not met the existing finite union, choose a smaller cylinder inside it of a sufficiently large new exponent. In any 2-adic open neighborhood of a point outside the union, infinitely many J_j meet the neighborhood: otherwise remove those finitely many closed pieces and obtain a nonempty open subneighborhood disjoint from the dense union.

Partition the odd primes into pairwise disjoint sets P_j each with divergent reciprocal sum. To build them, allocate disjoint finite blocks of fresh primes with reciprocal sum at least one along an enumeration in which every j is visited infinitely often; leftover primes can go to P_1. For each p in P_j put in the row of modulus d_j p that asks for membership in J_j and for residue zero mod p. **Do not insert the core row** of modulus d_j. Sort all actual moduli increasingly (they are distinct). On its own core J_j, a row for p has first-kill subcylinder specified by residue zero mod p and nonzero residues at the finitely many earlier primes in P_j. Rows from other cores are disjoint. Hence every first-kill piece is nonempty and has positive measure.

For Haar-almost every point of J_j at least one p in P_j matches, because the miss probability in any finite prime subset is the product of (1−1/p), which tends to zero. Thus the Haar survivor has mass 1−sum_j 1/d_j. It can also contain exceptional points *inside* some J_j; the next argument handles those points too.

Let U be any basic neighborhood of a surviving point x, modulus D. If x is outside all cores, infinitely many J_j meet its 2-adic projection; select a j such that P_j contains no prime divisor of D, possible by disjointness. Every first-kill of that core meets U by CRT, and their reciprocal weights sum to infinity. If x is inside J_j, no p in P_j divides the profinite x. All prime constraints imposed by U at p in P_j are therefore consistent with the earlier-prime avoidance constraints. For each p in P_j not dividing D, CRT again gives a first-kill point in U. The divergence is unchanged by omitting finitely many primes. This proves the stronger assertion at *every* survivor, including the Haar-null exceptions.

For ordinary counting, once a row in cluster j activates its argument is at least d_j, and is in the single class J_j mod d_j. Thus at most X/d_j active removals at or below X can be charged to that entire cluster. The tails after finitely many clusters are uniformly summable. In each fixed core the union of finitely many active prime rows has density tending to 1/d_j as the number of rows grows, by the same finite CRT product. The delayed removed set therefore has natural density sum_j 1/d_j: use finite rows for the lower bound, finitely many whole cores and the cluster tail bound for the upper bound.

This is a test example for a stronger criterion: any future use of first-kill occupancy should allow cheap clopen covers of clusters rather than pay the full reciprocal row count. It does not assert that a suitable cluster cover exists for a general Erdős #25 sieve.
