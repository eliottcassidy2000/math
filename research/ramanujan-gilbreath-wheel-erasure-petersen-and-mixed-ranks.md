# The prime-wheel erasure budget: a sharp Petersen law

The [prime-wheel independence-complex dictionary](https://github.com/eliottcassidy2000/math/blob/d4b07a170546825d156d2802fb8e06b48ba9af3a/research/gilbreath-wheel-independence-complexes-biclique-prime-budget.md) assigns one biclique to one odd prime. The [projective erasure bank](https://github.com/eliottcassidy2000/abstract-structures/blob/ce7156c1ff51de40098729c98db636c32038fa2e/research/project03-projective-gate-erasure-and-full-distance-laws.md) suggests a different question: how much does it cost if any e whole prime checks may go missing?

Use distinct even offsets, m mandatory sites, and one optional site per vertex of a nonempty graph G. Require every independent set to remain admissible and every nonindependent set to be vetoed after arbitrarily erasing up to e odd prime checks. Write d=e+1, and let p_i be the i-th odd prime (p_1=3). Then the minimum m is

    p_B − 2,

where B is the smallest number of bicliques, with repeats allowed, covering each edge at least d times. The graph is not a graph of actual primes or of folds.

## Proof of the translation

A minimal forbidden pair needs d distinct odd-prime witnesses; 2 cannot veto any set because all offsets are even. No singleton can be vetoed, so each witnessing prime has exactly two missing residues on the mandatory sites. The optional sites in those two residues form the sides of a biclique contained in G. Such a prime has p−2≤m, giving the lower bound. Conversely assign a minimum multicover to the first B odd primes. At each, put the two sides in the two missing residues, use the m mandatory sites to hit the other p−2 residues, and put inactive sites in one of those occupied residues. Neutralize other primes through the total number of sites by using one residue. CRT and separate multiples of the modulus produce distinct even integer sites in any prescribed order; larger primes cannot veto. Each edge still has a witness after e erasures. Checking the minimal forbidden sets suffices by monotonicity.

## Exact regular, square-free graph formula

Here square-free means there is no 4-cycle as a subgraph. In that case every biclique is a star, and we can enlarge it to the full star at its center without introducing any unwanted edges. The minimum B is exactly the minimum sum of nonnegative integer weights x_v with x_u+x_v≥d along every edge. One may cap x_v at d. If G is regular of positive degree on n vertices, this integer optimum is

    B = floor(d/2) n + (d mod 2) τ(G),

where τ(G) is the ordinary vertex-cover number.

For the lower bound write the sum as the sum of the sizes of the threshold layers {x≥i} for i=1,...,d. For paired layers i and d+1−i, every neighbor of {x<i} belongs to {x≥d+1−i}. In a positive-degree regular graph a set has at least as many neighbors as vertices, by counting incidences out of the set. The two layer sizes therefore sum to at least n. If d is odd the unpaired middle layer {x≥(d+1)/2} is a vertex cover. For attainment use weight floor(d/2) everywhere and, for odd d, add one on a minimum cover.

Represent Petersen vertices by the ten pairs of a five-element set, adjacent if disjoint. It is cubic and has no 4-cycle: two different pairs have at most one common neighbor, because their union has at least three elements. An independent family consists of pairwise intersecting pairs. It either shares a point (size at most four), or is precisely the sides of a triangle up to taking a subfamily: once ab, ac, bc are all present, no other pair meets all three. Thus τ=6. The first five useful-prime counts are 6,10,16,20,26. In particular the mandatory count jumps from **15** clean to **29** for one erased prime. The exact cost for every e follows by using d=e+1 in the formula.

Replay: enumerate the pairs in lexicographic order and edges by disjointness. A recursion over x_v=0,...,d that rejects already assigned edges with sum <d reproduces the first five costs. At d=2 use one star per vertex, indexed by the odd primes from 3 to 31, and mandatory residues i mod (p−2) for i=0,...,28. Put the center in p−2, its neighbors in p−1, everyone else in 0. Neutralize 37. The even CRT modulus through 37 is 7420738134810. Across all 1024 optional subsets the veto-count histogram, for counts 0 through 10, is (76,0,135,120,175,192,160,110,45,10,1). Independent sets are exactly the 76 zero-veto subsets.

## Mixed-rank checks compete for primes

For a hereditary family with minimal forbidden sets of different sizes, the corresponding exact test is this. Choose local pieces consisting of all the transversals of r disjoint nonempty color classes; every transversal must be forbidden. Require each minimal forbidden set to occur as a transversal of at least d pieces. A rank-r piece must be assigned a distinct odd prime from [r+1,m+r]. Feasibility of this assignment is exactly [Hall's distinct-representative test](https://deltadbu.github.io/UCAS_algorithm_course/Lectures/Hall1935.pdf#page=2) on those prime lists, including repeated pieces. Necessity follows because a minimal forbidden set can hit all missing residues only by using exactly one site per missing residue: otherwise a proper subset is already vetoed. Sufficiency is the same CRT lift. For example, two disjoint forbidden pairs and one disjoint forbidden triple cost four mandatory sites, not the maximum three of their individual rank costs. The pairs cannot share a piece; at m=3 they need 3 and 5, leaving no prime for the triple (its list is only 5). At m=4 use 3,5 for the pairs and 7 for the triple.

The [March archive's mixed comparison](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61) explicitly finds no structural identification of Petersen with the size-five tournament metagraph. Here the transfer uses the actual disjoint-pair adjacency, not just the shared order ten. The [July CRT strata replay](https://github.com/eliottcassidy2000/math/blob/f18a751d054d177d5084dd64f88c77fc11f89e76/05-knowledge/results/crt_stratification_monad_S12.out) separates within-prime strata (automatic congruence) from mixed ones (a constraint); the same bookkeeping distinction is essential here. Individual rank budgets do not allocate the primes jointly. This is a free-offset, local-wheel theorem; neither the short physical bridge nor Gilbreath's leading wall follows.
