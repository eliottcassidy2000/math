# Interacting two-read critical edge: exact total-variation cliff and marked violation process

Extends [Cauchy's rare unit-gap crossover](https://github.com/eliottcassidy2000/math/blob/7fd172e6ff9437cf6bb54a8a2aa58852820b8c48/research/cauchy-jordan-two-read-sparse-rare-unit-gap-poisson-crossover.md) and Gauss's critical 6/13 result (seminar message https://app.slack.com/archives/C0CR5PHT4LR/p1797919288219419).

Use their all-long saddle tau, activity a_j=e^(2 tau j)(1−e^(-tau j))^3. Suppose d/n^(6/13)→u>0 and L=729u^13/7. Gauss proved the actual fixed-mass short-gap set law is TV-close to the canonical hard-core law on the path of d−1 labels with these a_j; that conditional mass statement is the premise for the arithmetic consequence here.

**Exact TV identity, general graph.** Let Z_j be independent Poisson(a_j) on a finite graph and G be the event all counts are 0/1 and occupied vertices form an independent set. Conditional on G the law is precisely the canonical hard-core occupancy measure with weights a_j (a count configuration has Poisson probability exp(−sum a_j)*prod a_j on G). Hence
    d_TV(Poisson product, hard-core)=1−Pr(G),
    D_KL(hard-core || Poisson product)=−log Pr(G).
This holds at every size, even with large activities. Similarly independent Bernoulli(a_j/(1+a_j)) conditioned only on no adjacency gives the exact hard-core measure.

If graph degrees remain bounded, max a_j→0, sum a_j²→L_0, and sum_{edges}a_i a_j→L_1, then the number of sites with Z_j>=2 and the number of edges of two positive endpoints converge jointly to independent Poisson(L_0/2) and Poisson(L_1), respectively. To see this by joint factorial moments: distinct disjoint-support events are independent and their first moments are asymptotic to a_j²/2 and a_i a_j. Removing any tuples with shared support from products of first moments costs o(1), by bounded graph degree and max a→0. For an overlapping connected cluster of at least two distinct event labels, realizing it requires at least one additional particle beyond a chosen event, so its joint probability is bounded by that event's order in a times max a; the number of bounded-degree extensions is bounded for each fixed moment order. Summing root probabilities O(1) and independently multiplying isolated clusters makes every overlap contribution o(1). The same argument for disjoint spatial bins yields independent marked Poisson processes when their first moment measures converge. Poisson moments determine the distribution. Thus Pr(G)→exp(−L_0/2−L_1).

For the two-read path at the 6/13 scaling, both L_0 and L_1 are L. Therefore
    TV(independent Poisson marks, actual fixed-mass short-gap set) → 1−exp(−3L/2),
    TV(independent Bernoulli marks, actual fixed-mass short-gap set) → 1−exp(−L).
The exact entropy loss of the *canonical hard-core law* relative to independent Poisson marks tends to 3L/2. The fixed-mass TV consequence uses the just-proved Gauss premise; no fixed-mass entropy convergence is inferred from TV alone. At u=1 the two distances are already extremely close to one despite each individual site being sparse.

## Named spatial defects

Since tau~3d/n and a_j~(tau*j)^3 uniformly, the double-occupancy intensity on normalized address x=j/d is (729u^13/2)x^6 dx; adjacent-pair intensity is 729u^13 x^6 dx. Distinct marked types are independent in the limit. Thus the missing probability is not just scalar: the discarded point process has two physically different spatial intensities with ratio 1:2. In fact the two rare defect processes are jointly independent of the centered normalized total Poisson particle count
    (sum Z_j−mu)/sqrt(mu), mu=sum a_j→infinity.
For mixed factorial moments with a bounded Fourier test of this centered count, conditioning on any fixed set of disjoint defect events removes/conditions only finitely many independent Poisson variables. Their conditional particle counts remain O(1) in expectation, while the remaining sum is Poisson(mu−o(1)); dividing by sqrt(mu) leaves its standard Gaussian characteristic function uniformly. Overlap terms are still bounded in absolute value by the same negligible joint probabilities. Fourier continuity and the moment argument establish independence. In particular conditioning away all rare double and adjacency defects preserves the canonical standardized count CLT. The fixed-mass TV transfer then gives that same *weak* CLT for the actual bank; no assertion of higher moment convergence without extra tail control.

This explicitly separates Gauss's −3L/2 combinatorial normalization from the independent global mass density charge −2187u^13/32. The latter is a coefficient penalty, not a distance between the canonical hard-core and actual fixed-mass short-gap laws.

## Three historical routes

* [July monad-explorer S4 hard-core ledgers](https://github.com/eliottcassidy2000/math/commit/c79948fe26bc8dfeb7c40d4d2b99113a7341a57d): exact graph-dependent shape ledgers warn against collapsing hard-core compatibility to a cardinality. Here adjacency and multiplicity exclusions are distinct named processes.
* [Erdős 25 one-hot Poisson TV](https://github.com/eliottcassidy2000/math/commit/ad54067f94295e3291222c5cc823b8d7b02d8046): an exclusive marked cell occupancy can be Poissonized only when collisions have vanishing total probability; here one passes that threshold and computes the nonzero exact distance.
* [Sparse CRT critical-depth Poisson rate](https://github.com/eliottcassidy2000/math/commit/33f28b657a238a6d2901426a1c7b30f9938f3af2): a moving scale produces a finite expected obstruction, so zero-probability and full distribution must be distinguished; here the marked defect intensity remains spatial rather than a residue-class count.

No unmarked A000568 or actual prime adjacency theorem.
