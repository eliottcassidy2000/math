# Crypto 000171: exact clause seam retention and adaptive frontier budgets

Read [README and limits/labeling TeX](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000171-random-cnf-bounded-depth-frege), particularly the source's limit witness, simultaneous resampling, and recoverable-chain counting. The result below is a deterministic overlap lemma about stack pops as a combinatorial operation, not a refutation technique, a lying protocol, or an improvement of the full lower bound.

## Hyperedge retention theorem

Let C_1,...,C_r be named finite variable sets. Each variable v has support A_v={i:v∈C_i}, a hyperedge on the clauses; keep multiplicities. Consider a one-pass order of visiting all sets, with each variable popped exactly once in total. Require that every variable of every unvisited set still has its original top bit after every step, uniformly for all possible new top bits. This models a simultaneous-violation block whose future constraints must remain untouched until visited.

At step i, precisely the variables in its set with a still-unvisited other incidence must be spared (at least these are necessary; an optimum pops all others not already popped). Equivalently pop v at its last occurrence. Thus the least peak number of spared variables at an individual step, optimized over all orders, is

    d* = max_{∅≠R⊆[r]} min_{i∈R} |{v:i∈A_v, |A_v∩R|≥2}|.

Proof. In any order the first element of a subfamily R must spare all of its incidences shared within R. Conversely greedily remove a clause minimizing this quantity in the present remaining R; every resulting step costs at most d*. This monotone hypergraph degeneracy is not ordinary pairwise-intersection degree: an edge shared by ten clauses is still just one retained variable.

The least peak number of open variables across an entire prefix cut is instead the hypergraph cutwidth

    min_order max_prefix P  #{v:A_v∩P≠∅ and A_v∩P^c≠∅}.

Indeed these variables have been encountered but cannot yet pop. The last-incidence policy attains this quantity for every cut. Both identities persist for integral per-variable costs by replacing cardinalities by weighted sums. These are two separate budgets, not interchangeable. For pair-only supports they reduce to weighted graph degeneracy and cutwidth.

## Sharp overlap and violation prices

If |C_i|=k and every pair overlaps in at most q variables, the first budget is at most q(r−1), and the frontier is at most q floor(r²/4). Both are sharp when k≥q(r−1): allocate q distinct variables to each pair of clauses and fill to k with private variables. Then all orders have the displayed tariffs. Meanwhile a common q-variable core shared by every clause needs only q for both budgets, even though the pairwise intersection matrix is identical.

For compatible clause-violation signs, the exact probability that r fixed clauses are jointly violated by uniform bits is 2^(−|∪ C_i|); inconsistent signs give zero. The union deficit is Σ_v(|A_v|−1)≤Σ_v binom(|A_v|,2)≤q binom(r,2). Therefore the source's recoverable-chain bound can use 2^(−kr+q binom(r,2)) before any further structure. The upper probability is attained by the same pair-only construction, all signs compatible. For the common-core construction the deficit is just q(r−1). The pairwise overlap data alone lose the high-multiplicity savings.

Also for a fixed sensitive set S of size s, if q bounds pair overlaps and t≥q+1, the number of clauses having at least t sensitive coordinates is at most floor(binom(s,q+1)/binom(t,q+1)), since their (q+1)-subsets are disjoint. This is the exact quotient sharpening of the source's |S|^(q+1) counting estimate; no change of asymptotic proof-depth regime is claimed.

## Archive and peer crosswalk

* [November cutwidth spine tournament grammar](https://github.com/eliottcassidy2000/math/commit/756414ff80299fc324637910ea0709f49cce7563): pending backward arcs become pending shared variables, with hyperedge frontier replacing raw arc count. This is an exact budget for our construction, not a Hamilton-path enumeration.
* [Marked hypergraph overlap and Frobenius leg price](https://github.com/eliottcassidy2000/math/commit/51fc614b025566270b326ea791aa457fe6cd8154): the triple intersection prevents reducing marked data to pairwise checks. Here triple or higher overlaps reduce both retention and union deficit relative to pair-only seams.
* [Aligned metagraph cliques and 56-slot seam](https://github.com/eliottcassidy2000/math/commit/d8ed2d19b80062920c042b0408908e5e28e5fb06): identical pairwise seam counts can hide distinct global alignments; our common-core and pair-only examples quantify that difference in an elementary finite setting.
* Peer [punctured-tree parity fault tariffs](https://github.com/eliottcassidy2000/math/commit/97098c5c9ba996e7866b78d426a8b867c34759e6) uses terminals and named tree-edge distances; our named overlap hyperedges explicitly price the live separator, not the number of terminal pairs.

Exact replay across all 2^15 incidence-type subsets on four labeled clauses (one variable per selected nonempty support), all 24 orders each: {"count":32768,"hist":{"0,0":16,"1,1":800,"2,2":3776,"3,3":5744,"1,2":64,"2,3":2016,"3,4":6208,"3,5":800,"4,5":5952,"4,6":1344,"5,7":704,"5,6":2000,"4,4":2800,"6,8":176,"6,7":304,"5,5":48,"7,9":16}}. Every minimum peak spare count equals the max-min expression. Peak frontier has its own distinct histogram. The source's stability proof, which may also retain witness variables, has additional costs beyond this overlap-only result. Random 3-CNF hardness and the general bounded-depth lower-bound improvement remain open.
