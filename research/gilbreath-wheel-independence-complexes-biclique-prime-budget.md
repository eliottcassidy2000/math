# Prime-wheel admissibility realizes every finite independence complex

The [shortest depth-2/4 bridge result](https://github.com/eliottcassidy2000/math/blob/681f819623e1e44178c7d0fc4c229e1fe66451c1/research/gilbreath-optimal-two-four-bridge-partition-matroids.md) gives a partition matroid in a rigid family. With freely chosen even integer offsets and named optional sites, the wheel has no such universal restriction. It realizes every hereditary family containing the empty set. For graph independence, there is even a sharp mandatory-site cost: the biclique cover number turns directly into a prime cutoff.

## Exact local pieces

Take m≥1 distinct mandatory offsets, and k distinct optional offsets, all even. Assume the mandatory pattern alone is admissible. For each odd prime p let a=p−ν_p be the number of unmarked residues. Assign each optional site in such a residue to its corresponding color class; all other sites are inactive at p. The prime forbids a subset if it meets all a colors. If any color is empty the prime does nothing. Otherwise the minimal forbidden sets for that prime are the complete multipartite transversal family on its a disjoint color classes, with
```
max(1,p−m) ≤ a ≤ p−1.
```
The global family is the intersection of these local predicates. Only p≤m+k can matter. Conversely any specification of those predicates at distinct odd primes with the displayed size restriction is realizable: at prime p assign the m mandatory labels surjectively to the p−a marked residues, assign the optional labels to the specified colors or a marked residue, and set all other residues for primes through m+k to zero. Set parity even. CRT independently lifts every labeled site; add different multiples of the common modulus to ensure literal distinctness and any desired order of all labels. Higher primes cannot exhaust their residues. The optional labels can, in particular, all sit between two marked endpoints by adding two mandatory sites if needed in the basic construction.

To realize an arbitrary finite hereditary family, take one distinct odd prime p>|E| for each minimal forbidden set E. At that prime assign |E| different colors to the members of E and mark every other residue; all other ports are inactive. Take m large enough for every p−|E|. The one appropriate transversal is then exactly E. This includes complexes with forbidden singletons. It does not encode additional constraints on literal gap lengths or actual primality.

## Sharp mandatory cost for graph independence

Let G be a nonempty simple graph on the named optional labels. Write b(G) for its biclique cover number: the least number of complete bipartite subgraphs whose union of edge sets is E(G), allowing overlaps. Write p_b for the b-th **odd** prime (p_1=3). The minimum possible number of mandatory even offsets that gives exactly the independent sets of G is
```
m_min = p_(b(G))−2.
```
Indeed, each edge of G is a minimal forbidden pair. It must be vetoed at some prime; no individual singleton may be vetoed, and a prime with three or more missing residues cannot veto a pair. Thus every edge must come from a prime with exactly two active colors, and those colors contribute a single biclique. No other graph edges may be produced. Such a prime needs p−2≤m, so at least b(G) odd primes must lie at or below m+2. Conversely choose the first b(G) odd primes and use a minimum biclique cover, with those two parts as the colors at the corresponding prime. The CRT construction gives exactly the independent sets. All other primes are neutralized or too large.

A matching of b edges forces b different primes. At the other extreme, for a clique of k vertices, b(G)=ceil(log₂ k): binary labels give a cover, and conversely each vertex defines a subcube by fixing its side in each biclique it occupies. Adjacent vertices have disjoint subcubes, so there can be at most 2^b vertices. The half-gap order can be freely arranged, but this theorem is not about the shortest physical Gilbreath tapes or about existence of prime tuples.

**Archive route.** The [cross-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) keeps the optional sites distinct. The [March metagraph/Petersen comparison](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61) suggests marking exact graph edges, [July CRT strata](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76) suggests realizing different constraints in a common lift, and [October tournament/frieze signs](https://github.com/eliottcassidy2000/math/commit/f0b6e24d1f82a38b04b1bf2391e37aaa1e1a79) distinguish a hidden pair substitution from the full object. In this dictionary the exact object is a forbidden-set family; what is lost is all information about size optimization, consecutive occurrence, and the leading prime-2 column.
