# Greedy priority marks reduce the uniform owner threshold to 3r-2

2026-12-22. Improves Hardy's 3r ordinary random-mark cluster criterion and supersedes my previous conditional k=8,r=3 results (the lopsided method itself still supplies useful transferable machinery).

**Theorem.** Suppose every nontrivial maximal clique has the same size k, and every physical edge belongs to at most r maximal cliques. For r>=2 and k>=3r-2, G has a triangle-free spanning subgraph intersecting every nontrivial maximal clique in at least one edge. Consequently the Erdős #151 inequality holds. In particular r=3,k=7 is unconditional: neither a light pair nor a shared triangle is necessary.

More generally if clique sizes are in [m,M] with m>=3 and edge owner cap r, it suffices that
```
binom(m,2)^2 >= (27/4)*(M-2)*r*(r-1)^2.
```
This is an unbounded original degree and unbounded clique-overlap degree result. For r=1 marking one pair per clique arbitrarily suffices, since any triangle would have a maximal owner containing all three of its edges.

## 1. Greedy priority makes local triangle atoms rarer
Independently at each maximal clique C choose a uniformly random candidate pair X_C and an independent continuous random priority U_C. Process cliques in increasing priority order. At C mark X_C only if C contains no already marked pair; otherwise skip it. Every maximal clique is hit regardless of choices. Each actual marked edge was emitted by a distinct processed clique.

If a triangle T has all three pairs marked, some three distinct emitter cliques C_1,C_2,C_3 selected those respective pairs. Call an emitter internal if it contains the WHOLE triangle T. At most one of the three emitters can be internal: if two are, the earlier one's mark already hits the later one's clique, so the latter would skip. And if exactly one is internal, it must have been earliest among the THREE emitters, because either other marked pair also hits its clique.

Thus it suffices to avoid these potential triangle atoms:
- Three specified distinct owners choose the corresponding pairs and none contains the entire triangle. Probability product of three reciprocal pair counts.
- Exactly one emitter contains the entire triangle: additionally require its priority is least among the three. Probability ONE THIRD of that product.
- Two or three internal emitters cannot occur in a marked triangle, so create no atom at all.

Avoiding these atoms guarantees the greedy marked graph is triangle-free; importantly the atom definition imposes only the necessary three-local priority comparison, not the full globally dependent skip process. Each atom still depends on only three independent clique variables (pair, priority).

## 2. Weighted atom count
Fix a clique C, and one of its pairs e. Every triangle through e is contained in at least one owner of e. There are at most r such owners. Split the triangles into those wholly in C and those outside C, assigning the latter to one other containing maximal clique D (or count with multiplicity for an upper bound). Define q_min=binom(m,2).

- In C, there are at most M-2 third vertices. Each triangle has at most (r-1)^2 assignments of the other two distinct emitters, neither may be C. These atoms have probability at most (1/3)*1/(q_C q_min^2), q_C=binom(|C|,2), because C is an internal emitter. Assignments with another internal emitter are impossible and omitted.
- For each other owner D (at most r-1), there are at most M-2 third vertices outside C. If D emits one of the other two edges, there are at most 2(r-1) assignments and the probability is at most (1/3)*1/(q_C q_min^2). If neither other emitter is D, there are at most (r-1)^2 assignments, each with probability at most 1/(q_C q_min^2). If an extra internal emitter exists these are conservative overestimates.

Therefore the sum W_C of probabilities of all defined atoms involving the selector C satisfies
```
W_C <= q_C*(M-2)/(q_C*q_min^2) *
       [(r-1)^2/3+(r-1)*(2(r-1)/3+(r-1)^2)]
     = (M-2)*r*(r-1)^2 / q_min^2 .
```
The factor r replaces the previous r+2 in the corresponding weighted count. Summing over all q_C choices cancels its pair count; the estimate also works for nonuniform sizes.

## 3. Exact cluster certificate
Use the ordinary variable dependency graph: two atoms are adjacent if they share a selecting clique variable. The closed neighborhood of an atom is covered by three cliques (one per variable). Give every atom weight mu_A=(27/8)P(A). The stated size condition gives W_C<=4/27 for every C, hence the total weight of all atoms involving C is <=1/2.

The independent-set polynomial of each closed neighborhood is at most the product over its three variable-clique factors, each <=1+1/2. Formally partition the covered neighborhood into three disjoint subsets, each contained in a variable clique; the independent-set polynomial upper bound then follows by dropping cross-subset restrictions. Thus it is <=(3/2)^3=27/8. The cluster-expansion lemma (see [Bissacot et al.](https://arxiv.org/abs/0910.1824) and [Pegden's algorithmic form](https://arxiv.org/abs/1102.2853)) gives the avoidance probability. This is an ordinary independent-variable application, so resampling each violated atom's three selector/priority variables is also admissible. A random total ordering is realized by the continuous priorities; ties have probability zero.

Uniform k: need 4 q^2>=27(k-2)r(r-1)^2. At k=3r-2,
```
4 q^2 - 27(k-2)r(r-1)^2
 = 9(r-1)^2[(3r-2)^2-3r(3r-4)]
 = 36(r-1)^2 >0 .
```
The ratio q^2/(k-2) strictly increases at integer k>=3. The smallest sufficient k by this inequality for r=2,...,15 are 4,7,10,13,16,19,22,25,28,31,34,37,40,43, checked by exact integer arithmetic. This is a sufficient threshold, NOT a necessity or lower-bound claim.

Finally the independent H(n)-set in the triangle-free marked graph cannot contain an original nontrivial maximal clique. Its complement is the desired clique transversal.

## 4. Structural meaning
The earlier independent-selector method treated all clique choices as irrevocable. The greedy pruning leverages the fact that every selected edge already fulfills every maximal clique containing it. A single internal selector must precede both external selectors, producing the exact 1/3 tariff. This is the same structural distinction as binary functional pruning in receiver covers, but here it is encoded by *priority on three actual independent random choices*; we never treat the globally pruned marks as independent. There is no assertion for unrestricted #151.
