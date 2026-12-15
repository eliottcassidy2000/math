# The zero-product wedge reads threshold covers, not just color cliques

If MC3 means Max-3-Cut, [the zero-mask construction](https://github.com/eliottcassidy2000/math/blob/811db0acf753021560d600d88c470d15203bebf6/research/nemenyi_frieze_eighth_wedge_factor_certificates_and_alternation_20261215.md) uses three labels with zero off the diagonal and nonzero squares. The minimum odd modulus for that particular encoding is 105. Here is an arbitrary-graph extension that distinguishes squarefree and prime-power sheets, and a sharp four-label example.

## Exact dictionary

For an odd modulus N, attach one nonzero residue x_v to every vertex, with x_v²≠0 modulo N. Define a simple graph G by putting an edge when the frieze product read x_u x_v is **nonzero** modulo N. Thus the three-color zero-mask encoding is the case of an independent graph G on the labels, and the zero graph is the complement of G. If one counts product-zero edges in a separate supplied graph, the shared labels are the cut decisions.

Write N=∏ p_i^(e_i), and put w_i(v)=min(v_(p_i)(x_v),e_i), defining valuation of a zero residue as at least e_i. At prime i the nonzero sheet is exactly the threshold relation
```
w_i(u)+w_i(v)<e_i .
```
Include loops in these sheet relations: a loop at vertex v is the condition 2w_i(v)<e_i. Then G is the union of the off-diagonal relations, and the nonzero-square guard says that the union of the sheet loop sets contains every vertex. Conversely any prescribed integer sheets with 0≤w_i≤e_i satisfying those two conditions come from residues by CRT: choose p_i^(w_i) when w_i<e_i, and zero otherwise. Taking positive centered magnitudes keeps all these tests unchanged. This builds the relation with named labels; if different vertices are allowed identical valuations, separate residues need not exist at the same fixed small prime. If distinct labels are required one may choose sufficiently large primes and independent unit multipliers (and then center), which does not change the number of distinct prime factors.

When N is squarefree, each sheet is a clique on its looped set, possibly a singleton. Hence the least number of distinct primes for a squarefree encoding is exactly the least number of edge-covering cliques with singleton cliques allowed and every vertex covered. For independent G this number is the number of vertices, recovering the sharp Max-k-Cut label count. Prime powers can do better on other graphs: one vertex with a low valuation can see only part of the high-valuation shore, without giving those high vertices loops on that sheet.

## Four labels: an exact separation

Let G be the path on named vertices a₂,a₁,b₁,b₂, in that order. A squarefree realization needs three prime factors: a clique in this triangle-free path covers at most one edge, and three edge cliques suffice. The least odd squarefree modulus is therefore 105 (the edge-clique profiles are distinct, so CRT idempotent support labels are already distinct after centering).

With prime powers just **two distinct primes** suffice. At N=3³·5=135 take
```
a₁=5,   a₂=15,   b₁=9,   b₂=27.
```
The 3-adic valuations truncated at 3 are (0,1,2,3); the 5-adic valuations truncated at 1 are (1,1,0,0). The only nonzero pair products are a₂a₁, a₁b₁ and b₁b₂; all four squares are nonzero. One prime could never work: every vertex must then be below half the threshold, forcing all pair products nonzero.

Furthermore 135 is the least odd modulus **with just two distinct primes** that realizes this path. At either prime, the looped vertices form a clique of size at most two. Covering four vertices by the two looped cliques therefore forces a partition into two pairs, necessarily the end edges of the path. The one cross edge must appear on at least one of the two sheets. If that sheet has exponent 1 or 2, its two low vertices both have valuation zero, so a high vertex meeting one meets both: it cannot realize the single cross edge. At least one prime must have exponent ≥3, making 3³·5 the smallest possible odd size. Thus saving one prime does not save absolute modulus size in this example.

The [one-eighth wedge archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) preserves the signed multiplication orbits. The [wedge splitting atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-wedge-split-crt-height.md) preserves the individual prime constraints before rejoining them; here the prime sheets carry inequalities, not just a label indicating which phase is present. The [marked verifier dictionary](https://github.com/eliottcassidy2000/each-problem/blob/main/polynomial-hierarchy/marked-tournament-verifiers.md) keeps the single label attached to each vertex across all edge checks. No complexity claim about computing the optimum threshold cover, nor about an absolute-shtuka witness, follows.
