# Moore shell recovery improves to ten and eighty-five erasures

This strengthens the [uniform star estimate](https://github.com/eliottcassidy2000/math/blob/289ddfd5bc344bca571e9dd64160d5a6427cc67e/research/ramanujan_moore_graph_deeper_erasure_decoder_20261214.md) by picking a vertex whose erased two-step losses pay for its erased degree. It gives a second consequence: above degree three, the Petersen ambiguity cannot generalize by switching a single cell in the sense of Godsil–McKay.

## Named erasure theorem
Let G be a triangle-free strongly regular graph with parameters (k²+1,k,0,1). Suppose k≥7 and k≥2t+3 with t≥1. The parameter set and named induced survivor graph uniquely determine a completion after at most k+1+t erasures, up to permuting the erased labels. There is a polynomial-time decoder. For k=7 this permits 10 erasures; for k=57 it permits 85 if the graph exists.

At an intermediate step with s=k+1+τ vertices still erased, take τ>0 and suppose no visible row has erased degree 1. The [two-step budget](https://github.com/eliottcassidy2000/math/blob/289ddfd5bc344bca571e9dd64160d5a6427cc67e/research/ramanujan_moore_graph_deeper_erasure_decoder_20261214.md) at an erased vertex w is
```
Σ_(visible x∼w) (|N(x)∩erased|−2) + b(w) ≤ τ,
```
where d(w) is erased degree and b(w) counts erased sites reached at distance two by an erased intermediate. The terms are nonnegative. In particular every visible row with an erased neighbor has size at most τ+2. The count of exact-two visible neighbors of w is at least k−τ+b(w)−d(w).

Unless the erased graph is a perfect matching, it has a vertex with b(w)≥d(w). If there is an isolate use it. If a leaf has an erased neighbor of degree at least two use the leaf. Otherwise degree-one vertices occur only in isolated edges, so choose any vertex of a remaining component of minimum degree at least two. Each of its neighbors contributes a distinct second neighbor, as there are no triangles or 4-cycles. Its star of exact-two rows has size at least k−τ≥τ+3≥4. This is strictly larger than the maximum row size. Four pairwise intersecting exact-two rows identify the star, and taking everybody that meets all its rows reconstructs the entire missing column.

If the erased graph is a perfect matching, b=0 and d=1 everywhere. Let q be the maximum size of a visible row. For q=2 any star has size k−1 and works. For q≥3 choose an erased vertex on a size-q row. Its larger-than-two neighboring rows have already spent q−2 units on that one row, so there are at most τ−q+3 such rows total. The chosen vertex consequently has at least k−τ+q−4 exact-two neighbors. This is at least q+1≥4 because k≥τ+5: for τ≥2 it follows from k≥2τ+3, and for τ=1 from k≥7. The same star read decodes it. The algorithm need not know the erased graph: it reads q from the Gram diagonal and looks for any star with at least max(4,q+1) exact-two rows. Add the recovered vertex to the visible set and repeat. At τ≤0 the earlier decoder applies.

## A single switching cell is a Petersen-level obstruction
In the [Godsil–McKay construction 2.1](https://users.cecs.anu.edu.au/~bdm/papers/GodsilMcKayCospectral.pdf), take one proper switching cell of even size s≥4, internally regular of degree d. Every visible vertex sees 0, s/2 or s cell vertices. For a fixed cell vertex, each visible neighbor uses at least s/2−1 of its nonadjacent cell partners as common-neighbor pairs, with no repetition since μ=1. Thus
```
(k−d)(s/2−1) ≤ s−1−d .
```
For s=4 this yields k≤3. For s≥6 it forbids k−d≥3. If k−d=2 it yields d≤1 and hence k≤3. If k−d=1, visible neighborhoods partition the cell into one full group or two half groups. A cell vertex can have at most one neighbor in each group: two would share that cell vertex and the same visible vertex. So d≤2 and again k≤3. The remaining k=d would disconnect the graph. A cell of size two only relabels the two sites. Thus in a Moore graph of degree at least four no single-cell Godsil–McKay move can produce a new registration. This does not rule out multiple-cell switching or all other kinds of distant ambiguities.

The [Petersen first-stall proof](https://github.com/eliottcassidy2000/abstract-structures/blob/92f193a9ad46a9131b888dec931c6b2e8a02f802/abstract-concepts/erased-strongly-regular-neighborhoods-petersen-switch.md) gave precisely the small exception. The proof here also borrows the distinction from the [two-loss shadow ledger](https://github.com/eliottcassidy2000/math/blob/caa98772926953a358529a722a6fa609b303edc9/research/erdos151_shadow9_distributed_three_losses_and_two_loss_residue.md) between an aggregate budget and a named source of spent capacity. No order threshold is proved for #151.
