# Frozen arcs turn the append-only Ferrers envelope into named cut tests

The [Ferrers newcomer-score theorem](https://github.com/eliottcassidy2000/math/blob/339ccb2222e54824a55d2804e7744a6400b6da74/research/tournament-append-only-ferrers-majorization-score-envelope.md) solves the case where every arc touching a newcomer is free. The [balanced auxiliary construction](https://github.com/eliottcassidy2000/math/blob/80fd6425c0d808eb625e9caafd5abbac3fc44ab4/research/weil-grh-append-only-imbalanced-score-width-deficit.md) chooses one optimal profile in that case. Freezing even a few newcomer seams changes the right criterion: cuts must keep their labels, and any one of them can be the only obstruction.

Let A be the named newcomers of an arbitrary frozen old tournament. Some arcs with a newcomer endpoint are already assigned and immutable. For each old vertex i, let F_i⊆A be the still free arcs at that vertex, and specify that exactly ℓ_i of those arcs must be won by newcomers. Necessarily 0≤ℓ_i≤|F_i|. Let E be the set of unoriented free newcomer-newcomer pairs, and f_v the total fixed wins of newcomer v. To realize a given labeled *total* newcomer score t_v put y_v=t_v−f_v and R=|E|+Σ_iℓ_i. The exact criterion is
```
sum_v y_v = R, and for every S⊆A,
sum_(v∈S) y_v ≥ |E[S]| + Σ_i max(0, ℓ_i−|F_i∖S|).
```
Singletons force nonnegative y. The free arcs need not form cliques or have a prefix description.

## Cut proof and exact minimum-change construction

Make a flow network with a source, one node of capacity one from the source per free internal pair, one node of capacity ℓ_i from the source per old row, newcomer nodes, and the sink. Internal pair nodes can send their unit to either endpoint; old row nodes can send at most one to each newcomer in F_i. Newcomer v can send at most y_v to the sink. An integral flow of R orients every free arc with the required margins.

For a fixed set S of newcomer nodes on the source side, minimize the cut independently over the internal edge and row nodes. An edge with both endpoints outside or split contributes one; an edge wholly inside contributes zero. An old row contributes min(ℓ_i,|F_i∖S|). The newcomer-to-sink term is y(S). Thus this cut has size R+y(S)−|E[S]|−Σ_i max(0,ℓ_i−|F_i∖S|). Max-flow/min-cut proves the formula. It also gives a polynomial-time constructor and a specific violated named cut if infeasible.

If minimizing changes from a given reference orientation, give each internal edge choice cost zero for the reference winner and one for the other. On old row i give an arc to v cost −1 if v was the reference winner and +1 otherwise. Add the fixed constant equal to the number of free old-row arcs whose reference winner was a newcomer. The total equals the number of altered free arcs, since the row's cost counts gains minus retained original wins and the constant accounts for original wins lost. Integral min-cost flow therefore produces the minimum arc-change completion; no shortest-path assumption in the tournament is needed when the available graph has holes.

When all arcs touching newcomers are free, E is complete and F_i=A, so the right-hand side depends only on |S|. The worst cut of each size is the set of k lowest scores, exactly recovering the prior Ferrers rule.

## Every named cut can be the sole obstruction

Take any proper nonempty subset B⊂A whose complement C has at least three vertices. Use one old row, with its free arcs only to B and ℓ=1; the old vertex is fixed to beat every member of C. Leave all newcomer-newcomer arcs free. For the proposed target, take the internal scores of an orientation with all C→B and a strongly connected tournament on C, and add one virtual win to a single vertex of C. It has the correct total.

If S does not contain B, its required free old-row contribution is zero, and the target satisfies the inequality by the internal-edge count. If S strictly contains B but is not A, its nonempty proper intersection with C has an outgoing arc in the strongly connected tournament on C. The extra outgoing arc pays the compulsory old-row win. The full set passes by the chosen total. But S=B has no outgoing internal arc and receives no virtual win, so it fails by exactly one. No other cut fails.

Concrete six-newcomer example: take two directed triangles B and C and all C→B; ask for labeled scores (1,1,1 ; 4,4,5). All singleton, pair, four- and five-element cuts pass; the named first triple fails, requiring four wins where it has three. This is not a simple upper bound on any individual score. With no frozen seams, the same score list passes the all-free Ferrers test.

The same principle is visible in [ragged Pascal graph erasures](https://github.com/eliottcassidy2000/math/blob/0819ade895fb4498295c39140e8cf6327b3b0282/research/gilbreath-ragged-gap-pascal-series-parallel-graphic-decoder.md) and [the registered matrix seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md): a symmetric global read can discard the named register only while the available pattern is symmetric. These are finite extension and minimization results, not bounds for prime cancellation.
