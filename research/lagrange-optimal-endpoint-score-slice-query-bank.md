# An optimal query bank on one unequal score slice

For the [all-grade load and skew kernel](https://github.com/eliottcassidy2000/each-problem/commit/c5b7d5a4adbb1c688451062caec1c2234bb3dd84), write the read as
R(a,b)=4F(a,b)=d·(b−a)−aᵀKb.
The two sign vectors have fixed distinct means α,β in (−1,1). An explicit fixed bank of exactly m(m+1)/2 legal scalar reads recovers every (d,K), with no assumption that the register comes from a physical tournament. This is optimal in the unrestricted real linear model, not a lower bound for the discrete library of tournaments.

1. Pick lexicographic base assignments a₀,b₀ at the prescribed scores. On each shore the possible one-swap moves form the edges of the complete bipartite graph between the plus and minus indices. Use a spanning tree: take all edges from the least plus to all minuses, and all edges from the least minus to the remaining pluses. The m−1 signed changes uᵢ and vⱼ from these swaps are bases of U=1⊥, because they are twice the oriented tree incidence columns.
2. Read the base and all 2m−2 one-shore swaps. Their differences determine the two linear functionals gₐ=−P(d+Kb₀), g_b=P(d+Ka₀) on U, using the Euclidean representative, where P projects to U.
3. Order the (m−1)² pairs (i,j) lexicographically. Keep the wedge uᵢ∧vⱼ whenever it is independent of previously kept wedges. Both families span U, so exactly binom(m−1,2) wedges are kept. For each kept pair read the single both-shores swap. Subtract its two one-shore reads and add back the base read: the result is −uᵢᵀKvⱼ. Thus the kept mixed reads reconstruct K₀=PKP exactly. This finite integer selection depends only on m and the scores, not on any measured values.
4. Recover k=K1 by
   k=[gₐ+g_b−K₀(a₀−b₀)]/(α−β).
   Indeed K=K₀+(k1ᵀ−1kᵀ)/m. Now g_b determines Pd; the base read determines the constant component of d, since the sum of b₀−a₀ equals m(β−α).

The count is 1+2(m−1)+binom(m−1,2)=m+binom(m,2). Fewer scalar linear reads cannot separate a real vector space of this dimension, even adaptively: on the zero transcript their common nullspace still contains a nonzero register. For a formal multigrade read the same bank works simultaneously by applying the decoder coefficientwise; no claim that one scalar evaluation recovers every coefficient.

The same chosen measurements at equal means span the quotient by precisely the gauge described in the source: they recover K₀ and the linear functional P(d+αk), but neither k nor the constant part of d separately. At equal means there is an additional count improvement: use equal bases a₀=b₀ and equal trees on both sides. Skip the base read (identically zero); measure only the first-shore swaps, since the second-shore values are their negatives. Then measure both swaps for each pair i<j. This gives (m−1)+binom(m−1,2)=binom(m,2) queries, the exact quotient dimension.
