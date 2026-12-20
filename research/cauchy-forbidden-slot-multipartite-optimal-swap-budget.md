# Optimal swap weight when every shore forbids internal swaps

[Hadamard's gap reduction](https://github.com/eliottcassidy2000/math/blob/6f397c65228d3a26ace7046d8a1d0a5909fe9b36/research/hadamard-forbidden-slot-general-network-and-missing-clique-budget.md) says preserving the unordered spectral gap means asking for a weighted slot Laplacian with λ₂≥k. Suppose the k slots are partitioned into at least two shores of sizes s_i≥2, all swaps within any shore are forbidden, and any cross-shore swap may receive nonnegative weight. Write S=max s_i. The exact minimum total undirected swap weight is
```
max(k²/2, k S).
```
With just one shore no finite budget suffices. For balanced shores (S≤k/2), all optimum schedules have a geometric description: choose unit vectors u_i with ∑ s_i u_i=0, then put weight 1−⟨u_i,u_j⟩ on each cross edge between shores i,j. Conversely every optimizer is obtained by such a Gram matrix. At the boundary S=k/2 the schedule is unique: weight two across the balanced bipartition, and zero on every other edge.

## Lower bounds and saturation

Let J be the all-ones matrix. The spectral condition is L≥kI−J. On a shore of size s≥2, use the projection onto its coordinate contrasts: because the shore has no internal edges, the Laplacian trace there is (1−1/s) times its total degree. The lower bound on this trace is k(s−1), so the degree sum of the shore is at least ks. Summing gives total edge weight≥k²/2. Also the largest shore has no internal edges, so its degree sum is at most the total edge weight, giving ≥kS.

When S≥k/2 choose the complete bipartite graph joining that shore to all the others, with weight k/(k−S) on each such edge and zero elsewhere. The three nonzero eigenvalue types of this weighted graph are (k−S)w, Sw, kw, so the gap is k and the weight is kS.

When S≤k/2, vectors of lengths s_i can form a closed planar polygon, giving the displayed unit vectors. One elementary construction criterion is that the attainable lengths of a sum of prescribed planar vectors range from max(0,2S−k) to k: append one vector at a time, using the triangle-inequality interval of lengths. Set an auxiliary Gram vector at each slot equal to its shore's u_i. The Gram matrix G of all these vectors has zero row sums since the weighted polygon closes. The weight construction has degree k and the Laplacian identity L=kI−J+G. Thus L meets the spectral requirement at cost k²/2.

## Why these are all balanced optimizers

At equality every shore degree trace equals its lower bound. The positive-semidefinite defect L−kI+J therefore kills each within-shore contrast: a positive-semidefinite form of trace zero on a subspace vanishes there, including cross terms. Hence every row of cross weights from one shore agrees with every other row from the same shore, every individual degree is k, and the defect has diagonal entries one. A Gram representation gives one unit vector u_i per shore (equal diagonal and equal rows within a shore force identical Gram vectors). The row sums give the closure equation, and the off-diagonal entries give 1−⟨u_i,u_j⟩. At S=k/2 equality in the triangle inequality forces all smaller-shore vectors to point directly opposite the largest shore's vector, proving uniqueness as a weight assignment.

For three shores the Gram weights simplify to
```
w_ij = k(k−2s_l)/(2s_i s_j),    {i,j,l}={1,2,3},
```
in the balanced regime. Four equal shores already admit different optimizers: square vectors give weights 1 and 2, while a regular tetrahedron of vectors gives every cross weight 4/3. Both cost exactly k²/2.

**Singleton extension in the balanced residual case.** If q shores are singletons and the largest remaining shore is at most half of the remaining k−q slots, the exact optimum is (k²−q)/2, including the all-singleton case. A singleton has degree≥k−1 by its single-coordinate Rayleigh test; the old trace bound applies to each larger shore. Give every edge incident to a singleton weight one and use the polygon optimum on the non-singleton part. The singleton contrasts then have rate k and the other contrast rates increase by q, attaining the combined bound. This statement does not classify the case where one non-singleton shore dominates that residual part.

The geometry is a vector closure constraint rather than a coincidence of counts. Compare the [contingency-table repair colors](https://github.com/eliottcassidy2000/math/blob/e98a165944d46b20fe975d773947052843726a9a/research/cauchy-gilbreath-permutation-repairs-fixed-contingency-table.md) and the [named-slot visibility formula](https://github.com/eliottcassidy2000/math/blob/90200f68f33fe5be9fa9080b13df2b7b92f6ee91/research/cauchy-forbidden-slot-full-marked-young-spectrum.md). These remain abstract repair networks, not an assertion about actual prime gaps.
