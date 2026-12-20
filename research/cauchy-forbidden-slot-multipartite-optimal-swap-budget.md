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

## Exact budget with singleton shores, including the intermediate regime

Let q>0 be the number of singleton shores. If at least one other shore exists, let S be the largest non-singleton size and B=k−q−S the total of the others. The whole answer is:
```
(k²−q)/2                         if S≤B;
(k²−q+(S−B)²/q)/2                if B<S≤B+q;
kS                               if S≥B+q.
```
The endpoints agree. The all-singleton optimum is k(k−1)/2. The disconnected one-shore case is excluded.

Only the middle range needs proof. Put a=(S−B)/q∈(0,1]. Between the largest shore and other non-singleton shores use weight 2; between the largest shore and singleton slots use 1+a; between other non-singleton shores and the singleton slots use 1−a; among singleton slots use 1−a². Edges between other non-singleton shores get weight zero. These weights are nonnegative. Give each slot in the largest shore Gram vector +1, every other non-singleton slot vector −1, and each singleton vector −a. They sum to zero, and L=kI−J+G follows directly. Its trace gives the displayed middle cost.

For necessity, let g_x be any Gram vectors of the positive-semidefinite defect L−kI+J. Within a non-singleton shore i of size s_i, off-diagonal inner products are all 1. The squared length of its vector sum v_i=∑_(x in i)g_x is s_i² plus the excess of its total degree over ks_i; thus ‖v_i‖≥s_i. For a singleton its squared length is its degree minus k−1. All these shore sums add to zero. Let t be the sum of singleton lengths and Δ the sum of length excesses of the non-largest non-singleton shores. Polygon closure requires t+Δ≥S−B=qa. By Cauchy the singleton squared lengths cost at least t²/q. Each excess length δ on another non-singleton shore costs at least 4δ in squared length because s_i≥2. The largest shore's own excess costs nonnegatively. If t≥qa the singleton cost already meets qa². Otherwise,
```
t²/q + 4Δ ≥ t²/q + 4(qa−t) ≥ qa²,
```
because qa²−t²/q=(qa−t)(a+t/q)≤2(qa−t). These are the excess costs above the baseline trace k²−q. Dividing by two proves the middle optimum. Equality forces t=qa, all singleton lengths equal, and all non-singleton shores to have zero excess. Equality of the vector triangle inequality then aligns every other shore opposite the largest. Zero degree excess in a non-singleton shore kills its internal contrast subspace, so its individual Gram vectors equal the average shore vector. This recovers the displayed weights and proves uniqueness in the middle regime. The endpoint S≥B+q is precisely S≥k/2 and follows from the weighted bipartite construction above.

For one non-singleton shore and q singletons, setting B=0 reproduces Hadamard's missing-clique formula in both branches. For a strict mixed example, shore sizes 4,2,1,1,1 give a=2/3 and minimum 119/3 rather than the raw trace lower bound 39.
