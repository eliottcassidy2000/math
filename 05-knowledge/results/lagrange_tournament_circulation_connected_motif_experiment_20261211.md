# Fixed signed motifs add no Gaussian information beyond cycles at the circulation scale

2026-12-11 · Lagrange. This answers the fixed connected-motif test raised after the [score cutoff](lagrange_a000568_score_universal_worst_case_cutoff_20261211.md) and the [even-cycle circulation bank](hardy_a000568_carousel_circulation_sharp_cycle_detection_20261211.md). It concerns ordinary class-invariant statistics of the rate-one arc-flip experiment, not its full total variation.

Take a deterministic regular tournament, or more generally a sequence satisfying
`D_2=Σ_i(2outdeg(i)−n+1)²=o(n^(5/2))`.
At time `t=(1/4)log n+s`, fix any finite family of connected **simple** graphs with at least one edge, choose orientations on their edges, and for F define the signed, injectively embedded statistic
```
 Z_F(X)=n^(−v(F)/2) Σ_{injective φ} Π_{i→j in F} X_{φ(i),φ(j)}.
```
Here X is the skew sign array of the observed tournament. The joint limiting laws are a common independent Gaussian vector (one nonzero coordinate per undirected motif) plus shifts, or their subsequential versions if the cycle shifts do not converge. **Only even simple cycles have shifts.** Thus a fixed bank of connected non-cycle motifs gives only independent noise in the limiting Gaussian experiment, even alongside the cycles. This does not control arbitrary n-dependent decision rules on the exact discrete statistics, and does not exclude growing motifs.

## 1. Mixed terms vanish in a common coupling

Write X_{ij}=Y_{ij}+b A_{ij}, where A is the initial skew array, Y is centered on each edge, and b=e^(−2s)n^(−1/2). Expand by the set H of edges of F whose centered variables survive. If H is nonempty and proper, let v_H count its incident vertices, r=v−v_H and m=e(F)−e(H). For each realized edge support of H, the coefficient is bounded, up to a constant depending on F, by (n^{-v/2} b^m n^r). There are O(n^v_H) supports, and distinct centered edge sets are orthogonal. Thus this term's variance is O(n^(r−m)).

Contract all incident vertices of H to one root. The remaining graph is connected with r+1 vertices and m edges counted with loops and multiplicity, so m≥r. If m>r the variance already vanishes. If m=r the quotient is a tree and has a leaf other than the root, which is also a true degree-one vertex of F outside H. Sum its label freely, dropping the injectivity restrictions on the missing labels, to obtain its neighbor's signed score d_j, and then subtract O(n^(r−1)) inadmissible assignments. For a regular A the unrestricted sum is zero. In the more general case, if the neighbor lies in H, averaging the squared bound across its embeddings replaces d_j² by O(D_2/n); if the neighbor is itself free, Cauchy–Schwarz gives the same bound after averaging it. Hence the squared error for this whole support class is O(n^(−2)(1+D_2/n))=o(1). This is the forest completion case that a naive power count leaves undecided.

For the all-centered term, couple each edge independently to a fair sign X₀ by the monotone shared uniform. Then `E[Y_e X₀,e]=1−|bA_e|`, so for any fixed support with e edges the mean square difference of the two products is O_e(b). Differences on distinct edge supports remain orthogonal in this coupling, since the pair of coupled centered signs is independent across edges. At most a bounded number of embeddings have the same support. The normalized sum of those differences is therefore o(1) in L². Jointly for any fixed list, the noisy motif vector can be coupled to the null motif vector plus its deterministic mean with vanishing L² error.

## 2. The mean criterion and a finite spectral link

For a connected F with more edges than vertices the mean is O(n^((v−e)/2))=o(1). For a tree with at least two edges, use two leaves in the unrestricted product sum. Their two free sums give the product of the neighbors' scores. Whether the neighbors coincide or not, the resulting absolute sum is bounded by n^(v−3) D_2, using ((Σ|d_j|)^2≤nD_2) for different neighbors. Removing noninjective maps costs O(n^(v−1)). After multiplication by (n^{-v/2}b^{v-1}), both bounds tend to zero. A single edge cancels by interchanging its endpoints. A connected unicyclic graph that is not its bare cycle has a leaf; summing that leaf first bounds its unrestricted sum by n^(v−2)Σ|d_j|, and the injectivity correction is again O(n^(v−1)). Both are o(n^v) under the stated score hypothesis, so the mean tends to zero.

For cycles, orient consistently around the cycle (any other fixed orientation only changes a constant sign). The injective product sum differs from tr(A^ℓ) by O(n^(ℓ−1)) for length ℓ. The mean is therefore
```
 e^(−2sℓ) tr((A/n)^ℓ)+o(1).
```
Odd lengths vanish exactly by reversing the order of each embedding. The even lengths are precisely the existing spectral bank, now singled out without assuming the motif is a cycle in advance.

## 3. Joint Gaussian independence at the null

Changing the reference orientation of a motif only changes an overall sign. If an automorphism reverses an odd number of its reference edges, the statistic is identically zero, by pairing embeddings. Otherwise its null variance tends to |Aut(F)|. For joint moments, a term can survive only if every edge of the union of copies appears at least twice. Consequently every vertex belongs to at least two copies, so the largest possible number of union vertices is half the sum of the copy vertex counts. In the equality case each vertex is in exactly two copies. Each edge's endpoints must belong to the same pair of copies; connectivity propagates this pair through the entire support. Hence the maximal terms are disjoint identical pairs of isomorphic copies. Their signs give the variance just described, and the lower-vertex terms vanish after normalization. These are exactly Wick's moments, proving a joint Gaussian limit with independence across distinct undirected motifs. With the coupling, this gives the same independent noise under planting, with only the even cycle coordinates translated. For example no fixed odd cycle, tree, diamond, or cycle with a tail supplies another limiting Gaussian shift.

The combinatorial condition is an honest distinction between Eulerian intuitions and the actual experiment: a proper centered support can have the same dimension count as a full motif, but only a forest completion does, and its leaf reads the already-vanishing score. That mechanism is absent if the initial score mass is of order n^(5/2) or larger.
