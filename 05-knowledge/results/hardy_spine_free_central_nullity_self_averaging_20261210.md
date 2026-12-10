# The central cut nullity self-averages over spines of one unmarked tournament

Choose a uniform unmarked tournament node on N vertices. On a directed Hamilton spine, let X be the matrix over F₂ of arcs from its first m=⌊N/2⌋ vertices to the remaining m+ε, where ε=N mod 2. Let K=m−rank X be the left nullity. Write μ_T for the conditional law of K when the node T is fixed and the spine is uniform.

**Theorem.** Along each parity, μ_T tends in expected total variation to the limiting left-nullity law of an iid binary m×(m+ε) matrix. This also holds for nodes merged by converse. Thus the central part of the rank data has a deterministic, spine-independent typical law *inside a typical node*, not just after averaging over the node. It does not assert that the entire joint cut profile self-averages or that a canonical spine works.

The proof strengthens the [one-spine transfer](hardy_unmarked_tiling_rank_histogram_transfer_20261210.md) using the correlation of two spine cuts.

## 1. Two cuts and the exact overlap of their constraints

Fix two ordered spines and assume their directed path arcs are compatible. Write their row sides as A∪B and A∪C, and their column sides as C∪D and B∪D, respectively, with A,B,C,D disjoint. Assume all four sizes are at least N/8. Before requiring the path arcs, all unordered edges are independent orientation bits. On the common blocks, A×D uses the same orientation in both cuts, and B×C uses transpose and complement in the second. Complements alter constants, not linear constraint spaces.

For fixed test dimensions r,s, choose independent uniform subspaces U₁≤F₂^(A∪B), U₂≤F₂^(A∪C) of dimensions r,s. Requiring U_i to annihilate its cut is a family of linear equations on edge bits. Its coefficient space V_i is U_i tensored with all columns of that cut. Use U_(i,J) for the subspace of U_i supported entirely on J.

The spaces V₁ and V₂ share only A×D and B×C. To belong to their intersection, their private blocks must vanish. On A×D, each column of the common constraint must lie in U_(1,A)∩U_(2,A). On B×C, both the column restriction U_(1,B) and the row restriction U_(2,C) must hold. The latter space is their tensor product, by choosing bases beginning in the designated subspaces. Therefore their joint rank before fixing the path arcs is
```
(r+s)(m+ε) − Δ,
Δ = |D|·dim(U_(1,A)∩U_(2,A)) + dim(U_(1,B))·dim(U_(2,C)).
```

## 2. Prescribed path arcs cost nothing on typical tests

Fixing the path arcs removes the coordinates of a graph of maximum degree at most four. Let E be the coordinate subspace supported on those arcs. The loss of further equation rank is dim((V₁+V₂)∩E). It is bounded by a constant depending only on r,s, uniformly in N and in the subspaces. Here is a useful way to bound it.

A matrix whose columns lie in an r-dimensional space is determined by at most r selected rows (a coordinate information set for that space). If it is supported on a degree-four graph, its dimension is consequently at most 4r. The same holds with rows and columns exchanged. For a sum of a column-space restriction and a row-space restriction, the two information slices together determine the sum: apply the coordinate reconstruction projection on the rows, then the complementary row projection on the columns. Thus a degree-four intersection with such a sum has dimension at most four times the total of the dimensions of the two restrictions.

Project V₁+V₂ to its four private rectangles. Each has a column-space restriction of dimension at most r or s, and each rectangle is supplied by just one cut; the image of the sparse intersection therefore has bounded dimension by the information-set argument. In the kernel of this projection, each V_i contribution is supported on the shared rectangles. On A×D their sum has column-space restriction U_(1,A)+U_(2,A); on B×C it has the sum of the column restriction U_(1,B) and row restriction U_(2,C). The same argument bounds its sparse intersection. This proves the uniform bound on the rank loss.

Moreover with probability 1−exp(−cN+O(log N)) over the test subspaces, every nonzero vector in U₁ has weight greater than four on each of A,B, and every nonzero vector in U₂ has weight greater than four on each of A,C. Indeed for a fixed test dimension the expected number of bad vectors is bounded by the probability that a uniform nonzero vector has such a low-weight restriction, times 2^r−1 or 2^s−1. On this typical event no nonzero column constraint of either cut can be supported on the shared plus prescribed edges: on its private rows the column would have weight at most four. Thus Δ and the sparse intersection dimension are both zero. All affine equations then have their full rank on the remaining unforced bits, whatever constants the path arcs impose.

Finally the overlap correction on atypical tests is uniformly integrable. If h=dim(U_(1,A)∩U_(2,A)) is positive, count j-dimensional subspaces in A and use the probability that a fixed one lies in each random test subspace. For each fixed j≥1 this gives
```
Pr(h≥j) ≤ C_(r,s) 2^[j(|A|−2m+r+s)].
```
Since |D|=|A|+ε and |B|,|C|≥N/8, multiplying by 2^(j|D|) still gives an exponentially small bound. Summing over the finitely many possible h, and using the bounded second term of Δ and the bounded prescribed-coordinate loss, shows that atypical tests contribute o(1) *relative to* the baseline joint annihilation probability. If h=0, the bounded amplification times the atypical probability already suffices. Inconsistent equations can only reduce the contribution.

Thus for each fixed r,s, uniformly over compatible balanced cuts, the joint annihilation probability averaged over the test subspaces is (1+o(1))2^(-(r+s)(m+ε)).

## 3. Mixing over spines

In an iid tournament tilt its probability by H(T)², where H counts directed Hamilton spines, then select two independent uniform spines from T. Equivalently choose two uniform permutations and condition on both being directed. The squared size bias costs o(1) in TV: the [variance computation](hardy_unmarked_tiling_rank_histogram_transfer_20261210.md) gives E(H/EH−1)²=O(1/N), and Cauchy–Schwarz applied to the difference of its square and one gives the claim. The unlabeled or converse-merged stabilizer tilt also costs o(1) by that same note.

Nearly all permutation pairs under the conditioning have all four cuts of size ≥N/8. Before conditioning this follows from the usual hypergeometric concentration. The conditioning weight is zero for conflicting shared path arcs, and otherwise 2^J up to normalization, where J counts shared unoriented path arcs. Its second moment is bounded: for any k chosen arcs along the first path, forcing the second permutation to contain them joins them into runs; each run has two orientations. Thus E binom(J,k)≤binom(N−1,k)·2^k/(N)_k≤2^k/k!, and E4^J≤exp(6). Cauchy–Schwarz transfers the balance probability, and the normalization tends to one by the same spine variance result.

For the two nullities K₁,K₂, testing uniform subspaces gives mixed expectations of binary Gaussian binomials [K₁ r]₂[K₂ s]₂. On the balanced conditioning these tend to the product of the iid single-matrix test limits, since each cut has [m r]₂ or [m s]₂ candidate subspaces and the averaged joint annihilation probability was just proved. These expectations determine the joint limit here by finite truncation, without a general moment-determinacy assumption. For nullity k use
```
1_(K=k) = Σ_(j≥0) (−1)^j 2^[j(j−1)/2] [k+j k]₂ [K k+j]₂ .
```
The absolute error after truncating is bounded pointwise by the next summand in absolute value (the partial q-binomial identity). Its limiting expected value tends to zero as the cutoff grows: [m r]₂2^(−r(m+ε)) is O(2^(−r²−εr)) with a constant uniform in r, while the coefficient grows like 2^(j²/2+O_k(j)). For two indicators the error is bounded by the two next terms plus their product, so the mixed moments give the same conclusion. Unbalanced cuts can now be discarded for probabilities rather than moments. The two nullities consequently converge jointly to independent copies of the iid limit.

Conditional on the node, the two spines are independent. Hence for each fixed k, E μ_T(k) and E μ_T(k)² tend to the limiting atom and its square. The atom therefore converges in L². Summing on any finite window and using marginal tail tightness proves expected total variation convergence of the entire one-cut law. Converse reversal together with reversing the spine merely transposes the balanced cut, and for the odd case one can take the mirrored central cut on the reversed representative; equivalently average the two orientations, each covered by the same conclusion for a uniform labeled tournament.
