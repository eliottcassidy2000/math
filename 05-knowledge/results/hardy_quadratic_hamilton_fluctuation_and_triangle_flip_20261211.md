# Second-order Hamilton fluctuation and the scale of a score-preserving triangle flip

For a uniform labeled tournament let H, μ, Q be as in the [cyclic-triangle readout](hardy_triangle_readout_after_tiling_self_averaging_20261211.md), so Q is the exact degree-two projection of H/μ−1 and √N Q⇒N(0,2). Then
```
H/μ = 1 + Q + (Q²−E Q²)/2 + R,
E R² = O(N^−3).
```
In particular N(H/μ−1−Q)⇒χ²₁−1, not a second independent normal. The same distributional assertion holds for genuinely uniform unmarked tournaments, by the TV transfer.

There is a different finer scale for a concrete move on the metagraph. Fix three labeled vertices, condition their orientation to be a directed triangle, and reverse its three arcs, producing T′. The degree scores are unchanged; in this coupling
```
(E[(H(T′)−H(T))² | the triple is cyclic])^(1/2) / μ
  = Θ(N^−5/2).
```
This is a uniform-random local sensitivity result, not a statement about deterministic gaps between attainable counts.

## Fourth Fourier degree

Use independent fair signs on the unordered edges. A Fourier support contributing to H/μ has to be a union of vertex-disjoint paths. If it contains any odd-length path, reversing that marked block cancels the coefficient. When it consists of c even runs and d total edges, the coefficient has magnitude 2^c/(N)_d with the sign supplied by the coherent arcs. This is the block count in the [relative variance proof](hardy_unmarked_tiling_rank_histogram_transfer_20261210.md). In particular odd degrees vanish, and the squared mass summed over degrees ≥6 is O(N^−3) (even when weighted by the degree, since the k-th term is bounded by (C/N)^k).

At degree four the supports are either two vertex-disjoint two-edge wedges or a single four-edge run. The former terms have exactly the same signs as in Q²/2, and their coefficients differ by a relative O(1/N), since those in Q²/2 have magnitude 4/(N)_2² versus 4/(N)_4. There are O(N^6) such supports, so their squared discrepancy is O(N^−4). The O(N^5) single-run supports each cost O(N^−8) in squared norm.

In Q²/2, two distinct wedges that meet a vertex but have disjoint edges yield O(N^5) possible pairs; each four-edge support has bounded multiplicity, costing O(N^−3). When exactly one edge is shared the resulting support has two edges. For disjoint remaining edges there are at most four choices of the canceled common edge, so this costs O(N^−4). For remaining edges meeting, there can be O(N) choices of the canceled edge, but only O(N^3) surviving supports; each coefficient is then O(N·N^−4), so their squared cost is O(N^−3). Identical wedges only give the constant E Q²/2. These estimates prove the expansion and the limit by the known Gaussian law and N·E Q²→2.

## Conditional triangle reversal

The residual R in the expansion is invariant under relabeling a tournament. By the above estimates its **degree-weighted** squared Fourier mass is O(N^−3) as well. Consequently the sum of squares of its coefficients involving a specified edge is O(N^−5): sum over edges, count each support by its degree, and divide by binom(N,2) using symmetry. Flipping three specified independent signs changes R by at most O(N^−5) in mean square, since only supports meeting those edges can change. Conditioning that the specified triple is cyclic has cost at most four. On that event the score statistic Q and its square are unchanged, proving the upper bound.

For the lower bound fix a cyclic orientation on a,b,c. Conditional on it the other edge signs remain independent. For each choice of three distinct outside vertices x,y,z, take the exterior Fourier monomial on edges xa, by, yz. The coefficient of this monomial in the Hamilton-count **difference** comes from supports with an odd number of internal triangle edges. All three internal edges cannot occur in a Hamilton path; with just one internal edge there are three possibilities:
* ab joins the two exterior runs into a four-edge path, magnitude 2/(N)_4.
* ac creates two disjoint two-edge runs, magnitude 4/(N)_4.
* bc leaves odd runs and cancels.

Reversing the triangle doubles each of the first two contributions in the difference. Regardless of their relative sign, their different magnitudes leave a coefficient of magnitude at least 4/(N)_4. The Ω(N³) exterior supports just listed are distinct, so conditional Fourier orthogonality gives squared norm Ω(N³·N^−8). This matches the upper bound for either cyclic orientation.
