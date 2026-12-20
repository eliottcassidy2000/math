# Lift the entire comparison graph, not each rail separately

[Euler's fixed-degree prism](https://github.com/eliottcassidy2000/math/blob/5806f885a8be13bf22521b5ff35d2e1dcfe69086/research/euler-bsd-prism-fixed-degree-spectral-optimality.md) uses two copies of the same bipartite rail, connected by the identity matching. Matched long-wavelength modes are then retained in both copies. Keep the *named* seam and the query budget, but allow the two rail edge sets to differ. The sharp transition shifts from rail degree seven to rail degree six.

## Model and result

After the old register has been decoded, an edge in the comparison graph is an additive difference of two new-state coordinates, up to known offsets and the fixed real coordinate transformations of the prism model. Take two equal layers with two equal types per layer. Each layer has a simple bipartite (d−1)-regular rail, with edges between types. The interlayer edges are a perfect matching preserving type. A lift retains this exact structure, and the matching can be made the identity by naming its endpoint pairs. Nothing requires the two edge sets to coincide under that naming. With N vertices the query count remains Nd/2. Real least-squares amplification modulo constants is 1/sqrt(λ₂(L)); binary comparison distance is edge connectivity. The latter follows directly because the support of nonzero differences of a binary vertex function is its cut.

For every d≥3 the optimal asymptotic amplification, *with distance exactly d*, is
```
1 / sqrt(min(2, d − 2 sqrt(d−1))).
```
For d≥7 the value 1/sqrt(2) is exact on a tower of doubling sizes. For d≤6 it is unattainable on unbounded sizes. In particular rail degree six suffices even though two identical degree-six rails cannot do so on unbounded sizes.

## Proof

The signs +1 and −1 on the layers form an exact Laplacian eigenvector of eigenvalue 2. [Alon–Boppana in Nilli's form](https://www.sciencedirect.com/science/article/pii/0012365X9190112F) bounds the other possibility by d−2sqrt(d−1)+o(1) on arbitrary growing simple d-regular comparison graphs. These give the upper bound on the gap.

Start with two copies of K_(d−1,d−1) and match like labels. Its signed adjacency spectrum consists of ±d, ±(d−2), and ±1 with multiplicities (the direct tensor-sum calculation). In a graph cover the old eigenvalues are retained, as are the layers, types, and the matching. Global bipartiteness uses opposite color conventions on the two layers. Apply [MSS Theorem 5.3](https://arxiv.org/pdf/1304.4132#page=8) to the **whole** graph, even when the base itself is not Ramanujan: each 2-lift can add only new eigenvalues of absolute value at most 2sqrt(d−1). Thus each new Laplacian gap is at least min(2,d−2sqrt(d−1)). For d≥7 this is 2. A gap of 2 implies distance d: for a cut with smaller side size s≤d, there are at least s(d−s+1)≥d crossing edges; for d<s≤N/2 the cut Rayleigh bound gives ≥2s(1−s/N)≥s>d. A singleton gives equality.

To impose distance d also at d=3,4,5,6, take random n-covers of the same simple base. [Bordenave's random-lift theorem](https://arxiv.org/abs/1502.04482) gives the same lower gap bound up to o(1) with probability tending to 1, and the layered structure is again preserved. A cut with fewer than d edges can only have smaller side s>d. The Rayleigh bound with a fixed positive spectral gap bounds s above by a constant depending only on d. Its internal graph has e≥(ds−d+1)/2>s (including d=3 and s≥4). A fixed labelled graph with s vertices and e edges embeds in the cover with probability of occurrence O(n^(s−e)): count O(n^s) assignments over the finite base, and for each base edge its random permutation must realize the specified disjoint pairs, an event of probability O(n^(-number of pairs)). Inconsistent choices have probability zero. There are only boundedly many candidate graphs. Thus with high probability no such cut exists. Singleton cuts give exact distance d. The lower bound on achievable amplification and this family prove the formula.

## Transfer, and what is not transferred

* [Named versus census in broadcasting](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md): the old layer quotient can remain exact without freezing the matching of modes within the fibres.
* [Petersen marked-cut stability](https://github.com/eliottcassidy2000/math/commit/105bf1d6667e50170a16a332d7781123bc07d3a1): the boundary-degree and real squared-noise certificates need not be the same; here a cut estimate or an additional bounded-support test closes the distinction.
* [Gauss's root insertion turnover](https://github.com/eliottcassidy2000/math/blob/310747b9ea1d787db1556423c6429b98f9b8cc5f/research/gauss-bsd-mixed-bank-root-insertion-turnover.md): a covering tower preserves the labelled *quotient*, not necessarily a copy of every old query on a common vertex subset. No claim about a no-turnover tower follows.
* This improves the finite comparison conditioning at fixed query count. It is not a uniform arithmetic height bound. The [prime-field simplex-jet inequality](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md) addresses a different cost in the manuscript: it changes the auxiliary congruence ideal. Lifting a comparison graph does not supply such a congruence.
