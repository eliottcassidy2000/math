# The cube prism reaches the layer bound, but fixed low degree cannot keep it on all rungs

The [hypercube prism](https://github.com/eliottcassidy2000/math/blob/c076136f26f194afcdd5f718d66ea23a55de20a1/research/hadamard-bsd-prism-hypercube-spectral-conditioning.md) gives noise amplification 1/√2 on its designated rungs, optimal because of the layer contrast. That does not imply the same uniform conditioning at a fixed cut distance as the shores grow. In fact there is a sharp asymptotic distinction. For simple connected j-regular bipartite bases with unbounded equal shores, the best asymptotic *spectral* prism amplification for j≥3 (without a separate binary cut constraint) is
```
1 / sqrt( min(2, j − 2 sqrt(j−1)) ).
```
This is a local Euclidean norm after the stated old-register and shared-edge coordinate transformations. It is not a bound on the raw recursive bank or an arithmetic height estimate.

**Lower bound.** For the bipartite base, nontrivial adjacency values come in ± pairs, and λ₂(L)=j−λ₂(A), where λ₂(A) is the second largest signed adjacency value. The Alon–Boppana lower bound gives liminf λ₂(A)≥2√(j−1) along any such growing family. Since the prism's gap is min(2,λ₂(L)), this is the claimed lower bound on limiting noise. There is no conflict with a one-off cube or a family whose degree grows.

**Attainment.** The [Marcus–Spielman–Srivastava bipartite Ramanujan 2-lift theorem](https://arxiv.org/abs/1304.4132) supplies an infinite tower starting from K_(j,j), since the old nontrivial eigenvalues are retained and the new ones lie in [−2√(j−1),2√(j−1)]. This attains the displayed spectral optimum. The binary cut constraint additionally asks that the base have edge connectivity j; that does not follow immediately at the small degrees from the displayed spectral bound.

For j≥7 the spectral gap is ≥2 and does guarantee j-edge connectivity in any simple j-regular graph: for the smaller side a of a cut, if a≤j then the cut has at least a(j−a+1)≥j. If a>j, the Rayleigh cut bound gives λ₂ a(1−a/N)≥a>j. Hence for j≥7 the Ramanujan sequence attains the layer-contrast bound with full binary distance j+1 and no extra queries on unboundedly many equal-shore rungs. For j=3,4,5,6, Alon–Boppana gives j−2√(j−1)<2, so no large fixed-degree sequence can attain the cube's exact layer bound, even before imposing binary cut j. At degree j=2 the only connected bases are cycles, and the amplification grows linearly in the shore size; at degree one there is no connected growing family.

The two requirements are thus distinct: the cut controls arbitrary missing signs, while the continuous Gram estimate controls squared noise. The same finite invariant can optimize both once the degree is at least seven on these rungs, but not by merely retaining the original cyclic neighbor order.
