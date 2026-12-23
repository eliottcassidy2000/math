# Joint affine parity read: exact coset-radius characterization

Circular pass 60, directory 000222. Security-game source methods excluded; directory disposition is independent graph-query mathematics, not a source proof review. Extends the preceding standalone single-parity statement without any security scenario.

Let x be uniform on a known affine Boolean fiber x0+V, and identify its character group with V*=F_2^M/V^perp. Define d(a) as minimum physical support size of a representative of a character. Set S_T={a:d(a)<=T}. Suppose the exact target is the ENTIRE parity register corresponding to a subspace W<=V*. In the standard abstract bit-query model its exact quantum query complexity is
```
Q_exact(W)= min_{a∈V*} max_{w∈W} d(a+w).
```
This is not the maximum of individual half-distances; it is the radius needed to fit one full affine copy of the requested character space.

Necessity. Any exact T-query quantum read can be taken pure by storing intermediate outcomes and workspace. Its final states have character expansion ψ_x=∑_{a∈S_T} χ_a(x)|v_a⟩, because after T coordinate queries each amplitude has real multilinear degree<=T, and reducing Walsh supports on the affine fiber gives precisely admissible classes in S_T (known shift absorbed in coefficients). Input pairs differing by h with W(h) nonzero have different output labels, so their states are orthogonal under exact distinguishability. Average ⟨ψ_x,ψ_(x+h)⟩ over uniform x. Orthogonality of characters gives ∑_a ||v_a||² χ_a(h), which vanishes outside W^perp. Fourier inversion then forces the nonnegative weights ||v_a||² to be invariant under translation by every element of W. Their sum equals one by state normalization. Consequently some positive-weight coset a+W lies entirely in S_T. This proves the lower bound.

Sufficiency in the elementary mathematical phase-query model: if a+W⊆S_T, choose a minimum-size representative of each character in this coset. A superposition of its names can acquire the corresponding characters using at most T coordinate phase queries, padded on shorter supports by no-op queries. All auxiliary coordinate indices are determined by the known representatives, so the final name register has uniform amplitudes χ_(a+w)(x). Removing the common phase χ_a(x) in the interpretation leaves the characters of W; the ordinary Fourier transform on W reads the full parity register exactly. This proves existence of a T-query reading strategy. This is a finite query theorem, not a cryptographic implementation or random-oracle reduction.

For dim W=1, the coset radius equals ceil(d(u)/2): two supports for a,a+u have total weight at least d(u); split a shortest representative into equal-sized halves for the reverse bound. For the full register W=V*, the cost is the entire covering radius of the physical dual code (not half of it). A classical exact full register costs dim V, by rank and an information set.

## Exact rooted tournament switch census
For K5 score-parity fibers the character group has the 64 rooted switch addresses, with cut-minimum distance. Enumerate every subspace W and every translate, and compute its maximum distance. The exact histograms by rank are:
```
rank W    number W   optimal query-cost histogram
1         63         1:40, 2:23
2         651        1:5, 2:615, 3:31
3         1395       2:190, 3:1205
4         651        2:31, 3:620
5         63         3:63
6         1          4:1
```
At K4, all seven one-dimensional and all seven two-dimensional subspaces cost one; the full three-dimensional register costs two. At K5 the full six-bit register costs four, although every single character individually costs <=2. Thus the cut-quotient 64 register exhibits a strict simultaneity charge, distinct from the unrooted metagraph.

Reproduce the counts by fixing the root-star to zero in the character representatives. For each of the 2^6 masks on nonroot pairs compute d as min Hamming count after XOR by every cut. Build subspaces recursively from {0}, adjoining one vector outside and taking the union of W and its translate, deduplicating sorted sets. For each W evaluate the formula over the 64 possible a. The number per rank matches Gaussian coefficients. The exact result applies to zero-error; the simpler maximum individual bound applies to any reader required to succeed on the entire vector with worst-case probability >1/2, but the coset necessity above used exact distinguishability.

Archive roots: adaptive product score frontier (whole completion instead of separate marginal reads), two-erasure signatures (one named simultaneous upgrade gap), common CRT sign reveal deadline (same information in different physical registers). This directly extends the preceding single-parity query result and Shannon's 64-class switching-distance histogram. Independent mathematical disposition of this directory.
