# 000069 — Complete rank-four tournament triangle spectrum, via a finite-extension theorem

Source: [000069](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000069-lpn-from-worst-case-decoding), opening generic finite binary-code motif only. This is a deterministic graph quadratic-form classification, with no cryptographic assumption, implementation, or key analysis.

Use the triangle character q_H and its alternating polar B_H from [000068](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b). Write M=C(n+1,4). Rank-two characters are exactly singleton triangles and K4 full faces.

## Theorem (finite-certified, all n)

The rank-four characters are exactly:
1. XOR of two distinct rank-two characters (all C(M,2) choices distinct).
2. Full triangle sets of a 5-clique or a 6-clique (C(n,5)+C(n,6)=C(n+1,6) choices, disjoint from family 1).

Every rank-four character has positive Fourier bias 1/4. In particular the two strongest nontrivial bias shelves are now completely classified:
```
rank 2: C(n+1,4)
rank 4: C(C(n+1,4),2)+C(n+1,6).
```
For n5, n6, n7, n8, n9 the rank-four counts are 106,602,2443,7959,22155. Rank-four extra rather than pair-sum counts for those n are 1,7,28,84,210. The extra family is another literal simplex layer.

The finite verification below covers all rank≤4 characters through nine vertices. It proves an infinite theorem via the extension lemma, not an extrapolation.

## Extension lemma and all-order reduction

On adjoining vertex v to an n-vertex board, the new triangle set is specified by an undirected link graph L on the n old vertices: L_ij=H(v,i,j). The new polar matrix has blocks:
```
[ B  C ]
[ Cᵀ L ]
```
where row of C indexed by old edge ij has value L_ij in columns i,j and zero elsewhere. Thus column c_i of C is supported on the old star at i. By congruence elimination of the nondegenerate part of B,
```
rank(new) >= rank(B) + 2 dim(span(C) modulo im(B)).
```
If old rank4 and new rank≤4, every c_i belongs to im(B). In particular an old zero row must also have zero new cross row; any triangle on v involving an inactive old vertex is impossible.

Every rank-four alternating matrix has a nonsingular four-coordinate principal minor: choose a nonzero pair pivot, use Schur complement, then choose the second pair. Thus there are four edge labels on at most eight vertices whose restriction already has rank4. For n≥10 choose a vertex outside those eight. Its deletion retains rank4; by induction the smaller board is either a pair of rank-two boards on ≤8 active vertices or a clique on ≤6. The extension lemma forces the new board to have ≤9 active vertices. The finite classification on nine vertices therefore applies. Inactive vertices can be removed without changing rank. The base n≤9 is explicitly verified below. Pair-sum distinctness follows from the absence of relations of length≤4 among rank-two characters, already established by the augmented simplex. Disjointness and the ranks of the exceptional clique characters were checked at the small sizes and are preserved by adding inactive vertices.

## Exact finite verification, with reproducible enumeration description

Start n=3 with zero and the one triangle. For each existing rank≤4 board, compute a basis of B by binary Gaussian elimination, then enumerate links L using the following rules:

* Rank4: for each old vertex i enumerate all vectors of the size-16 space im(B) supported on its incident edge labels. Interpret as a row of L. Keep only symmetric choices of these rows.
* Rank2: the span of residual cross columns modulo im(B) must have dimension ≤1. Enumerate the zero residual and every possible residual generator by taking all binary vectors supported on a single old star, reducing modulo im(B); duplicate residuals are removed. For each generator w enumerate symmetric rows from im(B)+<w>, as above. Deduplicate links.
* Rank0: C is the ordinary incidence matrix of L on its selected edges. Its rank must be ≤2; these are exactly empty, one edge, two edges, or a triangle. Enumerate these explicitly.

For every candidate recompute the full polar rank, retain rank≤4, and compare the entire resulting *set* of triangle masks with the predicted two families plus zero and the rank-two family. All arithmetic was exact binary XOR; triangle masks BigInt. This procedure retains every possible extension by the rank inequality. In all tested sizes the candidate count was already exactly the full retained count.

Pseudocode:
```
for H in verified_boards(n):
    B=polar(H); S=rowspan(B); rank=dimension(S)
    if rank==4: spaces={S}
    if rank==2:
        R={reduce_S(c): c is supported on any vertex star}
        spaces={S+span(w): w in R}
    if rank==0: links=empty/single/two edges/triangle
    else:
        links=union over W in spaces of symmetric matrices L
              whose ith vertex-star vector is in W
    for L in links:
        Hnew=H union {vij: Lij=1}
        if rank(polar(Hnew))<=4: record Hnew
assert recorded_set==predicted_set
```

Results:
[{"n":4,"cand":16,"found":16,"expected":16,"bad":[],"miss":0},{"n":5,"cand":122,"found":122,"expected":122,"bad":[],"miss":0},{"n":6,"cand":638,"found":638,"expected":638,"bad":[],"miss":0},{"n":7,"cand":2514,"found":2514,"expected":2514,"bad":[],"miss":0},{"n":8,"cand":8086,"found":8086,"expected":8086,"bad":[],"miss":0},{"n":9,"cand":22366,"found":22366,"expected":22366,"bad":[],"miss":0}]
There are zero extras and zero misses against the predicted sets at every step. This is a finite computer-assisted component of the proof, with the induction giving all orders.

## Bias and change of anchor

For pair-sums of rank-two characters their two 2-dimensional polar row spaces must be disjoint (rank sum4). Each quadratic vanishes on its radical, so the two underlying two-bit quotient coordinates are independent for uniform tournament bits. Bias is the product (1/2)^2. For K5 and K6, the score-boundary formula from [000067](https://github.com/eliottcassidy2000/math/commit/764f501ae5c72ec0c0999b62a4af937330fe62e3) gives signed differences4/16 and8/32 respectively, both1/4.

The augmented simplex also gives an exact change-of-anchor law for *all* ranks. Extend a tournament by one source *. Q_S for |S|=4 (cyclic triangle parity) is invariant under every vertex-cut switch, as proved in 067. Encode arbitrary character H as sum of the four-set observables Q_{*∪t} over t∈H. Switch to make another anchor r a source. This is an invertible linear affine coordinate change on the cut-gauged chart of size n. Expand the same four-set observables as parity sums of triangles not containing r. The resulting coefficient vector equals the simplicial boundary cycle with triangles containing r deleted. Thus polar rank and Fourier bias are invariant under changing the augmented anchor. The exceptional K5 and K6 are the two views of a full 6-vertex 2-skeleton, depending on whether the anchor belongs to it. The first rank-four exceptions are genuinely 6-vertex objects.

## Prior themes and peer link
* [Simplex-cuboid packing binomial framework](https://github.com/eliottcassidy2000/math/commit/20694a1ce788eabd01e5b3e15bb0bb4cf4fbd9c8): the C(n+1,4) and C(n+1,6) shelves are actual simplex subsets.
* [Flip-rank excess and self-converse](https://github.com/eliottcassidy2000/math/commit/b9327866b0ecd646f1ed031de1a6847703b06214): naive pair budget misses a structured exceptional family, now classified in polar rank.
* [Anti-Rédei fiber law](https://github.com/eliottcassidy2000/math/commit/dab0c67ba2b8a1ef4a191dc138d4182941466cdf): changing charts while retaining intrinsic structure, here changing anchor preserves the entire rank spectrum.
* [Peer cut-switch spectral mass](https://github.com/eliottcassidy2000/math/commit/852a662f972f880bd0ac8855792d1a4b55bf5aac): the second nontrivial Fourier shelf now has exact named support and masses, rather than mere rank saturation.

Session 104/223. The result is a finite-certified all-order tournament character classification, not a proof of an open conjecture or a cryptographic result.
