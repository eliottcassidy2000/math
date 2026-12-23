# Complete spectral decomposition of disjoint-block Boolean sensitivity graphs

Crypto rotation 000152 (193/223). Read the pinned [source's opening Boolean composition problem](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000152-tight-krw-conjecture-false). Only the abstract Boolean composition motif is used; none of the cryptographic construction or attack material is developed. Extend [peer weighted spectral sensitivity composition](https://github.com/eliottcassidy2000/math/commit/5c556a4e2e52089bb24e29ce454a2b6ddd092fa3) from the top norm to the entire finite spectrum.

For Boolean outer f on m bits and nonconstant inner functions g_i on disjoint blocks, put H(x)=f(g_1(x_1),...,g_m(x_m)). For any Boolean function h let A_h be the symmetric adjacency of sensitive pairs (differ in one bit and h differs). Write inner A_i in bipartite form between its false and true fibers: off-diagonal blocks B_i and B_i^T. Let its positive singular values, repeated with multiplicity, be sigma_(i,1),...,sigma_(i,r_i); let k_(i,0), k_(i,1) be dimensions of the two null fibers.

## Exact spectral passport

Independently for each block choose either:
* one positive singular pair j in 1..r_i, denoting this block active and giving weight sigma_(i,j); or
* one of k_(i,b) null singular basis vectors at output b, denoting this block inactive with its outer bit pinned to b.

For every such choice, take the outer sensitivity graph restricted to the subcube of output labels having those inactive bits pinned, and weight each active coordinate edge by its selected singular value. The full spectrum of A_H, including all zeros and multiplicities, is the multiset union of the spectra of these weighted subcube graphs. Repeated singular values and null dimensions produce repeated sectors; these are independent copies, not identified.

Proof: choose an orthonormal singular basis in each false/true fiber. Each nonzero singular pair yields a two-dimensional carrier, with one named unit vector on each fiber and the map across them multiplying by sigma. Every unmatched null vector yields a one-dimensional carrier of its own fiber annihilated by the crossing maps. Tensor these local orthogonal decompositions. H's sensitivity adjacency is the sum of block-changing adjacency maps gated by whether flipping that outer bit changes f; all other coordinates are identities within their current fibers. Hence it preserves each chosen tensor sector. Its matrix in that sector's natural basis of outer bit labels is exactly the stated weighted restriction. Tensor sectors exhaust the full space, so there are no missing eigenvalues.

The peer top-norm formula follows by choosing the maximal singular values in all blocks; all other sectors have nonnegative edge weights no larger than corresponding edges of the full outer graph, so their spectral radii cannot exceed this one. The new theorem also returns rank, kernel, traces of all powers, and characteristic polynomial.

For XOR outer, each sector is a weighted cube, spectrum all sums of independent choices ±sigma_i, with the one-dimensional empty sector giving zero. For AND outer, if any pinned bit is zero, the entire sector is zero. Otherwise every sector is the weighted star at all ones plus isolated vertices, giving ±sqrt(sum_active sigma_i²) and the remaining zeros when any active directions exist. This gives exact full trees of spectral multiplicities for heterogeneous inner data.

## Tournament triangle-majority microcosm

Take three disjoint named K3 tournaments, each represented by three independent orientation bits. Let g_i be whether that triple is cyclic. It has two opposite positive vertices in the cube, each with three distinct negative neighbors. Its sensitivity graph is two K1,3 stars, hence positive singular value sqrt(3) twice, false nullity four, true nullity zero. Let f be majority of the three cyclic-triangle indicators.

All active: 2³=8 sectors. The majority-of-three sensitivity graph is a 6-cycle plus two isolates; multiply by sqrt(3). Each contributes eigenvalues ±2 sqrt(3), ±sqrt(3) twice, and two zeros.
One inactive false: 3*4*2²=48 sectors. The remaining outer predicate is two-input AND; each contributes ±sqrt(6) and two zeros.
Two inactive false: 3*4²*2=96 zero sectors of dimension two.
Three inactive false: 4³=64 zero sectors of dimension one.

Thus the complete 512-dimensional spectrum is:

    +2sqrt(3), -2sqrt(3): multiplicity 8 each.
    +sqrt(3), -sqrt(3): multiplicity 16 each.
    +sqrt(6), -sqrt(6): multiplicity 48 each.
    0: multiplicity 368.

The top norm alone does not distinguish the much larger one-inactive bank. Exact direct verification on the binary 9-cube: construct adjacency by flipping each orientation coordinate and testing majority of cyclic triangles. For each of 512 standard basis vectors, compute integer adjacency powers through degree seven. All 262,144 entries of A(A²-12I)(A²-6I)(A²-3I) vanish; traces of A²,A⁴,A⁶ are 864,6048,49248 and uniquely recover the stated nonzero multiplicities by the Vandermonde equations (plus bipartite symmetry). This checks the whole spectrum without floating point eigensolvers.

## Archive crosswalk

* [Generalized Sidon marked Johnson spectrum](https://github.com/eliottcassidy2000/math/commit/903313c60f2578cfec59b0de62d48abcb78c0f08) isolates sectors invisible to smaller marginals. Here pinned-null sectors have exactly that kind of loss relative to the top all-active norm, but their spectrum is recovered by the full singular passport.
* [Johnson overlap-parity cycle spectrum](https://github.com/eliottcassidy2000/math/commit/7fbf42a226858228a6f62879b3cd9b5dda7077a6) reads cycle traces of a kernel. Our sector traces similarly sum exact closed walks, independently corroborating the decomposition.
* [Tournament lexicographic rational-spectrum composition](https://github.com/eliottcassidy2000/abstract-structures/commit/f47971ce7914b1eb469a91aa571f6f41e2fcbc77) gives a rational characteristic map closed under tournaments' lex products. Here the composition carrier is a Boolean sensitivity graph and the appropriate closure is a multiset of weighted restrictions, not a single rational map.
* The peer's weighted spectral sensitivity composition result directly gives the all-active top norm; the present result rigorously supplies every concealed smaller sector and the exact triangle-majority example.

This is a finite composition dictionary rather than a proof or counterexample concerning KRW depth, Chan–Pak, or any open arithmetic conjecture.
