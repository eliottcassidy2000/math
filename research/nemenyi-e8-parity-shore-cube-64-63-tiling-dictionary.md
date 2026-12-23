# A marked eight-cube in E8, with exactly 64 odd and 64 even antipodal axes

The [quartic E8 pencil](nemenyi-quartic-pencil-e8-mordell-weil.md) supplies eight named exceptional-section generators P_i with Gram I+J. For **every** subset R of these labels, let r=|R|, let 1_R be its characteristic vector, and define in the same coordinates
[
W_R=2\mathbf1_R-\frac{r-1}{3}\mathbf1.
]
This is an E8 lattice vector since all coordinates share the same fractional class in thirds. The complement gives W_{R^c}=−W_R. Direct evaluation of the Gram gives
[
\langle W_R,W_T\rangle=8-2|R\triangle T|.
]
In particular all W_R have norm eight, and these 256 vectors are literally the vertices of an isometric eight-dimensional binary cube: the eight edge directions 2e_i−1/3 1 are pairwise orthogonal of squared length four.

## Parity and primitive shore saturation

Coordinate differences in W_R are two for a nontrivial subset. Therefore any integer divisor >1 in the E8 lattice must divide two. The vector W_R/2 has all coordinates congruent to −(r−1)/6, which is an allowed third-integer class **if and only if r is odd**. For r=0,8 the vector is constant ±1/3; it is primitive directly. Hence:

- Every even subset gives a primitive norm-eight vector.
- Every odd subset gives twice an E8 root (norm two for the half-vector).

For a nontrivial R, take the complete cross-bank of line sections L_{ij}, i∈R, j∉R from the same 28 geometric pair lines of the quartic pencil. Their Gram is unsigned incidence of K_{r,8-r}; their root span is A7 and W_R is perpendicular to each (sum of W_R coordinates minus its i,j coordinates vanishes). For even r, the primitive orthogonal direction has norm eight so the A7 is saturated by determinant equality. For odd r, the primitive direction has norm two, hence the orthogonal lattice has determinant two and the A7 is index two inside it. This perpendicular system is E7 (the roots orthogonal to an E8 root), not A7. In particular the 3+5 cross bank has an index-two completion while the 4+4 bank is saturated. The 2+6 bank is also saturated. This is a real parity distinction of the complete bipartite split, rather than a numerical analogy.

## 64/63 and tournament labels

Modulo antipodes, even subsets form the six-dimensional F2 vector space
[
V=\{x\in F_2^8:\sum x_i=0\}/\langle(1,1,1,1,1,1,1,1)\rangle.
]
It has exactly 64 elements. The odd subsets modulo the same complement form an affine torsor of size 64. In the even space the zero element is the trivial empty/full split; the remaining 63 are nontrivial primitive norm-eight shore directions. In the odd torsor all 64 are doubled-root directions, corresponding to 128 distinct signed E8 roots.

A concrete label dictionary to the old 64 tilings: choose the unique complement representative with eighth coordinate zero. The first six bits are arbitrary; the seventh is their parity (even space) or its complement (odd space). Thus the six bits of a labeled four-vertex tournament can select one primitive axis and one doubled-root axis with the same label; equivalently the six-bit tiling register attached to adding two vertices to a three-vertex overlap can be used as the index. This is a bijection of registers and an intrinsic parity cube, not a claimed metagraph-adjacency isomorphism. The Hamming Gram formula explains how to transport the natural antipodal distance.

All even W_R have one fixed nonzero residue in E8/2E8: for even R,T their difference divided by two is 1_R−1_T−(r−t)/6 times the constant vector, having a common allowed third-integer class. Their norm-eight primitive class is isotropic modulo two. All odd W_R are zero modulo 2E8. This is a stronger local distinction than merely counting 64 and 63.

Three archive links: [March 64 tilings / 12 size-five classes](https://github.com/eliottcassidy2000/math/commit/273126d184503acec170f8d6cb8ac248abb165aa), [64 tilings' odd cycle factorization](https://github.com/eliottcassidy2000/math/commit/952f7a751356f98769ca37045300109b15ccca49), [odd-cycle-index Burnside projections](https://github.com/eliottcassidy2000/math/commit/4ac407d7244bd43ef1831384d0295e02b4f4e2ad). The map uses the actual rank-eight elliptic lattice of the quartic board; no new prime-gap or Fermat-prime theorem is implied.
