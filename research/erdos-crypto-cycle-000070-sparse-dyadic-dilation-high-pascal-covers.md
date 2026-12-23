# Crypto-notes traversal 000070 — sparse dyadic dilation, exact cooling scale and multi-level Pascal high covers

Session 137. [000070](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000070-pke-from-worst-case-sparse-lpn) title only. Independent pure absolute difference dynamics.

## Exact sparse dilation identity

For a nonnegative tape x indexed by Z define I_d x by (I_d x)_(dj)=x_j and zero at all other locations (zero insertion), with D adjacent absolute difference. Then
`D^d I_d x = I_d D x for every x  iff d is a power of two.`

Stronger: for ANY positive d and 0<=r<d, every nonzero input symbol x_j independently expands at row r into the disjoint Pascal mask on sites dj−s for 0<=s<=r with binom(r,s) odd, every such cell having value x_j. Thus multiset of nonzero values is repeated exactly 2^popcount(r) times. In particular the maximal amplitude is unchanged throughout an incomplete block.

Proof: a width r+1 causal window for r<d contains at most one d-grid symbol, and difference evolution of one value with zeros is exactly binary Pascal evolution times that value (absolute difference of 0 and x, or x and x). For r=d a grid window with two endpoint symbols has the two d−1 subwindows containing only the respective endpoints; endpoint Pascal coefficients one imply its value is |x_j−x_(j+1)|. Off-grid windows contain at most one grid symbol, at an interior position s, and are its value times binom(d,s) modulo 2. These vanish for every 1<=s<d exactly when d is a power of two (factor (1+z)^d over F2 according to binary digits). Necessity already follows from one nonzero impulse.

This is genuinely different from old repeated-symbol dilation S_d: I inserts zeros, not repeating the old amplitude. For dyadic d and any threshold K>=0, if T_K(x) is first time all cells <=K, then
`T_K(I_d x)=d T_K(x)`
(including zero or infinite). Indeed sample rows qd are exactly I_d D^q x, and maxima do not change within incomplete blocks. There are no hidden earlier threshold crossings. On each interval qd+r, the exact count of entries >K is 2^popcount(r) times their count in D^q x (for finite support; per-site disjoint expansion otherwise).

## Application: arbitrary-length boundary-only cooling obstruction

Use [069](https://github.com/eliottcassidy2000/math/commit/73cc40540101b7775d977dcac2cd011cd50a37b7): seed ...0,1,A,1,0... has first full binary row A−1+[4|A]. Sparsely dilate by d=2^j, so nonzero symbols are at positions -d,0,d. Outer ray sees the unit payment every d ticks exactly (Lucas trace of isolated impulse at spacing d); both rays first cool to one at d(A−1). Full binary cooling **exactly** d(A−1+[4|A]). Hence boundary certification may lead actual interior cooling by any prescribed dyadic delay d.

When 4 divides A, let a=2^v2(A), k=popcount(A), H=(a−2)2^(k−1). At first boundary cooling there are exactly H twos on the sparse d-grid in the explicitly known 069 subset-sum address blocks. For every 0<=r<d before full cooling, the exact number of high cells is
`H · 2^popcount(r)`.
Their actual locations are those d-grid addresses translated by the Pascal support {−s: s submask r}; all expansions disjoint. At r=d−1 the high population reaches dH and next row becomes binary. Thus fixed outer success can be followed by increasingly large physical high coverage (despite every high cell being just 2). Example A508, d16: first boundary 8112, full cooling8128, high count128 at boundary and2048 immediately before full cooling. This is a literal nonoverlapping triangular-cover / staircase mechanism with two independent binary addresses (height address and dilation-time address).

For arbitrary dyadic e,d, composing zero-insertion and repeated-symbol dilation gives two distinct rectangular embeddings with same sampled total clock de. The previous repeated-symbol theorem [cafb2fc](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1) and the sparse identity imply D^(de) S_d I_e = S_d I_e D, and D^(de) I_e S_d = I_e S_d D. Only the sparse version has the intermediate exact unchanged-max law above; no full-time exactness claimed for repeated version.

## Archive bridges

- [Dyadic spacing refinement of affine-tail Gilbreath bound](https://github.com/eliottcassidy2000/math/commit/814143aac5e6ca4efbe6470c0d42af10ba8cb4d6): spacing is now an exact dilation identity for arbitrary amplitude instead of only a bound.
- [Sparse Pascal ones budget and integer fold carry](https://github.com/eliottcassidy2000/math/commit/109d2729448e789d5cd4a9254d134371571deb13): popcount controls the actual high population, since the input symbol is isolated during each incomplete block.
- [Gilbreath-Sierpiński mask and unpaid turn audit](https://github.com/eliottcassidy2000/math/commit/e0331f74aa4d75a9bff814948c8d5d7aa3ea0d56): named Pascal exits can increase after outer payment is complete, and here independent sparse placement gives an exact count and eventual vanishing.

This is not a prime half-gap counterexample (top row contains zeros) and does not solve Gilbreath; it strengthens the need for interior marked information and provides an exact higher-horizon test for any proposed boundary-only certificate.
