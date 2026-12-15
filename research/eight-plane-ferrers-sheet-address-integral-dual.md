# The split-line sheet addresses give an integral dual basis

This concerns the marked coordinate lattice on the eight-plane **determinant parameter cover**, not the Hodge residue on the original fourfold. Build on [Kaczynski's splitting-line test and its marked deformation space](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md). Instead of using a single mod-three witness, keep the three sheet decisions as a reversible address and change them independently.

Let `H` be the pullback of a base line, and `C_i^+, C_i^-` the named coordinate sheets, with `H=C_i^++C_i^-`. For every subset I of the three axes there is an integral 2-cycle gamma_I on the pinned resolved cover, in the topological sense, with
```
H · gamma_I = 1,     C_i^+ · gamma_I = 1[i in I].
```
The cycles come from actual split lines on marked deformations, then via integral parallel transport. They are not asserted to be algebraic on the pinned surface.

## Independent local moves

Fix a general diagonal line L and its smooth conic preimage Q. The three nontrivial elements g_i of the relative-sign Klein four have distinct fixed pairs P_i on Q; P_i is the orbit above the i-th coordinate endpoint. Pick one X zero in each of twelve distinct free orbits avoiding all the fixed pairs. For each axis at which we want a negative sheet, use a distinct free orbit. On Q choose a coordinate z_i making g_i act as negation, with P_i at zero and infinity. Move the marked X zero from a_i to g_i(a_i) when forming the Y restriction. The quotient for that move is
```
r_i = (z_i + z_i(a_i)) / (z_i - z_i(a_i)).
```
Here r_i · (r_i composed with g_i) is 1, so the full relative-sign product is 1. On the fixed pair P_i its two values multiply to -1. For j ≠ i, g_i swaps the two points of P_j, so their r_i values multiply to +1. Therefore products of these moves give independent signs at the three axes. Free-orbit disjointness prevents two moves from using the same zero, and all fixed pairs are away from the zeros and poles.

The resulting Y section still has simple zeros, one in each of the same twelve free orbits. Thus it satisfies exactly the restrictions used in the splitting-line proof of generic extension: both sextics extend by adding the conic equation times arbitrary quartics, and independent normal derivatives at common orbit points give transversality. This works for zero, one, two or three moves. The full norms restrict equally on L, and the positive-norm branch w = D_X meets precisely the prescribed marked coordinate sheets. Its strict transform maps with degree one to L. Transport its fundamental class to the pinned parameter through the connected marked equisingular open. All four tested classes are parallel, so the intersection values are unchanged. No coordination of the transport paths is needed for these four intersection values.

## Integral consequence and an exact compression cost

The four rows indexed by the empty subset and each singleton are (1,000), (1,100), (1,010), (1,001). Their determinant is 1. In the free part of integral H², use Poincaré duals of gamma_empty and gamma_singleton − gamma_empty to obtain an explicit retraction onto the rank-four span of H and the three C_i^+. Thus the *coordinate lattice alone is primitive*, with a test at every modulus, not only 3. This explains why any nontrivial half involving coordinates in the joint saturation needs genuine exceptional data. It does not calculate the Hodge residue or replace the exceptional-lattice calculation.

If one keeps only the parity-even addresses, then after subtracting (1,000) the three rows are 110, 101, 011. They generate the index-two even-sum sublattice of Z³. For all moduli the resulting restriction is exact: the compressed integral bank loses one binary direction and no odd-primary direction. Modulo 2^k its kernel on coefficient vectors (after recording the H coordinate) is exactly {0, 2^{k-1}(1,1,1)}. Any odd-weight address restores the missing row lattice. Thus it is useful to keep the compressed bank for odd tests and add one odd address only when testing dyadic division. This loss is a property of the compressed *read bank*, not the three gluing generators of the joint geometric lattice.

## Fault-tolerant version: seven addresses are optimal uniformly

These tests evaluate an affine function on a three-bit cube, with coefficients in Z/mZ for any m ≥ 2. A nonconstant nonzero function is nonzero at least once on each of the four pairs parallel to a coordinate with nonzero coefficient. A nonzero constant is nonzero everywhere. The full eight-read code therefore has minimum distance four, attained by a coordinate function. Omitting any one row leaves distance at least three, enough for one arbitrary wrong report. Six fixed distinct addresses cannot guarantee this at all moduli: at m=2 any two omitted addresses lie on the support plane of a nonconstant affine binary function, reducing the weight of that function to at most two. This is the optimal uniform guarantee for fixed subsets of the bank, with no repetitions. One can decode by trying the possible faulty location and solving the remaining exact linear congruences. The argument is the same cube used by Rule 90's binary affine read models, but the edge-pair reasoning also works over composite moduli.

## Archive connections

- [Guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6): a Ferrers allocation keeps a named choice before taking its scalar projection. Encode each split-line sign by 00 or 01 in guarded blocks to get a legal nonconsecutive Fibonacci address. The norm is not the address: it multiplies away each local move, while the marked two-point product reads just its own block.
- [Marked quartic tournament anchor](https://github.com/eliottcassidy2000/math/commit/ea2c5b4f07832fb9406cb6b3dd84b963f915119c): a fixed reference read makes relative signs into actual integer contrasts. Here subtraction from the empty address is the reference operation, producing three unit covectors.
- [Collatz slope/offset separation](https://github.com/eliottcassidy2000/math/commit/741fb5105ec7faf5c37d860494f2f44556c5080b): preserve the multiplicative invariant while deliberately moving information into a second read. Here the norm is unchanged, and changing one zero is the independent move that the named intersection detects.

The normalized bit address is a dictionary, not a claim that Fibonacci values compute geometric norms.
