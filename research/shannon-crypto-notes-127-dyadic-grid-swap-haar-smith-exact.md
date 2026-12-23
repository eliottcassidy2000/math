# Dyadic grid swaps: exact Haar support and integral Smith spectrum

Source [000127](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000127-permutable-prp-from-owf/README.md) motivates rectangular counts on permutation grids. We study only the dyadic linear geometry of ordinary permutation matrices, not a permutation encoding or cryptographic construction.

An elementary column exchange between two permutation dots has difference matrix D=(e_i−e_j)(e_a−e_b)^T, up to sign. For a power-of-two row bank N=2^h, let d_r be the depth of the lowest common ancestor of i,j in the full binary interval tree (root depth0); define A=h−d_r, and similarly B=k−d_c for M=2^k columns.
- The full dyadic rectangle-sum report changes in exactly 4AB counts. At each pair of depths where both row leaves and column leaves have separated, there are four distinct changed rectangles, each ±1. At any earlier depth on either axis they cancel.
- In the nonconstant unnormalized Haar basis on each axis (left half +1, right half −1 of a named dyadic interval), the difference vector has precisely 2A−1 nonzero coordinates: the LCA wavelet contributes ±2 and the two descendant chains contribute ±1. Hence the tensor Haar patch has exactly (2A−1)(2B−1) changed coordinates. The LCA×LCA value has magnitude4, one-LCA values magnitude2, other values1. This distinguishes an independently named count patch from an orthogonal coefficient patch.

## Exact integral defect of the Haar grid
Let H_h be the square N×N integer matrix of the full Haar rows, including constant row. Its Smith normal form is
    2^a with multiplicity 2^(h−a−1) for a=0,...,h−1,
    together with one 2^h.
Proof: order the finest sibling differences first. Within each sibling column pair replace the second column by the sum of the pair, an integral unimodular operation. Its finest difference row has entries 1,0 there and zero elsewhere. Eliminate the coarse entries in the first columns via these rows. The remaining square block on pair-sum columns is exactly 2 H_(h−1); thus H_h is integrally equivalent to I_(N/2)⊕2H_(h−1). Induct from H_0=(1).
Now restrict to the zero-sum lattice L_N={x∈Z^N:Σx=0} and retain only nonconstant Haar rows. In domain basis e_i−e_N (i<N), e_N, the constant row is (0,...,0,1). Eliminate its last column entries from other rows to isolate the unit. Therefore the restricted Haar map's Smith factors are exactly the full list with one 1 omitted. Its index is 2^(N−1).

The lattice of N×M integer zero-row-and-column-margin matrices is L_N⊗L_M, since the first (N−1)×(M−1) entries determine every remaining entry integrally, via the outer-product basis (e_i−e_N)(e_j−e_M)^T. Its dyadic tensor Haar map has Smith factors all pairwise products of the two restricted one-dimensional lists (tensor the unimodular transformations and sort powers of 2). Thus exact index is
    2^[2(N−1)(M−1)].
No denominator depends on the actual matrix or choice of exchanged dots.

At 8×8, rank49, the restricted one-axis Smith multiplicities are 1^3,2^2,4^1,8^1. Two-axis multiplicities at 2^a, a=0,...,6, are (9,12,10,10,5,2,1). Their exponent sum is98, hence index 2^98. Rational Haar coordinates are completely faithful, but the named integral reconstruction has this unavoidable dyadic defect. This is a literal Smith-level connection between a 64-cell binary square carrier and its 49-dimensional mixed coordinate complement.

## Archive and peer bridge
- [collatz-dyadic-obstruction-through-twenty-one-twenty-fifths.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-dyadic-obstruction-through-twenty-one-twenty-fifths.md)
- [collatz-silent-seams-dyadic-filtration-first-valuation-split.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-silent-seams-dyadic-filtration-first-valuation-split.md)
- [connected-smith-banks-signed-cube-simplex-determinants.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/connected-smith-banks-signed-cube-simplex-determinants.md)
The Collatz first-split dyadic seam retains the actual divergence height at equal budget; the 21/25 continuous dyadic obstruction is a different finite-grid cost; connected signed Smith banks certify odd denominator obstructions. Our dyadic hierarchy instead gives every integral invariant factor by a unit elimination. Peer Hadamard's exact XOR square-seam 8×8 tariff and Fermat's mixed-difference sandpile quotient use the same zero-margin lattice in different bases; the Haar spectrum supplies a specific alternative integral read, not an assertion those indices coincide. This is elementary lattice geometry, not a global arithmetic or protocol theorem.
