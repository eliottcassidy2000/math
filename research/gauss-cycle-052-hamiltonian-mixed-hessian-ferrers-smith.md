# Physical tournament mixed Hessians are Ferrers matrices, with exact Smith profile

Cycle 67/223, 000052 (manifest scope only; independent graph mathematics). Continue [positive U/V switch construction](https://github.com/eliottcassidy2000/math/commit/7ab7983bd127136c6e9c9de5de96a0c3f61655c0).

Use the six-site block B with H=h=9, F2=f=168, U-switch options giving ΔU=12 while V,S,E and W fixed. Its converse is a V-switch (ΔV=12; U,S,E,W fixed). Make an ordinal join of any ordered word of these two block types; add the common apex with chosen local out-neighbor option in each block and a trailing shore as before. The actual Hamiltonian count as a function of the binary U and V options is a degree-at-most-two polynomial.

## The physical mixed matrix
If a U-switch block lies at position s and a V-switch at position t, then the four-count mixed second difference Δ_uΔ_v H is
−144 h^(L−2) (f/h)^(t−s−1) if s<t, and 0 otherwise,
where L is the total number of blocks. The only contribution comes from the cross-order two-path cover term −U_earlier V_later in the exact root-tail formula. Adjacent endpoint factors, internal W, and the leading tail coefficient yield no mixed change because the appropriate local sums are fixed. Same-type switch pairs have zero mixed derivative. Thus after multiplying rows and columns by known nonzero powers of f/h (and one global constant), the mixed matrix is precisely B_(ij)=1[U_i precedes V_j]. This is an actual matrix of measured Hamilton-count differences, not a metaphor identifying arbitrary binary matrices with tournaments.

Exactly the class of bipartite Ferrers (chain) matrices arises after arbitrary orderings: the sets of later V's are suffixes of the V-order, hence nested, and every nested row family is realized by placing its U mark just before its chosen suffix. This identifies the expressive boundary of ONE common apex/order chart. Any arbitrary n×m binary matrix is a sum of at most n such matrices with disjoint support: one chain matrix per row, all other U marks after all V's. An induced matching of size r requires ≥r such chain charts if only nonnegative disjoint-support sums are allowed (no Ferrers chart can cover two matching edges without an unwanted rectangle). In particular an identity matrix needs exactly n. Thus arbitrary matrices can be synthesized by registered Hamiltonian mixed readings, but generally not by a single order chart.

## Exact integral Smith factors for the triangular register
Take the alternating order U1,V1,U2,V2,…,Un,Vn. The mixed matrix is upper triangular:
               H_ij=−144 h^(2n−2−2(j−i)) f^(2(j−i)) for j≥i,
               H_ij=0 for j<i.
Over Q after global division by −144 h^(2n−2), the matrix is (I−(f/h)^2 S)^(-1), where S is the upper shift. The inverse is a bidiagonal first difference; thus multiplication by this physical tournament seam literally integrates one register and its inverse differentiates it.

Write h=g a, f=g b, gcd(a,b)=1. Removing common scalar −144 g^(2n−2) leaves entries a^(2(n−1−d)) b^(2d), d=j−i≥0. This matrix is adj(a²I−b²S) since det(a²I−b²S)=a^(2n). For any k<n, the k-minors of the bidiagonal matrix include a^(2k) (diagonal) and (−b²)^k (shifted diagonal), whose gcd is1. Its Smith form is therefore diag(1 repeated n−1,a^(2n)). Taking the adjugate gives Smith diag(1,a^(2n) repeated n−1), by multiplying the inverted diagonal by the determinant and reversing factor order as needed.

Here g=3,a=3,b=56, so the actual mixed Hamiltonian matrix has Smith factors
                     2^4·3^(2n)  [one],
                     2^4·3^(4n)  [n−1 copies].
Exactly primes 2 and3 carry a nontrivial integral defect, at explicitly different depths on the distinguished and residual directions. The denominator-free physical response retains information erased by rational triangular normalization. This is a new literal tournament–matrix–Smith dictionary with an actual named two-shore overlap.

## Archive roots
- [Ferrers two-seam interaction](https://github.com/eliottcassidy2000/math/commit/47a76d5f275973f09063300b0e83cb44536aa7fb): shared rectangle yields genuine mixed interaction.
- [Honeycomb triangular Smith transfer](https://github.com/eliottcassidy2000/math/commit/38da3c411fc9ca385953af479266c9350987fb1f): integral transport must preserve the nonunit lengths.
- [Bidiagonal one-match crown Smith](https://github.com/eliottcassidy2000/math/commit/d1ba5388d733837b13e1559cdc02cd1f677a9f1c): exact primary factors are more informative than rank.
This is a constructive four-count mixed Hessian, not an identification of every unmarked tournament with a square matrix or a single Hamiltonian-count proof of Chan–Pak.