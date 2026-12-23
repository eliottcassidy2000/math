# Complete symmetric-shadow Jordan census, all primary partitions

Standalone graph/algebra mathematics pass 000084 (manifest Merkle public-key near-optimal; source methods excluded). Extends the uniform cyclic-spectral theorem to every Jordan partition. With the earlier exact characteristic-polynomial map, this gives the FULL binary characteristic polynomial distribution of uniformly labeled fixed-converse even tournaments.

## Primary-block formula
Fix an irreducible polynomial of degree d, q=2^d, and a local module M=⊕_e (F_q[t]/t^e)^(m_e). Put
  U=Σ_{e<f} e m_e m_f,
  G=|Aut(M)|=q^(2U) ∏_e |GL(m_e,q)| q^((e−1)m_e²).
Let S_m(q), A_m(q) be counts of nonsingular symmetric and alternating m×m matrices over F_q (m=0 counts both one). Then the counts of NONDEGENERATE invariant symmetric and alternating F2-bilinear forms on M are respectively
  N_S=q^U ∏_e S_(m_e)(q) q^((e−1)m_e(m_e+1)/2),
  N_A=q^U ∏_e J_e q^((e−1)binom(m_e,2)+floor((e−1)/2)m_e),
where J_e=A_(m_e)(q) if e odd, S_(m_e)(q) if e even.

For any specified collection of primary partitions over distinct irreducibles, with total dimension k, the exact count of ordinary symmetric binary k×k matrices of that similarity type is
  |O_dot(k,2)| · [∏ N_S − ∏ N_A] / ∏ G.
All expressions are integers. The subtraction removes the all-alternating global form, not each alternating local factor individually. This is the full type census, not just cyclic or semisimple spectra.

To count fixed-converse even tournaments for a prescribed full characteristic polynomial χ_A, first require that χ_A is a square and invert the exact square-root spectral map to recover f_K. If f_K has the wrong trace, count zero. Otherwise sum the primary-partition formula over every partition compatible with f_K and multiply by 2^(binom(k,2)+1), the exact labeled preimage count per K. This is a finite divisor-and-partition formula, without enumerating tournaments or matrices.

## Proof
An invariant symmetric form makes distinct primary spaces orthogonal (Bezout on their relatively prime minimal polynomials). In a single primary space use the coefficient field F_q and each truncated polynomial block. A pairing between a block of length e and length f is specified by an F_q coefficient vector of length min(e,f), through trace of the top coefficient of the product in the shorter block. Symmetry identifies the two directions. Within equal-length groups, this yields a symmetric matrix over the truncated algebra, with one independent coefficient in each entry per degree. Between different lengths, choose freely the m_e×m_f block of min(e,f) coefficients; its transpose supplies the reverse pairing.

The full pairing is nondegenerate iff the leading coefficient matrix of each same-length group is invertible over F_q. To see this, use each block's standard top-coefficient trace pairing to identify the dual module with M. The resulting module homomorphism has local diagonal reductions of sizes m_e. Invertibility of an endomorphism of a finite module over the truncated DVR is exactly invertibility of these reductions: on M/tM the induced matrix is block triangular by length (a map from a shorter block into a longer one lands in a multiple of t), with the stated diagonal blocks. Nakayama then gives surjectivity and invertibility. This gives the first product and, with no symmetry condition, the automorphism order G.

For the alternating count, the cross summands cancel identically in B(x,x) in characteristic two. In a diagonal entry of a length-e block the polynomial coefficient must vanish at indices e−1−2j, 0≤2j≤e−1, by the nondegenerate field trace and surjectivity of squaring on F_q. If e is odd, the leading coefficient of each diagonal must vanish, so the leading matrix is alternating; there are (e−1)/2 remaining free diagonal coefficients per basis vector. If e is even, the leading diagonal is unrestricted and (e/2−1) higher diagonal coefficients are free. In either case the off-diagonals have e−1 free higher coefficients, giving exactly the second product. Derivative interactions from different lengths are not lost because every full cross block is kept in U.

Finally a nondegenerate symmetric binary form is congruent to ordinary dot product iff nonalternating. This is the standard symmetric bilinear classification in characteristic two. Count a permissible invariant form plus an isometry to the fixed dot space (D_k choices), divide by the number of distinct module identifications of a given self-adjoint operator (∏ G). This yields the formula.

For computing the finite-field constants, A_m(q)=0 for odd m, and for m=2h, A_m=|GL(m,q)|/|Sp(m,q)|. The nonalternating symmetric count is |GL(m,q)|/D_m(q), where D_(2h+1)(q)=|Sp(2h,q)|, D_(2h)(q)=|Sp(2h,q)|/(q^(2h)−1); the odd dot group fixes a norm-one vector and even dot group fixes a specified nonzero vector in its alternating completion, exactly as over F2. Thus S_m is the sum of these two counts for m>0. Standard GL and symplectic basis counts give all factors.

## Integer checks
Independently enumerated all primary partition types of total degree k=1..8, using the irreducible counts by degree. The number of types was 2,6,14,34,74,166,350,746 respectively. Every individual formula was integral. Their sums exactly recovered total binary symmetric counts 2,8,64,1024,32768,2097152,268435456,68719476736. Restricting each primary partition to one block recovers our previous cyclic formula with the square-spectrum discount, which is a further symbolic check.

Three roots: the antidiagonal universal trace repair, the tower of ramified Smith layers in absolute-shtuka deobfuscation, and the staircase Young diagram partition profile. The direct sum of primary blocks genuinely organizes a tournament's full characteristic spectrum by those partitions; the odd/even multiplicities determine where alternating form types survive. This describes spectral classes not vertex-isomorphism classes, and it does not solve unrestricted A000568.

Prior cyclic formula https://github.com/eliottcassidy2000/math/commit/aeef4a30ee9d1d432a2d886617117d116a344e4d and spectral dictionary https://github.com/eliottcassidy2000/math/commit/b78f6a8b8df32e136e7aae870cff9da3e5f00474 .
