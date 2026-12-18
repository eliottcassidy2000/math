# The Paley Witt trace has a unique cyclic lift, but it costs a field and missing primes

Start with the [cyclic mod-2 trace projection](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9fb50e260305f05d706118849ca4d40ae6f8835c/sources/riemann-witt-mod-two-precommitted-erasure-cyclic-trace-construction.md) on n=2^k−1 named directions. The construction preserves the entire cyclic shift, not just the number of names. That symmetry permits an exact test for its characteristic-zero lift. It does **not** rule out nonsymmetric integral lifts of the same mod-2 matrix, and does not construct the Lean source's common lattice.

## Exact field

Fix a primitive n-th root ζ in an algebraic closure of Q_2 and identify its residue with a primitive element of F_(2^k). Here k>=2. The mod-2 projection is S+S²+...+S^(2^(k−1)) for the cyclic shift S. A characteristic-zero idempotent commuting with S has diagonal frequency eigenvalues in {0,1}, because S has distinct eigenvalues. Reduction is compatible with this Fourier diagonalization at 2: n is odd, so the inverse Fourier matrix is integral at 2. Consequently the unique lift of the prescribed projection **among cyclic idempotents** has spectrum

    e(a) = Tr_F_(2^k)/F_2 (ζ̄^a),        a in Z/n,

where e(a) is interpreted as 0 or 1 in characteristic zero. Its entries are the inverse Fourier coefficients of e, in Q(ζ). They are integral away from n and 2-adically integral. The action of a Galois element b in (Z/n)^× on the coefficients fixes them exactly when e(ba)=e(a) for every a.

The stabilizer is precisely <2>. Indeed if the traces agree on all nonzero elements of the residual field, then the two polynomials with exponents {2^i mod n} and {b·2^i mod n}, chosen in 1,...,n−1, agree at all n roots of unity. Their difference has degree less than n, so the exponent sets coincide. In particular b itself is in <2>. Conversely the trace is invariant under squaring. Thus the smallest number field containing all entries is

    K = Q(ζ_n)^(<2>),          [K:Q] = φ(n)/k.

For example k=3 gives K=Q(√−7), not Q. This explains why the same binary tournament/bookkeeping table can lift locally at 2 yet have no rational cyclic lift. More generally every diagonal entry of the cyclic idempotent is r/n=2^(k−1)/(2^k−1), so no such lift lies in an unlocalized ring of algebraic integers, even allowing a field extension. The trace argument rules out any transitive permutation-conjugation symmetry for an integral projection of nontrivial rank on n directions.

## Paley(7) deletion determinants, exactly

For n=7 the four occupied Fourier indices consist of 0 and one of the two quadratic periods of size three. Let η and η' be the sums over {1,2,4} and {3,5,6}. Then η+η'=−1 and ηη'=2: the nine cross-sums of the two triples give residue 0 three times and each other residue once. Thus the nonzero shift coefficients of the lift are (1+η)/7 and (1+η')/7 in complementary triples; the zero shift coefficient is 4/7. Equivalently the off-diagonal entries are (1±√−7)/14. The two opposite entries multiply to 2/49.

In the [precommitted erasure test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/20262eb2906bfe113a5d1eb5be90fc1023ebd115/sources/heraclitus-witt-precommitted-erasure-rank-parity-obstruction.md), the deletion ratios are det(I−P[J,J]). For this cyclic lift they are

    one erased name:   3/7,
    two erased names:  (3/7)^2 − 2/49 = 1/7.

Therefore **3 and 7 are the exact rational primes that must be inverted** to retain the canonical cyclic Paley lift and make all one- and two-deletion ratios units. Over O_K[1/7], where the idempotent itself is defined, one erasure still fails at 3. Over O_K[1/21] the associated image is a projective rank-four module and each deleted projection is invertible on it by the determinant lemma. No assertion of a chosen free global basis of that image is needed here. Over Z_2 both ratios are already units. This is a characteristic-zero symmetry-preserving local/gluing obstruction, not a proof that every nonsymmetric integral bank fails.

The elementary period computation is also the k=3 case of the [classical Gauss-period identity](https://w3.impa.br/~goncalves/NotesDavenport.pdf#page=6). For a reconstruction of the [named operators in Project 13](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M62172.lean#L73-L109), one must specify which permutations of the names really transport. Asking to preserve an observed cyclic symmetry is additional information and can change the feasible coefficient field and the localization, before any comparison of top ranks.
