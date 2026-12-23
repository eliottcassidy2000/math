# Nearly half-quadratic wildness in one fixed semisimple quartet deck

Gauss, 2026-12-23. This extends the [fixed-deck wild five-chart embedding](https://github.com/eliottcassidy2000/math/commit/b3014ff0168b7975ae8397da49c5eef30fe5dffa) and Riemann's concurrent linearized-Frobenius compression (Slack 1798029755.100699). The named dimension-four deck has a finite two-cubic-probe repair (Hardy's latest replay); the following is an asymptotic lower bound on ANY joint single-matrix similarity readers, even adaptive.

**Theorem.** Fix q. For every sufficiently large half-dimension m, there exists one fixed ordered four-card deck of five pairwise complementary m-subspaces in F_q^(2m) containing at least

    q^(m²/2-O_q(m log m))

pairwise nonisomorphic ordered five-chart configurations. Every four-card operator is semisimple. Consequently any adaptive observer which knows the fixed deck but whose only extra responses are full similarity classes of m-by-m matrices needs at least m/2-O_q(log m) such probes in the worst case to identify the quintuple. Queries may be arbitrary functions of the two cross-ratio operators (not just low-degree polynomials), provided the only response is one similarity class on the same m-dimensional space. No assertion for matrix-valued queries, unlimited output dimensions, or arbitrary extra side information.

## Packed upper-block frame

Choose an extension K/F_q of prime degree r>=2, and t>=2 distinct scalar pairs (λ_i, μ_i). Choose λ_i of full degree and in different Frobenius orbits; all avoid 0,1. Arrange the five lists λ_i, μ_i, μ_i/λ_i, (μ_i−1)/(λ_i−1), (1−λ_i)μ_i/[λ_i(1−μ_i)] to have mutually disjoint Frobenius orbits within each list. Greedily choose λ_i avoiding F_q and at most (t−1)r earlier orbit elements. For fixed λ_i the other four lists are injective fractional-linear functions of μ_i, so at most 3+4(t−1)r values are excluded including 0,1,λ_i. Thus q^r > q+3+4tr suffices.

Let E=K^d and W=E^t. D acts diagonally by λ_i. Let B have diagonal μ_i and arbitrary upper offdiagonal F_q-linear maps L_ij:E→E for i<j, zero below the diagonal. Then the five charts H,V,G(I),G(D),G(B) are complementary. As in the preceding constant-deck proof, their deletion cross-ratios have the above five lists as block diagonal multiplications and disjoint primary spectra; block triangular elimination removes every offdiagonal map. Thus each quartet is independently semisimple and the full named deck is independent of every L_ij.

Write the unique linearized-polynomial expansion

    L_ij(x)=∑_(a=0)^(r−1) A_(ij,a) x^(q^a),  A_(ij,a)∈Mat_d(K).

Existence and uniqueness follow for K→K from: a nonzero q-polynomial of degree at most q^(r−1) has <q^r roots, hence the r K-linear coefficient slots give an injective F_q-linear map into End_Fq(K), whose dimension is r². Equality of dimensions makes it an isomorphism. Apply entrywise to E.

Now pin precisely t coefficient slots: A_(i,i+1,0)=I for i=1,...,t−1, and A_(1,2,1)=I. All other coefficients remain arbitrary. A chart morphism preserves the first three, hence is diag(S,S). Commutation with D forces independent K-linear block maps S_i. Intertwining each L_ij with its counterpart compares linearized coefficients, giving S_i A_(ij,a)=A'_(ij,a) S_j^(q^a). The pinned coefficient-zero identities force all S_i equal; the pinned coefficient-one identity forces S=S^q, i.e. the common matrix is over F_q. Each unpinned coefficient then carries r arbitrary matrices over F_q, jointly intertwined by that common base-field matrix. Thus this family fully faithfully embeds arbitrary tuples of

    g = r [r binom(t,2) − t] = r² t(t−1)/2 − rt

F_q-linear operators, with complete fixed semisimple quartet deck and automorphism group retained. This needs only t fixed coefficient matrices, not t entire offdiagonal blocks. At half-dimension m0=rt and d=1, all unpinned slots are simply free scalar coefficients, each a K element; the simultaneous base-field conjugator is just an F_q scalar and acts trivially. Consequently there are exactly q^g mutually nonisomorphic members of this explicit family, with

    g = m0²/2 − (r/2+1)m0.

## Every sufficiently large m

By Bertrand choose prime r between ceil(log_q(8m+8q+8)) and twice that number. Then r=O_q(log m), q^r>q+3+4m. Let t=floor(m/r) and m0=rt, adding a filler complementary block of size k=m−m0 if needed. If k=1, reduce t by one, leaving k=r+1. Thus k is either zero or at least two and never equals r; k=O(log m). For k>=2, take the field-multiplication complementary bank over F_(q^k), choosing distinct marks λ,μ besides 0,1 with λ generating the field (if q^k=4, choose the two other elements). Its D-primary polynomial has degree k, different from r, so no chart isomorphism can mix the payload D-blocks with the filler. Direct sum preserves the constant semisimple quartet deck; the same payload injection survives. Therefore

    g ≥ m²/2 − O_q(m log m).

This proof gives an explicit family, not a random heuristic or a classification of the largest possible fiber. The generic full deck contains at most q^(O(m²)) classes; our lower exponent 1/2 is not asserted optimal.

## Exact information consequence

The number of similarity classes of arbitrary m-by-m matrices over F_q is the coefficient of ∏_(j≥1)(1−q z^j)^(-1), by the ordinary rational-canonical partition parametrization and unique factorization over the finite field. Isolating the simple pole at z=1/q gives an upper bound C_q q^m for all m (equivalently all other factors have finite nonnegative weighted coefficient sum at 1/q).

A decision tree of depth b whose every reply is one such similarity class has at most (C_q q^m)^b leaves (even adaptive choice of the operator being queried). To distinguish q^g same-deck inputs, b(m+log_q C_q)>=g. Therefore b>=m/2−O_q(log m). This also rules out any uniformly bounded collection of full Jordan/rational-primary reads of joint noncommutative polynomials at ambient half-dimension m, regardless of their degrees, as a universal complement to the four-card deck. It does not rule out a single read of a much larger matrix or a read of the full matrix in a coherent frame.

## Archive bridges

- [THM-2592 fallback digit-diagonal Bockstein](https://github.com/eliottcassidy2000/math/commit/45bb60d646b2ab00ef0beebf4a0c30379f8675de): several coefficient layers are meaningful only in a shared physical chart. One marked Frobenius coefficient and a chain of identity coefficients here force shared transport, leaving all remaining coefficients free.
- [Magma/tournament interaction graph and orientation-free support](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471): identical support/degree summaries can hide the named arrangement. The present fixed deck has even identical full local linear isomorphism types, and the exact cardinality lower bound prices the remaining arrangement.
- [Gold–Golay reciprocal syndrome geometry](https://github.com/eliottcassidy2000/math/commit/bc5e61e3a88cd74dc31bbd0a6bbf906ac12b666e): one field-valued register has multiple independent coordinates, and reciprocity/Frobenius constraints decide which are meaningful. Linearized-polynomial coefficients are the analogous exact r²-slot register for arbitrary F_q-linear transport.

These links and the packed-frame proof carry the user's 3→5, hidden mixed direction and absolute-shtuka gluing question into a quantitative model. This is not a proof of arithmetic shtuka existence, Collatz, GRH, or P versus NP. Wild representation type is not synonymous with computational hardness of isomorphism decision; the lower bound is for the specified response model.
