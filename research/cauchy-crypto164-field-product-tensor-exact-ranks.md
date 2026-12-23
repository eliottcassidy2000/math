# Finite-field product tensor: exact CP ranks, cut spectrum, and characteristic gap

Cycle 000164 (205/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000164-branching-program-time-space) for its finite-field product predicate only. Here is an independent pure tensor/spectral calculation, not a branching-program lower bound or any memory-hard attack.

Let q=2^m and F=F_q. For k>=2 define the trace-bit tensor T(x_1,...,x_k)=Tr_(F/F2)(prod_i x_i) and its real sign version S=(-1)^T, on full finite-field alphabets including zero. CP rank means the least number of products of single-coordinate functions summing to the tensor over the specified coefficient field. Every cut below splits the k variables into two nonempty parts.

## Exact CP rank changes with encoding

The sign tensor has complex CP rank exactly q, and every nontrivial flattening has complex rank q. The trace-bit tensor has CP rank exactly m over the extension coefficient field F_q, and all its nontrivial flattenings have rank m even over F_2.

For the sign tensor let psi(x)=(-1)^Tr(x). On F* expand psi(z)=sum_chi c_chi chi(z) in multiplicative characters. Extend each chi to zero by chi(0)=0 (including the trivial character). Then

    S(x)=1 + sum_chi (c_chi - [chi trivial]) prod_i chi(x_i).

Indeed when some input is zero all products vanish and S=1; otherwise multiplicativity gives the stated expansion. This uses exactly q terms. Every cut has a submatrix obtained by fixing all but one variable on each side to 1; it is the q×q Walsh-type character matrix H(a,b)=psi(ab), whose rows are orthogonal with norm sqrt(q) by nontrivial additive character cancellation. Conversely the full flattening factors through the two products of each side, so its rank is q. This proves exact CP rank. No numerical Gauss-sum evaluation is needed.

For the trace tensor use the Frobenius expansion over F_q:

    T(x)=sum_(j=0..m-1) prod_i x_i^(2^j).

Thus CP rank <=m over F_q. Each cut contains the q×q trace product matrix as before. In a basis of F over F2 its entries are the nondegenerate trace bilinear pairing of coordinate vectors; rank is exactly m over F2, since the coordinate label matrix contains the basis vectors and the pairing matrix is invertible. Rank remains m over the extension (the entries are binary), so it gives the matching lower bound. Over F2 itself this proves only flattening ranks, not equality of multiway CP rank in that coefficient field.

Hence the same Boolean predicate has q versus log_2(q) exact CP ranks under a change of encoding and coefficient field. Neither numerical rank can be used without specifying the observer's actual algebra.

## Exact singular spectrum with uniform inputs, arbitrary partition sizes

Let the cut have a and b variables on its shores, a+b=k. For uniform inputs F^a and F^b, use normalized counting Hilbert spaces. Define p_a=1-(1-1/q)^a, and w_a=(1-p_a)/(q-1), with analogous p_b,w_b. These are mass at zero product and at each particular nonzero product. Each nonzero field value has the same product multiplicity by scaling one coordinate.

The flattening's nonzero singular values are:
* sqrt(q w_a w_b), multiplicity q-2;
* the two singular values of the 2×2 matrix

      [ sqrt(p_a p_b)           sqrt(p_a (q-1)w_b) ]
      [ sqrt((q-1)w_a p_b)      -sqrt(w_a w_b)      ].

Proof: quotient each shore by product addresses, passing to orthonormal basis of product-fiber indicators. Its reduced kernel is diag(sqrt(prob_a)) H diag(sqrt(prob_b)). The subspace of nonzero labels with zero sum, and zero entry at label zero, is preserved by H (each nonzero row sums to -1 on nonzero labels). H acts isometrically times sqrt q there. The complementary basis consists of the zero address and the normalized all-one vector on nonzero addresses. In that basis H has matrix [1, sqrt(q-1); sqrt(q-1), -1]; multiplying the weights gives the displayed block. The squares of its singular values are the two roots of

    z² - (p_a+p_b-p_a p_b+w_a w_b) z + q² p_a p_b w_a w_b = 0.

This follows from squared Frobenius norm and determinant. Every singular value is nonzero for a,b>=1. Total squared singular mass is one, as must hold for a sign kernel under normalized uniform counting. At a=b=1 all q values equal 1/sqrt q; for larger blocks two distinguished modes change because the zero-product address grows more likely. On the nonzero-only alphabets instead, the spectrum of the uniform sign flattening is sqrt(q)/(q-1) repeated q-2 times and 1/(q-1) once, independent of a,b.

Thus cuts agree in ordinary rank, but generally differ in energy distribution. This is independent of any branching program's adaptive queries.

## Checks

For binary fields of orders 2,4,8,16,32, construct multiplication in polynomial basis, compute field trace by repeated squaring, and form the trace and sign character matrices. Row reduction over F2 and F101 gives trace ranks 1,2,3,4,5 and sign ranks 2,4,8,16,32 respectively; the sign real rank is full by orthogonality. Exact formulas cover all k and fields 2^m, not merely the five-factor source example.

## Archive crosswalk

* [Complementary Frobenius tensor Smith gluing](https://github.com/eliottcassidy2000/math/commit/f643a0cb8abade85fd5586ff7ad1c60160e8bbec) uses small homogeneous coefficient tensors to read extension field direction relations. Here the m Frobenius powers are literally a product-rank decomposition in the extension coefficient field.
* [Frobenius-registered tournament seam spectrum](https://github.com/eliottcassidy2000/math/commit/8d86c0b3c06c7da9ba9b2006c519574a756c2a1e) tracks the named middle permutation as a different observer. The present zero-product fiber has a distinguished two-shell spectral correction even with all multiplicative addresses registered.
* [Finite trace indicator integral Smith digit bands](https://github.com/eliottcassidy2000/abstract-structures/commit/cf8d5e8572b97d524034159c853a4f750127708b) already shows all product flattenings collapse duplicate addresses and retain integral Smith bands. Our addition is the exact multiway factor rank in two coefficient fields, together with the unequal-fiber singular spectrum.
* [Peer live-color cut rank versus compatibility rank](https://github.com/eliottcassidy2000/math/commit/c92e3239dbb22911f686ff0ee21681e942c13546) gives a rank w physical cut but up to 2^w for the compatibility observer. The trace/sign pair is an algebraic analogue of this distinction, not an assertion that their respective complexity measures are equivalent.

This supplies a precise finite-field product-table and tensor dictionary for the user's arithmetic tensor geometry and tournament matrix program. It does not prove a new time-space or open-problem lower bound.
