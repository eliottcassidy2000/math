# All cyclic symmetric shadow spectra: exact counts including repeated factors

Standalone graph mathematics pass 000083 (manifest ideal-cipher Merkle puzzles; source methods excluded). Generalizes the squarefree fixed-converse tournament spectral census to every cyclic half-size symmetric shadow, without assuming the shadow's characteristic polynomial separable.

For monic f of degree k over F2, let D_k be the ordinary dot-product isometry group order. The exact number of symmetric k×k matrices with characteristic f and one cyclic vector (equivalently the minimal polynomial is f) is
  D_k if f is not a perfect square,
  D_k(1−2^(−k/2)) if f is a perfect square.
This is a count of **cyclic shadow operators**; when repeated factors occur it does not automatically assert cyclicity of the full 2k tournament adjacency. Each such K with the compatible trace bit still has exactly 2^(binom(k,2)+1) fixed-converse tournament antecedents. Thus every compatible nonsquare spectrum has precisely the old nilpotent stratum size C_k; the perfect-square spectra have an explicit multiplicative discount.

## Invariant forms on a possibly nonreduced cyclic algebra
Put R=F2[z]/f. A cyclic operator with characteristic polynomial f is the regular multiplication-by-z map on R. Every compatible symmetric bilinear form is B_c(x,y)=L(cxy) for a unique c∈R, with L any fixed Frobenius functional (a linear functional giving nondegenerate product pairing). Indeed self-adjoint multiplication forces B(x,y)=B(xy,1); choose the nondegenerate reference L to identify all linear functionals as L(c·). The form is nondegenerate iff c is a unit. One choice of L is the coefficient of z^(k−1), whose product Gram is integral antitriangular with a unit antidiagonal; this is also the divided trace functional in the separable case.

To count alternating versus nonalternating forms, decompose R into local factors F_(2^d)[t]/t^e for each irreducible degree d and multiplicity e (the finite field coefficient section exists by separability and Hensel lifting). On each use the trace of the t^(e−1) coefficient as a Frobenius functional; changing this choice merely multiplies c by a unit and hence preserves the count. Then B_c(x,x)=0 for every x iff the coefficients of c with exponents e−1−2j vanish for all 0≤2j≤e−1. This follows by choosing x with a single monomial t^j times an arbitrary field element and the nondegenerate finite-field trace pairing (squaring permutes the field).
* If e odd, this forces the constant coefficient zero, impossible for a unit.
* If e even, these are exactly all odd coefficients of c, leaving (2^d−1)·2^(d(e/2−1)) alternating units out of (2^d−1)·2^(d(e−1)).
The product form is alternating iff every local factor is alternating. Thus there are no alternating unit forms unless every multiplicity e is even, equivalent to f being a square. In that case the alternating fraction is exactly 2^(-Σ de/2)=2^(-k/2).

All nondegenerate nonalternating symmetric forms over F2 are equivalent to ordinary dot product (symmetric bilinear classification). Count pairs consisting of an allowable c and an isometry of B_c to the standard dot space: each allowable form has D_k such isometries. A given cyclic symmetric matrix is counted exactly |R^*| times, because its cyclic vectors are the images of unit generators of the regular module, and choosing a cyclic vector fixes the module identification and its pulled-back product form. Divide by |R^*|. This gives precisely the theorem without requiring the unit-square action to be free.

## Exact probabilities
Write c_k=∏_{i≤floor((k−1)/2)}(1−4^−i) as in the previous reversal census, so D_k=2^(binom(k,2))c_k. There are 2^(k−1) monic degree-k polynomials with a prescribed trace coefficient. Squares occur only in even k with trace coefficient zero, and number 2^(k/2) in that case. In the fixed-reflective tournament the trace is binom(k,2) mod2, so the square discount subtracts exactly one weighted stratum iff k≡0 mod4. Consequently
 Pr(the half-size shadow is cyclic)=c_k[1−2^(1−k)·1_(k≡0 mod4)].
It tends to c∞≈0.688…, exactly double the asymptotic probability of the previously classified squarefree shadow stratum. This separates cyclicity from separability while retaining an explicit tournament spectral census. The additional question whether the lifted adjacency itself is cyclic in every such stratum is separate and still requires rank-one pencil analysis.

Independent exhaustive symmetric-matrix replay through k=5 gave (trace0 cyclic,trace1 cyclic):
 k1:(1,1), k2:(2,4), k3:(24,24), k4:(336,384), k5:(11520,11520).
These match the formula; cyclicity was checked by trying every candidate vector and testing whether its Krylov sequence spans.

Three archive roots: Hadamard's antidiagonal divided trace and ramified jet pairing, the 3→5 transition's repeated vs distinct local factors, and the A000568 nilpotent orbit's odd-cycle root clock. The exact count now bridges nonreduced local algebras and the tournament metagraph, rather than using only separable eigenvalues.

Prior squarefree result https://github.com/eliottcassidy2000/math/commit/9e5b532356dde2a9f51fe43f96eb24a28f5cfe2f .
