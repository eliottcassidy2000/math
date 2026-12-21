# Mass tomography: a totally positive leakage kernel instead of exact prime-only readout

The [one-outlier threshold](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md), [primitive-prime scalar injectivity](https://github.com/eliottcassidy2000/math/blob/60d2df1b017da20c4c55a87901a3ad42e170026c/research/arithmetic-tensor-one-outlier-cyclotomic-injectivity.md) and [large-mass moment delay](https://github.com/eliottcassidy2000/math/blob/a60056840cb2b9594ae86c965ce70cf41872907e/research/arithmetic-tensor-one-outlier-large-mass-moment-delay.md) suggest a second exact compiler. Vary the mass while keeping the **same folded character profile**, rather than choosing new local frames.

For C_N odd, put u_k=sin²(π k/N), k=1,…,(N−1)/2, strictly increasing. For mass m≥2 and one-outlier weights m−1,1, put s=4(m−1)/m². The single-frequency leakage is
    L(s,u)=−(1/2)log(1−su)=Σ_{j≥1} (su)^j/(2j).
The observed scalar is Σ_k c_k L(s,u_k). Each mass m≥2 has a distinct s (decreasing after2).

## Strict total positivity (all minors, not only pairwise tests)
For any r increasing positive sample values s_1<…<s_r≤1, and any r increasing angle values 0<u_1<…<u_r<1, the matrix K_{ij}=L(s_i,u_j) has strictly positive determinant. The same holds for every square ordered minor of any rectangular sample bank.

Proof: truncate the power series at J≥r. Factor the kernel matrix into the two generalized Vandermonde matrices, with positive diagonal weights 1/(2j). Cauchy–Binet expresses the determinant as a sum over 1≤j_1<…<j_r≤J of
    [∏_l 1/(2j_l)] det(s_i^(j_l)) det(u_i^(j_l)).
Both generalized Vandermonde determinants are positive: after factoring ordinary Vandermondes the factors are Schur polynomials with positive coefficients on positive variables. Thus every summand is positive. Passing to the convergent limit preserves the positive lower bound supplied by j_l=l. In particular
    det K ≥ [ (∏ s_i)(∏ u_i) ∏_{i<j}(s_j−s_i)(u_j−u_i) ] / (2^r r!).
No pairwise-only positivity assumption is being used.

## Exact tomography and sparse probes
- With d=(N−1)/2 distinct masses, the d×d bank recovers an arbitrary real folded mask vector by linear inversion. No transcendence or cyclotomic independence assumption is required.
- With r distinct masses, any r-sparse difference is detected (all r-column submatrices invertible), so 2k masses suffice to identify a k-sparse profile among all k-sparse profiles.
- Any fixed set of r columns gives an explicit noise bound. Let Lmax denote the largest entry; σ_max≤r Lmax and σ_min≥det K/(r Lmax)^(r−1). Distinct integer coefficient vectors on those columns differ in Euclidean norm at least1, so their observation vectors differ in at least one coordinate by ≥det K/[√r(r Lmax)^(r−1)]. Substituting the displayed determinant bound gives a completely explicit finite separation, applicable even when the mass-three cyclotomic argument is not useful numerically.

The one-mass exact injectivity theorem for binary/integer masks is stronger in its own setting. This result instead gives a recovery operator for arbitrary real profiles, and separates sparse profiles at a finite positive noise floor. It also explains why clustered sample masses have a cost: their Vandermonde factor tends to zero.

## The one-frame jet compiler
At a fixed s=s0, the j-th derivative is
    ∂_s^j L(s0,u) = (j−1)!/2 · [u/(1−s0 u)]^j, j≥1.
The nodes v_k=u_k/(1−s0 u_k) remain strictly increasing and positive. The first d derivatives form an ordinary shifted Vandermonde, with determinant
    [∏_{j=1}^d (j−1)!/2] · (∏ v_k) · ∏_{i<j}(v_j−v_i).
Thus d same-frame derivatives recover the complete profile; restricted r-site supports need only r derivatives. This is an exact higher-moment lift analogous to a marked jet comparison, not an assertion that an actual global arithmetic auxiliary polynomial satisfies the required bounds.

## Structural dictionary
The user has repeatedly contrasted relational second moments with negative full Gram determinants; here the kernel has **all-order** positivity by a literal sum of rank-one monomial tensors, and the positive minors are compatible with integral profile reconstruction. The different masses supply the independent scale axis while angles supply the finite cyclic axis. The exact leading-order delay is a Fourier periodicity of the marked profile; varying the mass restores it with a Vandermonde geometry rather than changing the profile.

A possible next absolute-shtuka test is to find an actual arithmetic comparison family whose local norm curves have this positive common-profile form and whose downstream derivative precision grows slowly enough in the coefficient height. The theorem only supplies a finite formal tomography mechanism, not that arithmetic input.
