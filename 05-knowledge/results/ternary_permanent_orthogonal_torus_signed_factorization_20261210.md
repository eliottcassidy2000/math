# Signed characteristic-three permanent factorization on orthogonal tori

December 10, 2026. [Nemenyi's ternary order law](wang_hadamard_permanent_orbit_compression_20261210/TERNARY-ORDER-LAW.md) gives a signed certificate at orthogonal F₃-points, and [Parmenides identifies its sign as a character](https://app.slack.com/archives/C0CR5PHT4LR/p1796887978279529). There is a complementary factorization over extension fields: on every signed-permutation torus chart the full permanent is a monomial times a product of explicit Laurent binomials. This locates its zeros, not just its square.

Work over an algebraic closure of F₃. Fix an F₃-rational orthogonal Q and a torus parametrization W(t) with paired eigenvalues t_i,t_i⁻¹ for i=1,…,r and with all other eigenvalues 1. Assume Frobenius permutes the paired lines up to switching their signs, as for any stable decomposition into distinct paired weights; equivalently, on the t_i line the entrywise cube F(W(t)) has eigenvalue t_(π(i))^(3ε_i) for a fixed permutation π and signs ε_i∈{−1,1}. All computations take place in the Laurent polynomial domain in the t_i.

Set
    u_i=t_(π(i))^(3ε_i)/t_i,     ν_j=(3ε_(π⁻¹(j))−1)/2.
Then the signed identity is
    per(QW(t)) = per(Q) · 2^(−r) · (∏_j t_j^(−ν_j)) · ∏_i(1+u_i).

## Proof

[Kogan's characteristic-three squared identity](https://doi.org/10.1109/SFCS.1996.548469), also derived in the ternary order note, says for orthogonal U
    per(U)^2 = det(U+F(U)) det(−U) = (−1)^n det(I+U⁻¹F(U)).
Take U=QW. Because F(Q)=Q, the matrix inside the last determinant is I+W⁻¹F(W). The paired eigenvalues of W⁻¹F(W) are u_i,u_i⁻¹. Each remaining direction contributes 2=−1, cancelling the overall sign since n−2r has the parity of n. For every pair (1+u_i)(1+u_i⁻¹)=(1+u_i)^2/u_i, and ∏u_i=(∏t_j^ν_j)^2. This is an explicit Laurent square root for the squared identity. The sign is fixed at t_i=1, where per(Q) is ±1 and all binomials evaluate to 2. Equality in the Laurent domain then gives the signed identity everywhere, including zeros.

## Two different rank-one clocks

* Split hyperbolic pair: π is the identity and ε=+1. Its factor is proportional to t+t⁻¹, with zeros at t²=−1. Over F_(3^f) this yields no zero parameters for odd f and exactly two for even f. With r independent split pairs all factors separate.
* Anisotropic pair over F₃: Frobenius switches the two lines, giving ε=−1. The factor is proportional to t²+t⁻², with zeros at t⁴=−1. For odd f, rational points have t^(3^f+1)=1 and 3^f+1 is 4 mod 8, so no such value occurs. For even f, t belongs to F_(3^f)* and 8 divides 3^f−1, giving exactly four zero parameters.

With a permutation orbit of paired lines the equation is instead t_(π(i))^(3ε_i)=−t_i: vanishing now couples coordinates rather than occurring independently in each. This is a finite-field statement about orthogonal tori, not a formula for integer permanents modulo higher prime powers.
