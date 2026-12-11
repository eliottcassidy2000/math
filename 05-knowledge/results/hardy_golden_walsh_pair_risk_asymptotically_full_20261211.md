# Nearly all higher-order Walsh variance is invisible to pair reads

The [exact four-label calculation](https://github.com/eliottcassidy2000/math/commit/2f546c6a7997da89bdcd7642fd02263556b88e37) and [optimal affine-coset reveal](https://github.com/eliottcassidy2000/math/commit/e498d837f3736dba2f2f2a2a707ad74c99062862) force a positive residual. At large k the result is stronger: in the limiting uniform cut simplex, **the full pair bank explains only O(k^5/2^k) of the variance of each higher-order coefficient**, uniformly over the target character. Thus the optimal total squared error tends to 1 in ordinary Walsh normalization. This controls the Bayes estimator itself, not just polynomials of bounded degree. It does not apply to finite exact logarithms of gcds.

Let m=2^(k−1), b=binom(k,2), and d=b+2. For any nonconstant even character χ not in the b pair reads, if U is the vector of all observed pair coefficients, then

    Var E[Ŵ_χ | U] / Var(Ŵ_χ) ≤ O(d² log m / m).

## An entropy estimate for a small Walsh projection of exponentials

Use independent mean-one exponential variables E_i, i=1,...,m, and W_i=E_i/Σ E_i. Let v_i∈{−1,1}^d collect the i-th values of the constant character, all pair characters, and the target. The columns are orthogonal: Σ v_i v_iᵀ=m Id. Let

    Z = m^(−1/2) Σ_i (E_i−1)v_i,    M = m^(−1) Σ_i E_i v_i v_iᵀ.

Here Z is isotropic and has a density by the full-rank linear map from the continuous E_i. Exponential integration by parts gives the Stein kernel τ(Z)=E[M|Z]. Consequently its squared Stein discrepancy from standard Gaussian is at most E||M−Id||_HS²=d²/m.

Here is a polynomial bound on Fisher information, needed rather than assuming a dimension-free density theorem. Write λ for the least eigenvalue of M. Removing the r−1 smallest E_i, with r=1+floor(m/(2d)), removes at most half the deterministic frame in operator norm, since each v_i has squared norm d. Hence λ≥E_(r)/2. The r-th order statistic of 1−exp(−E_i) is Beta(r,m+1−r) and is at most E_(r). Its fixed inverse moments are O(d^j) at order j for r≥2j, by the beta integral. Thus E λ^(−j)=O(d^j) for each fixed j used below.

To obtain a weak score, lift differentiation in each output direction e into the independent exponential coordinates by

    a_i = m^(−1/2) E_i v_iᵀ M^(−1)e.

Indeed Σ a_i v_i/√m=e. Integration by parts against the product exponential densities gives the score, up to the standard minus sign, as the conditional expectation of the vector

    b = M^(−1)Z + m^(−3/2) M^(−1) Σ_i E_i v_i(v_iᵀ M^(−1)v_i).

The field a_i vanishes on the face E_i=0: for fixed positive other E's the frame with that one vector removed remains full rank. Boundary terms at infinity vanish by exponential decay. The inverse-moment bounds justify integration and the differentiation of M^{-1}. For its L² cost, the first term is bounded by λ^(-1)||Z|| and the second by λ^(-2)d^(3/2) meanE/√m, where meanE=m^(-1)Σ E_i; this follows by the operator norm and ||v_i||=√d. Since E||Z||⁴=O(d²) by the bounded fourth moments of each standardized coordinate and E(meanE)^4=O(1), Cauchy–Schwarz gives E||b||²=O(d³+d⁷/m). Adding the Gaussian score term ||Z|| gives the same polynomial bound for relative Fisher information.

Apply the [Gaussian HSI inequality of Ledoux–Nourdin–Peccati, Theorem 2.2](https://arxiv.org/abs/1403.5855): relative entropy is at most (S²/2) log(1+I/S²). For the weak density, apply it first to the Ornstein–Uhlenbeck regularization. Its Stein kernel is the conditional average of the old kernel contracted toward Id, and its relative score is the conditional average of the contracted old relative score by Gaussian integration by parts; neither bound increases. Lower semicontinuity of entropy then yields the bound for Z itself. Using S²≤d²/m and the polynomial I bound gives

    D(law(Z) || standard Gaussian) = O(d² log(m)/m).

This argument is uniform over which target Walsh character was added.

## Transfer entropy back to Bayes risk

Write Y for the target coordinate of Z and X for the constant-plus-pair coordinates. The entropy chain rule and the Gaussian variational bound for a conditional mean give

    E[(E[Y|X])²] ≤ 2 D(law(X,Y) || standard Gaussian).

Indeed for any one-dimensional law of mean μ, testing its entropy against a linear function gives at least μ²/2 relative to standard Gaussian. Let T=Σ E_i/m. Knowledge of X is equivalent to knowledge of (T,U), and T is independent of W. Since Y=√m T Ŵ_χ, the left-hand side equals m E[T²] E[(E[Ŵ_χ|U])²]=(m+1)Var E[Ŵ_χ|U]. The target's prior variance is 1/(m+1), so the entropy estimate is exactly the asserted upper bound on the *fraction explained*. There are m−1−b hidden coordinates, each with that prior variance, so their summed optimal squared error is 1−O(k^5/2^k). In particular the optimal affine-coset lower bound of 1/4 on the aggregate risk is valid at every size but is asymptotically nonsharp.
