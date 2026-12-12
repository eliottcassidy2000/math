# Sharp uniform approximation for noninteger projective beta thinning

**Proved.** For fixed noninteger k>0, the minimum total-variation error of a deterministic deletion-coherent bank with L named auxiliary vertices, targeting shared Beta(k,1) thinning, is Θ_k(L^(−k)) uniformly over all finite active sizes. The budget for error ε is thus Θ_k(ε^(−1/k)); e.g. the square-root thinning law k=1/2 needs order ε^(−2) auxiliaries. This is the approximate all-sizes complement to [Kaczynski’s exact finite-size projective compiler](https://github.com/eliottcassidy2000/math/commit/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3). It also contrasts with the [interior-zero calculation](https://github.com/eliottcassidy2000/math/commit/0ac085757219cdb736509864e6b2f989774c4e4b): the endpoint window here has width L^(−1), not L^(−1/2).

By the [coherent thinning dictionary](https://github.com/eliottcassidy2000/math/commit/75b0e7ab1ae856790c089fff71bd412ff78f470a), allowable mixing laws are nonnegative combinations of the L beta gap densities (normalized degree n=L−1 Bernstein functions) and endpoint atoms, with weights in 1/L! steps. Such combinations are realized by assigning permutations of the marked auxiliaries to choices of gaps. As in the interior-zero calculation, the supremum TV over all finite active sizes equals the mixing-law TV: shared thinning is a common Markov kernel, and the observed survivor proportion converges conditionally to the mixing variable.

## Upper bound: truncate a positive series at the endpoint

Write k=m+κ with integer m≥0 and 0<κ<1. For x in (0,1] the [generalized binomial series](https://dlmf.nist.gov/4.6.E7) gives
$$
k x^{k-1}=k x^m \sum_{j\ge0}\frac{(1-\kappa)_j}{j!}(1-x)^j.
$$
Retain j≤J=n−m. Each term is a nonnegative multiple of a Bernstein function of degree m+j; elevation to degree n preserves nonnegative coefficients by expansion of (x+1−x)^(n−m−j). The omitted mass is exactly
$$
M_n=\frac{\Gamma(m+1)}{\Gamma(1-\kappa)}
\frac{\Gamma(J+2-\kappa)}{\Gamma(J+m+2)}
\sim\frac{\Gamma(m+1)}{\Gamma(1-\kappa)}n^{-k}.
$$
Indeed integrate each tail term by the beta integral: its mass is k times Γ(m+1)/Γ(1−κ) times Γ(j+1−κ)/Γ(j+m+2). That telescopes as the difference of consecutive Γ(j+1−κ)/Γ(j+m+1). The truncated density lies below the target, so renormalizing costs TV at most M_n. Round the beta weights to multiples of 1/L! with total one, adding at most L/L! in TV. This gives both an explicit compiler and the stated upper rate.

## Lower bound: a forward difference reads the noninteger exponent

Use w=Lx/(1−x), so x=w/(L+w), and for a competing interior density q define
$$
Q_L(w)=L^{k-1}(1+w/L)^n q(w/(L+w)).
$$
Every Bernstein monomial divides down to a positive multiple of w^j. Thus Q_L is a polynomial with nonnegative coefficients, and every positive-step forward difference of every order is nonnegative on w>0.

On compact subintervals of w>0, the same transform of the target density converges uniformly to F(w)=k w^(k−1)e^w. For r=m+1 the r-th derivative of F is negative on a sufficiently small positive interval: its leading term as w↓0 is k times the falling factorial (k−1)↓r times w^(k−1−r); there is exactly one negative factor. Choose r+1 successive equally spaced windows of equal small width entirely in this interval. The corresponding alternating binomial combination of the target window averages is strictly negative, by expressing the r-th difference as an r-fold integral of the derivative. It stays bounded away from zero for large L. The competitor’s combination is nonnegative, even when the mixing law also has endpoint atoms.

The change of variables has dw/dx=L/(1−x)², which is O(L) on this fixed w-window, and the factor (1+w/L)^n is bounded there. Each transformed average difference is thus at most C_k L^k∫₀¹|q−f|dx, with the integral at most twice mixing TV. The fixed negative gap gives TV≥c_k L^(−k). This obstruction applies even to arbitrary real nonnegative gap weights. It does not claim a lower bound for exactly matching any fixed finite collection of moments. Positive integer k is excluded: the exact law then uses k auxiliaries.
