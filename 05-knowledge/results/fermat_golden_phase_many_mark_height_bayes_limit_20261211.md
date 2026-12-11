# Pairwise heights predict asymptotically none of the common height fluctuation

In the uniform-simplex law for \(k\) golden marks, let \(m=2^{k-1}\) be the number of cut bins, \(W_0\) the all-agree bin's weight, and \(H=1-W_0/2\) the [common intersection-height exponent](https://github.com/eliottcassidy2000/math/blob/6be6cb9d27168b4bab3ea4b63374679bff4ee0e9/05-knowledge/results/kaczynski_golden_joint_lattice_contact_height_law_20261211.md). Reveal every pairwise height, or equivalently the \(\binom{k}{2}\) pair Walsh coefficients. As \(k\to\infty\), the minimum risks over all estimators are
\[
 \operatorname{MSE}(H)\sim \frac1{4m^2},\qquad
 \operatorname{MAE}(H)\sim \frac{\log 2}{2m}.
\]
These are also the leading errors with **no** pair readings at all. This strengthens the fixed-constant lower bounds from the [affine-coset fibers](https://github.com/eliottcassidy2000/math/blob/2f0293825b0701ac296d4f6b552d65b3ae471a7b/05-knowledge/results/hadamard_golden_walsh_hidden_coset_exact_risk_20261211.md): the entire pair bank saves a vanishing fraction of prior risk, not merely less than some fixed fraction. The corrected four-mark errors \(1/128\) and \(1/9216\) are a finite case, not these asymptotics. The order of limits is the simplex law first, then the number of marks. Exact arithmetic gcd readings before the continuous limit are not subject to this conclusion.

## Unnormalized measurements: a TV statement for any small Walsh bank

Take a deterministic bank of \(d-1\) distinct, nonconstant Walsh characters, and include the constant as measurement 1. Write \(a_j\in\{\pm1\}^d\) for the column at bin \(j\), so \(\sum_j a_j a_j^\top=mI\). If \(E_j\) are independent rate-one exponentials, \(T=\sum_jE_j\) and \(W_j=E_j/T\), a change of variables has joint density proportional to \(t^{m-1}e^{-t}\) times uniform simplex measure; in particular \(T\) is independent of \(W\). The unnormalized observation is \(O=a_0E_0+Y\), with \(Y=\sum_{j\ne0}a_j E_j\) independent of \(E_0\).

For \(d\le m/2\), there is an absolute constant for which
\[
 d_{\mathrm{TV}}\big(\mathcal L(E_0,O),\,\mathcal L(E_0,Y)\big)
 \ \ll\ \sqrt{d/m}+d^2/m .
\]
The observation need not be bounded or Gaussian, and the assertion is about the full joint distribution, not just its covariance.

To prove this, express the rate-one exponential density as a mixture with weight \(1/4\) of \(g(x)=4x^2e^{-2x}\mathbf1_{x\ge0}\) and weight \(3/4\) of a residual density. The residual is nonnegative since \(\frac14g(x)/e^{-x}=x^2e^{-x}\le4/e^2\). Conditional on the mixture indicators and the residual samples, the indices \(J\) using \(g\) give an independent smooth vector. They form a Bernoulli-\(1/4\) random set among the \(j\ne0\). With \(G=\sum_{j\in J}a_j a_j^\top\), its expectation is \((mI-a_0a_0^\top)/4\), with minimum eigenvalue at least \(m/8\). The mean square Frobenius deviation is \(O(md^2)\), since each column outer product has squared Frobenius norm \(d^2\). Hence except on probability \(O(d^2/m)\), \(G\) has minimum eigenvalue at least \(m/16\).

On that event, a translation \(z a_0\) can be made by shifting the independent smooth coordinates by the vector \(\delta=A_J^\top G^{-1}(za_0)\), where \(A_J\) has columns \(a_j\). Its squared norm is \((za_0)^\top G^{-1}(za_0)\le16z^2d/m\). Now \(\sqrt g=2xe^{-x}\mathbf1_{x\ge0}\) has weak derivative of squared \(L^2\)-norm 1 on \(\mathbb R\). Consequently the squared distance between square roots of its densities under shift \(\delta_j\) is at most \(\delta_j^2\), by integrating that derivative over the shift. Product affinities multiply, making the squared square-root distance of the product at most \(\|\delta\|_2^2\). Cauchy–Schwarz bounds total variation by that square-root distance (before squaring). Mapping the smooth vector to its measurement and averaging the conditioning can only decrease this bound. Thus \(d_{\rm TV}(\mathcal L(Y+za_0),\mathcal L(Y))\ll |z|\sqrt{d/m}+d^2/m\). Average over \(z=E_0\) to obtain the result.

## Convert information loss into the exact two leading risks

If \(d=o(\sqrt m)\), the TV bound goes to zero. For a finite cutoff \(B\), clip the target to \(X_B=\min(E_0,B)\). A Bayes estimator for its squared or absolute loss may also be clipped to \([0,B]\). Bounded losses transfer across total variation, so for each fixed \(B\) the optimal risks converge to the independent risks for \(X_B\) (using the bound uniformly over estimators). The \(L^2\) and \(L^1\) distances from \(X_B\) to \(E_0\) go to zero as \(B\to\infty\). The triangle inequality applied to the infimum losses (square root for MSE) then yields optimal unnormalized risks tending to \(\operatorname{Var}(E_0)=1\) and \(\mathbb E|E_0-\log 2|=\log 2\), respectively. This also shows why moment or rank checks alone would not suffice: optimal estimators can be nonlinear and unbounded prior to clipping.

The data \(O\) are equivalent to \((T,S)\) with \(S\) the normalized Walsh readings. Since \(T\) is independent of \((W,S)\) and \(E_0=T W_0\), the unnormalized squared and absolute risks equal the corresponding risks for \(W_0\) given \(S\), multiplied by \(\mathbb E T^2=m(m+1)\) and \(\mathbb E T=m\), respectively. Scale by \(1/4\) and \(1/2\) for height. All pair readings use \(d=1+\binom{k}{2}=o(\sqrt m)\); the same result even allows every Walsh character of any fixed bounded order. It does not assume independence of prime powers at a fixed integer level.
