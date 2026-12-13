# A single split-knot test for full Dedekind RH with a vanishing principal read

[Euler's nonsplit upper test](https://github.com/eliottcassidy2000/translations/commit/aae3047cf02ccd308b9f0d3db52049acf5b34503) uses a separate ζ test. One can instead combine the relative and principal channels on the **same** split-prime knots, allowing the principal excess to tend to zero. This distinction is arithmetic: an exactly zero principal coefficient loses ζ, but a reciprocal-logarithmic coefficient still detects it.

Let \(L/\mathbb Q\) be a fixed nontrivial Galois extension of degree n. Write \(\theta_s(X)\) for the completely split good-prime Chebyshev sum and \(\theta_{\rm all}(X)\) for the all-good-prime Chebyshev sum. Define
\[
D_r(X)=n\theta_s(X)-\theta_{\rm all}(X),\qquad
D_s(X)=\theta_s(X)-X/n.
\]
For any fixed integer \(k\ge1\), **Dedekind RH for \(\zeta_L\)** is equivalent to the one-sided condition at all sufficiently large completely split primes P:
\[
D_r(P)+\frac{D_s(P)}{(\log P)^k}
\ge -C_{L,k}\sqrt P\log^2(2P).
\]
It uses one binary Frobenius read: for the cutoff P, a split prime has weight \(n-1+(\log P)^{-k}\) and a nonsplit prime weight −1, with mean \((\log P)^{-k}/n\). A cyclic/transitive triangle distinguishes those two states but does not prove the required cancellation. No separate ordinary RH is assumed.

## Prime knots are sufficient even though their weight changes

Let \(\eta(X)=(\log X)^{-k}\), and let \(W(X)=D_r(X)+\eta(X)D_s(X)\). Between split primes, \(\theta_s\) is constant and nonnegative, and \(D_r\) is nonincreasing: nonsplit jumps are negative. Also \(\eta\) decreases whereas \(X\eta(X)\) increases for \(X>e^k\). Thus \(W\) is nonincreasing between split primes. If P is the next split prime after X, then
\(W(X)\ge W(P)-(n-1+\eta(P))\log P\).
Fixed-field Chebotarev gives \(P=O_L(X)\) for large X, so the claimed bound propagates to all real X, with adjusted constants. Conversely the all-real bound implies the knot bound.

## The analytic separation is by pole order, not by size of the coefficient

Use Mellin transforms with \(X^{-s-1}\). Let R(s) and S(s) be the transforms of \(D_r,D_s\) for Re s>1. First-power Frobenius weights give, modulo functions holomorphic on Re s>1/2,
\[
R(s)=-\frac1s\frac{(\zeta_L/\zeta)'}{\zeta_L/\zeta}(s),\qquad
S(s)=-\frac1{ns}\frac{\zeta_L'}{\zeta_L}(s)-\frac1{n(s-1)}.
\]
For R the quotient has no pole at 1; in S the main term cancels the pole at 1. Higher Euler powers and finitely many bad primes contribute holomorphic corrections in this half-plane, including after every fixed number of differentiations.

Multiplying the uniform lower inequality by \((\log X)^k\) gives a lower bound for \(H_k(X)=(\log X)^kD_r(X)+D_s(X)\) by \(-C'\sqrt X\log^{k+2}(2X)\). Its transform is \((-1)^k R^{(k)}(s)+S(s)\). For every zero \(\rho\) of \(\zeta_L\) in Re s>1/2, put \(m_L=\operatorname{ord}_\rho\zeta_L\) and \(m_r=\operatorname{ord}_\rho(\zeta_L/\zeta)\), nonnegative by Aramata–Brauer. If \(m_r>0\), the leading pole of the transform is
\[
-\frac{k!m_r}{\rho}(s-\rho)^{-k-1};
\]
it cannot cancel against the simple pole of S. If \(m_r=0\) but \(m_L>0\), the S term still has residue \(-m_L/(n\rho)\). These are the only possible poles in this half-plane, and every real one has a negative leading coefficient. In particular this treats exceptional real zeros as well.

Add the positive error majorant to H_k and start the integral sufficiently late to obtain an eventually nonnegative integrand. The added term is holomorphic as a Mellin correction on Re s>1/2. Landau's lemma would force a real singularity at the abscissa of convergence if this abscissa were >1/2. Each possible real pole instead has a negative leading coefficient and would force the integral to tend to negative infinity from the right, contradicting its nonnegativity. Hence the Mellin integral is holomorphic on Re s>1/2. The pole calculation excludes all off-line zeros on the right; the functional equation supplies the left. Conversely Dedekind RH implies RH for ζ by Aramata–Brauer, and the fixed-field explicit formula gives the desired bound for both D_r and D_s.

Thus the log-varying stream keeps the principal zero information without keeping a separate ζ sum. The higher-order poles supplied by the relative term protect it against cancellation with the principal simple pole. The lower bound itself is not proved by this translation.
