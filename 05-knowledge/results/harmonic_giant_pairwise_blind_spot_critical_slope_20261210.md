# Pairwise branching reads the giant threshold but not its first slope

The [arithmetic hypergraph thresholds](harmonic_uniform_arity_giant_exact_volterra_spectrum_20261210.md) and the [capped ternary spectrum](harmonic_ternary_giant_exact_spectral_threshold_20261210.md) use only the pair branching operator. This is sufficient for the location of the giant transition, but it discards an explicit cubic contraction that determines how much giant appears immediately after the transition. A pairwise random graph with exactly the same branching kernel gives a genuinely different amount.

## A critical-slope formula for bounded finite arity

Take a finite type measure \(\mu\) and bounded, nonnegative symmetric kernels \(a_j\), \(2\le j\le r\). Use the convention in which the incident hyperedge intensity for a root of type \(x\) is
\[
 \frac{c}{(j-1)!}\,a_j(x,y_1,\ldots,y_{j-1})\,d\mu(y_1)\cdots d\mu(y_{j-1}),
\]
as in the [inhomogeneous clustered-graph branching process](https://arxiv.org/abs/0807.2040) after fixing the unordered-edge normalization. Define
\[
 T f(x)=\sum_{j\ge2}\frac{1}{(j-2)!}
     \int a_j(x,\mathbf y) f(y_1)\,d\mu^{j-1},
 \qquad
 Q(f,f)(x)=\sum_{j\ge3}\frac{1}{2(j-3)!}
     \int a_j(x,\mathbf y) f(y_1)f(y_2)\,d\mu^{j-1}.
\]
Restrict to the irreducible active type set. Let \(\psi\ge0\) be the unit \(L^2\) Perron eigenfunction of the compact self-adjoint \(T\), with simple positive top eigenvalue \(1/c_*\). At \(c=c_*(1+\epsilon)\), \(\epsilon\downarrow0\), the survival function satisfies, in \(L^\infty\),
\[
 \rho_c=\frac{\epsilon}{D}\psi+O(\epsilon^2),
 \qquad D=\frac12\int\psi^3\,d\mu+c_*\langle\psi,Q(\psi,\psi)\rangle.
\]
The giant mass in the normalization of \(\mu\) is the integral of \(\rho_c\). The second term in \(D\) is a rooted three-slot contraction. It survives for the cubic arithmetic seam even though the exact threshold itself depends only on the pair marginal.

### Proof

The survival equation is \(\rho=1-\exp(-cU(\rho))\), where \(U\) replaces \(f(y_1)\) in the root hyperedge sum by \(1-\prod_\ell(1-\rho(y_\ell))\), with the incident-edge coefficients \(1/(j-1)!\). Uniformly for small \(\rho\) this gives
\[
 \rho=cT\rho-cQ(\rho,\rho)-\tfrac12 c^2(T\rho)^2+O(\|\rho\|_\infty^3).
\]
At or below \(c_*\), any nonzero survival would satisfy \(\rho\le cT\rho\) with strict inequality wherever \(\rho>0\), since \(1-e^{-t}<t\) for \(t>0\). Integrating against the positive Perron function rules this out. The monotone limit of survival as \(c\downarrow c_*\) solves the critical equation by dominated convergence, hence is zero. Boundedness of the pair kernel and \(\rho\le cT\rho\) promote that limit to \(L^\infty\).

Let \(\rho=b\psi+w\), with \(w\perp\psi\). On this complement the inverse of \(I-cT\) is uniformly bounded on \(L^2\) near \(c_*\), by compactness and the simple top eigenvalue. The expansion yields \(\|w\|_2=O(\|\rho\|_\infty^2)\). Since \(T:L^2\to L^\infty\) is bounded, the projected fixed-point equation also gives \(\|w\|_\infty=O(\|\rho\|_\infty^2)\), and thus \(\|\rho\|_\infty=O(b)\). Project the expansion onto \(\psi\) to obtain \(\epsilon b=D b^2+O(\epsilon b^2+b^3)\). Supercritical survival is positive by the branching phase theorem. This gives \(b=\epsilon/D+O(\epsilon^2)\), proving the claim.

## Exact comparison with the pair-only surrogate

Use the same \(T\) as the size-two kernel and discard every higher interaction. The pair-only surrogate has \(D_{\rm pair}=\frac12\int\psi^3\). Its survival dominates pointwise at every \(c\), since \(U(\rho)\le T\rho\) and iteration from the all-ones function constructs both maximal fixed points. Its critical slope is strictly larger if some hyperedges of size at least three have positive measure on the active set. In fact
\[
 \frac1{r-1}
 \le \frac{\text{true critical giant slope}}{\text{pair-only critical giant slope}}
 =\frac{\int\psi^3/2}{D}
 \le1.
\]
For each symmetric kernel, the contraction with \(\psi(x)\psi(y_1)\psi(y_2)\) is at most the contraction with \(\psi(x)\psi(y_1)^2\): average the six permutations of the three factors of the latter integrand and apply AM--GM pointwise. The former, multiplied by \((j-2)/2\), is the \(j\)-part of \(\langle\psi,Q(\psi,\psi)\rangle\) in the \(T\)-normalization. The corresponding latter contractions sum to \(\int\psi^2 T\psi=(1/c_*)\int\psi^3\). This proves the factor \(r-1\). A homogeneous pure \(r\)-model attains the lower bound. Equality there requires, on contributing kernels, maximal arity and equal Perron values in the incident slots.

For a genuinely ternary arithmetic band with threshold computed from the pair kernel, the giant slope is therefore strictly below its pair-independent surrogate and at least half of it. The loss is not an informal consequence of clustering: it is exactly the explicit third-order contraction above. This provides a concrete example of a pair observation that gets the transition point right while missing a first-order macroscopic observable.
