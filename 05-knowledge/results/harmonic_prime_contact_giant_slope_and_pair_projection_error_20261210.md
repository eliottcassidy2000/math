# The pair spectrum predicts when the giant begins, not how fast it grows

December 10, 2026. The [all-arity Volterra spectrum](harmonic_uniform_arity_giant_exact_volterra_spectrum_20261210.md) gives the onset of the prime-contact giant. The first term *above* onset already sees a datum absent from the projected pair spectrum. The ternary seam at \(L=2\) realizes a substantial gap: replacing its contacts by independent pair edges with the **same mean kernel** overestimates the initial giant slope by about \(1/0.57307\).

## Two branching models with identical linearization

Use a finite type measure \(\mu\), bounded symmetric nonnegative kernels \(\kappa_r\) for \(2\le r\le R<\infty\), and intensity \(c\). Here \(\kappa_r\) counts one unordered \(r\)-contact, so at a root its Poisson intensity integrates over the other \(r-1\) types with factor \(1/(r-1)!\). The [clustered branching limit of Bollobás–Janson–Riordan](https://arxiv.org/abs/0807.2040) gives the giant through the maximal nonnegative survival solution
\[
 \rho=F_c(\rho):=1-\exp[-c\,\Psi(\rho)],\qquad
 \Psi(f)(x)=\sum_r\frac1{(r-1)!}
 \int\kappa_r(x,x_2,\ldots,x_r)
       \left[1-\prod_{j=2}^r(1-f(x_j))\right]\,d\mu^{r-1}.
\]
Assume the projected pair operator \(T=D\Psi(0)\) is irreducible on the active type space. Its kernel is
\[
 T(x,y)=\sum_r\frac1{(r-2)!}
          \int\kappa_r(x,y,x_3,\ldots,x_r)\,d\mu^{r-2}.
\]
Let \(c_*=\|T\|^{-1}\) and \(\phi\) be the positive Perron eigenfunction normalized by \(\int\phi^2d\mu=1\). The independent pair model with the same \(T\) has survival map \(1-e^{-cTf}\), hence the same critical point. We compare this independent model to the hypergraph, not the clique graph obtained by keeping the dependent edges of each hyperedge (which has identical components to the hypergraph).

Define the two integrals
\[
 A=\frac12\int\phi^3\,d\mu,\qquad
 J=\frac{c_*}{2}\sum_{r\ge3}\frac1{(r-3)!}
 \int \kappa_r(x_1,\ldots,x_r)\phi(x_1)\phi(x_2)\phi(x_3)\,d\mu^r.
\]
Then as \(\delta=c/c_*-1\downarrow0\),
\[
 \rho_{\rm hyper}(x)=\frac{\delta}{A+J}\phi(x)+O(\delta^2),
 \qquad
 \rho_{\rm pair}(x)=\frac{\delta}{A}\phi(x)+O(\delta^2).
\]
The bounds are in essential supremum norm. Integrating over types gives the ratio of initial slopes \(A/(A+J)\). Thus the **projected triple kernel** suffices for the first correction, even if there are contacts of arbitrarily many different finite sizes. Genuine higher contacts on the active space give \(J>0\); more generally
\[
 \frac1{R-1}\le \frac{A}{A+J}\le1.
\]
The lower bound is attained by a homogeneous pure \(R\)-contact model. For every supercritical \(c\) the independent pair giant also dominates pointwise, with strict inequality on positive mass if genuine higher contacts survive.

## The calculation

The survival polynomial has expansion \(\Psi(f)=Tf-Q(f)+O(\|f\|_\infty^3)\), where the positive quadratic term \(Q\) integrates \(f(x_2)f(x_3)\) with coefficient \(\kappa_r/(2(r-3)!)\). The exponential adds its own quadratic term, so
\[
 F_c(f)=cTf-cQ(f)-\frac12(cTf)^2+O(\|f\|_\infty^3).
\]
The \(Q\) term is what independent pair projection deletes. The global comparison follows at once from \(1-\prod_j(1-f_j)\le\sum_j f_j\): iterate the independent pair map upward from the hypergraph fixed point and compare with its maximal fixed point. If some positive-mass contacts have at least two active nonroot types, the inequality is strict on a positive-mass set. The supercritical solution is positive almost everywhere on the active irreducible space, since positivity propagates through the pair kernel.

For the expansion, the survival solution decreases to zero as \(c\downarrow c_*\). Monotonicity gives a limiting fixed point; at \(c_*\) any nonzero one contradicts the strict exponential bound \(F_{c_*}(f)<c_*Tf\) on a set of positive mass after testing against \(\phi\). Bounded kernels also give \(\|\rho\|_\infty\ll\|\rho\|_2\), so the convergence is in essential supremum. Decompose \(\rho=a\phi+w\), \(w\perp\phi\). On the orthogonal space \(I-cT\) is invertible with uniformly bounded inverse near \(c_*\), by the compact symmetric operator and its simple top eigenvalue. Projection of the fixed-point equation gives \(\|w\|_2=O(\|\rho\|_\infty^2)\), hence \(O(a^2)\); using the bounded kernel in that same equation upgrades this to \(\|w\|_\infty=O(a^2)\). Projection onto \(\phi\) now yields
\[
 \delta a=(A+J)a^2+O(\delta a^2+a^3).
\]
Divide by \(a>0\) to obtain the result. The pair case has \(Q=0\).

For the lower slope bound use \(c_*T\phi=\phi\) to write
\[
 A=\frac{c_*}{2}\sum_{r\ge2}\frac1{(r-2)!}
      \int\kappa_r\,\phi(x_1)^2\phi(x_2)\,d\mu^r.
\]
By AM–GM, \(\phi(x_1)\phi(x_2)\phi(x_3)\) is at most the mean of \(\phi(x_1)^2\phi(x_2),\phi(x_2)^2\phi(x_3),\phi(x_3)^2\phi(x_1)\). Symmetry makes the three integrals equal. Thus an \(r\)-part contributes to \(J\) at most \(r-2\) times its contribution to \(A\). In the homogeneous pure-arity model equality holds.

## Numerical ternary example and what it reads

For the [pure ternary prime seam](harmonic_ternary_giant_exact_spectral_threshold_20261210.md) at \(L=2\) and full band, one can drop the common scalar from \(\kappa_3\) (it cancels with \(c_*\) in \(J\)). Use \(\mu(ds)=ds\) on \([1,2]\) and \(\kappa_3(s,t,u)=\mathbf1_{\{stu\le2\}}\). The projected kernel is \((2/(st)-1)_+\) as in the exact threshold calculation. Midpoint Nyström power iteration with 2000 cells, integrating the last coordinate in the triple term by a cumulative sum of the piecewise constant eigenfunction, gives approximately
\[
 \|T\|=0.19486638,\qquad
 \int\phi^3=1.69039149,\qquad
 \int_{stu\le2}\phi(s)\phi(t)\phi(u)\,ds\,dt\,du=0.24540250.
\]
The slope ratio is thus approximately \(0.57306675\) (500 cells give \(0.57306539\)); these are numerical illustrations, not error-certified enclosures. The formula and inequality do not use quadrature.

The distinction is exact: the pair kernel retains enough relational information to locate onset, but its separate edges do not preserve the shared exposure of two siblings in one prime contact. That missing term is already of first order in the macroscopic giant size just above the transition.
