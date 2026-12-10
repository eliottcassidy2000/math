# Rational parity spectra with rank \(O(T\log(1/\epsilon))\)

The [global Cauchy moment certificate](artin_parity_cauchy_fredholm_rational_certificates_20261210.md) is efficient at short windows. At large \(T\), its parameter \(\tanh(T/4)\) approaches one exponentially. **Center the same Cauchy chart separately on unit-size panels** and the series ratio stays below \(9/16\), uniformly over both panel separation and total window length. This gives a rational finite-matrix enclosure of the entire parity spectrum in operator error \(\epsilon\), with optimal rank order \(T\log(1/\epsilon)\) for \(T\ge1\). The construction applies to the gamma parity difference \(K(t,s)=\tfrac14\operatorname{sech}((t-s)/2)\), not the full Weil form including prime shifts.

## The local Cauchy chart

Partition \([0,T]\) into \(P=\lceil T\rceil\) equal panels of length \(h=T/P\) (so \(1/2\le h\le1\) for \(T\ge1\)); let \(c_i\) be their centers. On panel \(i\) set \(u=\tanh((t-c_i)/2)\), so \(u\in[-q,q]\), \(q=\tanh(h/4)<1/4\). On panel \(j\) use \(v=\tanh((s-c_j)/2)\). Set \(A=(c_i-c_j)/2\), \(r=\tanh A\). Including the square roots of the Jacobians in the unitary kernel, its cross block becomes exactly
\[
 \frac{\operatorname{sech} A}{2[\,1-uv+r(u-v)\,]} .
\]
Indeed \(\cosh(A+\operatorname{arctanh}u-\operatorname{arctanh}v)\) has the numerator \(\cosh A(1-uv)+\sinh A(u-v)\) over \(\sqrt{(1-u^2)(1-v^2)}\); that denominator cancels the Jacobians. After a further unitary scaling \(u=q x,v=q y\) to \([-1,1]\), the prefactor is \(q\operatorname{sech}A/2\), and
\[
 \frac1{1-Z},\qquad Z=q^2xy-rq(x-y),\qquad |Z|\le q^2+2q<9/16.
\]
Thus the first \(m\) geometric terms give a polynomial of degree at most \(m-1\) in each variable, and a kernel error \(O((9/16)^m e^{-|A|})\). This is uniform in panel separation, including \(i=j\).

## Finite rational enclosure and sparsity

The polynomial kernel on the full panel union has range in the \(Pm\)-dimensional space of panelwise polynomials. Schur's test gives an operator error \(O((9/16)^m)\) independent of \(T\), because \(\sum_j e^{-|c_i-c_j|/2}\) is uniformly bounded. Discard blocks \(|i-j|>R\) and the additional operator error is \(O(e^{-R/4})\), since \(h\ge1/2\). Choose \(m,R=O(\log(1/\epsilon))\). Symmetry is retained by using the same approximation in a block and its transpose.

For purely rational computation bracket \(q,r,\operatorname{sech}A\) (or compute them by elementary exponential intervals) while keeping \(q\le1/4\) and \(|r|\le1\). Sensitivity of the truncated geometric sum to these parameters has a uniform bound because \(\sum_{k\ge1}k(9/16)^{k-1}<\infty\). Taking parameter errors \(O(\epsilon/(R+1))\) makes the accumulated numerical operator error \(O(\epsilon)\) by Schur's test over the retained blocks. A monomial basis on each unit chart has exact rational mass matrix \(\int_{-1}^1x^{i+j}dx\); every kernel matrix entry is an integral of a rational polynomial. Thus the finite spectral comparison is a rational generalized-eigenvalue test, for instance by exact inertia at a rational threshold. Extend the finite-rank approximation by zero when using operator-norm eigenvalue enclosures. There are \(O(T\log(1/\epsilon))\) basis functions and \(O(T\log^3(1/\epsilon))\) retained scalar matrix entries, not an exponentially large global moment matrix.

For example, resolving the [long-window gap of order \(T^{-2}\)](artin_parity_kernel_carleman_sturm_liouville_both_edges_20261210.md) uses only \(O(T\log T)\) panel modes. Window length \(T<1\) can use one panel.

## Why the rank order cannot improve

The Fourier symbol of the untruncated kernel is \(m(y)=(\pi/2)\operatorname{sech}(\pi y)\). In the span of the first \(k\) Dirichlet sine functions on \([0,T]\), any unit vector extended by zero has
\[
 \frac1{2\pi}\int y^2|\widehat f(y)|^2\,dy\le (\pi k/T)^2 .
\]
Hence at least \(3/4\) of its Fourier mass lies in \(|y|\le2\pi k/T\). The min--max principle gives
\[
 \lambda_{k-1}(K_T)\ \ge\ \frac{3\pi}{8}\exp(-2\pi^2 k/T),
\]
using \(\operatorname{sech}u\ge e^{-|u|}\). A rank-\(r\) approximation cannot have operator-norm error smaller than \(\lambda_r(K_T)\). Therefore it needs order \(T\log(1/\epsilon)\) dimensions as \(T\ge1\) grows or \(\epsilon\) shrinks, up to constants. The local-chart certificate achieves that order while retaining rational, banded blocks.
