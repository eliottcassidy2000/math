# A linear rational RH area, sampled only at fourth powers

Combine the [positively invertible dilation filter](riemann_square_gate_ternary_dilation_rational_comparator_20261210.md) with [Euler's harmonic squarefree weight](https://app.slack.com/archives/C0CR5PHT4LR/p1796866784865109). Set
\[
 A(X)=\sum_{n\le X}(X-n)\frac{1+\mu^2(n)}n,\qquad
 \Phi(X)=A(4X)-4A(2X)+4A(X).
\]
Then for either fixed sign, **RH is equivalent to**
\[
 \pm \Phi(m^4)\le C_\epsilon m^{1+\epsilon}
 \quad\text{for every }\epsilon>0\text{ and all sufficiently large integers }m.
\]
The summands are rational, the test uses no \(\pi\), derivatives of zeta or Gamma values, and the kernel splits the comparison into two positive sums at exactly \(n=4m^4/3\). The weight is linear, not quadratic. This is a quantitative equivalent, not a proof of its bound.

## Control and positive inversion

Set \(a_n=(1+\mu^2(n))/n\) and \(S(X)=\sum_{n\le X}a_n\). The elementary squarefree count
\[
 \sum_{n\le X}\mu^2(n)=X/\zeta(2)+O(\sqrt X)
\]
follows by writing \(\mu^2(n)=\sum_{d^2\mid n}\mu(d)\) and splitting at \(\sqrt X\). Partial summation gives
\[
 S(X)=c\log X+c_0+O(X^{-1/2}),\qquad c=1+1/\zeta(2).
\]
Thus \(D(X)=A(X)-cX\log X-(c_0-c)X\) satisfies \(D'(X)=O(X^{-1/2})\) almost everywhere and \(D(X)=O(\sqrt X)\). The exact value of \(c_0\) is unnecessary for the comparator.

Let \(T f(X)=f(2X)\). The polynomials in \(\log X\) times \(X\) of degree at most one form a two-step generalized eigenspace of \(T\), so
\(\Phi=(2I-T)^2D\), with both unknown constants killed exactly. On \(O(\sqrt X)\) functions,
\[
 (2I-T)^{-1}U(X)=\sum_{j\ge0}2^{-j-1}U(2^jX);
\]
this is a telescoping identity with positive coefficients. Applying it twice transfers any real one-sided envelope of power \(<1\) from \(\Phi\) back to \(D\). Also \(\Phi'(X)=O(X^{-1/2})\). Adjacent fourth powers at scale \(X\) are \(O(X^{3/4})\) apart, so a real evaluation between knots differs from the nearest earlier knot by \(O(X^{1/4})\). That exactly fits the exponent allowed by the test and works for either sign.

## Why the area bound reads RH

The Dirichlet series of the positive coefficients is
\[
 P(s)=\zeta(s+1)\left(1+\frac1{\zeta(2s+2)}\right).
\]
The first Riesz mean has Perron integral \(X^{s+1}P(s)/(s(s+1))\), initially on \(\Re s>0\). The pole at zero gives exactly the \(X\log X\) and \(X\) terms above: the constant term of the Laurent expansion of \(P(s)-c/s\) is \(c_0\), by the displayed cumulative estimate. On RH shift to \(\Re s=-3/4+\delta\). The factor \(1/(s(s+1))\) gives quadratic decay in height, \(\zeta(s+1)\) costs less than one power by convexity (or the sharper estimate in Euler's quarter-power calculation), and the reciprocal zeta factor costs arbitrarily little on a fixed line right of \(1/2\) by Littlewood's bound. The integral is absolutely convergent and gives \(D(X)=O_\epsilon(X^{1/4+\epsilon})\).

For the converse, a real one-sided bound on \(D\) transfers by positive Laplace integration: \(t^2\int_0^\infty A(X)e^{-tX}\,dX=\sum_n a_n e^{-nt}\), and the centered Laplace residual inherits the corresponding one-sided \(O_\epsilon(t^{3/4-\epsilon})\) bound. Its Mellin transform is \(\Gamma(s)P(s)\) with the explicit log and constant residues removed. In the strip \(-3/4<\Re s<0\) there is no real pole (zeta has no real zero on \(0<u<1\)). If RH fails, choose a nontrivial right-of-line zero \(\rho\) of smallest positive height. Its translate \(s=\rho/2-1\) is an uncanceled pole: if \(\zeta(\rho/2)=0\), the functional equation reflects that zero to a right-of-line zero at half the height. The [one-sided Mellin abscissa argument](anchored_zeta_square_dilation_one_sided_rh_edge_20261210.md) now excludes the residual envelope by that nonreal pole. Combined with the positive inverse, this proves the stated fourth-power criterion.

## Integer form and the \(4/3\) crossing

The kernel in \(\Phi(X)=\sum a_n W_X(n)\) is exactly
\[
 W_X(n)=
 \begin{cases}
 -n,&0<n\le X,\\
 3n-4X,&X<n\le2X,\\
 4X-n,&2X<n\le4X,\\
 0,&n>4X .
 \end{cases}
\]
Thus \(\Phi(X)\) is the upper positive sum minus the lower absolute sum across \(4X/3\). Below \(X\) the factors of \(n\) cancel completely. At \(X=m^4\), multiplying by \(\operatorname{lcm}(1,\ldots,4m^4)\) clears all denominators of the two sums. This is the same one-sided RH problem on a sparse rational knot sequence, with no transcendental normalization.
