# Finite round tournaments have an exact macroscopic gate-distance rate

**Proved.** Let \(D_n\) be the intrinsic distance from a uniformly random locally transitive class at even order n to the near-regular locus. For each fixed \(0<x<1/4\),
\[
 \lim_{n\to\infty,\ n\ {\rm even}}\frac1n\log
 \Pr(2D_n/n^2\ge x)=-I(x),\qquad
 I(x)=\sup_{\lambda\ge0}\{\lambda x-\Psi(\lambda)\},
 \quad
 \Psi(\lambda)=\int_0^1\log\cosh(\lambda(1/2-t))\,dt .
\]
Moreover \(I(x)=6x^2+(108/5)x^4+O(x^6)\) near zero and \(I(x)\to\log2\) at the upper edge \(x\uparrow1/4\). The entropy-minimizing unit-time shape at area x is a rounded tent with derivative \(\tanh(\lambda(1/2-t))\), with \(\Psi'(\lambda)=x\), up to antiperiodic phase and sign. This is a finite-board exponential-rate result at macroscopic distance, distinct from [the Brownian scale](https://github.com/eliottcassidy2000/math/commit/13022b5da10b167ec4624e0c0fadcf5b724322b6) and its [two limiting-law tails](https://github.com/eliottcassidy2000/math/commit/827a07b19c6cb054e530155bf1a757a132979898).

## Discrete walk and the extremal log moment

In a marked chart let \(\xi_i=\pm1\) be the iid sheet steps, W their walk, U its height after subtracting \(W_n/2\), and let \(h_n\) interpolate \(U_i/n\) linearly at the grid \(i/n\). The gate area formula gives \(A_n=\int_0^1|h_n|=2D_n/n^2+1/(2n)\) exactly: the absolute value is linear on each step (zero can only be at a grid point), and the endpoint magnitudes agree.

For a deterministic test \(|\sigma|\le1\), define \(Z_n=\int\sigma h_n\) and
\[
 w(s)=\int_s^1\sigma(t)\,dt-\tfrac12\int_0^1\sigma(t)\,dt .
\]
Then \(nZ_n=\sum_i c_i\xi_i\) with \(c_i=n\int_{(i-1)/n}^{i/n}w(s)\,ds\). Thus
\[
 n^{-1}\log\mathbb E e^{\lambda n Z_n}\to
 \int_0^1\log\cosh(\lambda w(s))\,ds .
\]
The centered antiperiodic w is 1-Lipschitz. By the same occupation bound as for the Brownian upper tail, \(\max|w|\le1/2\) and \(\mu(|w|\le u)\ge 2u\) for \(0<u<1/2\): shift a maximal height to an endpoint, continue to its opposite in one unit of time, and count the crossing of \([-u,u]\). Consequently the distribution of |w| is stochastically dominated by that of \(|1/2-t|\) for uniform t. Since log cosh increases with absolute value, the limiting log moment is at most \(\Psi(\lambda)\), with equality for \(\sigma=1\).

## Upper and lower exponential rates without a path-space theorem

For a fixed partition into M equal intervals, test the \(2^M\) possible choices of signs constant on those intervals. For any 1-Lipschitz h, choose the sign of its midpoint value on each interval. An incorrectly signed point then lies within height \(1/M\) of zero, so the largest of the tested signed areas is at least \(\int |h|-2/M\). A union bound followed by the previous log-moment inequality gives the exponential upper bound for \(A_n\ge x\), first letting n tend to infinity, then M to infinity and optimizing \(\lambda\).

For the lower bound use only the constant sign test. For any \(x<y<1/4\) choose the unique \(\lambda>0\) with \(\Psi'(\lambda)=y\). Exponential tilting by \(e^{\lambda nZ_n}\) preserves independence of the steps and gives their means \(\tanh(\lambda c_i)\). The tilted \(Z_n\) tends to y in probability, because its mean is a Riemann sum and its variance is \(O(1/n)\). An arbitrarily small interval about y lies above x, and \(A_n\ge Z_n\). Undoing the tilt there, then letting the interval shrink and \(y\downarrow x\), yields the exact lower rate. The \(1/(2n)\) normalization change does not affect either bound by continuity. For uniform unmarked classes rather than words use orbit sizes between 1 and \(2n\): for any orbit-invariant event the probabilities under the two measures are within a factor \(2n\). Thus their exponential rates are identical, even near the upper edge.

## Deterministic optimal shape and calibration

Let \(J(v)=\sup_{\theta}(\theta v-\log\cosh\theta)\), the fair sign mean entropy for \(|v|\le1\), and let h be antiperiodic with \(|h'|\le1\) and area at least x. For \(\sigma=\operatorname{sgn}h\), \(\int\sigma h=\int w h'\). Fenchel's inequality and the occupation bound give \(\int J(h')\ge \lambda x-\Psi(\lambda)\). The shape
\[
 h(t)=\lambda^{-1}\big[\log\cosh(\lambda/2)
                      -\log\cosh(\lambda(1/2-t))\big]
\]
is nonnegative, has area \(\Psi'(\lambda)\), and achieves equality. For \(\lambda>0\), equality in occupation forces max \(|w|=1/2\) and a single linear ramp between opposite extrema, up to shift and sign. Equality in the pointwise Fenchel bound then forces the displayed derivative. This proves the stated minimizing shapes without assuming conditional path concentration.

Finally \(\Psi(\lambda)=\lambda^2/24-\lambda^4/960+O(\lambda^6)\), which gives the small-x expansion after the Legendre transform. And \(\Psi(\lambda)=\lambda/4-\log2+o(1)\) at infinity, so the upper-edge rate is \(\log2\). The \(\lambda\to0\) shape normalized to unit area is the parabola in the Brownian-tail calculation, and the \(\lambda\to\infty\) shape is the fully aligned tent. These are two limits of the same macroscopic profile.
