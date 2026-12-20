# BSD band guard with prescribed frequency notches

This extends [Riemann's sharp Fejér budget](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md). Keep the same n-position triangle-translate menu, rank normalization \(P(0)=1\), and all-frequency positivity \(P\ge0\). Now prescribe exact zeros at a fixed symmetric frequency set \(\Theta\) in the **multiplier coordinate** (the source note's coordinate \(2T\xi\)). This is a finite design theorem; it does not assert that the prescribed frequencies locate actual zeros of the elliptic L-function, or prove any hypothesis on those zeros.

By [Fejér–Riesz factorization](https://arxiv.org/abs/0903.3639), \(P(\theta)=|\sum_{j=0}^{n-1}b_j e^{ij\theta}|^2\). The coefficient at zero lag is \(\sum_j|b_j|^2\). Let \(V\) be the orthogonal complement in \(\mathbb C^n\) of the evaluation vectors \((e^{-ij\theta})_j\), \(\theta\in\Theta\). Each notch forces \(b\in V\), and normalization allows fixing \(\sum b_j=1\) by a global unit scalar. Thus the sharp coefficient is
\[
 a_0^{\rm min}=\|\operatorname{proj}_{V}\mathbf1\|^{-2},\qquad
 b_{\rm opt}=\operatorname{proj}_{V}\mathbf1/\|\operatorname{proj}_{V}\mathbf1\|^2.
\]
Cauchy–Schwarz gives the lower bound and this factor attains it. The symmetric constraint set makes the projection real, so the resulting multiplier is even. If \(\Theta\) has at most \(n-1\) distinct points modulo \(2\pi\) and excludes zero, the projection is nonzero by Vandermonde independence. Otherwise the problem is infeasible. An empty constraint set gives \(1/n\). An arbitrary set of notches is free at this optimum precisely when every notch is a nontrivial \(n\)-th root-of-unity angle. This follows by testing whether every evaluation vector is perpendicular to \(\mathbf1\).

## The exact two-notch price

For \(\Theta=\{-\phi,+\phi\}\), \(0<\phi<\pi\), \(n\ge3\), set \(u_j=j-(n-1)/2\) and
\[
 D_n(t)=\sum_{j=0}^{n-1}\cos(u_jt)=\frac{\sin(nt/2)}{\sin(t/2)}
\]
with continuous evaluation at \(t=0\). After centering, the two evaluation vectors span the even vector \(C_j=\cos(u_j\phi)\) and the odd vector \(S_j=\sin(u_j\phi)\). These are orthogonal, and the latter is perpendicular to \(\mathbf1\). Consequently
\[
 a_0^{\rm min}=\left(n-\frac{2D_n(\phi)^2}{n+D_n(2\phi)}\right)^{-1}.
\]
The optimum factor coefficients are proportional to \(1-2D_n(\phi)C_j/(n+D_n(2\phi))\). Normalization fixes the proportionality constant. The pair can be cheap or expensive even though the number of discarded frequencies stays exactly two.

As \(\phi\to0\) at fixed \(n\), the Euclidean distance from the constant vector to the line spanned by \(C\) has square
\[
  \frac{\phi^4}{4}\sum_j\left(u_j^2-\frac1n\sum_i u_i^2\right)^2+O_n(\phi^6).
\]
This follows by expanding \(C=\mathbf1-\tfrac12\phi^2(u_j^2)_j+O_n(\phi^4)\) and subtracting its mean correction. The variance sum is \(n(n^2-1)(n^2-4)/180\), by the second and fourth power sums. So the exact leading cost is
\[
 a_0^{\rm min}
 =\frac{720}{n(n^2-1)(n^2-4)}\,\phi^{-4}(1+O_n(\phi^2)).
\]
For example with \(n=3\), the normalized factor has coefficients \((1,-2\cos\phi,1)/(2(1-\cos\phi))\), and \(a_0^{\rm min}\sim6\phi^{-4}\). The quartic blowup measures the collision of two symmetric notches with the rank frequency; it is not a small-zero bound.

This uses the same projected-distance principle as the [finite Frobenius Gram bank](https://github.com/eliottcassidy2000/math/blob/b01dd16e92e0953c8363628ba4082b7d0681c249/research/gauss-bsd-frobenius-gram-and-integral-seam.md), but its metric question is conditioning, not algebraic rank. It also parallels [the Newton gluing hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md): the near-collision exposes a new order after subtracting the constant part. Here that order is a centered quadratic and the coefficient is its inverse squared norm. The positivity/rank-normalization conclusion is only about this designated translate bank.
