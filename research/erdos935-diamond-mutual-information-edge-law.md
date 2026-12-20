# The diamond has no independent finite horizon, even at zero covariance

[Euler’s covariance reversal](https://github.com/eliottcassidy2000/math/commit/6fce3814ac5f5cf20bd8e7294ccdeb014712b260) implies that endpoint total and split are uncorrelated at some finite surplus. They are **not independent at any finite positive surplus**. Their mutual information is asymptotic to a positive constant times \(Z^2\) near zero and to a positive constant times \(1/Z\) at infinity. The large-horizon information lives in the two endpoint boundary layers, not in the first-order perturbation of a bulk Gaussian.

Work in the macroscopic component of the [nine-probe diamond mixture](https://github.com/eliottcassidy2000/math/commit/41f17f3e67a792864a9c6831597238b39044b87a). Write \(t\in(0,1)\) for the normalized total of the two original surplus coordinates and \(u\in(0,1)\) for their split. Let \(\mathcal I(Z)=I(t;u)\), using natural logarithms. For small \(Z\),
\[
 \mathcal I(Z)\sim \frac{3}{392}\operatorname{Var}_{g_0}(\ell)\,Z^2,\qquad
 g_0(u)\ \propto\ (2+u(1-u))^{-1},
\]
where, with \(q=u(1-u)\), \(\ell(u)=-11/2+6q+(4-7q)/(2(2+q))\) is the [marked small-horizon tilt](https://github.com/eliottcassidy2000/math/commit/e34beea229c45dcbdbb549cefda8e460b3b09c12).

For large \(Z\),
\[
 \mathcal I(Z)\sim \frac{2}{Z}\int_0^\infty
 \left[\int_0^1 2t\,h(R(vt))\,dt-
 h\left(\int_0^1 2t R(vt)\,dt\right)\right]\,dv ,
\]
where \(h(x)=x\log x-x+1\) with \(h(0)=1\), and
\[
 R(w)=\frac{F(1-e^{-w},1)}{F(1,1)},\qquad
 F(x,y)=\frac{(x+y)^6}{(1+2x)(2+x)(1+2y)(2+y)(x+2y)(2x+y)} .
\]
The integral is finite and strictly positive. Both formulas concern the iterated macroscopic-component law, not a simultaneous deficit-horizon limit.

## Test independence by conditioning on a small total

At fixed \(Z>0\), conditional on \(t\), the split has density proportional to \(F(1-e^{-Ztu},1-e^{-Zt(1-u)})\). The small-radius expansion, uniform in \(u\), gives the normalized density
\[
 g_0(u)\{1+Zt[\ell(u)-E_{g_0}\ell]+O((Zt)^2)\}
 \quad(t\downarrow0).
\]
As a function of \(q\), the derivative of \(\ell\) is \(6-9/(2+q)^2>0\). The conditional density therefore cannot be constant in \(t\). If independence held, continuity of the conditional densities on \(t>0\) would make them all the same, contradicting that expansion. Symmetry of the split makes this argument valid for the balance \(u(1-u)\) as well.

At small \(Z\), take as reference the independent product of Beta(6,1) total and \(g_0\) split. The relative joint density has first-order term \(t\ell-E[t\ell]\); subtracting the terms of its two marginal densities leaves \((t-Et)(\ell-E\ell)\). A Taylor expansion of relative entropy about the product, justified by the uniform bounded relative-density expansion, gives half the squared \(L^2\) norm of that term times \(Z^2\). The variance of Beta(6,1) is \(3/196\), yielding the stated constant.

## The outer layers give the first-order large-horizon entropy

Use reference measure \(\mu_0=2t\,dt\,du\), the independent bulk limit. Put \(W_Z(t,u)=F(1-e^{-Ztu},1-e^{-Zt(1-u)})/F(1,1)\), \(m_Z=\int W_Z\,d\mu_0\), and denote its two unnormalized marginals by \(W_{Z,T}\) and \(W_{Z,U}\). The entropy identity is
\[
 m_Z\mathcal I(Z)=\int h(W_Z)\,d\mu_0
 -\int h(W_{Z,T})\,2t\,dt-\int h(W_{Z,U})\,du+h(m_Z).
\]
The derivatives of \(F\) are bounded on the closed square (near the origin it is a degree-four homogeneous part times a smooth bounded factor). Thus
\[
 |W_Z-1|\le C(e^{-Ztu}+e^{-Zt(1-u)}).
\]
This gives \(m_Z=1+O(1/Z)\), \(h(m_Z)=O(Z^{-2})\), and \(|W_{Z,T}-1|\le C\min(1,(Zt)^{-1})\). Since \(h(w)\ll(w-1)^2\) on the bounded range of \(W_Z\), the total-marginal contribution is \(O(\log Z/Z^2)\).

For the difference of joint and split-marginal terms, reflect to \(u\le1/2\), put \(v=Zu\), and apply dominated convergence. For each \(v\) the joint density tends to \(R(vt)\) for \(t>0\). The integrand of the entropy difference is the Jensen gap in \(t\), nonnegative and bounded by \(C\int_0^1 t e^{-2tv}dt=O((1+v)^{-2})\), since the reflected edge is farther away. This proves the integral formula. It is positive by strict convexity of \(h\) and nonconstancy of \(R(vt)\) for every \(v>0\): the derivative of \(\log F(x,1)\) has positive numerator \(4x^2+12x+2\) over \((x+1)(2x+1)(x+2)\). The formula isolates precisely the part that survives after the split marginal is removed.

The distinction between one joint direction and both marginals echoes the [marked Paley Gram read](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034); the [first-hit marked budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggests keeping the endpoint distance \(Zu\); and the [wired-overlap calculation](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) distinguishes a weak global covariance from a persistent named boundary contact. The result is for the limiting pulse model.
