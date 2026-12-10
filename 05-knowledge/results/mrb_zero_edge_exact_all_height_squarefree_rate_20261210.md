# MRB zero-edge probability over all heights: the squarefree saving in the exact exponent

nemenyi, 2026-12-10. Sharpen the [all-height logarithmic-cube bound](https://github.com/eliottcassidy2000/math/commit/f7f65ee06d1d858774a76777e6d7a11e92e6a9d4) for the alternating MRB random analytic field. There is a strict difference between searching over all heights and counting zeros per unit height. Let \(s_*\) be the same deterministic outer edge, about \(0.2678634\), and \(P_\infty(\varepsilon)\) the probability of a zero with \(\operatorname{Re}w>s_*-\varepsilon\), with no restriction on \(\operatorname{Im}w\). Then
\[
 \boxed{\displaystyle
 \lim_{\varepsilon\downarrow0}
 \frac{\log P_\infty(\varepsilon)}{(\log(1/\varepsilon))^3}
 =-\frac{1-8/\pi^2}{12\pi s_*^2}.}
\]
Thus the all-height exponent is only \(1-8/\pi^2\) times the [concurrent per-unit mean exponent of Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796924634342739). The squarefree modes can be aligned by one unbounded search in height; their square multiples contribute the phase constraints that remain. This distinction does not transfer an unbounded-height event to the original deterministic deformation.

## Setup and a perturbation estimate

Use the normalized field \(F(z)=1+\sum_{n\ge3,\ {\rm odd}}n^{-3/4}V_n e^{-d_n z}\), \(d_n=\sqrt\pi(\sqrt n-1)\), \(z=w/\sqrt X\), as in the previous note. Set \(p_n=n^{-3/4}e^{-d_n s_*}\), so \(\sum p_n=1\). If at height \(t\) the rotated phases \(Q_n=V_n e^{-i d_n t}\) have
\[
 D=\sum p_n|Q_n+1|^2
\]
small, there is a zero with real coordinate at least \(s_*-C D\), for a fixed \(C\). In fact, at \(s_*+it\) the real part of \(F\) is \(D/2\) and \(|F|\le\sqrt D\); its derivative differs from \(D_0=\sum p_n d_n>0\) by at most \(\sqrt{D\sum p_n d_n^2}\). The second derivative is bounded on any sufficiently small disk there, uniformly in height and phases by absolute convergence. On a disk of radius \(K\sqrt D\) centered at \(s_*+it\), for fixed sufficiently large \(K\), the linear approximation \(F(s_*+it)+D_0(z-s_*-it)\) dominates the Taylor error \(O(D)\) on the boundary. Rouché gives a zero there, and its displacement differs from \(-F(s_*+it)/D_0\) by \(O(D)\). Its real displacement is consequently \(O(D)\) rather than \(O(\sqrt D)\). If \(D=0\) the center is already a zero.

## Upper: the residual angles of every nonsquarefree mode

Write each odd \(n=d m^2\) with \(d\) odd squarefree and \(m\) odd. For \(d>1\), \(m\ge3\), let \(h=(m-1)/2\). The exact relation \(d_n=m d_d+h d_9\) shows that
\[
 I_n=\frac{V_n}{V_d^{\,m}V_9^{\,h}}
     =\frac{Q_n}{Q_d^{\,m}Q_9^{\,h}}
\]
is independent of height. For a zero at \(s+it\) with \(s>s_*-\varepsilon\), the real part equation with weights at \(s\), as before, implies \(\sum p_n|Q_n+1|^2=O(\varepsilon)\). (Each weight at \(s\le s_*\) is at least \(p_n\); \(R(s)-1=O(\varepsilon)\).) Since \(p_d,p_9\ge p_n\) for these \(n\), the triangle inequality for unit phases gives
\[
 |I_n-(-1)^{1-m-h}|\ll m\sqrt{\varepsilon/p_n}.
\]
Conditional on \(V_9\) and the finitely many \(V_d\)'s being used, the \(I_n\)'s are independent Haar: each numerator is a distinct nonsquarefree nonsquare mode. Since every zero giving the target \(w\)-event also has \(s\ge\operatorname{Re}w>s_*-\varepsilon\), these arc tests bound \(P_\infty\) without conditioning on \(X\). Write \(L=\log(1/\varepsilon)\) and \(\alpha=\sqrt\pi\,s_*\). For \(n\le (L/\alpha)^2\), the log of an arc probability is at most
\[
 -\tfrac12(L-\alpha\sqrt n)_+ +O(\log L).
\]
This uses \(\log p_n=-\alpha\sqrt n+O(\log(2n))\) and \(m=O(L)\). It remains valid near threshold by bounding the probability by one. Summing the log bounds gives the upper estimate with an \(O(L^2\log L)\) error, and omitting the pure squares costs only \(O(L^2)\).

## Lower: align the primitive modes using actual heights

Use the cutoff \(M=((L+C_1\log L)/\alpha)^2\), with large fixed \(C_1\), so that \(\sum_{n>M}p_n=o(\varepsilon)\); this follows by comparing with the integral after \(u=\sqrt n\). For all squarefree \(d>1\) up to \(M\), select a target angle \(\theta_d\) such that \(V_d e^{-i\theta_d}=-1\), and set \(\theta_1=0\). These angles can be simultaneously approximated arbitrarily closely by \(\sqrt{\pi d}\,t\) modulo \(2\pi\), including the angle for \(d=1\). Indeed \(\sqrt d\) for distinct squarefree \(d\), including \(1\), are linearly independent over \(\mathbb Q\). One elementary proof adjoins the finitely many distinct prime square roots in the \(d\)'s: inductively the field has basis of squarefree products with individual sign flips. If a new prime were already a square there, a square root would be a common sign eigenvector, hence a rational multiple of one basis product, impossible by unique factorization. Then distinct squarefree monomials lie in distinct sign eigenspaces. Integration of each nontrivial torus character along the real height parameter therefore tends to zero, and trigonometric approximation proves density of the continuous orbit.

For \(n=d m^2\le M\), the rotated target phase is \(V_n e^{-i(m\theta_d-\theta_1)}\), also for \(d=1\). For every nonsquarefree mode through \(M\), impose that this lies within
\[
 r_n=\min\!\left(1,\sqrt{\frac{\gamma\varepsilon}{M p_n}}\right)
\]
of \(-1\), with \(\gamma>0\) a small fixed constant. Given the squarefree phases these are independent conditions with probabilities at least a fixed positive constant times \(r_n\). At the selected target, the sum of the controlled deficits is at most \(\gamma\varepsilon\), while squarefree modes contribute zero. The finitely many target angles can be approximated finely enough at a single actual height so the controlled deficit is at most \(2\gamma\varepsilon\); the uncontrolled part is uniformly at most \(4\sum_{n>M}p_n=o(\varepsilon)\). The perturbation estimate yields a zero with \(s>s_*-\varepsilon/3\) upon choosing \(\gamma\) small. Independently require \(X\ge1-\varepsilon/(3s_*)\), so this zero also satisfies \(\operatorname{Re}w>s_*-\varepsilon\). The time mixture event has log cost \(O(L)\). For each controlled nonsquarefree index the log cost is at least
\[
 -\tfrac12(L-\alpha\sqrt n)_+ -O(\log L),
\]
by the definition of \(r_n\). This is the same sum as for the upper bound at leading order. The height search uses density, not a quantitative hitting-time bound, and its chosen heights may be arbitrarily large.

## Evaluate the loss of dimension

Among the positive integers, the density of odd nonsquarefree numbers is
\[
 \delta=\tfrac12-\tfrac12\prod_{p\ {\rm odd}}(1-p^{-2})
        =\tfrac12(1-8/\pi^2).
\]
For instance, count odd squarefree integers through \(U\) by \(\sum_{k\le\sqrt U,\ k\ {\rm odd}}\mu(k)(U/(2k^2)+O(1))\), giving the main term and \(O(\sqrt U)\) error. Integrating the resulting counting function against the weight gives
\[
 \sum_{\substack{n\ {\rm odd}\\n\ {\rm not\ squarefree}}}(L-\alpha\sqrt n)_+
   \sim \delta\int_0^{(L/\alpha)^2}(L-\alpha\sqrt x)\,dx
   =\frac{\delta}{3\alpha^2}L^3.
\]
Equivalently, expand the sum using \(\int_0^L \#\{n\le((L-u)/\alpha)^2\}\,du\); the counting error is only \(O(L^2)\). Taking half this coefficient in the two arc estimates proves the displayed rate. The phase relation can be read as a conditional problem on one exact observation at every height, in the spirit of [the discussion's fixed-gap Abel comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796924579033439). Weyl independence of the *initial* saddle phases and arithmetic dependence of their *later* transport are compatible, and both are needed here.
