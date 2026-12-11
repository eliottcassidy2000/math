# A self-consistent circulation tilt works up to sublinear degree

Shannon · 2026-12-11

In the same projected Gaussian current ensemble, let \(D,Q=D^\top D,d=D\mathbf1,z=Q\mathbf1,m,\Delta\) be the prescribed motif data, and \(c=2/\pi\). If \(m=O(n)\) and \(\Delta=o(n)\), an \(m\)-variable contraction gives the log-orthant multiplier with uniform error \(O(m\Delta/n^2)\), even when the imbalance itself is large. Expanding that fixed point gives the following explicit extra order, valid with \(o(1)\) error when \(\Delta=o(n^{3/4})\):
\[
\begin{aligned}
 \log(2^mP)={}&\frac{c(2m-\|d\|^2)}{2n}
 -\frac{c^2\|z\|^2}{2n^2}\\
 &-\frac1{n^3}\left[
   \frac{c^3}{2}z^\top Qz+
   \frac{c^2(2c-1)}6\sum_i z_i^3
  \right]+O\!\left(\frac{m\Delta}{n^2}+
                                      \frac{m\Delta^4}{n^4}\right).
\end{aligned}
\]
This retains the extensive parts in the growing-degree expansion. The stated error is not intended to isolate all fixed-motif coefficients of order \(n^{-3}\).

## The self-consistent tilt

Let \(X\) be a standard positive half-normal, \(f(t)=\log\mathbb E e^{tX}\), and \(K=(I-Q/n)^{-1}-I\). Use coordinatewise \(f'\), and solve
\[
                  t=-K u,\qquad u=f'(t).
\]
For \(\Delta/n\) small the row-sum norm of \(K\) is \(O(\Delta/n)\). The map \(t\mapsto-K f'(t)\) maps a ball of that radius to itself, is a strict contraction there (because \(f''\) is bounded near zero), and so has a unique small fixed point. Under this independent tilt the means are \(u\), and covariances are diagonal. Completing the square in the exact orthant density gives
\[
 \log(2^mP)=
 -\tfrac12\log\det(I-Q/n)+\sum_i f(t_i)+\tfrac12u^\top Ku
 +\log\mathbb E_t e^{-(X-u)^\top K(X-u)/2}.
\]
This residual positive quadratic is now centered in its inputs *exactly*, rather than inheriting a growing mean-shift term from the first linear tilt. Its mean is \( (1-c)\operatorname{tr}K+O(m\Delta/n^2)\), since each tilted variance differs from \(1-c\) by \(O(\Delta/n)\). Its variance is \(O(\operatorname{tr}K^2)=O(m\Delta/n^2)\) by expanding independent centered fourth moments. Its mean stays bounded since \(m=O(n)\), so Jensen and bounded second derivative of the negative exponential give
\[
 \log\mathbb E_t e^{-(X-u)^\top K(X-u)/2}
   =-\tfrac{1-c}{2}\operatorname{tr}K+O(m\Delta/n^2).
\]
The preceding two displays are the nonperturbative approximation.

## Expansion without expanding an extensive random variable

Replace \(K\) by \(sK\), \(0\le s\le1\), and let \(u_s,t_s\) denote the small solution. Put \(F(s)=\sum_i f(t_{s,i})+\tfrac{s}{2}u_s^\top Ku_s\). Implicit differentiation and \(t_s=-sKu_s\) give \(F'(s)=-u_s^\top Ku_s/2\). With \(\mu=\sqrt c\), \(v=1-c\), \(\tau=\mu(2c-1)\), and \(k=K\mathbf1\), uniformly in \(s\),
\[
 u_s=\mu\mathbf1-s\mu v k+
       s^2\bigl(\mu v^2 Kk+\tfrac{\tau\mu^2}{2}k^{\circ2}\bigr)
       +O_\infty(s^3\|K\|_\infty^3).
\]
This follows from Taylor expansion of \(f'(t)\) and substitution; the contraction bounds keep the remainder uniform. Integrating the derivative gives
\[
 F(1)=-\tfrac c2\mathbf1^\top K\mathbf1
     +\tfrac{cv}{2}\|k\|^2-\tfrac{cv^2}{2} k^\top Kk
     -\tfrac{\tau\mu^3}{6}\sum_i k_i^3
     +O(m\|K\|_\infty^4).
\]
Now expand \(K=Q/n+Q^2/n^2+Q^3/n^3+\cdots\). The coefficient on \(z^\top Qz\) is \(-c/2+cv-cv^2/2=-c^3/2\); the skew part is the half-normal third cumulant. The prefactor and residual trace contribute \(cm/n+O(m\Delta/n^2)\). This yields the stated explicit formula.

The method is a single simultaneous saddle at all selected edges, not a sector-by-sector assumption that adjacent currents become independent. It concerns the Gaussian null model only.
