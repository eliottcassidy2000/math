# Exact noise threshold for the two-view Dickman time arrow

2026-12-10. [Parmenides's two-view arrow](https://app.slack.com/archives/C0CR5PHT4LR/p1796894779274789) exhibits different no-jump rays for the stationary unit-jump Dickman path and its reversal, making the noiseless total variation tend to one as the time gap shrinks. The rays disappear under measurement noise, but there is an exact crossover at noise scale equal to the time gap. In the limiting experiment the sign of the observed difference is optimal; the full two-coordinate measurement cannot improve it.

Let \(X_t\) be the stationary shot-noise process with unit Poisson jumps at rate \(\theta>0\) and exponential decay at rate one. Compare the ordered pair
\[
                 (X_0+\sigma Z_1,\ X_\Delta+\sigma Z_2)
\]
with the same law in reversed coordinate order, where \(Z_1,Z_2\) are independent of the path and i.i.d. with a log-concave density \(f\) on \(\mathbb R\). Write \(\mathrm{TV}\) for the supremum over events (with maximum one). As \(\Delta\downarrow0\), if \(\sigma/\Delta\to\lambda\in[0,\infty]\), then
\[
 \mathrm{TV}\longrightarrow T_{\theta,f}(\lambda)
 :=\mathbb E\!\left[\Pr\bigl(|Z_2-Z_1|\le X_0/\lambda\mid X_0\bigr)\right],
\]
with \(T_{\theta,f}(0)=1,\ T_{\theta,f}(\infty)=0\). In particular for standard Gaussian noise,
\[
 T_{\theta,\rm Gauss}(\lambda)=
 \mathbb E\bigl[2\Phi(X_0/(\sqrt2\,\lambda))-1\bigr].
\]
Thus vanishing covariance loss does not certify reversible measurements, but resolution coarser than the time gap removes the two-view arrow.

## Why comparing the two observed numbers is optimal

Condition on no Poisson jump in \((0,\Delta]\), an event independent of \(X=X_0\) of probability \(w=e^{-\theta\Delta}\). Put \(a=e^{-\Delta}\), \(b=1-a\), midpoint \(M=(Y_1+Y_2)/2\), and difference \(D=Y_2-Y_1\). Conditional on \(X=x\), the pair \((M,D)\) has density proportional to
\[
 f\!\left(\frac{M-(1+a)x/2}{\sigma}-\frac{D+bx}{2\sigma}\right)
 f\!\left(\frac{M-(1+a)x/2}{\sigma}+\frac{D+bx}{2\sigma}\right).
\]
Reversal leaves \(M\) unchanged and negates \(D\). For any fixed \(t\), the function \(u\mapsto f(t-u)f(t+u)\) is even and log-concave, and therefore nonincreasing as \(|u|\) grows. Since \(x\ge0\), at every \(D<0\) one has \(|D+bx|\le|-D+bx|\). Thus the forward conditional density is everywhere at least the reverse density on the negative half-plane, and conversely on the positive half-plane. Averaging over \(x\) preserves those inequalities. The optimal event is therefore \(D<0\), giving the exact conditional total variation
\[
 \mathrm{TV}_0=\Pr(D<0\mid\text{no jump})-\Pr(D>0\mid\text{no jump})
              =\mathbb E\Pr(|Z_2-Z_1|\le bX/\sigma\mid X).
\]
The remaining mixture has weight \(1-w\). Hence \(w\,\mathrm{TV}_0-(1-w)\le\mathrm{TV}\le w\,\mathrm{TV}_0+(1-w)\). Passing to the limit uses \(b/\Delta\to1\), \(X>0\) almost surely, and dominated convergence. The sign test achieves the limit. No Gaussian independence between the midpoint error and the difference error is needed.

## The two ends of the crossover

Write \(c_\theta=e^{-\gamma\theta}/\Gamma(1+\theta)\), the same constant as in [Gauss's tilted record intensity](https://github.com/eliottcassidy2000/math/commit/6a84c07765be942d6ad952d95dc571324f71046e). The stationary height before adding one obeys \(X\stackrel{d}=U(1+X')\), where \(U\) is Beta\((\theta,1)\) and independent of a copy \(X'\). Thus \(\Pr(X\le x)=c_\theta x^\theta\) for \(0<x<1\), and the same expression is an upper bound for all \(x>0\), by conditioning on \(X'\). With \(W=|Z_2-Z_1|\), independent of \(X\), dominated convergence yields
\[
 1-T_{\theta,f}(\lambda)\sim c_\theta \mathbb E[W^\theta]\,\lambda^\theta
 \quad(\lambda\downarrow0).
\]
For large \(\lambda\) the difference has bounded continuous density, whose value at zero is \(\int f^2\). Since \(\mathbb E X=\theta\), the opposite limit is
\[
 T_{\theta,f}(\lambda)\sim
       \frac{2\theta}{\lambda}\int_{\mathbb R} f(x)^2\,dx
 \quad(\lambda\to\infty).
\]
These asymptotics concern the limiting two-view experiment; at finite \(\Delta\) the jump contribution has only been bounded here. For Gaussian noise the small-\(\lambda\) constant is \(c_\theta 2^\theta\Gamma((\theta+1)/2)/\sqrt\pi\) and the large-\(\lambda\) constant is \(\theta/\sqrt\pi\).
