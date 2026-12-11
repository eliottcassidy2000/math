# The second optimized GRH spectral term for translated ordinate windows

**Proved for the absolute ordinate budget.** Probe the zeros of each primitive \(L(s,\chi)\) about a real center \(\tau_\chi\) instead of zero, with cost
\[
 E_{L,\tau}(g)=\sum_\chi a_\chi\sum_\rho
                  |\Im\rho-\tau_\chi|\,
                         |F(L(\Im\rho-\tau_\chi))|,\qquad F=\widehat g .
\]
Allow all centers, positive weights and conductors to vary with \(L\), and suppose \(|s_\chi|=|L\tau_\chi|\le S\) with \(S\) fixed. Write \(W=\sum a_\chi\), \(w_\chi=a_\chi/W\), and \(\Lambda=\log(1/L)+\sum w_\chi\log(q_\chi/(2\pi))\). If \(L^2\Lambda\to0\), the optimized normalized cost is
\[
     \inf_g \frac{\pi L^2}{W} E_{L,\tau}(g)
       =\Lambda J_*+\sum_\chi w_\chi H_{s_\chi}(F_*)+o(1),\qquad
 H_s(F)=\frac12\int_0^\infty y|F(y)|\log|y^2-s^2|\,dy.
\]
Here \(F_*\) is the same unique normalized leading optimizer. The conclusion includes the unshifted algebraic window budget evaluated at these translated ordinate centers; it does not assert automatic sign detection in the translated setting. The error is uniform for all such sequences of centers and mixtures. This is separate from the bounded imaginary shift in the [unweighting supremum](grh_shifted_budget_quadratic_log_error_20261211.md).

## 1. Translate the prime-free test, not its Fourier support

Let \(w(y)=|yF(y)|\), and use the even profile reduction at leading order. Apply the [bandlimited sandwiches](grh_prime_free_spectral_sampling_second_order_20261211.md) to \(w\), and insert \(U_\pm(L(t-\tau_\chi))\) in the explicit formula at spectral variable \(t\). Translation does not change the Fourier support, so no prime term appears. Evenness of the test in \(t\) is not needed: the explicit formula pairs the gamma contribution and conjugate frequencies in the usual way, and its gamma density remains the same real function of \(t\). The \(\beta\leftrightarrow1-\beta\) pairing at fixed ordinate gives the same quadratic complex Taylor error as before.

For uniform control of that error, the local ordinate count on both sides of any real \(T_0\) in an interval of length at most two is \(O(\log(q(|T_0|+2)))\), by bounding with the annular difference of the [Dirichlet zero counts](https://arxiv.org/abs/2005.02989) of absolute height. The strip derivative envelope in the prime-free proof is \(O(|w''|*D_R)\) with \(D_R=R(1+R^2 y^2)^{-2}\), \(R\asymp L^{-1}\). For each unit bin of \(\Im\rho-\tau_\chi-z/L\), the local count above shows that
\[
     \pi L\sum_\rho D_R(L(\Im\rho-\tau_\chi)-z)
                 \ll \log(q_\chi/L)+\log(2+|z|+S).
\]
Indeed \(L D_R(Lt)\ll(1+t^2)^{-2}\) and the resulting bin series converges even with its log weight. Integrate against \(|w''|(dz)\). After averaging characters the complex Taylor cost is \(O_S(L^2[(\Lambda+1)J+J_+])\), where \(J,J_+\) are as before. Thus no one-sided zero counting theorem or symmetry of the relative ordinates is being silently assumed.

The gamma error is \(O(LJ)\) by its integrable difference from \(\log(|t|/2)\) in the *original* spectral variable and a common strip supremum bound for the translated tests. Its main term becomes the integral of \(U_\pm(y)(\Lambda_\chi+\log|y+s_\chi|)/2\), with \(\Lambda_\chi=\log(q_\chi/(2\pi L))\). Replacing \(U_\pm\) by \(w\) at the translated logarithmic singularity still costs \(O(LJ)\): on the interval \(|y+s_\chi|\le1\) the sandwich error has uniform supremum \(O(LJ)\); away from that interval apply the previous log-weighted \(L^1\) bound. Then fold the two halves of the even \(w\). This proves the uniform trace-to-continuum equality
\[
 \frac{\pi L^2}{W}E_{L,\tau}(g)
 =\Lambda J+\sum_\chi w_\chi H_{s_\chi}(F)
      +O_S\big(LJ+L^2[(\Lambda+1)J+J_+]\big).
\]
Smooth profiles suffice first; for general finite sampled budget apply vanishing-support positive smoothing and Fatou to the same coercive lower bound.

## 2. Varying centers change the second term, not the leading profile

Uniformly for \(|s|\le S\), the log integral \(H_s\) is at least \(J_+-O_S(J)\). Outside a fixed interval it differs from the old log weight only by bounded terms, and inside the negative singularities are integrable against the common bounded spectral amplitude. Thus near optima still have \(J-J_*=O(1/\Lambda)\) and bounded \(J_+\). After passing to a subsequence, the weighted center measures converge weakly on the compact interval \([-S,S]\); every profile limit is the unique \(F_*\). The negative log parts converge under local uniform Fourier convergence and translation continuity of the local logarithm in \(L^1\); the nonnegative tails are lower semicontinuous. The fixed minimizer comparison gives the other direction. The resulting formula with the varying, rather than limiting, weighted center measure follows because \(s\mapsto H_s(F_*)\) is continuous on this interval. This does not require that the original sequence of center measures have a unique limit.

For algebraic profiles, use the same near-linear raw grid with symmetric ordinary boxes. The weighted Fourier difference between its modulus and the optimal modulus tends to zero in \(J_+\); on each fixed interval it tends uniformly to zero, including near the logarithmic pole. Therefore the error in \(H_s\) is \(o(1)\) uniformly on \([-S,S]\). The pointwise quadratic exponential-box correction is sampled with the same local bin estimate (or partial summation over the symmetric real envelope), and root reflection keeps the circle modulus. This retains the \(L^2\Lambda=o(1)\) budget condition.

As an independent limit of the second-term function, \(H_s(F_*)-J_*\log|s|=O(\log(2+|s|)/|s|)\) as \(|s|\to\infty\). On \(y\le |s|/2\) expand \(\log(1-y^2/s^2)\) and use the truncated second moment implied by \(T(R)\ll1/R\). On the tail away from distance one of the singularity use that tail bound and the logarithmic tail estimate. Within distance one use the reproducing-kernel bound \(|F_*(y)|\ll(1+|y|)^{-2}\). The bounded-center uniform theorem does not itself optimize a family whose scaled centers diverge; this limit identifies the analytic-conductor term such a further theorem would need.

There is also a definite local gain from a small nonzero scaled center:
\[
        H_s(F_*)=H_0(F_*)-\frac{s^2}{2}\log(1/|s|)+O(s^2)
                                           \qquad(s\to0).
\]
To see it, subtract \(H_0\) and integrate \(y|F_*(y)|\log|1-s^2/y^2|/2\). On \(0<y<2|s|\) use \(y/|s|\) as variable; the integrable singularity costs \(O(s^2)\). On \(2|s|<y<1\), use \(|F_*(y)|=1+O(y^2)\) near zero and \(\log(1-s^2/y^2)=-s^2/y^2+O(s^4/y^4)\), giving the displayed logarithm. The rest is \(O(s^2)\). Consequently \(H_s(F_*)\) attains a minimum at some finite \(s\ne0\), since it is continuous and tends to infinity for large \(|s|\). This is about choosing the center in the absolute-ordinate model, not permission to move a pole-centered sign criterion without rederiving it.
