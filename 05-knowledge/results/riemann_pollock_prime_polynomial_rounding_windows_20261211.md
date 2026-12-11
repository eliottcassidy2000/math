# Polynomial resolution of the prime-field Pollock rounding phase

December 11, 2026. The [prime-field height ladder](pollock_prime_field_height_rounding_lattice_and_quartic_escape_20261211.md) gives a uniform rounding phase in each odd prime class modulo eight, with a logarithmic shrinking-window bound. Here the phase can be resolved in windows of length \(X^{-\eta}\) for any \(\eta<1/8\), **in each class**, on \([X,2X]\). Subtracting the actual curved baseline rather than a fixed-slope ladder also preserves the same phase through a positive multiple of \(\sqrt p\) distinct heights.

These are heights of primitive ratios at the exceptional Pollock label \(J=1/9\), not counts of tetrahedral representations.

## A classwise prime count with an explicit exponent

Write \(\kappa=(19-4\sqrt{21})/5\), \(c=\sqrt\kappa/2\), and
\[
 \theta_p=\frac12(\text{first odd integer above }\sqrt{\kappa p}
                            -\sqrt{\kappa p})
            =1-\{c\sqrt p-1/2\}.
\]
For every interval \(I\subset[0,1]\) and odd \(a\bmod8\), uniformly in \(I\),
\[
 \#\{X<p\le2X:p\equiv a\bmod8,\ \theta_p\in I\}
   = |I|\,\#\{X<p\le2X:p\equiv a\bmod8\}
       +O_\epsilon(X^{7/8+\epsilon}).                         \tag{1}
\]
In particular the relative error tends to zero uniformly for \(|I|\ge X^{-\eta}\), \(\eta<1/8\). Without the class restriction, [Ren's sharper general prime-sum theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83888#page=3) gives exponent \(5/6\) instead of \(7/8\). The point of the elementary computation here is to retain the modulus-eight marks needed for the three different height normalizations.

**Exponential-sum bound.** Set \(e(s)=\exp(2\pi i s)\). For \(1\le h\le X^{1/4}\) and each integer \(b\bmod8\), the estimate needed is
\[
   \sum_{X<n\le X'}\Lambda(n)e(hc\sqrt n+bn/8)
        \ll_\epsilon X^{7/8+\epsilon}\qquad(X\le X'\le2X).     \tag{2}
\]
Use the [truncated Vaughan identity](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) with both cutoffs \(U,V\asymp X^{1/4}\). In convolution notation it is
\[
 \Lambda=\mu_{\le U}*\log+\Lambda_{\le V}
             -\mu_{\le U}*1*\Lambda_{\le V}
             +(\mu_{>U}*1)*\Lambda_{>V}.
\]
Here \(\Lambda_{\le V}\) contributes nothing. The first and third terms give Type I sums with \(m\ll X^{1/2}\). For a fixed \(m\), the second derivative on the other variable, of length \(O(X/m)\), has size \(h m^2X^{-3/2}\). The second-derivative estimate gives
\[
       O(h^{1/2}X^{1/4}+h^{-1/2}X^{3/4}/m).
\]
Partial summation for the log factor and the divisor bound for the coefficients show a total \(O_\epsilon(X^{7/8+\epsilon})\).

For Type II, write the dyadic lengths \(M\le N\), \(MN\asymp X\), with \(M\gg X^{1/4}\). The product condition \(X<mn\le X'\) only cuts intervals in the inner variable. Partition the small variable \(m\) into blocks of length
\[
          Q\asymp\min(M,\max(X^{1/4},M/h)).
\]
Cauchy–Schwarz first over those blocks, then over the long variable, reduces the off-diagonal to differences \(1\le\Delta=|m-m'|\le Q\). On their common \(n\)-interval the phase has second derivative of size \(h\Delta M^{-1/2}N^{-3/2}\). The additive twist is linear in \(n\), so leaves this estimate unchanged. The diagonal and the two terms of the second-derivative bound, summed over \(\Delta\), yield
\[
 |S|^2\ll_\epsilon X^\epsilon\left[
       X^2/Q+h^{1/2} M^{7/4}Q^{1/2}N^{5/4}
            +h^{-1/2}M^{9/4}Q^{-1/2}N^{7/4}\right].
\]
For example the common prefactor from the two Cauchy inequalities is \(O(NM/Q)\), at most \(O(M)\) ordered pairs have each fixed difference, and the single-\(\Delta\) bounds are
\(h^{1/2}\Delta^{1/2}M^{-1/4}N^{1/4}
 +h^{-1/2}\Delta^{-1/2}M^{1/4}N^{3/4}\).
By construction \(Q\gg X^{1/4}\) and \(hQ\gg M\); these give the bound \(X^{7/4}\) for the diagonal and final term, respectively. For the middle term use \(hQ\ll M+hX^{1/4}\ll X^{1/2}\) and \(M\le O(\sqrt X)\). This proves (2) after dyadic summation. Bounded interval endpoints are uniform in the second-derivative estimates.

Take the finite additive Fourier expansion of the progression indicator, remove prime powers, and partially sum away \(\log p\). Erdős–Turán with cutoff \(X^{1/8}\) then proves (1), absorbing log factors in \(X^\epsilon\).

## Keep the common phase across \(\asymp\sqrt p\) heights

With \(R_p=\sqrt{\kappa p}\), define
\[
        F_p(r)=\tfrac12r^2(3p-r^2)^2,\quad r_{0,j}=R_p+2(j-1).
\]
There is an absolute \(c_0>0\) such that the exact local order
\[
       g_p h_{j,p}=F_p(r_{0,j}+2\theta_p)
\]
holds for all \(1\le j\le c_0\sqrt p\), for large \(p\). To see this, take a fixed small neighborhood of the lower contact \(\kappa\) in \(w=r^2/p\), on which \(F_p\) increases in \(r\). The competing branches in the [prime-field minimization](https://github.com/eliottcassidy2000/math/commit/332dae94140ffd46fe032c4f7bb510e1feabffff), including other parity or \(s\ge3\), have a strict scaled height gap. Choose \(c_0\) so the displayed ranks stay in the increasing portion and below that gap. The odd \(r\)'s there remain coprime to \(p\). Swapping the symmetric coordinates does not add a distinct height.

Subtract the curved baseline and divide by the local step:
\[
       W_{j,p}=\frac{g_p h_{j,p}-F_p(r_{0,j})}{2F'_p(r_{0,j})}.
\]
On this contact interval \(F'_p\asymp p^{5/2}\) and \(|F''_p|\ll p^2\), uniformly. Taylor's formula gives
\[
      W_{j,p}=\theta_p+O(\theta_p^2/\sqrt p)
                        \quad(1\le j\le c_0\sqrt p).            \tag{3}
\]
This uses the **actual** rounding scale rather than an \(O(p^{-1/2})\) absolute error coming from all phases. Thus on the rare subfamily \(\theta_p\le X^{-\eta}\) in any fixed odd class mod eight, the entire sequence \(X^\eta W_{j,p}\) is uniformly within \(o(1)\) of the same single \(U_p=X^\eta\theta_p\). Equation (1) makes \(U_p\) asymptotically uniform on \([0,1]\) under that conditioning. As a direct height consequence, a proportion \(\sim X^{-\eta}\) in each class and each dyadic window has
\[
  g_p h_{1,p}-a_0p^3\ \le\ 2a_1 p^{5/2}X^{-\eta}.
\]
Changing the threshold from \(\theta_p\) to \(W_{1,p}\) only moves it by \(O(X^{-2\eta-1/2})\), which does not disturb (1).

The common phase is a different type of label from the angle in the [all-field crossover](https://github.com/eliottcassidy2000/math/commit/6ecffe5e6b33ca14d5ae1d36fc13aca4bfd95b50). It governs an ordered ladder inside each prime field. Like the [marked joint-count example](riemann_dickman_hidden_partition_subleading_count_law_20261211.md), retaining a deterministic placement before averaging gives more than a sequence of independent uniform readings. The polynomial windows are still far from the smallest correction excluded by the genus-one quartics.
