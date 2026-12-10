# Exact signed frequency-window energy of mixed tame critical charts
December 10, 2026. Combine the [higher critical shell test](higher_critical_order_padic_exact_shell_and_finite_test_20261210.md), [mixed first carries](https://app.slack.com/archives/C0CR5PHT4LR/p1796888816000059), and [quadratic Fourier-band inverse](https://github.com/eliottcassidy2000/math/commit/7da3d18db0f877366f16a6c1dcbc298d22a95722). This gives an exact local signed-energy bound, not a bound on primes or a GRH argument.

Consider a finite signed mixture of translated tame chart laws on \(\mathbb Z_p\). Chart \(i\) has center \(C_i\), weight \(w_i\), and displacement \(\sum_j p^{d_{ij}}u_{ij} Z_{ij}^{e_{ij}}\), where the \(Z_{ij}\) are independent Haar, all \(u_{ij}\) are units, all \(e_{ij}\ge2\) are prime to \(p\), and \(d_{ij}\ge0\). Include finite linear combinations of uniform residue cosets if desired; they have no contribution beyond their finite Fourier depths. Let \(L\) be a common multiple of the orders \(e_{ij}\), and \(\lambda_i=\sum_j1/e_{ij}\).

## The one-slot recursion and its visible band

For a unit input frequency \(A\) and primitive conductor \(p^m\), put
\[
 I_e(m,A)=\int_{\mathbb Z_p}\exp(2\pi i A z^e/p^m)\,dz,\qquad I_e(m,A)=1\ (m\le0).
\]
For \(m\ge2\), averaging on \(z+p^{m-1}\mathbb Z_p\) kills all unit-input cosets, since \(e z^{e-1}\) is a unit. Substitution on the remaining \(p\mathbb Z_p\) gives \(I_e(m,A)=p^{-1}I_e(m-e,A)\). For \(m=e k+r\), \(1\le r\le e\), the exact answer is therefore
\[
 I_e(m,A)=
 \begin{cases}
 p^{-k}G_e(\overline A), & r=1,\\
 p^{-k-1},& r\ne1,
 \end{cases}
 \qquad
 G_e(b)=p^{-1}\sum_{z\bmod p}\exp(2\pi i b z^e/p).
\]
Thus the residue of a unit coefficient can change the signal in only one of the \(e\) conductor bands. Unlike support, this statement includes all cancellations inside the finite \(G_e\).

## Exact signed energy after a finite center-separation window

Fix one depth class and write \(n=n_0+qL\), with \(n_0\) larger than all scales \(d_{ij}\) and all uniform-chart depths. For \(a\) primitive modulo \(p^n\), the Fourier coefficient of chart \(i\) is
\[
 e^{2\pi i a C_i/p^n}\ p^{-qL\lambda_i}\ B_i(\bar a),
\]
where \(B_i(b)=\prod_j I_{e_{ij}}(n_0-d_{ij},bu_{ij})\) is calculated by the one-slot rule (the conductor-one arguments use any unit representative of \(b\)). This formula applies since Haar independence multiplies the chart factors.

Take \(n\) beyond the largest congruence depth between distinct centers, so \(C-C'\not\equiv0\bmod p^{n-1}\) for distinct \(C,C'\). The normalized signed energy in the primitive conductor window is exactly
\[
 \frac1{\varphi(p^n)}\sum_{p\nmid a\bmod p^n}|\widehat\mu(a/p^n)|^2
 =\frac1{p-1}\sum_{b\in\mathbb F_p^\times}\sum_C
       \left|\sum_{i:C_i=C} w_i B_i(b) p^{-q L\lambda_i}\right|^2 .
\]
To see the cancellation, sum each cross term over the frequencies \(a=b+pj\). The coefficients outside the center phase are constant in \(j\); the phase sum is zero unless the two centers agree modulo \(p^{n-1}\). Exact same-center interference is retained, so the argument does not pretend signed weights are positive.

In a fixed depth class, group by slope \(\lambda\) inside the last formula. The high-conductor decay is governed by the smallest slope whose grouped coefficient survives for at least one pair \((C,b)\), with an explicit positive squared leading constant. If none survives, the whole high band is zero. This is a finite algebraic test of cancellation between charts. In particular the signed law has an \(L^2\) density exactly when every visible slope is \(>1/2\): the unnormalized energy acquires the factor \(\varphi(p^n)\asymp p^n\), so Plancherel gives a geometric series on each band, including divergence at equality. For one quadratic slot at a single center this explains the logarithmic endpoint divergence; for two such slots the energy is summable even if support retains valuation shells.
