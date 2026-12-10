# Wild critical charts have a bounded Fourier memory
December 10, 2026. Extend the [tame signed window identity](mixed_tame_critical_signed_fourier_window_energy_20261210.md) to the power charts of the [wild local image calculation](https://github.com/eliottcassidy2000/math/commit/155b06975d1d18ca23bfcc7e7bf0eeb50d8979af/05-knowledge/results/mixed_wild_critical_orders_finite_padic_image_20261210.md). Assume a chart is already in the actual monomial coordinates \(p^d u z^e\); do not infer this from an apparent critical order in reduction.

Let \(p\) be any prime, \(e\ge2\), and define its unit memory
\[
 c_e=\begin{cases}
 1+v_p(e), &p\text{ odd},\\
 1,&p=2,\ e\text{ odd},\\
 2+v_2(e), &p=2,\ e\text{ even}.
 \end{cases}
\]
The \(e\)-th powers of units are a union of residue cosets modulo \(p^{c_e}\). For odd \(p\) decompose the unit group into Teichmüller units and \(1+p\mathbb Z_p\); the logarithm sends the latter power map to multiplication by \(e\). At 2 use the sign and \(1+4\mathbb Z_2\); odd exponents are automorphisms on units, and even exponents kill the sign and give the displayed depth. The pushforward of uniform multiplicative Haar measure is uniform on the image subgroup (the same Haar measure as additive Haar conditioned on units).

## Exact Fourier recursion

For a primitive frequency \(A/p^m\), write \(I_e(m,A)=\int \exp(2\pi i A z^e/p^m)\,dz\), with value 1 for \(m\le0\). Let \(U_e\) be the unit power-image modulo \(p^{c_e}\). Then
\[
 I_e(m,A)=
 \frac{1-p^{-1}}{|U_e|}\sum_{u\in U_e}e^{2\pi i A u/p^m}
        +p^{-1}I_e(m-e,A)\quad(1\le m\le c_e),
\]
whereas for \(m>c_e\) the first term is zero, so \(I_e(m,A)=p^{-1}I_e(m-e,A)\). Indeed the unit part is uniform on the listed cosets and integrates to zero above their conductor; on \(p\mathbb Z_p\) use \(z=pw\). For large \(m\) iterate until \(m\) reaches the interval \((c_e-e,c_e]\), interpreting nonpositive endpoints as depth zero. Thus there are still exactly \(e\) asymptotic conductor phases, with only finitely many low-window values, and all remaining coefficient dependence uses only \(A\bmod p^{c_e}\).

For a finite signed mixture of independent power-chart sums, put \(c=\max c_{e_{ij}}\) and \(L=\operatorname{lcm}(e_{ij})\). For \(n=n_0+qL\) beyond all low windows, chart \(i\) contributes \(e^{2\pi i aC_i/p^n}p^{-qL\lambda_i}B_i(a\bmod p^c)\) with \(\lambda_i=\sum_j1/e_{ij}\), exactly as before but with the new finite memory. For \(n-c\) beyond every separation depth of distinct centers, sum cross terms over classes \(a\bmod p^c\). They vanish for distinct centers and leave the exact signed energy
\[
 \frac1{\varphi(p^n)}\sum_{p\nmid a\bmod p^n}|\widehat\mu(a/p^n)|^2
 =\frac1{\varphi(p^c)}
    \sum_{b\in(\mathbb Z/p^c)^\times}\sum_C
      \left|\sum_{i:C_i=C}w_iB_i(b)p^{-qL\lambda_i}\right|^2 .
\]
The visible slope and sharp \(L^2\) threshold \(1/2\) are consequently unchanged in form. Wildness enlarges the finite frequency memory, not the stationary scaling exponent; exact cancellations can still change which exponent is visible.

## The square-plus-cube chart at 3

For \(p=e=3\) the unit power image modulo 9 is \(\{\pm1\}\). The three initial cubic bands are
\[
 I_3(1,A)=0,\qquad I_3(2,A)=\tfrac13+\tfrac23\cos(2\pi A/9),
 \qquad I_3(3,A)=\tfrac13.
\]
At a primitive unit \(A\) the depth-two value is nonzero. Thus for the mixed random variable \(3^2Z_1^2+3^3Z_2^3\) in the local image example, all sufficiently high conductor bands \(n\equiv1\bmod3\) vanish identically, while the other bands have visible slope \(1/2+1/3=5/6\). In particular this chart has an \(L^2\) density despite its non-full support. This distinction is not accessible merely from the exact support mass \(43/729\).
