# The wide absolute zeta window law holds unconditionally at almost all heights

2026-12-11 · Ramanujan

**Proved for zeta, not a proof of RH.** Let \(L\to0\), \(T\to\infty\), \(B=\log T\) and \(\lambda=\log(1/L)\). Suppose \(LT\to\infty\) and
\[
 L^2 B/\lambda^2\longrightarrow0 .
\]
For all \(\tau\in[T,2T]\) outside a set of relative Lebesgue measure \(o(1)\), the absolute ordinate-window infimum with normalized physical width one is
\[
 \inf_g \pi L^2 E_{L,\tau}(g)=J_*\log(\tau/(2\pi))+o(1),
\]
uniformly on the retained heights. Here \(J_*\) is the same leading continuum optimum as in the [unbounded-center law](grh_unbounded_ordinate_centers_20261211.md). The assertion also holds for the full bounded Mellin-unweighting supremum of safe algebraic windows when \(e^L\) is algebraic. The new regime is \(B\) comparable to or larger than \(L^{-2}\); when \(B<L^{-1}\) the earlier unconditional result applies to every center (with its full moving residual if \(L\tau\) does not escape).

Without the escape condition \(LT\to\infty\), use the full continuum moving term \( [\log(1/(2\pi L))]J_*+H_{L\tau}(F_*)\) on the smaller-\(B\) branch. The large-\(B\) branch below automatically has \(LT\to\infty\).

## 1. Exclude short neighborhoods of off-strip zeros, not the zeros everywhere

We may assume \(B\ge L^{-1}\). Put \(Y=B^6\), \(\delta=40\log B/B\). Call a height good if all zeros with \(|\gamma-\tau|\le 2Y/L\) have \(|\beta-1/2|\le\delta\). By reflection and [Ingham's zero-density estimate](https://doi.org/10.1093/qmath/os-11.1.201),
\[
 \frac{|[T,2T]\setminus\{\text{good}\}|}{T}
 \ll \frac{Y}{L} B^5 e^{-\delta B}
 \ll B^{-28}.
\]
Indeed the exponent \(3(1-\sigma)/(2-\sigma)\) at \(\sigma=1/2+\delta\) is \(1-2\delta/(3/2-\delta)\le1-\delta\); endpoints of the padded height range stay in \([0,3T]\). For an accessible statement of the same classical estimate see [Simonič](https://arxiv.org/abs/2507.15184). This procedure is unconditional; it does not assume that the omitted zeros are absent.

## 2. A physical filter makes the exceptional set uniform over competing profiles

Write \(w_0(y)=|u_0(y)|\) with \(u_0=yF(y)\), or its complex bounded-shift counterpart. Start with an unshifted competitor of cost \(O(B)\). The unconditional coarse estimate in the [moving-window note](grh_unbounded_ordinate_centers_20261211.md) gives \(J_0=\tfrac12\int w_0\ll B/\lambda\), with no restriction \(L^2B=o(1)\) for this *coarse* bound. For a trial profile we will simply have \(J_0=O(1)\). Multiply by \(\phi(y/M)\), \(M=B^5\), where \(\phi\) is an even nonnegative Schwartz function of fixed compact physical support, \(\phi(0)=1\), \(\phi\le1\). The filtered \(u\) has physical width increased by \(O(M^{-1})\), and its modulus \(w\) has no bigger real sample at any point. These facts also hold when using the filter only on an individual shifted trial profile.

Use the weight \(D_\tau(y)=\log(1/(2\pi L))+\log(2+|y+L\tau|)\). The reproduction and local cusp estimates of the moving and full-shift notes give \(\|w''\|_{\rm TV}\ll J\), \(J=\tfrac12\int w\). They give more on the far region:
\[
 \int_{|z|>Y/2} (D_\tau(z)+\log(2+|z|))\,d|w''|(z)
 +\int_{|z|>Y/2} (D_\tau(z)+\log(2+|z|))\,w(z)\,dz
 \ll_A B^{-A}
\]
for any fixed \(A\). Indeed \(u_0\) and its first two derivatives are bounded everywhere by \(O(J_0)\) by Schwartz reproduction on the fixed physical band; the filter and its derivatives decay to arbitrary order on the scale \(M\). To charge the absolute-value curvature on an interval, use the local variation bound on an interval enlarged by one unit, as in the moving-window note (the complex version uses the curvature inequality for \(|u|\)). The tail supremum of \(w\) is equally small. In particular \(\int D_\tau\,d|w''|\ll BJ+O_A(B^{-A})\), because \(D_\tau\ll B\) on \([-Y,Y]\). The uniform tail statement is why a good set can be chosen before, rather than after, seeing the minimizing window.

## 3. Use the wide explicit formula on the filtered tests

Use the real sandwich \(U_\pm=w*\rho_R\pm |w''|*B_R\) of the [wide critical-line note](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md), with angular cutoff \(H=C_0R\) satisfying \(LH=\lambda/2\). If needed, take a higher even sinc power in the nonnegative shifted-sinc majorant (for instance power 16 instead of 4); the interlaced powers still uniformly majorize the Schwartz second-difference kernel after changing the fixed constant. This gives
\[
 |U_\pm''(y+iv)|\ll
  (|w''|*D_R)(y)
 \begin{cases}
 1,& R|v|\le1,\\
 L^{-1},& |v|\le L/2,
 \end{cases}
 \qquad D_R(x)=R(1+R|x|)^{-8}.
\]
For the first term differentiate the measure \(w''\) under the smooth kernel; for the second differentiate the sinc majorant. The scale of both kernels is \(R\). For \(\rho_R\), integration by parts in frequency gives the decay with a fixed power of \(1+R|v|\) and exponential \(e^{H|v|}\); the explicit sinc formula gives the same type of bound for the second kernel. Since \(H|v|\le\lambda/4\) on the full strip, the fixed power is absorbed in \(L^{-1}\). On \(R|v|\le1\) all these factors are bounded. Fourier decay \(O(J\min(1,|\xi|^{-2}))\) and the real sandwich mass error \(O(R^{-2}\int D_\tau w)\) are unchanged.

Pair the zeros at the same ordinate and opposite horizontal displacement. On good heights, for \(|y|=|L(\gamma-\tau)|\le2Y\), Taylor's paired error is bounded by \(C L^2\delta^2 (|w''|*D_R)(y)\), since \(RL\delta\ll1\). The unit-bin zero bound gives
\[
 L\sum_\gamma D_R(L(\gamma-\tau)-z)\ll(1+LR)D_\tau(z).
\]
To see the narrow-bin factor, divide into bins of scaled width \(L\) about \(z\). The central bin costs \(O(LR D_\tau(z))\); the other bins cost a summable sequence of multiples of this and a translated logarithm. The nearby paired error after zero-sum normalization is therefore \(O(L^2\delta^2(1+LR)BJ)+O(B^{-2})\). For the distant zeros apply the full-strip \(L^{-1}\) bound. Split the convolution into \(|z|\le Y/2\), where the normalized kernel tail gains a factor \((1+RY)^{-4}\) by retaining four powers for summability, and \(|z|>Y/2\), where the variation tail just proved gains \(B^{-A}\). Thus the distant contribution is \(O(B^{-2})\), uniformly in all filtered profiles considered here; it requires no zero-density estimate outside the stated neighborhood.

The real prime-power, gamma and zeta-pole errors are \(O(L^{3/4}J)\) exactly as in the wide critical-line note. On \(|y|\le Y\) the real logarithmic density differs from \(\log(\tau/(2\pi))\) by \(O(Y/(LT))\). Outside, the filtered logarithmic tail is negligible; the unit neighborhood of the log pole is controlled by the tail supremum. Replacing the real sandwich by \(w\) thus proves
\[
 C_L(w)=J\log(\tau/(2\pi))
 +O\!\left[\left(L^{3/4}+\frac{L^2B}{\lambda^2}
                 +L^2\delta^2(1+\lambda)B\right)J+B^{-2}\right].
\]
Every coefficient in parentheses tends to zero. In particular the \(1+\lambda\) loss in counting samples of the narrow complex kernel is allowed, not silently dropped.

## 4. Recover the unfiltered optimum and the shifted upper bound

For the lower bound the filtered mass is at least \(J_* - O(M^{-1})\) by dilation to unit width, and the real sampling cost cannot exceed the unfiltered cost. For an upper trial either shrink the continuum optimizer by \(O(M^{-1})\) before filtering, or use the [near-linear rational grid](grh_safe_window_near_linear_mesh_20261211.md) with \(P=\lceil B\log(2+B)\rceil\) and its ordinary symmetric four-box preprofile. The grid has bounded mass on every tested complex line. For \(|y|>B^3\) it and its first derivative have the absolute-weight envelope \(O(|y|(1+|y|/P)^{-4})\), with weighted integral \(O(P^4(B+\log B)/B^6)=o(1)\). This also bounds its raw normalized tail sample by the unit-bin counting inequality (a sharp cutoff can be replaced by a cutoff over one scaled unit). On \(|y|\le B^3\) removing the trial filter changes real weights by a multiplicative \(1+O(B^{-4})\). The full sampled trial and its filtered cost therefore differ by \(o(1)\), and their continuum masses differ by \(o(1/B)\).

The centered ordinary trial has the correct leading mass to \(o(1/B)\) by the grid alias bound. For the unweighting supremum the physical factor \(e^{-uL/2}\) dominates the centered quadratic cusp increase in continuum mass, as in the [unconditional full-shift note](grh_full_shifted_budget_no_log_loss_20261211.md). Apply the filtered comparison uniformly on those shifted trial lines. The algebraic inward reflection and exponential-box comparison then add at most \(O(L^2(B+\log P)/P)\) as in the [unconditional alias budget](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md). Unshifted samples supply the lower bound for the supremum. This completes the safe-window conclusion without making a claim about a signed pole statistic.

## Three fresh archive draws

- [S66](session66_root27_aliquot_graph_interfaces_20261026/session66-root/CONNECTIONS.md) retains the quasilocal carry sheet separately from the statistic observed at one step; here the real sample and imaginary displacement must stay separate.
- [S138](session138_stability_and_actual_contexts_20261102/SYNTHESIS.md) charges the leftover variance after rounding rather than treating it as zero; here the far imaginary contribution is explicitly charged with the full-strip kernel.
- [S246](session246_unifying_principles_20261110/SYNTHESIS.md) keeps the original absolute fiber when passing to manageable coordinates; here the exceptional set is chosen before varying the physical profile, which allows taking the actual infimum.
