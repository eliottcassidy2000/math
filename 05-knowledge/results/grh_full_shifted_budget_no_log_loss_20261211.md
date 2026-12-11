# The full unweighting supremum has no logarithmic conductor loss

**Proved for the actual one-sided physical windows** (normalized support in \([0,1]\), mass one before unweighting). The two-term absolute Dirichlet zero-window optimum, with the supremum over \(0\le u\le1\) of the bounded Mellin unweighting shift, holds for arbitrary translated ordinate centers \(s_\chi=L\tau_\chi\) under
\[
 B=\sum_\chi w_\chi\{\log(q_\chi/(2\pi L))+\log(1+|s_\chi|)\},
 \qquad L^2B\to0 .
\]
For safe algebraic four-box windows and algebraic \(e^L\), the normalized optimum is
\[
 B J_*+\sum_\chi w_\chi\{H_{s_\chi}(F_*)-J_*\log(1+|s_\chi|)\}+o(1)
\]
with the exact same constants as the [unshifted unbounded-center law](grh_unbounded_ordinate_centers_20261211.md). Ordinary unshifted centers have \(B=\Lambda\). This removes the extra \(\log(1/L)\) from the [previous shifted conductor range](grh_shifted_budget_quadratic_log_error_20261211.md). It concerns the absolute cost, not the validity of any translated signed pole test or GRH itself.

## The physical exponential beats the centered cusp

Use the near-linear mesh \(P=\lceil B\log(2+B)\rceil\), and let \(F_0\) be its symmetric real ordinary-box preprofile **centered** at zero. Put \(f(z)=zF_0(z)\), \(w_\epsilon(y)=|f(y-i\epsilon)|\), \(\epsilon=uL\), and \(J_\epsilon=\frac12\int w_\epsilon\). In the physical support \([0,1]\), the same ordinary raw preprofile under unweighting is not centered: its shifted differential modulus is
\[
                              e^{-\epsilon/2}\,w_\epsilon(y).
\]
The coefficient \(1/2\) is the chosen physical midpoint. The previous centered angular estimate gives \(J_\epsilon\le J_0+C\epsilon^2\log(2/\epsilon)\). Although a simple real zero can make this positive centered cusp genuine, \(J_0\ge J_*>0\); thus for all sufficiently small \(L\), uniformly on \(0\le\epsilon\le L\),
\[
               e^{-\epsilon/2}J_\epsilon\le J_0-c\epsilon .
\]
Here the linear loss from physical unweighting beats the quadratic-log gain even at arbitrarily small \(\epsilon\). The earlier proof used the one-sided factor qualitatively but discarded its size; retaining it is essential in this proof. Re-centering **and renormalizing the shifted mass** would erase this mechanism and is not the operation in the spectral budget.

## Translate and sample without introducing a different loss

Write \(h_s(y)=\log|y+s|-\log(1+|s|)\) and \(R(w)=\frac12\int w\sum_\chi w_\chi h_{s_\chi}\). The symmetric preprofiles have uniformly bounded log-weighted masses, hence the fixed-support reproducing kernel gives uniform log-weighted \(L^1\) bounds and unweighted sup bounds on \(f'\) along the short complex segment. The fundamental theorem of calculus gives both
\[
  \int |w_\epsilon-w_0|\log(2+|y|)\,dy=O(\epsilon),\qquad
                 \|w_\epsilon-w_0\|_\infty=O(\epsilon).
\]
Uniformly in real \(s\), the positive part of \(h_s\) is at most \(\log(1+|y|)\); its negative part is bounded by \(\log(1+|y|)+\log(1+1/|y+s|)\). Charge the logarithmic singularity within unit distance of \(-s\) to the supremum bound, and the remainder to the log-weighted norm. Thus \(R(w_0)=O(1)\) and \(R(w_\epsilon)-R(w_0)=O(\epsilon)\) even with arbitrarily varying scaled centers.

The prime-free sampling proof for the [unbounded-center law](grh_unbounded_ordinate_centers_20261211.md) applies to \(w_\epsilon\) and gives
\[
 {\cal S}_L(w_\epsilon)=B J_\epsilon+R(w_\epsilon)+O(L+L^2B).
\]
One extra justification is needed for the now complex profile: on a unit interval use a nonnegative smooth cutoff equal to one there, supported in a fixed enlargement. For \(v_\eta=\sqrt{|f(y-i\epsilon)|^2+\eta^2}-\eta\) we have
\(v_\eta''=\Re(\overline f f'')/\sqrt{|f|^2+\eta^2}+K_\eta\) with \(K_\eta\ge0\). Integrating \(v_\eta''\) against the cutoff by parts twice shows that the mass of \(K_\eta\) on the interval is bounded by the enlarged integral of \(|f|+|f''|\). This gives, on letting \(\eta\to0\), the local total variation bound for \(w_\epsilon''\). The moving logarithmic weight \(D(y)=\sum w_\chi[\log(q_\chi/(2\pi L))+\log(2+|y+s_\chi|)]\) varies by a bounded factor on each enlargement. The weighted bound follows by summing these local estimates and using \(D(y)\le B+\log(2+|y|)\) and the uniform reproducing estimates. The prime-free sandwich, logarithmic pole comparison, and off-line cancellation remain exactly as in the unshifted law. Inserting the physical factor then gives the upper estimate
\[
 e^{-\epsilon/2}{\cal S}_L(w_\epsilon)
 \le B J_0+R(w_0)-cB\epsilon+O(\epsilon+L+L^2B)
 \le B J_0+R(w_0)+O(L+L^2B).
\]

Finally, inward root reflection is pointwise one-sided at the shifted radius as in the earlier shifted note. The actual four short exponential boxes cost only \(O(L^2(B+\log(2P)))\) normalized, by the quadratic box comparison and the translated local bin bound, uniformly in \(u\). The ordinary-grid approximation has \(B(J_0-J_*)=o(1)\) and \(R(w_0)=\sum w_\chi[H_{s_\chi}(F_*)-J_*\log(1+|s_\chi|)]+o(1)\) uniformly. These estimates give the upper bound for the actual supremum. The indispensable lower bound is the \(u=0\) member, with the unshifted infimum already proved. There is no claim that the sampled supremum is *exactly* attained at zero for each finite \(L\).

## Archive checks and boundary

[S64](../../00-navigation/S64.md) separates a transported encoding from extra precision lost by normalization; here the exact midpoint multiplier is the sidecar. [S140](../../00-navigation/S140.md) has an exact closure/placement distinction; likewise a centered modulus equality is not an off-axis transport bound. [S249](../../00-navigation/S249.md) retains the operation and its underlying carrier rather than guessing from aggregate coefficients; here the physical support choice is what fixes the sign of the linear term. None is an analytic premise. The centered raw cusp may still incur its logarithmic loss if its physical translation multiplier is absent.
