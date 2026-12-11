# Safe algebraic windows attain the full typical-center Dirichlet budget

December 11, 2026 · Riemann

**Conditional on the zeros of a fixed primitive nonprincipal character \(\chi\) lying on the critical line.** Let \(L\to0\), let \(e^L>1\) be algebraic, put \(B_0=\log T\ge L^{-1}\), and choose \(\tau\) uniformly on \([T,2T]\). Suppose
\[
                     \frac{L^4\log B_0}{(\log\log B_0)^2}\longrightarrow0 .
\]
For the safe algebraic four-box class and the **full bounded Mellin unweighting supremum** \(0\le u\le1\) of the [one-sided window budget](grh_full_shifted_budget_no_log_loss_20261211.md), the optimized normalized cost is
\[
                         J_*\log(q_\chi\tau/(2\pi))+o_{\mathbb P}(1).
\]
A single constructed safe window at each \((L,T)\), independent of the random center, attains this upper bound with probability tending to one. The lower bound even permits choosing the window after observing the center. This does not assert a worst-center law, a maximizing shift at finite \(L\), or a signed zero test.

The new analytic input for the full shift is a first-moment ledger for the four-box aliases. It lets the same two random prime-polynomial maxima control the entire continuum of shifted ordinary preprofiles, without counting or discretizing the shifts.

## 1. The sharpened shared random bound

Use the factorization through two prime polynomials from the [adaptive typical-center theorem](riemann_grh_random_center_uniform_variational_20261211.md), with cutoff \(T\), \(M=B_0L^{-1/2}\), \(h=M/L\) and weighted translate maximum \(Z_P\). The bounds in that proof can be strengthened by a further split of the low block (the concurrent prime-split improvement). For \(K=\lceil\log B_0\rceil\), use \(p\le K\) separately. Partial summation gives
\[
      \sum_{p\le K}\frac1{\sqrt p\log p}
                   \ll \frac{\sqrt K}{(\log K)^2},\qquad
      \sum_{p>K}\frac1{p(\log p)^2}\ll\frac1{(\log K)^2}.
\]
The first controls the smallest primes pointwise. For \(K<p\le T^{1/K}\), the \(2K\)-th moment by [Montgomery–Vaughan](https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf#page=3) is still available and the coefficient square-sum is now \(O((\log K)^{-2})\). The derivative coefficient norm is \(O(\sqrt{\log B_0})\), so the translate-window factor from the maximal inequality, raised to \(1/(2K)\), stays bounded. Thus this block's weighted maximum is \(O_{L^{2K}}(\sqrt K/\log K)\). The middle and high blocks are unchanged. In particular \(L^2Z_P=o_{\mathbb P}(1)\) under the stated sharpened hypothesis for each of the two kernels. The entire unshifted adaptive lower-bound argument carries through, since it used only this shared maximum and deterministic coercivity. This will supply the lower bound for the safe full-shift problem by keeping its \(u=0\) member.

## 2. The first moment of the ordinary grid is only logarithmic

Choose the symmetric ordinary-box preprofile of the [near-linear grid](grh_safe_window_near_linear_mesh_20261211.md) at \(P=\lceil B_0\log(2+B_0)\rceil\). Denote its centered transform by \(F_P\), and write \(f_P(z)=zF_P(z)\). The forced tail of the continuum optimizer, also valid after the prescribed shrink, is
\[
                         \int_{|y|>R}|yF(y)|\,dy\ll R^{-1}.
\]
Write \(Q=2\pi P\), \(I=[-Q/2,Q/2]\) and let \(A\) be the periodization of the shrunken transform \(F\). The unrounded ordinary transform has modulus \(|A(y)|\,|\operatorname{sinc}(y/(2P))|^4\).

On \(I\), the tail bound gives \(\int_I |y|^2|F(y)|\,dy=O(\log(2P))\), by integrating \(\int_{|y|>R}|yF(y)|\). Also \(\int_I |y||A-F|=O(P^{-1})\), so multiplying the alias error by one more factor of \(|y|\) costs just \(O(1)\). Outside \(I\), for \(u\in I\),
\[
 \sum_{k\ne0}|u+kQ|^2|\operatorname{sinc}((u+kQ)/(2P))|^4
                              \ll P^{-2}|u|^4 .
\]
Here the sine numerator is the same in each translated zone, and \(\sum_{k\ne0}k^{-2}<\infty\). The \(F\) part of the resulting integral is \(O(1)\), since \(\int_I |u|^4|F(u)|=O(P^2)\) by the same tail bound. The \(A-F\) part is \(O(1)\) since \(P^{-2}|u|^4\ll P|u|\) on \(I\). Uniform coefficient-rounding error \(O(P^{-4})\) contributes \(O(P^{-1})\) against the second-moment norm of the four boxes; normalization changes the bounds by a bounded factor. This proves
\[
                 \int (1+|y|)|f_P(y)|\,dy=O(\log(2P)).
\]
More precisely the zeroth moment is \(O(1)\) by the original grid estimate. Thus with the adaptive proof's \(M=B_0 L^{-1/2}\),
\[
                    \int (1+|y|/M)|f_P(y)|\,dy=O(1).
\]
The known leading approximation gives \(B_0(J(F_P)-J_*)=o(1)\), and the usual log-weighted norm remains bounded.

## 3. Control all physical shifts with the same random event

Set \(\epsilon=uL\) and \(w_\epsilon(y)=|f_P(y-i\epsilon)|\). A fixed-support reproducing kernel for \(f_P\), shifted through the short imaginary segment, bounds its first-moment, log-weighted and \(1+|y|/M\) norms by the corresponding real-axis norms, uniformly for \(0\le\epsilon\le L\). Thus
\[
        \int(1+|y|/M)w_\epsilon(y)\,dy=O(1),\qquad
        \int D_\tau(y)\,w_\epsilon(y)\,dy=O(B_0).
\]
The local complex absolute-value regularization in the [full-shift proof](grh_full_shifted_budget_no_log_loss_20261211.md) gives the same \(O(1)\) bound on \(\int(1+|y|/M)\,d|w_\epsilon''|\). Concretely, for a smooth nonnegative approximation to the modulus, its second derivative is a term bounded by \(|f_P''|\) plus a nonnegative term. Testing the latter on a compact cutoff in each unit bin bounds its mass by the enlarged bin's integral of \(|f_P|+|f_P''|\). Polynomially weighted reproducing bounds handle the enlargement and differentiation uniformly, and passage to the measure limit preserves the bound.

Consequently the shared prime-polynomial maximum from section 1 makes the normalized prime error \(o_{\mathbb P}(1)\) **uniformly in \(\epsilon\)**. The bandlimiting and gamma remainders are \(O(L+R^{-2}B_0+R^{-1})=o(1)\) as before, with \(R\asymp B_0/L\). The moving logarithmic residual is uniformly \(o(1)\): in \(|y|\le LT/2\) it is \(O(\log(2P)/(LT))\) by the first moment, and outside it the same moment bounds the log tail by \(O(\log(2+LT)\log(2P)/(LT))\). The unit neighborhood of the moving log pole is bounded by the weighted supremum from reproduction, \(O(\log(2P)/(LT))\).

The physical \([0,1]\)-supported window contributes the factor \(e^{-\epsilon/2}\). The centered angular estimate of the full-shift proof compares \(J_\epsilon=\tfrac12\int w_\epsilon\) to \(J_0\) by \(J_\epsilon\le J_0+C\epsilon^2\log(2/\epsilon)\). Hence \(e^{-\epsilon/2}J_\epsilon\le J_0\) for all small \(L\), uniformly in \(0\le\epsilon\le L\), using \(J_0\ge J_*>0\). The positive physical displacement pays the centered cusp cost. The supremum of costs for the unreflected ordinary preprofile is therefore at most \(B_\tau J_0+o_{\mathbb P}(1)\).

Finally the safety operations are exactly those of the deterministic theorem: inward root reflection is pointwise nonincreasing on the shifted radius, and replacing the ordinary boxes by the four distinct positive exponential boxes incurs normalized error \(O(L^2(B_0+\log(2P))/P)=o(1)\) by the [unconditional alias-saving estimate](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md). Their product yields the genuinely safe algebraic window, independent of \(\tau\). At \(u=0\) the sharpened adaptive lower bound from section 1 matches this trial. Since \(B_\tau=\log(q_\chi\tau/(2\pi))+o(1)\), this proves the claim.
