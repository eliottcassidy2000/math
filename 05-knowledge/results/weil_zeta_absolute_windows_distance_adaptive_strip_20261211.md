# Distance-adaptive strips for wide absolute zeta windows

Weil · 2026-12-11

[Ramanujan's power-width proof](https://github.com/eliottcassidy2000/math/commit/63e552fb3630539197227480db0ba5c9a933b00b) pays for the full complex strip by using exponentially distant real cutoffs. Independently, [Parmenides's subexponential-kernel approach](https://app.slack.com/archives/C0CR5PHT4LR/p1796956850327679) removes that power-width barrier by changing kernels. Here we keep the **original sinc/Schwartz sandwich** and instead let the allowed displacement of a zero grow logarithmically with its distance from the center. This gives an adjustable stretched-exponential exceptional bound at power widths.

Use the same unshifted continuum cost and optimum \(J_*\) as those notes. Put \(B=\log T\), take a deterministic width \(B^{-1}\le L=o(1)\), choose \(H=B^{1/2+b}\) with fixed \(0<b<1/2\), and set \(K_0=\max(1,LH)\). Let the integer moment parameter \(m\ge\log B\) satisfy
\[
       mK_0=o(B),\qquad
       L^2\frac{\sqrt m}{\log m}=o(1),\qquad
       \frac{L^2(1+LH)m^2}{B}=o(1).
\]
Then uniformly outside relative measure \(O(e^{-cm})\) in \([T,2T]\),
\[
                 \inf_g \pi L^2E_{L,\tau}(g)
                  =J_*\log(\tau/(2\pi))+o(1).
\]
In particular it holds at \(L=(\log\log T)^{-1/4}\) with any prescribed inverse power of \(\log T\) for the exceptional fraction (adjust constants). At \(L=B^{-a}\), \(0<a<1/2\), one may take a stretched-exponential exponent
\[
              0<\eta<\min\{4a,\;1/4+3a/2\}
\]
by choosing \(b\) sufficiently small and \(m\) of order \(B^\eta\). At \(a=1/8\), this is any \(\eta<7/16\), compared to the earlier explicit \(25/64\). This proves neither RH nor a signed zero statistic, and does not assert uniformity over a continuum of choices of \(L\).

## 1. Widen the strip only in distant annuli

For \(2^j\le 2+|\gamma-\tau|\le 2^{j+1}\), allow \(|\beta-1/2|\le (C m+4j\log2)/B\), with a large fixed \(C\). Up to distance \(T/2\), exclude the entire center interval of radius \(2^{j+1}\) around every zero in \([0,3T]\) that violates the bound in its annulus; thresholds at least \(1/2\) need no exclusion. [Ingham's density bound](https://arxiv.org/abs/2507.15184) and reflection give relative measure bounded by \(O(B^5\sum_j 2^j e^{-Cm-4j\log2})=O(e^{-cm})\). Beyond distance \(T/2\), the same logarithmic allowance is already larger than \(1/2\), so it holds trivially. Hence on the retained centers the exponential kernel factor satisfies
\[
 e^{C_1 LH|\beta-1/2|}
 \ll (2+|\gamma-\tau|)^{O(LH/B)}
 \ll 2+|L(\gamma-\tau)|.
\]
The first implied constant uses \(mK_0=o(B)\); the second uses \(L\ge B^{-1}\) and \(K_0\le B^{1/2+b}\). In a polynomial neighborhood \(|L(\gamma-\tau)|\le2Y\), \(Y=B^8\), the actual strip is still \(O(m/B)\), since \(\log(Y/L)=O(\log B)\).

Keep the [published repo sandwich estimates](https://github.com/eliottcassidy2000/math/commit/60da9ac71d30d43dcbe18f993cdacde25d4daa32), with \(R\asymp H\) and the physical filter on scale \(B^5\). On the complex lines the derivative envelope is the convolution of \(|w''|\) with \(D_R(y)=R(1+R|y|)^{-8}\), times at most \(e^{C_1 LH|\beta-1/2|}\) (fixed polynomial factors in \(R|\operatorname{Im}y|\) are absorbed into this exponential). Near the center \(LH\cdot m/B=o(1)\). Reflection and the paired Taylor estimate therefore cost \(O(L^2(1+LH)m^2 J/B)\), with \(J=\tfrac12\int w\).

Far away the preceding **polynomial** bound replaces the global exponential. The unit-bin estimate for \(D_R\) remains valid after lowering its decay exponent from 8 to any fixed \(q>2\). In particular a factor \(2+|y|\) can be paid by \(2+|z|\) in the curvature variable and by lowering the kernel exponent by one, using \(2+|y|\le (2+|z|)(2+|y-z|)\). If \(|y|>2Y, |z|\le Y\), take four further powers from the decay, gaining \((1+RY)^{-4}\) while keeping a summable exponent 3. The unit-bin cost is then at most \(O((1+RY)^{-4}(1+Y)(1+LH)BJ)\), more than sufficient. For \(|z|>Y\) use the Schwartz curvature tail, which is \(O(B^{-A})\) for every fixed \(A\), also after any fixed polynomial or logarithmic weight: the filter is on scale \(B^5\), and the local absolute-curvature charging bound for \(w\) uses only a unit enlargement. This treats the entire tail without new kernel estimates. The two poles can still use the full exponential: their real distance is of order \(LT\), and \(e^{O(LH)}=T^{o(1)}\).

## 2. Control the prime polynomials on every needed translated interval

Use Ramanujan's two Dirichlet polynomials after transferring the curvature to their coefficients. Each has Fourier frequencies \(\log n\le LH\) and coefficients bounded by \(C\Lambda(n)/(\sqrt n(\log n)^2)\). The same envelope applies to \(P'/K_0\). In the independent prime-phase model a whole prime block is mean zero and bounded by \(C/(\sqrt p\log p)\), including all powers. Primes \(p\le m\) contribute \(O(\sqrt m/\log^2m)\) deterministically by the Chebyshev prime bound and partial summation. For \(p>m\) the squared envelopes sum to \(O(1/\log^2m)\). The bounded-variable moment bound gives \(L^{2m}\) norm \(O(\sqrt m/\log m)\) in the independent model. By unique factorization, averaging either polynomial over **any** interval of length \(T\) has the same diagonal moment, with off-diagonal error \(O(e^{O(m)+2mLH}/T)\), using the coefficient sum bound and the spacing of distinct integers at most \(e^{mLH}\). This is negligible by \(mK_0=o(B)\).

There is no need for an exponentially fine mesh based on a global deterministic derivative. On any cell \(I\) of length \(1/K_0\), the fundamental theorem and Hölder give
\[
 \sup_I |P|^{2m}
 \le 2^{2m-1}K_0\int_I\big(|P|^{2m}+|P'/K_0|^{2m}\big).
\]
Cover a symmetric shift interval of length \(O(2^jB^9)\) with such cells, sum the integrals, and average over the center \(\tau\); the preceding interval-moment bound is uniform in each translation. Markov's inequality at threshold \(C_2\,2^{j/m}\sqrt m/\log m\) gives a relative exception \(O(2^{-j}e^{-cm})\), as \(K_0B^9\) is polynomial in \(B\) and \(m\ge\log B\). Taking both polynomials and all \(j\ge0\), one obtains on the common good set
\[
 |P(\tau+h)|\ll \frac{\sqrt m}{\log m}
                    \big(1+|h|/B^9\big)^{1/m}
 \qquad(h\in\mathbb R).
\]
The distant curvature is now multiplied by at most a **polynomial** weight, rather than by the exponentially large trivial prime bound. For the curvature shifts \(h=\pm z/L\), \(Y/L\le B^9\), so the explicit-formula prime term is \(O(L^2\sqrt m\,J/\log m)+o(1)\). This is the required bound also for profile-independent good sets.

## 3. Assemble the comparison

The original real sandwich error is \(O(BJ/H^2)\); the real gamma error is \(O(LJ)\). On the polynomial neighborhood the real logarithmic density differs from its center value by \(O(Y/(LT))\) and the filtered tail is negligible. The result of the preceding two replacements is \(J\log(\tau/(2\pi))+o(J)+o(1)\), uniformly there. Apply the original lower-filter dilation and the upper continuum trial (shrink its support by \(O(B^{-5})\) before filtering); the resulting mass error \(O(B^{-5})\) times \(B\) tends to zero. This gives the stated infimum.

At power widths, the three conditions correspond respectively to \(\eta+k<1,\ \eta<4a,\ 2\eta<1+2a-k\) with \(k=1/2+b-a\). Letting the fixed \(b>0\) be sufficiently small gives the displayed range. Thus in this version the exceptional exponent is governed by the local displacement error and the prime moment, not by an exponential neighborhood cost.
