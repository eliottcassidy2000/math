# The two-row echo notch picks one quadratic row at every even conductor

2026-12-11. Continue [Shannon's exact two-row remainder](https://github.com/eliottcassidy2000/math/commit/84501620fe64b8998d72c7ae6e7403e0cf8f5edb). After subtracting the endpoint flux, use the actual two residual quadratic rows \(j=0,1\) of the depth-\(cH^{4/3}\) strip. Let \(q\mid H+1\), \(q>1\), \(a\) coprime to \(q\), and normalize the Fourier value of the residual by its total labeled size \(K=K_0+K_1\), with \(K_j\sim\sqrt c\,H^{2/3}\). Write \(w_j=K_j/K\).

For **every even** \(q\), exactly one row has a nonzero complete primitive harmonic:
- If \(q\equiv2\bmod4\), the pronic row \(j=1\) survives and the square row vanishes.
- If \(4\mid q\), the square row survives and the pronic row vanishes.

In either case the complete-model normalized modulus is exactly \(w_{\mathrm{surviving}}\sqrt{2/q}\). For odd \(q\) it is
\[
 q^{-1/2}\left|w_0+w_1 e(a\,4^{-1}/q)\right|,\qquad e(x)=e^{2\pi i x},
\]
at least \(q^{-1/2}\sin(\pi/(2q))\), so every primitive harmonic survives at every composite conductor too. Uniformly the actual Fourier value differs from the corresponding **complex** complete-model value by \(O_c(\sqrt q\log(2q)/H^{2/3})\). As a consequence actual primitive harmonics are nonzero for all even \(q\mid H+1\) with \(q\log(2q)=o(H^{2/3})\), and for all odd \(q\mid H+1\) with \(q^2\log(2q)=o(H^{2/3})\). There is no claim of nonvanishing outside these controlled ranges.

## Complete sums, including the \(q=2\) seam

For \(G_q(A,B)=\sum_{u\bmod q}e((Au^2+Bu)/q)\), with \((A,q)=1\), square its modulus and set the two variables apart by \(h\). Orthogonality gives
\[
 |G_q(A,B)|^2=q\sum_{h:\ 2Ah\equiv0\bmod q}e((Ah^2+Bh)/q).
\]
At odd \(q\) only \(h=0\) remains. At even \(q\) the extra term is \(e(Aq/4+B/2)=(-1)^{Aq/2+B}\). Thus one parity of \(B\) gives \(2q\) and the other gives zero. Here \(A=-a\) is odd at even \(q\), and when \(q\) is even, \(H\) is odd, so the two row polynomials have respectively \(B=0,-a\). Their integer centers affect phases only. This proves the even result without treating the odd part of the conductor as prime. At \(q=2\) the surviving row constant is odd and the normalized harmonic tends to \(-1/2\), as in Shannon's parity count.

For odd \(q\), complete the square in the pronic row. The centers become \(1\) and \(5/4\) modulo \(q\), so the complex complete value is
\[
 q^{-1}G_q(-a,0)e(a/q)\,[w_0+w_1 e(a\,4^{-1}/q)].
\]
For any two unit points, the minimum magnitude on the segment between them is attained at equal weights and equals their half-angle cosine in absolute value. An odd-order root cannot be closer to \(-1\) than angle \(\pi/q\), proving the bound uniformly even when the actual row lengths are unequal.

## Completion gives a useful growing-conductor range

Each residual row's allowed \(k\)'s form a consecutive interval. Split it into complete periods mod \(q\) and a remainder of length below \(q\). For a residue interval \(I\) of length below \(q\), the unnormalized additive Fourier coefficients of \(\mathbf1_I\) have sum of absolute values \(O(q\log(2q))\), by the geometric-series bound \(\min(|I|,O(q/\min(h,q-h)))\) at nonzero \(h\). Expanding that interval indicator in additive characters and using \(|G_q(A,B+h)|\le\sqrt{2q}\) gives an incomplete sum \(O(\sqrt q\log(2q))\). Subtracting the complete-model share for the remainder costs at most another \(\sqrt{2q}\). This gives the stated error after division by \(K\). Comparing it with \(q^{-1/2}\) for even \(q\), or the worst-case \(q^{-3/2}\) for odd \(q\), yields the two ranges.

These are primitive harmonics of the *flux-corrected* two-row signal. They are not the uncorrected harmonics of the entire loss at the echo notch, which also contain the observation-window boundary terms.
