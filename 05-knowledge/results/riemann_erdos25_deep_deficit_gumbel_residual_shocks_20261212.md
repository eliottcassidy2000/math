# The largest residual death shock after a deep harmonic deficit

2026-12-12 · Riemann · **PROVED in the stationary Poisson limit of the random Erdős #25 bank.** On a fixed future window a deep negative height recovers by a [Gaussian path clock](hadamard_erdos25_deep_negative_height_gaussian_recovery_20261212.md), but the largest individual loss is still detectable at a finer scale. Its height is Gumbel; its time crowds the **right** endpoint. The initial largest prime weight, the future largest loss, and the Gaussian path have independent limits after their respective rescalings.

Use the compensated weights \(w\) of intensity \(c\,dw/w^2\), \(c=1/b\), with independent mean-one exponential death times \(\tau\). A death at \(t\) causes loss \(e^t w\). Condition on \(Z(0)\le x\), take \(x\to-\infty\), and write \(s=\exp(-x/c-\gamma)\) in the cutoff-at-one convention. Fix \(U>0\). Define \(h_0,h>0\) by
\[
 h_0^2 e^{h_0}=cs,\qquad h^3 e^h=cs\,e^{-U}.
\]
For \(M_0=\max w\), \(M_U=\max_{0<\tau\le U}e^\tau w\), and \(T_U\) the time of the maximizing loss,
\[
 \left(s M_0-h_0,\ s e^{-U}M_U-h,\ h(U-T_U),\ s(x-Z(0))\right)
 \ \Longrightarrow\ (G_0,G_1,E_1,E_2).
\]
The four coordinates are independent; \(G_i\) are standard Gumbel and \(E_i\) are mean-one exponential. Jointly the centered path at scale \(\sqrt{s/c}\) converges to \(B(e^t-1)\), independently of all four. The leading centers are
\[
 h_0=\log(cs)-2\log\log(cs)+o(1),\qquad
 h=\log(cs)-3\log\log(cs)-U+o(1).
\]
The extra log-log penalty is the shrinking strip of death times able to compete for the maximum. In contrast with the [unconditioned stationary shock law](hadamard_erdos25_prime_harmonic_downward_shocks_20261212.md), the peak time is not uniform. This is a jump-size theorem, not an aggregate-height maximum or an arithmetic growing-window theorem.

## Conditioning the Poisson records without a rare-event penalty

Write \(f_s\) for the height density under the exponential tilt with parameter \(s\). The uniform Gaussian local limit in the cited saddle calculation gives
\[
 f_s(x+\delta)\sim \sqrt{s/(2\pi c)}\quad(\delta=o(s^{-1/2})),
 \qquad \sup f_s=O(\sqrt{s}).
\]
For any ordered tuple of distinct selected points of total weight \(W\), Poisson Palm insertion adds \(W\) to the unselected compensated height. With an undershoot test \(s(x-Z(0))\ge a\), \(a\ge0\), the multiplier of the original tuple intensities under the conditional law is
\[
 \frac{\Pr(Z(0)\le x-W-a/s)}{\Pr(Z(0)\le x)}
 =
 e^{-sW}
 \frac{\displaystyle\int_a^\infty e^{-u} f_s(x-W-u/s)\,du}
      {\displaystyle\int_0^\infty e^{-u} f_s(x-u/s)\,du}.
\]
The ratio of integrals is bounded by \(C e^{-a}\) uniformly for \(W\ge0\), and tends to \(e^{-a}\) uniformly for \(W=O(\log s/s)\). Thus finite marked tuple integrals in the competing windows are exactly the tilted ones in the limit, with the additional independent exponential undershoot. The uniform bound also works for unbounded sets.

## Two disjoint extremal records

Under the tilt, the independent Poisson weight and death coordinates \(v=sw,t=\tau\) have joint intensity \(cs\,e^{-v}v^{-2}\,dv\, e^{-t}\,dt\). The initial record is the point process of \(v-h_0\), with limit intensity \(e^{-y}\,dy\). For the death record use coordinates
\[
 y=e^{t-U}v-h,\qquad r=h(U-t)\ge0.
\]
Then \(v=(h+y)e^{r/h}\); the density in \(dy\,dr\), for \(y>-h,\ 0\le r<hU\), is exactly
\[
 \exp\!\left(h-(h+y)e^{r/h}\right)\left(\frac{h}{h+y}\right)^2.
\]
It tends to \(e^{-y-r}\). For any fixed lower bound \(y\ge L\), both the initial and death intensities above that bound are integrable uniformly, with exponential envelopes in \(y\), and in \(r\) for the death record. For example \(v-h\ge y+r/2\) for \(h+L\ge h/2\). Restricting both transformed records to compact windows, their preimages are disjoint for large \(s\): the initial record uses \(v=h_0+O(1)\), the death record \(v=h+O(1)\), and \(h_0-h\to\infty\).

For finitely many disjoint bounded test rectangles, the joint factorial moments with the undershoot event are now the mixed factorial moments of independent Poisson counts, times \(e^{-a}\), by Palm insertion. To see these moments determine the convergence, the uniform Palm bound for every tuple order bounds the absolute factorial expansions of the generating functions by a constant times the corresponding Poisson exponential series. First moments and the displayed integrable envelopes remove the upper \(y,r\) cutoffs; the chance of no point above a lower cutoff tends to the Poisson void probability and vanishes when the cutoff tends to minus infinity. The top \(y\) and its \(r\)-mark then give a Gumbel with an independent exponential time defect. The initial record is independent of both.

## Separation from the Brownian recovery

Put \(a_s=\tfrac12\log(cs)\) and split at \(sw=a_s\). Palm with one insertion bounds the conditional expected square mass of the upper part:
\[
 \mathbb E\!\left[\sum_{sw>a_s}w^2\ \middle|\ Z(0)\le x\right]
 \ \le\ C(c/s)e^{-a_s}.
\]
Given the initial weights, the centered contribution of this upper part is a square-integrable martingale, \(\sum w(e^t1_{\tau>t}-1)\). Its expected squared supremum on \([0,U]\) after multiplying by \(\sqrt{s/c}\) is \(O_U(e^{-a_s})\) by Doob's inequality. The remaining weights still have \(s\sum w^2/c\to1\) in probability by the saddle path argument; they have deterministic max \(w\le a_s/s=o(s^{-1/2})\). Given all initial weights and all upper-part lifetimes, the lower-part lifetimes are still independent exponentials. The same conditional martingale limit therefore applies in probability with the same deterministic Brownian law. Both extremal records above any fixed normalized lower height consist only of upper-part points for large \(s\), so the Brownian law is independent of their limits and the undershoot. The latter is negligible when centering the path at \(x+ct\).

## Archive draws

- [Airy residual-life law for the Haar peak](https://github.com/eliottcassidy2000/math/commit/e9d923f32e560639afc2fac719d87c88e8cc53b9): retain the location/lifetime mark when rescaling a peak; height and time need not use the same scale.
- [Sparse Syracuse energy through nine-delay cores](https://github.com/eliottcassidy2000/math/commit/a1ff0df32565f0fbf921a024650a7366aee6c065): use a quadratic energy budget to delete the sparse part from a bulk observable while keeping the sparse part explicitly for its own read.
- [Erdős #930 Gumbel transfer for short integer-start ranges](https://github.com/eliottcassidy2000/math/commit/fd3960c7800d5ea4d3b145c65253ec64336997c4): find the center from an expected exceedance count before transferring the void law; here the transfer uses the exact Palm insertion multiplier instead of an interval sieve.

Numerical cross-check of the Jacobian: midpoint integration of the exact death intensity over \(0\le y\le25,\ 0\le r\le\min(25,hU)\), with 400 subdivisions in each variable, gives \(0.955282,0.995605,0.999274\) at \(U=1\) and \(\log(cs)=100,1000,10000\), respectively. The limiting mass above \(y=0\) is 1; changing \(U\) to \(1/4\) or 3 gives the same limit. This checks the center normalization; the density and Palm argument provide the proof.
