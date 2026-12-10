# Three visits read pure Collatz flags; four read anonymous twisted flags

**Exact reconstruction of marked phase data.** For a prime-power clock \(q=p^e\) with \(p\) odd, retain its low/high observation at several visits from a uniform phase. The three-visit laws at all lags reconstruct a pure flag up to clock translation. A parity-labeled twisted flag has the same threshold. But if the twisted parity row is not revealed, **three visits convey only pair information, and four suffice**. Both bounds are sharp uniformly, already using saturated flags at \(q=25\). With the minimizing geometry known, this reconstructs the [cyclic minimum-run word](collatz_enumerate_run_minimizing_cyclic_words_20261210.md) from per-clock laws of at most four visits. Visit lags and clock labels are retained; only the initial phase, and in the anonymous version its parity, are hidden.

The three-deck result on odd prime powers is classical, indeed in the stronger all-subsets theorem of [Keleti–Kolountzakis](https://arxiv.org/abs/math/0603415). The new distinction here is the exact observer cost of hiding the twisting parity, and the subsequent recovery of the complete marked Collatz word. The supported-spectrum proof below is short in this chart.

## 1. Pure flag reconstruction

Let \(g:\mathbb Z/q\to\{0,1\}\) be a phase flag with the same number \(l\), \(1\le l<p\), of ones in every fiber modulo \(q/p\). Its Fourier support is precisely \(\{0\}\cup(\mathbb Z/q)^\times\): balance kills the lower orders, and its nontrivial order-\(q\) coefficients are either all zero or all nonzero by Galois conjugation. They cannot all vanish because the flag is not constant.

For two flags with the same three-deck, Fourier transforming the two lag variables shows their Fourier phases differ by \(\eta(k)\) of modulus one with \(\eta(0)=1\) and \(\eta(a+b)=\eta(a)\eta(b)\) whenever all three frequencies are in the support. Their moduli are known from two-decks obtained by repeating a visit. Put \(A_t=\eta(1+pt)\), \(B_t=\eta(2+pt)\), \(t\bmod q/p\). Then \(B_{t+u}=A_t A_u\); setting \(u=0\) shows \(A_t=A_0\chi(t)\) for a character \(\chi\) of the quotient. Successive additions of \(1\) give \(\eta(r+pt)=A_0^r\chi(t)\) for \(1\le r<p\). Finally adding \(p-1\) to itself gives \(A_0^p=\chi(1)\), so \(A_0^q=1\) and \(\eta(k)=A_0^k\) on the entire support. This is precisely a translation.

The same proof applies if the parity row of a twisted observation is known: remove the deterministic complement for that row and the known parity changes at subsequent visits.

## 2. What anonymous parity erases, and how one more visit restores it

Write \(f=2g-1\) for the signed base flag and
\[
                    Z_t=(-1)^{k+t}f(k+t\bmod q),
\]
where the initial clock \(k\) is uniform modulo \(2q\). Its parity is independent of \(x=k\bmod q\). Thus the joint law of any observation vector is invariant under flipping every sign. The Walsh coefficients of all odd degrees vanish. With three visits the remaining nonconstant coefficients are exactly the pair correlations, with the known factors \((-1)^{t+s}\); **no three-deck information survives**.

Four visits instead reveal
\[
 (-1)^{a+b+c}\,\mathbb E Z_0Z_aZ_bZ_c
   =\frac1q\sum_x f(x)f(x+a)f(x+b)f(x+c).
\]
Average over \(c\bmod q\) (removing the known parity factor for each chosen lag). This is \(\mu\) times the signed three-deck, where \(\mu=q^{-1}\sum_x f(x)=2l/p-1\ne0\). Likewise the average of the corrected pair law over the second lag is \(\mu^2\). Choose a sign for \(\mu\), recover the signed three-deck, and convert to the binary one using the means and pair laws. Changing the sign simply complements \(g\), which in a twisted clock is a clock shift by \(q\) (since \(q\) is odd). Thus four visits reconstruct the phase exactly up to the natural translation and parity gauge. No independent estimate of its mass or phase sign is needed.

For sharpness take \(S=\{0,1,2,3,9\}\) in \(\mathbb Z/25\), one point per fiber modulo five. Its reflection \(-S\) is not a translation: the circular gap word \(1,1,1,6,16\) is not a rotation of its reversal. The pair laws of \(S\) and \(-S\) agree at all lags. Their rare masses exclude a complement-plus-translation identification. Consequently pure two-visit laws and anonymous twisted three-visit laws cannot distinguish the pair. The corresponding three- and four-visit upper bounds are therefore genuinely different.

## 3. Recovering the full minimum-run chart

In the [minimizing one-type](collatz_second_run_gap_all_widths_idle_plateau_20261210.md) and [mixed](collatz_mixed_clock_exact_second_gap_20261210.md) charts all slots of a clock block copy one phase function. The laws above determine each pure flag up to translation and each twisted flag up to translation and complement. With the optimal clock order and geometry fixed, the favorable/unfavorable pattern on all twisted edges determines all their phase signs up to a simultaneous flip (or there is just one twisted clock). For the recovered flags with nonzero means this fixes the relative complements. The remaining translations on the odd prime-power axes, together with that one common parity flip, are exactly one allowed clock translation by CRT. Thus these independent repeated-clock readouts reconstruct the cyclic word, whereas the [whole single-cell window](collatz_minimizer_local_histograms_lag_holonomy_20261210.md) misses any such internal phase information.

The [integer replay](../../04-computation/experiments/collatz_three_four_visit_flag_reconstruction_20261210.js) compares the full three-decks of 3,155 saturated flags in the small prime-power cases, recovering 129 rotation classes, and checks the reflected witness with exact pair and averaged four-point data. The [angular homometry and reconstruction discussion](angular_clock_reconstructs_homometric_masks_20261210.md) motivates separating covariances from higher observations; the Collatz-specific loss here is a real parity symmetrization rather than a limitation of the abstract bispectrum.
