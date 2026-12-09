# The 24/25 prime-knot equivalence with the 1, −9 square row

**Result.** Let \(A_j(X)=\sum_{q\ {\rm prime}}(X-q^j)_+\log q\), \(W(X)=A_1(X)-9A_2(X)\), and \(F_W(X)=W(X)/X^2\). RH is equivalent to
\[
576 W(p)-625 W(24p/25)\ \ge 0
\qquad\text{for every sufficiently large prime }p .
\]
Under the [independently checked RH theorem](https://math.mit.edu/~drew/shortgrh/), the sign is strict. The proof below gives a \(25p^{3/2}\) lower bound beyond an explicit conservative cutoff. This is a weighted prime-power criterion, not a sign statement about the original prime area \(A_1\) at this dilation. The companion [archive map](rh_24_25_archive_context_map_20261209.md) records the typed connections and the search saturation test.

## 1. The twelve-clock origin and the forward margin

The [full log-zeta quotient](aliquot_220_820_log_zeta_twelve_clock_20261209.md)
\[
Z_*(s)=\zeta(s)\zeta(3s)^7/(\zeta(2s)^5\zeta(4s)^3)
\]
has prime-power von Mangoldt weights \(b(m)=1-10[2\mid m]+21[3\mid m]-12[4\mid m]\). Its exponent clock has mean \(1-10/2+21/3-12/4=0\) over period 12, but the first two rows are \(b(1)=1,b(2)=-9\). Truncating after those rows gives \(W\). Keeping the full clock changes it only by \(O(X^{4/3}\log^2(2X))\), by the elementary bound \(\theta(u)\le u\log u\), so the leading margin and the knot criterion apply to **both** versions. This is different from the [four finite log-derivative rows](aliquot_220_820_log_zeta_four_layers_20261209.md), where the square row is \(-10\) rather than \(-9\).

By the [integrated explicit formula](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=2), under RH
\[
F_W(X)=\frac12-X^{-1/2}\left(\frac{20}{3}
+\sum_\rho\frac{X^{i\Im\rho}}{\rho(\rho+1)}\right)+o(X^{-1/2}).
\]
The ordinary Mangoldt area includes the squares once; replacing their weight \(+1\) by \(-9\) removes ten square rows, each asymptotic to \((2/3)X^{3/2}\) before normalization. The absolute zero cost is bounded by \(C=2+\gamma_{\rm E}-\log(4\pi)<0.046192\).

For \(\lambda\ge25/24\), put \(r=\lambda^{-1/2}\le\sqrt{24}/5\). Then uniformly for such \(\lambda\),
\[
\sqrt X\,[F_W(\lambda X)-F_W(X)]
\ \ge\ \tfrac{20}{3}(1-r)-(1+r)C+o(1)
\ \ge\ 0.0432444\ldots+o(1).
\]
An explicit cutoff follows by the same elementary remainder comparison in the [five-four proof](rh_five_four_outgoing_knots_20261208/README.md#2-make-sufficiently-large-effective): a bound on the remainder after multiplication by \(\sqrt X\) is \(15X^{-1/2}+800X^{-1/4}\log^2(2X)+2X^{-1/6}\log^2(2X)\). The increase in the middle constant from 80 to 800 pays ten copies of the square approximation. All terms decrease for \(X\ge10^{60}\), and their sum is less than \(10^{-5}\) there. Thus \(F_W(\lambda X)-F_W(X)>0.043/\sqrt X\) on that range. At \(\lambda=25/24\), the integer-scaled knot expression is \(576p^2[F_W(p)-F_W(24p/25)]\), so it exceeds \(25p^{3/2}\) for \(p\ge(25/24)10^{60}\) in the truncated filter. The explicit cutoff is conservative. Alternatively, even square weight \(-6\) is enough for this absolute-zero argument: the margin becomes \(0.0028362\ldots\). Weight \(-5\) does not pass that crude bound; this is not a sharp cutoff for the true sign.

## 2. Why prime-only knots suffice without a short-interval prime theorem

There are extra positive slope jumps at **unscaled squares** \(q^2\), so exact concavity of the weighted difference between successive shifted *prime* knots would be false. The [inherited twelve-clock argument](aliquot_220_820_log_zeta_twelve_clock_20261209.md#3-the-surviving-square-row-gives-a-stronger-weighted-sign-window) handles the chord error via short prime gaps. Here one can avoid that input and recover the lower envelope sharply.

More generally let \(W=A_1+\sum_{j\ge2}b_jA_j\) for bounded real weights \(b_j\), and fix \(\lambda>1\). Define \(B_\lambda(X)=W(\lambda X)-\lambda^2W(X)\). Write \(B_\lambda=B_{\rm p}+E\), where \(B_{\rm p}=A_1(\lambda X)-\lambda^2A_1(X)\) is concave between consecutive shifted prime knots. Chebyshev gives \(E(X)=O(X^{3/2})\); the PNT gives the sharper
\[
E(X)=e X^{3/2}+o(X^{3/2}),\qquad e=\tfrac23 b_2(\lambda^{3/2}-\lambda^2).
\]
Fix consecutive knots \(u=p/\lambda\) and \(v=p_{\rm next}/\lambda\). Ordinary PNT gives \(v/u\to1\) (every fixed relative-length interval eventually contains primes). On \([u,v]\) the function \(eX^{3/2}\) differs from its endpoint chord by \(O(X^{3/2}((v-u)/X)^2)=o(X^{3/2})\), uniformly. The actual sidecar differs from that smooth comparison by \(o(X^{3/2})\) also at the endpoints. Hence
\[
B_\lambda(X)\ \ge\
\frac{v-X}{v-u}B_\lambda(u)+\frac{X-u}{v-u}B_\lambda(v)-o(X^{3/2}),
\]
and the normalized lower envelope satisfies the exact identity
\[
\liminf_{X\to\infty}\frac{B_\lambda(X)}{X^{3/2}}
=\liminf_{\substack{p\to\infty\\p\text{ prime}}}
   \frac{B_\lambda(p/\lambda)}{(p/\lambda)^{3/2}} .
\]
The reverse inequality is restriction to a subsequence. This transfer handles every bounded higher-row perturbation, not just \(-9\). In fact, for **equivalence alone**, the \(O(X^{3/2})\) sidecar and Bertrand's postulate suffice: pass the relaxed knot bound \(B_{\rm p}(u)\ge-O(u^{3/2})\) through its concave chord, then restore the sidecar. No estimates on shorter prime intervals are necessary.

For the converse, Mellin transformation with \(\int_1^\infty B_\lambda(X)X^{-s-2}dX\) gives, up to an entire bounded-interval term,
\[
\frac{\lambda^{s+1}-\lambda^2}{s(s+1)}
\left(L(s)+\sum_{j\ge2}b_j L(js)\right),
\quad L(s)=\sum_q(\log q)q^{-s}.
\]
In \(\Re s>1/2\) the higher rows are holomorphic, and the scale factor kills the real density pole at 1 but not a zero pole in \(1/2<\Re s<1\). There are no remaining real poles to the right of \(1/2\). If \(B_\lambda(X)\ge-KX^{3/2}\) eventually, then adding \(KX^{3/2}\) gives a nonnegative tail and adds only a boundary pole at \(s=1/2\). The [one-sided Landau argument](rh_prime_area_mobius_quartic_20261208.md#1-doubling-really-is-equivalent-to-rh) excludes all off-line poles. This proves RH from even the relaxed prime-knot lower bound. The square row makes the sign easier under RH, but cannot manufacture the unconditional lower bound.

## 3. The triangle is literally present in the knot coefficients

The two marked endpoints \(24p/25\) and \(p\) have area multipliers \(25^2\) and \(24^2\). For an input label \(t\) the integer-scaled signed contribution is
\[
K_p(t)=576(p-t)_+-625(24p/25-t)_+,
\]
so before the first cutoff it is \(49t-24p\), on the middle interval it is \(576(p-t)\), and after \(p\) it is zero. Then the knot statistic is \(\sum_q \log q\,[K_p(q)-9K_p(q^2)]\). The coefficient \(49=25^2-24^2=7^2\) is the third squared leg of \((7,24,25)\). In general a consecutive-leg triangle \((a,b,c=b+1)\) gives the first branch \(a^2t-bp\) at dilation \(c/b\).

This is the same **cardinality subtraction** in the old [balanced endpoint product](balanced_fibre_endpoint_extensions_20261020/BALANCED_DELETION_EXTENSIONS.md#6-the-users-625-and-576-have-a-literal-tournament-product-model): \(25^2\) component choices, \(24^2\) after forbidding one marked choice on each side, and a frontier of \(49\) removed choices. There it is a row-and-column deletion, not a diagonal deletion. Here it is a coefficient of the prime ramp, not a count of prime pairs; the common arithmetic does not transport positivity. The Gaussian rotation \((24+7i)/25=(4+3i)/(3+4i)\) is another exact view of the same triangle, not a complex rotation symmetry of the zero set. The normalized analytic square bias uses \(\sqrt{24/25}\), not \(24/25\).

## 4. A narrower follow-on from the archived norm 1201

The [Størmer/49 note](chanpak_stormer_ramanujan_20261118/README.md) kept \(\|(25,24)\|^2=1201\) as a separate norm from the ratio \(24/25\). Squaring the corresponding Gaussian parameter gives the next triangle \((49,1200,1201)\). The same *family of filters*, with a different square weight, gives an eventual sign at \(\lambda=1201/1200\) under RH. In detail choose \(W=A_1-100 A_2\). For head ordinates the chord costs at most \(h/|\rho+1|\), \(h=\log\lambda<1/1200\). From the [first 24 enclosed ordinates](rh_five_four_outgoing_knots_20261208/replay.py),
\[
\sum_{j\le24}\gamma_j^{-1}<0.54,\qquad
C-2\sum_{j\le24}(\gamma_j^2+1/4)^{-1}<0.013125 .
\]
Both bounds follow by substituting the lower or upper endpoint of each \(10^{-6}\)-enclosure. The total zero cost is below \(2(0.54)/1200+2(0.013125)=0.02715\). The square margin is \(\tfrac{202}{3}(1-\sqrt{1200/1201})>0.0280\). It follows that the normalized increment has lower margin exceeding \(0.00085/\sqrt X+o(X^{-1/2})\), and by §2 the sign is equivalent to RH at its shifted prime knots as well. This is not a claim that \(-9\) works at \(1201/1200\), or that norms of other Gaussian parameters prove zeta estimates.

More generally, retaining phases through height \(1/h\) and bounding the tail absolutely gives total zero cost \(O(h\log^2(2/h))\) for \(h=\log\lambda\downarrow0\). Indeed on the head use \(|1-e^{(\rho-1)h}|\le h|\rho-1|\) and the \(O(\log T)\) zero count per unit height; on the tail use \(|1-\lambda^{\rho-1}|\le2\). Since every unit of square weight adds \((2/3)(1-e^{-h/2})\asymp h\) in the main bias, a square weight of order \(\log^2(2/h)\) suffices for these conditional sign criteria as the dilation approaches one. It is not a continuous-monotonicity claim for one fixed filter.
