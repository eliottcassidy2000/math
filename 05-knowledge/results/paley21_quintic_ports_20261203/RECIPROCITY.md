# How quintic reciprocity excludes the four-block colors

Let \(K=\mathbb Q(\zeta_5)\), \(u=\varphi^2\), and \(M=K(u^{1/5})\). For eligible rational primes \(p\equiv1\pmod 5\), write \(a(p)=4\) for complete splitting and \(-1\) for a nonidentity translation. Fixing the five labels can distinguish the four translations. The two-valued trace only uses whether the translation is zero. The [conductor and induction theorem](../golden_quintic_recursive_colors_20261203/HECKE-BRIDGE.md) identifies the full ray group modulo \((5)\) with \(C_5\) and the golden augmentation function with the entire Hecke function of any nontrivial character of that group. All four nontrivial choices have the same rational-prime traces. The [Fibonacci test](../golden_colors_quintic_euler_20261203/PRIME_PHASE.md) reads the same bit as \(p\mid F_{(p-1)/5}\). [Global Artin reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**PROVED.** Every member of the previous [four-block family](../prime_transport_fifth_repair_20261203/SYNTHETIC.md) fails this fixed-conductor constraint. Its formal Euler product would have a fractional logarithmic-derivative residue at \(s=1/2\). For memory exponent \(0\le\mu<3/10\) we obtain a quantitative separation. If \(\mathcal D\) is the set of eligible primes where the altered four-block assignment differs from the genuine one and \(\beta_*\) is the supremum of the real parts of the genuine nontrivial zeros, then
\[
 \inf\Big\{\sigma:\sum_{p\in\mathcal D}(\log p)p^{-\sigma}<\infty\Big\}
        \ \ge\ \max(\beta_*,4/5-\mu).
\]
In particular at \(\mu=1/10\), for every \(\epsilon>0\), the number of wrong bits through \(X\) exceeds \(X^{7/10-\epsilon}\) for arbitrarily large \(X\). The count concerns mismatch locations, regardless of sign. It provides no bound on the genuine signed prefix.

## A concrete failure in the modified record

In the original finite example on \((12^5,13^5]\), with five letters and incoming counters, the four-block edit changes the bit at 250031 from nonsplit to split. Yet
\[
 \mathrm N_{K/\mathbb Q}(8-\zeta+10\zeta^2-16\zeta^3)=250031.
\]
With \(t=\zeta-1\), the generator reduces modulo 5 to \(1+t+2t^2+4t^3\). The sum of the coefficients of \(t,t^2,t^3\) in its truncated logarithm is 4 modulo 5, giving a nontrivial ray class in every allowed gauge. Independently \(F_{50006}\equiv84729\pmod{250031}\). The two models have identical endpoint record histograms. Of the 2,421 eligible primes in this cell, the reference coloring misidentifies 792 and the modified one 784. The independently factored positive control at 248981 has ray exponent and Fibonacci residue both zero. Run [reciprocity_check.py](reciprocity_check.py) with Python-FLINT using \(\texttt{python3 -B reciprocity_check.py}\).

## Analytic consequence of the three canceled moments

Let \(P_c(s)=\sum_{p\equiv1(5)}c(p)(\log p)p^{-s}\) for any specified trace assignment, initially for \(\Re s>1\). Let \(c\) be an unmodified four-block assignment, with memory exponent \(0\le\mu<4/5\). Write \(v(p)\) for its pre-rounding real weight. These weights are supported on one record per cell, with constant weight on each of its four groups. Their three vanishing moments are against \(1,\log p,(\log p)/p\). The error after rounding has bounded prefix sum on each of the two ordered prime lists in each cell.

**PROVED.** Grouping completed cells continues \(P_c\) holomorphically to
\[
             \Re s>\max(1/5,2/5-\mu).
\]
Indeed consider a cell beginning at \(a\asymp X\). Put \(y=\log p,Y=\log a\), so \(|y-Y|\ll X^{-1/5}\). Approximate \(f_s(y)=y e^{-sy}\) by a linear combination of \(1,y,y e^{-y}\) matching value and first two derivatives at \(Y\). The coefficient of \(y e^{-y}\) is \(e^{(1-s)Y}(s^2Y-2s)/(Y-2)\). The third derivative of the difference throughout the interval is \(O_{\mathcal K}(X^{-\Re s}\log X)\), uniformly for \(s\) in compact \(\mathcal K\). Taylor's formula gives an error per active prime \(O_{\mathcal K}(X^{-\Re s-3/5}\log X)\), and the matching quadratic jet contributes zero by the three moments. Same-record prime spacing \(\gg X^\mu\) bounds the number of active primes in the dyadic band by \(O(X^{1-\mu}+X^{1/5})\). Partial summation of the bounded rounding prefixes costs \(O_{\mathcal K}(X^{-\Re s}\log X)\) on each of the \(O(X^{1/5})\) cells. Summing the dyadic estimates establishes the stated continuation. The reference weights have vanishing pre-rounding part and satisfy the same conclusion.

Define \(P_r^{\rm AP}(w)=\sum_{p\equiv r(5)}(\log p)p^{-w}\). With all local power traces imposed, the complete negative logarithmic derivative of the formal Euler product is
\[
 H_c(s)=P_c(s)+P_c(2s)+4P_4^{\rm AP}(2s)+U_{\ge3}(s),
 \qquad U_{\ge3}\text{ holomorphic for }\Re s>1/3 .
\]
The eligible square trace equals its first trace, and among the other unramified primes only residue 4 has nonzero square trace. By Dirichlet character orthogonality, nonvanishing on the one-line and the absolutely convergent prime powers of order at least two near that line, each \(P_r^{\rm AP}(w)\) is locally holomorphic at \(1+it\), except for a pole of residue \(1/4\) at 1. Thus \(H_c\) is holomorphic in \(\Re s>1/2\) and has residue **\(+1/2\)** at the real half. A negative logarithmic derivative of a meromorphic function has integer residues. This rules out the whole synthetic family. For the actual entire golden factor the [positive-kernel theorem](../golden_prime_seams_20261203/PRIME.md) gives nonvanishing at the center. Consequently the genuine prime series has residue **\(-1/2\)** there to cancel the square contribution.

This also gives a direct lower bound valid for every \(\mu\) in the construction. If the positive mismatch series converges at a sequence of real exponents decreasing to \(1/2\), its fivefold value bounds \(|P_c(\sigma)-P_a(\sigma)|\) by continuation from \(\Re s>1\). Otherwise it is infinite throughout a right neighborhood of the half. The residue difference gives
\[
 \liminf_{\sigma\downarrow1/2}
 (\sigma-1/2)\sum_{p\in\mathcal D}(\log p)p^{-\sigma}\ge1/10 .
\]
Partial summation implies \(\limsup_{X\to\infty}X^{-1/2}\sum_{p\in\mathcal D,\ p\le X}\log p\ge1/5\).

## How many bits must change

Write \(d=4/5-\mu>1/2\) and \(d_{\mathcal D}\) for the positive mismatch abscissa. The fake and genuine full logarithmic derivatives differ by the mismatch first terms plus higher powers. The latter converge absolutely for \(\Re s>1/2\). Hence holomorphy of \(H_c\) forces \(\beta_*\le\max(1/2,d_{\mathcal D})\). Supposing \(d_{\mathcal D}<d\), choose \(\max(1/2,d_{\mathcal D})<\sigma<d\). The [genuine sorted transport abscissa](../growing_abc_prime_repair_20261203/TRANSPORT.md) gives finite true cost at \(\sigma\). At each cutoff the signed prefixes for the two assignments differ by at most \(5\pi_{\mathcal D}(t)\). Integrating this bound at \(\sigma\) changes the sorted cost by at most \(5\sum_{p\in\mathcal D}p^{-\sigma}<\infty\). This contradicts the computed abscissa \(d\) for the four-block coloring and proves the claimed separation. An eventual bound \(\pi_{\mathcal D}(X)\le X^{d-\epsilon}\) would imply an abscissa below \(d\) by partial summation.

## A hostile control that already has the correct central residue and any finite list of zeros

Select finitely many distinct positive ordinates \(\gamma\) and positive integer multiplicities \(m_\gamma\). At sufficiently large eligible primes use the additional prescribed trace
\[
 b(p)=p^{-1/2}\Big(-2-8\sum_\gamma m_\gamma\cos(\gamma\log p)\Big).
\]
Set it to zero below a fixed threshold chosen so \(|b(p)|\le1/4\) above the threshold. Use trace \(b(p)+v(p)/2\) on the four groups and \(b(p)\) elsewhere, then apply the original split-fraction rounding. All prescribed traces lie in \([-1,4]\). The matching reference assignment uses \(b(p)\) everywhere. The two versions still have equal endpoint histograms because all three moments of \(v\) vanish. Their prefix rounding errors are bounded on each of the same two lists per cell. At cell endpoints the full running floor has error at most one throughout.

For this control \(P_c(s)\) is the sum of a function holomorphic in the strip proved above and the new term
\[
 -2P_1^{\rm AP}(s+1/2)
 -4\sum_\gamma m_\gamma\big(P_1^{\rm AP}(s+1/2+i\gamma)+P_1^{\rm AP}(s+1/2-i\gamma)\big),
\]
up to an entire Dirichlet polynomial. In \(H_c\) the first term cancels the real residue \(+1/2\). The two translated terms give residues \(-m_\gamma\) at the selected conjugate pair. The artificial Euler function therefore has holomorphic nonvanishing continuation on \(\Re s>1/2\), and near each boundary point integrates to a holomorphic function with precisely the selected zeros and multiplicities on the line. This follows by locally integrating \(-H_c\), factoring out \((s-\rho)^{m_\gamma}\) at those points. Its behavior farther left, growth, and a Hecke functional equation are separate conditions.

The new trace changes the pre-rounding prime-log prefixes by \(O(\sqrt t)\) everywhere, by the bound \(|b(p)|\ll p^{-1/2}\) and partial summation of Chebyshev's prime estimate. The unperturbed component of the first-power fifth readings from \(v/2\) and the rounding has the old cell bounds. Prime powers of order two and higher are \(O(\sqrt t)\) in total. Hence these new normalized fifth readings are uniformly bounded. For the unweighted signed cuts the new deterministic tilt contributes \(O(\sqrt t)\). More explicitly, the full new signed prefix equals half the old four-block prefix plus \(\sum_{p\le t}b(p)+O(1)\): the full-cell null zeroth moments and the globally carried floor leave a bounded error at each endpoint, and only the current cell's two prefix errors are additional. The integral of the added absolute error converges for every \(\sigma>1/2\), so the crossing abscissa remains \(d\) when \(\mu<3/10\). The mismatch lower bound of the previous section applies without change to these spectrally calibrated examples.

This control can match any chosen finite subset of the genuine critical-line zeros, retain the correct prime-square bias, and pass the positive fifth-sample bound while having divergent transport at some \(\sigma>1/2\). Its local choices do not come from the fixed ray class field. An all-scale bound for the true colors in their actual norm order is still required to prove the [genuine fifth-power criterion](../prime_transport_fifth_repair_20261203/FIFTH.md).
