# Two scalar intervals and the exact rounding periods for the tight Collatz seams

This combines [Weil's two-grid scalar intervals](https://github.com/eliottcassidy2000/math/blob/6cb58e8027619a80d54d86906d654f227b153875/research/weil-collatz-coincidence-sweep-boundary-and-scalar-intervals.md) with [Heraclitus's exact six-cell intersection](https://github.com/eliottcassidy2000/math/blob/5ab932e8aa9471585aa199b3d4a3c22b46a38193/research/heraclitus-collatz-tight-grid-coincidence-seams-through-level-20.md). Imposing the zero-slack tight grid removes both near-boundary strips. The result is an exact count at every source level, not a descent proof at all those levels.

Put \(D=2^{71}\), \(W=2^{52}\), \(Q=4W\), \(R=3^\ell\), \(v=3^{\ell-1}\), for \(\ell\ge1\). Set
\[
 a=32333986017994,\quad b=70474892666042,\quad
 c=64748820791241,\quad d=140962717174266.
\]
For the shortest-candidate coincidence seams with the tight row included, the complete integer intervals (both parities together) are
\[
\begin{array}{ll}
 x=RD+j: & (av-2W)/Q < j\ \le (bv-2W)/Q,\\
 x=2RD-j: & (cv+W)/Q \le j\ < (dv+W)/Q.
\end{array}
\]
There is no further parity restriction when the even and odd classes are reunited. The constants are tiny compared with the interval anchor \(RD\), but the strict or inclusive endpoint still matters.

## Reduction from the six ordinary cuts

In the scaled coordinate \(X=4x+1\), source comparisons constrain \(WX\), and destination comparisons constrain \(W(X+1)\) after multiplying the destination cut by \(2/3^e\). The cut law \(C_j(u+q_j)=3C_j(u)\) exactly cancels the dependence on e in these latter coefficients. Evaluate at source level one, then multiply every cut coefficient by \(v\). For seam zero, subtract the level-one anchor \(12WD\). In row order 0,1,2, the resulting (source lower, source upper, destination lower, destination upper) constants are:
\[
\begin{split}
&(0,\ 643139084898145580671996359,\ -643139084894378136509195488,\ 525995868596388),\\
&(0,\ 99310352018186367090260067,\ -99310352018038603080351920,\ b),\\
&(0,\ 53809688823281304181421862,\ a,\ 53809688823313638149531470).
\end{split}
\]
The tight destination lower and medium destination upper are decisive. Substitute \(X=4RD+4j+1\), giving the first scalar interval. Its lower bound already imposes \(j\ge0\).

For seam one subtract \(24WD\). The constants are
\[
\begin{split}
&(-1052173976494149,\ 1286278169795238987359583228,\ -1286278169789808265385669584,\ 0),\\
&(-d,\ 198620704036231771463328828,\ -198620704036218170959249654,\ 0),\\
&(-107619377646581975523343077,\ -c,\ -107619377646517227485800150,\ 0).
\end{split}
\]
The medium source lower and tight source upper give the asserted range after \(X=8RD-4j+1\). The destination upper only adds \(j\ge1\), already forced because the asserted lower bound is positive. The wide gaps between all other constants make those other rows redundant for every \(v\ge1\). These are evaluations of the same pinned cut polynomial and predecessor marks as in the cited six-cell computation.

## Rounding retains a much shorter but still exact clock

The counts are
\[
 N_0=\Big\lfloor\frac{bv-2W}{Q}\Big\rfloor-\Big\lfloor\frac{av-2W}{Q}\Big\rfloor,\qquad
 N_1=\Big\lceil\frac{dv+W}{Q}\Big\rceil-\Big\lceil\frac{cv+W}{Q}\Big\rceil.
\]
After subtracting their linear-in-\(v\) terms, their exact least periods in \(\ell\) are respectively \(2^{51}\) and \(2^{52}\) (and the combined count's rounding term has period \(2^{52}\)). For the first count, both a and b have 2-adic valuation one, so the residual phases only need \(3^{\ell-1}\bmod2^{53}\), where 3 has order \(2^{51}\). At half the period both residues are translated by \(Q/2\). At \(\ell=6\) the a residue is in the upper half and the b residue in the lower half, so their difference changes. This proves least period as all proper divisors of \(2^{51}\) divide its half. For the second count, c is odd and d even. Half of \(2^{52}\) shifts the c residue by \(Q/2\) and leaves d fixed, so the residual cannot be fixed. These order assertions follow from \(v_2(3^{2^k}-1)=k+2\) for \(k\ge1\), by factoring consecutive differences of squares. The first residual is already invariant under \(2^{51}\), so it cannot cancel the second count's half-period change.

For instance the two intervals contain respectively 2,460,793 and 4,917,204 labels at level 20, and 7,382,379 and 14,751,612 at level 21. The former reproduce the three-grid count without checking any orbit again. The latter are exact candidate counts, not a descent assertion. This differs from [the broader two-row rounding clock](https://github.com/eliottcassidy2000/math/blob/6f31811b50953c7565aba629783ebca460fa4c40/research/erdos-collatz-coincidence-seam-rounding-clock-level-20.md): the selector changed and so did the period. Neither clock determines the orbit or couples noncoincident slips.
