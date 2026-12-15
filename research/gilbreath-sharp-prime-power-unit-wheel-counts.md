# Exact unit-wheel counts at sharp prime-power width

Combine the [sharp third-fold \(p^k\) chains](https://github.com/eliottcassidy2000/math/blob/788f56ebfc50d185fc03c2d2838ca555e4e5fc19/research/gilbreath-third-fold-sharp-prime-power-torsion-width.md) with the [one-tent cubic unit count](https://github.com/eliottcassidy2000/math/blob/a92882b24b76acc65a64cf46785a33d2572b6a7f/research/nemenyi_gilbreath_width_sharp_torsion_unit_wheel_cubic_counts.md). For odd \(p\), \(k\ge2\), take the width-optimal chain with every arm exponent one. The complete unit wheel on this chamber already has false positives at modulus \(p\) itself. In fact its counts are exact at every precision \(p^a\).

Let \(S,R\) be the saturated and raw counts *modulo \(p\)*, respectively. For \(p\ge5\), put \(\mu=(p-\chi(-3))/3\) with \(\chi\) the quadratic character. Then
\[
 S=(p-1)(\mu+1),\quad R=(p-1)(\mu+1)^2.
\]
For \(p=3\), \(S=4\) and \(R=8\). For every \(a\ge1\) the full counts are
\[
 N_{\rm sat}(a)=p^{3(a-1)}S,\qquad
 N_{\rm raw}(a)=
 \begin{cases}
 p^{4(a-1)}R,&a\le k,\\
 p^{3(a-1)+k}S,&a>k.
 \end{cases}
\]
In particular the modulus-\(p\) counts are independent of \(k\). From precision \(p^{k+1}\) on, the first-digit projections agree but there are exactly \(p^k\) raw lifts for every saturated lift count.

## Why the deeper chain has the same first-digit test

The independent parameters after unit eliminations are the outer magnitudes \(A,B\), the first half-gap \(H\), and the first prime label \(r\). Propagation toward the central row multiplies by \(p\) at every arm step, so the only leftover raw tie is \(p^k(A-B)=0\). Saturation replaces it by \(A=B\). Modulo \(p\), all inner second-fold magnitudes vanish, and the outer columns contribute precisely \(p\) equal increments \(A\) at the left and \(p\) equal decrements \(B\) at the right (on the first-fold row).

After the first ramp, the first-fold entry is again zero mod \(p\), and the half-gap is back to \(H\) because the sum of one full \(p\)-step ramp is zero mod \(p\) for odd \(p\). For \(k\ge2\) the middle has at least \(p\) steps with zero second-fold increment, hence constant half-gap \(H\). If \(H\ne0\bmod p\), the prime-label arithmetic progression of step \(2H\) hits zero. Thus **the full wheel forces \(H=0\bmod p\)**; this is not an imposed slice.

For \(p\ge5\), with \(H=0\), the first ramp has label values \(r+(A/3)(y^3-y)\) over \(y\in\mathbb F_p\), and the raw label returns to \(r\) before the long middle. The last ramp gives \(r-(B/3)(y^3-y)\). The one-tent cubic count gives the same set of \(\mu+1\) choices (including zero) for each of \(A,B\) at any nonzero \(r\). The minus sign makes no difference by oddness of the cubic. This proves \(R,S\). For \(p=3\), do not divide the cubic by 3 in the field. Directly summing the first ramp's half-gaps gives prime-label set \(\{r,r+2A\}\), and the second appends \(r+2A-2B\). Choosing these three labels nonzero gives \(2^3\) independent choices, and \(A=B\) identifies the first and last, giving \(2^2\).

## Higher digits

Units test only the first digits; \(H\) therefore has \(p^{a-1}\) possibilities. In the saturated wheel \(B=A\), and \(r,A\) each have \(p^{a-1}\) lifts per good first digit. In the raw wheel with \(a\le k\), the closing row is automatic, and all four parameters lift independently. For \(a>k\), the row gives \(B=A\bmod p^{a-k}\), so the first digits agree, with exactly \(p^k\) high choices of \(B\) for each \(A\). This proves the counts. For example, \(p=3,k=2,a=2\) yields **648 raw versus 108 saturated** unit words. The [replay](gilbreath-sharp-prime-power-unit-wheel-replay.js) checks the zero-\(H\) slice at several widths and precisions; accounting for the free higher digits of \(H\) gives the full count above.

At \(p=2\), read half-gaps modulo \(2^a\), and read the first raw label modulo \(2^{a+1}\) with odd first label. The raw label path is automatically odd throughout. The corresponding width-optimal arms again leave \(2^k(A-B)=0\); the full counts are \(2^{3a+\min(k,a)}\) and \(2^{3a}\), including the free \(H\).

All claims concern the chamber specified through fold three. Rejecting an alias is an integral equality obstruction, not an assertion about any new consecutive-prime occurrence.
