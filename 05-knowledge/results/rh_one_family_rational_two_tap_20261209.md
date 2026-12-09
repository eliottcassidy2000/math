# A two-tap 5/4 filter with one outgoing prime family

**PROVED:** the one-family arithmetic criterion and its converse; the positive margin and numerical cutoff using the independently verified ordinary RH theorem. **OPEN as a new method:** proving the one-sided inequality without that theorem. This is not a new proof for arbitrary automorphic \(L\)-functions.

## Inheritance and sidecars

Read the [three-family 2-by-2 filter](https://github.com/eliottcassidy2000/math/commit/7829d48b90), its [rational square-clock](https://github.com/eliottcassidy2000/math/commit/51590ca83f), and the [effective 5/4 error bound](rh_5_4_prime_knot_explicit_cutoff_20261208.md). The new idea is to put the two taps on **one marked dilation chain**, rather than the 4-by-5 rectangle. The [digit-power basin note](all_base_digit_powers_modular_mixing_and_basins_20261208.md) and [predecessor/phase work](https://github.com/eliottcassidy2000/math/commit/246ccb871f) distinguish a cycle eigenmode from convergence to a basin. The [divisor braid](arithmetic_braids_20260917_divisors.md), [supersingular sidecar](supersingular_divisor_shapes_qseries_20261022.md), and [p²qr/prime event ledger](https://github.com/eliottcassidy2000/math/commit/99181f1707) distinguish a count balance from a weighted, ordered sign. Those distinctions matter here.

## 1. Replace the rectangle by its one-chain analogue

Set \(r=5/4,\ z=\sqrt r\), \(P(X)=[A(rX)-r^2A(X)]/(rX)\), and
\[
 V_a(X)=\tfrac12[P(X)+aP(X/r)].
\]
For \(0<a\le z\) one has the exact real-space identity
\[
 2rX V_a(X)=A(rX)+(ar-r^2)A(X)-ar^3 A(X/r).
\]
Only \(A(rX)\) has a positive coefficient. The two-step chart \(X/r\to X\to rX\) has **one** outgoing prime family, \(X=p/r=4p/5\). Between its successive points the displayed read is concave; hence positivity at that one family implies the eventual sign on all real \(X\). Combinatorially the old 2-by-2 rectangle in the 4–5 chart has a two-cell chain and two singleton chains under \((-1,1)\). One outgoing site per chain gave three. We keep the two-cell chain, not a torus wraparound.

The Mellin multiplier relative to \(P\) is \((1+a r^{-s})/2\), up to any entire lower truncation term. Its zeros are on \(\Re s=\log a/\log r\le1/2\). Thus the one-family sign for each such fixed \(a>0\) independently forces RH by the same Landau argument as for the unfiltered sign: an off-critical pole cannot be removed, but there is no real singularity of the Mellin transform to its right. The restriction \(a\le z\) is meaningful: an approximate rational coefficient chosen on the other side could erase poles precisely in the half-plane to be tested.

## 2. The two-tap multiplier and a rational margin

On [verified ordinary RH](https://math.mit.edu/~drew/shortgrh/) set \(C=2+\gamma_E-\log(4\pi)<0.046192\). The constant bias in \(P(X)/\sqrt X\) is \(b_0=(2/3)(r-z)\), and the individual zero amplitude is at most \((r+z)/|\rho|^2\). The balanced choice \(a=z\) preserves the bias exactly and multiplies each critical-line amplitude by \(|\cos(\gamma\log r/2)|\). The first two ordinate enclosures inherited from the [two-ordinate replay](https://github.com/eliottcassidy2000/math/commit/38c8051d06) now give the stronger useful factors \(0.007\) and \(0.70\). In detail, \(0.22314355<\log r<0.22314356\), and after subtracting \(\pi/2\) the two arguments lie in \((0,0.0063)\) and \((0,0.774672)\), respectively. Use \(\sin t\le t\) for the first and the alternating upper Taylor polynomial \(t-t^3/6+t^5/120<0.70\) at the stated endpoint for the second. The remaining modes are bounded by full mass. Consequently, before finite-height errors,
\[
 \frac{V_z(X)}{\sqrt X}\ \ge\
 b_0-(r+z)\left[0.046192
 -\frac{0.993\cdot 2}{14.135^2+1/4}
 -\frac{0.30\cdot 2}{21.023^2+1/4}\right]>0.00531.
\]
At \(X\ge r\,10^{24}\) the [explicit sign cutoff note](rh_5_4_prime_knot_explicit_cutoff_20261208.md) gives an area-remainder error at most \(0.00013\) in normalized area at every height used. The cost for this average is at most \((r+z)0.00013<0.000308\). Also \(|P(Y)|/\sqrt Y<0.2\) there, by the unfiltered bias and full zero mass. Therefore rounding \(a\) **down** to \(19/17<z\) costs less than \(0.000035\) in the normalized response, since
\[
 |V_{19/17}(X)-V_z(X)|/\sqrt X\le(1-19/(17z))\,0.2/2 .
\]
In particular \(V_{19/17}(X)>0.0049\sqrt X\) for \(X\ge r\,10^{24}\). This advances the inherited \(0.003\sqrt X\) margin while reducing three outgoing families to one.

For this rational choice the sign at \(X=4p/5\) is exactly
\[
 1088 A(p)-180 A(4p/5)-2375 A(16p/25)>0.
\]
The exponent of a prime \(q\) in its product form is \(1088(p-q)_+-36(4p-5q)_+-95(16p-25q)_+\), an integer. The explicit proof applies when \(p\ge r^2\,10^{24}\). The ordinary, unfiltered \(5/4\) sign already has its separate cutoff in the earlier note.

## 3. What the nine digit states and three excess divisors contribute

For decimal digit squaring on positive integers, the nine periodic values are \(1\) and the eight-cycle \(4,16,37,58,89,145,42,20\). These are two cycles, not nine fixed values; \(0\) would add another fixed point if admitted. On the eight-cycle the shift has an antipodal Fourier mode with eigenvalue \(-1\); \(I+\text{shift}\) erases that mode while retaining the constant. The actual frequency of the first zeta ordinate under \(\log(5/4)\) is *near* this antipodal mode, not exactly on the digit cycle. The two-tap bound exploits the same exact polynomial \(1+u\) and keeps the constant square-prime bias. Because the height map has no cyclic return, its endpoint remains marked.

For distinct primes \(p,q,\ell\), the \(p^2q\ell\) balance \(F=U+S\) says precisely that there are as many proper nonsquarefree divisors as prime divisors. The former are \(p^2,p^2q,p^2\ell\), the latter \(p,q,\ell\). This is a three-site *count* with a deleted corner, like the outgoing count in the old board; it imposes no relation between their log-prime weights or between the signs of three readings. The exact integer weights above, rather than that count, constitute the new arithmetic target. An independent proof would have to control that signed product on the single marked family.
