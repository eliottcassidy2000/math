# Two spare fixed confirmation probes have three sharp horizon jumps

Continue [Euler's one-spare frontier](https://github.com/eliottcassidy2000/math/commit/f39c8b55214537ab5dbe5940b81bbb34ad67e47e) and [Hadamard's horizon lattice](https://github.com/eliottcassidy2000/math/commit/5f1cdcacdea2a8326f615a18fbb921ea7be2a410). Take \(r\ge3\) separated hits, \(k=r+2\) fixed probes, unit expiry rate, minimum spacing \(\delta>0\), horizon \(L\), \(s=e^{-\delta}\), and \(h=(r-1)\delta\). The optimal rare-event coefficient is
\[
  0\quad(L<h),\qquad
  s^{r-1}\bigl[1+\min(2,\lfloor (L-h)/\delta\rfloor)(1-s)\bigr]\quad(L\ge h).
\]
It jumps at \(h,h+\delta,h+2\delta\) and is constant between and beyond them. Both later jumps have size \(s^{r-1}(1-s)\). The difference from the four-probe **two-hit** case is a shared physical probe.

## Two-window bound for any \(r\le k<2r\)

Put \(b=k-r\). Take two eligible \(r\)-sets. If their spans are nested, retain the smaller. Otherwise write them as \([a,b_0],[c,d]\), with \(a<c,\ b_0<d\), lengths \(U,V\), and outer span \(W=d-a\). The physical sets share a probe \(x\) since \(k<2r\). Give \(x\) zero-based positions \(i,j\) on the two chains. Then \(m=i-j\le b\): only probes belonging exclusively to the first chain can increase that difference. With \(\alpha=U-h,\ \beta=V-h\), the first chain's prefix and second chain's suffix give
\[
 W=(x-a)+(d-x)=h+m\delta+\eta,\qquad 0\le\eta\le\alpha+\beta .
\]
Thus \(m\le M=\min(b,\lfloor(W-h)/\delta\rfloor)\) and \(\alpha+\beta\ge W-h-M\delta\). Use \(e^{-\alpha}+e^{-\beta}\le1+e^{-(\alpha+\beta)}\) to bound the union coefficient:
\[
 e^{-U}+e^{-V}-e^{-W}
 \le e^{-h}+(e^{M\delta}-1)e^{-W}
 \le e^{-h}(2-s^M).
\]
The bound is sharp for the union of two chosen windows on each horizon band: take two grid windows of length \(h\) displaced by \(M\delta\), using \(r+M\) probes. For \(M=0\) one window suffices. Overlap of geometric spans alone does not give the bound; the same named probe must belong to both chains.

## The fully populated family for any \(r\le k<2r\)

For each starting index keep only the window with earliest feasible end, then discard windows containing another. At most \(b+1\) remain. Equality forces starts \(0,\ldots,b\) and ends \(r-1,\ldots,r+b-1\): the two endpoint lists are separately strictly increasing and no end is earlier than \(r-1\). Each uses consecutive probes, so every physical gap is at least \(\delta\). Hence \(L\ge(k-1)\delta\).

For two windows the intersection event is that the pulse covers their hull. When adding a new window, its intersection with the previous union is just its intersection with its immediate predecessor; all the corresponding intersections with earlier windows are subsets. The union coefficient is therefore the sum of individual spanning exponentials minus the sum of adjacent hull exponentials.

The fully populated windows share a probe, since \(b\le r-1\). For any fixed physical gap, the windows covering it form a prefix, suffix, or the entire list. Adjacent hulls covering the gap are exactly adjacent pairs with a gap-covering member, since adjacent windows overlap. Assign each such hull injectively to its left member for a prefix, or right member for a suffix (either for the full list). The hull is strictly longer than that member. On differentiating the union coefficient in this gap, each positive derivative from a hull subtraction is dominated by the negative derivative of its assigned window. Thus all gaps should be reduced to \(\delta\). The optimum for this full family is \(s^{r-1}[(b+1)-bs]\).

## Close the two-spare case

At most three windows survive here. Before \(h+2\delta\) at most two survive; their bound gives \(s^{r-1}\) up to \(h+\delta\) and \(s^{r-1}(2-s)\) thereafter. Both are attained by the corresponding initial grid. At and above \(h+2\delta\), the full grid attains \(s^{r-1}(3-2s)\); even two arbitrary windows can give at most \(s^{r-1}(2-s^2)\), smaller by \(s^{r-1}(1-s)^2\). For higher rare-square layers the same physical horizons hold: use the established layer prefactor and replace \(s\) by \(e^{-j\delta}\) at expiry rate \(j\).

The [Collatz first-hit marks](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggest keeping both chain positions at one common site; [Schläfli page closure](https://github.com/eliottcassidy2000/math/commit/b22348a81224148955dcaf12e535776fbb1dbbd2) suggests tracking actual pair intersections; and the [wired tensor square/hexagon comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests charging both slack amounts to a common cut. This is a limiting rare-square scheduling result, not a pointwise Erdős #935 bound.
