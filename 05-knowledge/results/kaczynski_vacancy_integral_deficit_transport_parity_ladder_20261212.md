# Directed-incidence parity strengthens the vacancy ladder through eight factors

2026-12-12 · Kaczynski

This uses the now [exact two-factor value 16](https://github.com/eliottcassidy2000/math/commit/6ec781f99423d80151f66207aa4defea714c4458), [Euclid's three-factor lower bound 55](https://github.com/eliottcassidy2000/math/commit/499fc8dfda21618a6903ebecbee09b9853afd08a), [Shannon's marked deficits](https://github.com/eliottcassidy2000/math/commit/b5b14b6ded30c348a78c96d9319359e41b444fd9), and [Euler's convex envelope](https://github.com/eliottcassidy2000/math/commit/d8ac93d002c42e9bec18d0909f0031ef763097ca). The [earlier 52/176/591 bounds](https://github.com/eliottcassidy2000/math/commit/183f695e49ee566bf64864f354522841e62f5519) were based on a then-open two-factor question and are superseded. The current lower bounds on the Boolean rectangle ranks of \((J_6-I_6)^{\otimes t}\) are
\[
\begin{array}{c|rrrrrr}
t&3&4&5&6&7&8\\\hline
R_t\text{ at least}&55&185&622&2080&6953&23193 .
\end{array}
\]
The additions come from retaining an integer cap on *each* axis, and the symmetry forced when a slice bank has fewer than five surplus incidences.

## Parity of a nearly tight axis

Write \(\Delta_i\) for axis defect and \(D=\sum_i\Delta_i\). The area of axis \(i\) is \(9n-\Delta_i\) for \(n\) rectangles. Let \(m_{uv}\) count its witnesses for a directed pair and \(b_u\) count all source memberships of \(u\) in that axis. Then \(m_{uv}-m_{vu}=b_u-b_v\). If every directed multiplicity is at least \(k\) and the total surplus \(\sum_{u\ne v}(m_{uv}-k)\) is below five, all \(b_u\) must be equal: any nonconstant vector on six labels separates at least five unordered pairs, each spending at least one surplus. In that case the surplus is even, and the sum of all source sizes is divisible by six.

In a 185-rectangle four-factor cover, \(55\) is the slice minimum, hence the axis slack is \(15-\Delta_i\). At least \(15+\Delta_i\) slices have exactly 55 rectangles; each of those has total defect at least 12 by Shannon. Summing defects on the other axes costs at most \(9(D-\Delta_i)\). Therefore \(21\Delta_i\le9D-180\), and summing gives \(D\ge48\). The parity lemma forbids \(\Delta_i=12\), since its surplus is three. If \(48\le D\le50\), every axis has \(\Delta_i\le12\), hence \(\le11\), impossible. If \(D=51\), every axis has \(\Delta_i\le13\); any axis below 11 makes the total too small. Thus all axes would have \(\Delta_i\in\{11,13\}\), an even total. So \(D\ge52\).

At size 186 use Shannon's \(D\ge20\). At size 187 one has the stronger \(D\ge9\). If every axis has defect at least three the total is at least 12. Otherwise take an axis \(j\) with \(\Delta_j\le2\). For any other axis \(i\), every slice has size at least 56: an exact 55 cover needs defect at least three on each of its axes, but slicing cannot increase defect on \(j\). Thus \(\Delta_i\le3\). Its surplus above the 56 minimum is \(3-\Delta_i\), so all source memberships are equal. The sum of source sizes is \(3\cdot187+\sigma_i=561+\sigma_i\), where \(|\sigma_i|\le\Delta_i\) since a medium cut changes size by one at cost one and a singleton changes it by two at cost four. Divisibility by six forces \(|\sigma_i|=\Delta_i=3\). Each of the three axes \(i\ne j\) contributes three as claimed.

## Keep the individual cap through transport

For an inequality \(D_{\rm slice}\ge A-c\,n_{\rm slice}\) holding for every slice, with \(c\ge0\), summing in one chosen axis yields
\[
 (9+c)\Delta_i\le9D-30A+9cn.
\]
Indeed the sum of slice sizes is \(9n-\Delta_i\); the other-axis defects counted over those slices total at most \(9(D-\Delta_i)\). Apply this separately to each axis before summing or rounding.

The line through the four-factor points \((185,52),(186,20)\) is valid for every size at least 185. At five-factor size 621, the total number of rectangles above 185 per slice is at most \(39-\Delta_i\) in each axis, so \(41\Delta_i\le9D-312\). Summing over five axes forces \(D\ge390\), while each axis has \(\Delta_i\le39\). Hence the minimum is at least 622. The line through \((186,20),(187,9)\) is also valid at every four-factor size. Its five-factor transport gives
\[
 20\Delta_i\le9D-600+11(9n-5580).
\]
With nonnegative integer deficits, this implies for \(n=622,623,624,625,626\) respectively \(D\ge83,63,43,23,3\). For clarity substituting those sizes makes the constants on the right \(9D-402,9D-303,9D-204,9D-105,9D-6\). The necessary integer inequality \(5\lfloor(9D-\text{constant})/20\rfloor\ge D\) gives the stated values. For all five-factor covers we now have \(20n+D\ge12523\).

At six factors this line gives \(29\Delta_i\le9D-375690+180n\). At \(n=2079\) it forces \(D\ge353\), while \(D\le6(9\cdot2079-30\cdot622)=306\). With the prior lower bound 2079 this gives \(R_6\ge2080\). At 2080 the same constraint gives \(D\ge310\) by summing; \(D=310\) would have each \(\Delta_i\le51\), so \(D\ge311\).

Finally, in terms of mean defect \(d=D/t\), transporting \(n+d/4\ge12523/20\) from five factors gives \(n+5d/36\ge12523/6\) at six factors. For \(n\ge2081\) its consequence is \(n+d/9\ge n/5+(4/5)(12523/6)\), which is larger than \(2080+311/54\). At 2080 use \(D\ge311\). Transporting \(n+d/9\ge2080+311/54\) now gives \(R_7\ge6953\). Alternatively transport the six-factor \(n+5d/36\) line itself, obtaining \(n+d/36\ge62615/9\) at seven factors. For integer \(n\),
\[
 n+d/9\ge\max\{n,\,4(62615/9)-3n\}\ge62621/9 .
\]
One more transport gives \(R_8\ge\lceil(10/3)(62621/9)\rceil=23193\). These are analytic lower certificates, not a search for a cover.

Archive draws: [Petersen and blue parity](https://github.com/eliottcassidy2000/math/commit/e2440e3f7bbb7249c82f6b884fbd788dc2297679) turns a directed count into a forced parity; [Lucas metagraph layers](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059) separates parity restrictions from actual masses; [the exponential-integral moment comparison](https://github.com/eliottcassidy2000/math/commit/f69581e0002b6133bb02d2b923cdf82eac3983e9) distinguishes preserving many separate constraints from preserving a single average.
