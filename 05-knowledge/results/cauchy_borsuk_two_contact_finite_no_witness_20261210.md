# Five colors for all finite two-contact tetrahedral sets, without an apex witness

**Theorem.** Let \(d\ge4\), and let a diameter-one set \(X\subset\mathbb R^d\) contain the \(d\) vertices of a unit regular \((d-1)\)-simplex. Suppose every point of \(X\) is at distance one from at least \(d-2\) of these anchors. The diameter graph is \((d+1)\)-colorable. Consequently **every finite such \(X\)** has a partition into \(d+1\) parts of diameter strictly less than one, with no apex-witness or mass-window hypothesis. The same strict-diameter conclusion holds for compact \(X\) if its anchors are isolated in \(X\).

For \(d=4\), this handles the whole finite tetrahedral two-contact problem discussed in [Shannon's near-apex result](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d) and the later [punctured-cap bound](https://github.com/eliottcassidy2000/math/commit/b481bfe55ee3ce153e8a21d57fa8b1623adfa0cf). For compact sets with accumulating anchors, pointwise strict coloring by itself does not give strictly smaller diameters. That case, and unrestricted [four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four), are not claimed.

## Geometry of one and two missed contacts

Place the anchor simplex in the hyperplane of normal height zero, centered at the origin. Write the deficit vector as \(\delta_i=1-|x-v_i|^2\), its mass as \(s=\sum_i\delta_i\), and the signed normal height as \(z\). For a second point use \(\epsilon,t,w\). The standard simplex-frame computation gives
\[
 |x-y|^2=1+\frac{(1-s)(1-t)}d-\delta\cdot\epsilon-2zw,\qquad
 z^2=\frac{d+1-2s+s^2}{2d}-\frac{\|\delta\|^2}{2}.
\]
Indeed \(\sum_i v_i=0\), \(\|v_i\|^2=(d-1)/(2d)\), and \(\sum_i v_iv_i^\top=\tfrac12 I\) on the hyperplane. Then \(\langle x,v_i\rangle=(\delta_i-s/d)/2\) and \(\|x\|^2=(d+1-2s)/(2d)\).

Call \(s\le1\) low and \(s>1\) high. Nonanchor singletons (points with just one positive deficit) have \(s<1\), since a deficit of 1 means the point is the corresponding anchor. For \(s<1\),
\[
 z^2\ge (1-s)(d+1+(d-1)s)/(2d)>0 .
\]
For \(s=1\), a nonanchor has two positive deficits and \(z^2\) is their product. Thus any nonanchor of zero normal height is high and has a two-point support.

The following strict inequalities will be used for nonanchors:

1. Two low points of the same strict sign have distance \(<1\). For \(s,t<1\), the height bound gives \(2|zw|\ge(d+1)\sqrt{(1-s)(1-t)}/d>(1-s)(1-t)/d\). If one mass equals 1, both heights still are nonzero. Low and high points on this same strict sign are also at distance \(<1\): their mass term is nonpositive and their height term is strictly negative.
2. High points on the same weak sign with a shared support index have distance \(<1\). Both positive deficits at a high point are at least its mass minus 1, so their dot product is at least \((s-1)(t-1)\), strictly beating the positive mass term. More generally any two nonanchors of the same weak sign that share a support index have distance \(<1\). The only extra boundary case is a low point of mass exactly 1 against a zero-height high point, and the shared positive coordinate makes its dot product positive.
3. Opposite strict signs cannot carry disjoint low supports, since the two height terms now make the distance strictly above 1. In particular, **at least one strict sign uses at most one site as the support of any singleton**. If one sign has singleton supports on two different sites, the other has none.
4. An opposite-sign high point of support \(S\) hits the support of every point with \(s\ge1\) on the other strict sign. Otherwise the dot product vanishes and the mass term is nonnegative, while the opposite strict heights strictly increase the distance above 1.

## The two palettes and the one unanchored color

First suppose no point has mass zero. If one strict sign has no high point, put that entire nonanchor sign in one class by item 1. Assign every point from the other weak sign to a site of positive deficit, using the \(d\) anchor colors. Item 2 and the deficit to the assigned anchor show these are valid classes.

Now suppose both strict signs have high points. Choose the sign with at most one singleton-support site to use the \((d-1)\)-site palette, and call it the minus sign. The other, plus, will use two colors. Put zero-height nonanchors on the minus sign. Pick a strict minus high point and let \(S=\{i,j\}\) be its support. Choose \(j\in S\) which is *not* a minus-singleton site, possible by item 3, and call the other site \(i\).

* On plus high points, allow the two sites \(i,j\); item 4 ensures a positive deficit at one. Put **all** plus low points in the plus-\(i\) color, without testing their supports. This color has no anchor. Item 1 controls the low part and its interaction with the high part, and item 2 controls two high points in the same site.
* On the minus sign, allow the \(d-1\) sites other than \(j\). Every nonanchor has an available positive deficit: a two-point support cannot be contained in \(\{j\}\), and no minus-singleton uses \(j\). Item 2 controls each site color.
* Attach \(v_j\) to plus-\(j\), and attach each other anchor to its own minus site. Every assigned point in an anchored class has positive deficit at its anchor. The duplicate site \(i\) is precisely the extra, unanchored class that can absorb the entire low plus side.

There are \(2+(d-1)=d+1\) colors, and every within-color distance is strictly less than 1. Finiteness then gives strict smaller diameters.

If a mass-zero point exists, it is a simplex apex with height \(Z=\sqrt{(d+1)/(2d)}\); orient it positively. All points with \(s\le1/2\) have positive height by the distance constraint to it and form a cap. Color outside the cap by largest deficit. Two same-site points have \(\delta\cdot\epsilon\ge st/4\ge st/d\), since each largest entry carries at least half its mass. Same-sign pairs are strict (the boundary \(s+t=1\) is controlled by the height term). For a negative point of mass \(t\), \(2Z|w|\le(t-1)/d\) by the apex constraint; hence an opposite-sign pair in one site has squared distance at most \(1-s/d<1\). This gives the same number of parts and a uniform gap.

## Compactness when the anchors are isolated

Remove the anchors to obtain a compact nonanchor set \(Y\). In the no-high case above, the low strict sign is compact: its closure could reach height zero only at a nonanchor of \(s\le1\), which is impossible. The other weak sign is compact, and a largest-deficit rule can be represented by closed sets, with overlaps permitted. Attach each anchor as above.

In the two-palette case, approximate the signed partition by leaving \(z\ge\eta\) in the two-color scheme and placing \(z\le\eta\) in the \((d-1)\)-color scheme, for small positive \(\eta\), with \(z>0\) the two-color side. For the latter scheme choose a largest available deficit. On \(Y\cap\{z\le0\}\), the maximum available deficit has a positive minimum, since a zero-height nonanchor has two-point support and \(j\) was not a minus-singleton site. By compactness this positive minimum persists, possibly reduced, for small \(\eta>0\).

All same-site pairs on \(z\le0\) are strict. Any limit of potentially bad pairs involving the moved strip \(0<z\le\eta\) has one zero-height point. That point has mass \(>1\); with another low point of mass \(<1\) the mass term is strictly negative, and against mass \(\ge1\) the common positive deficit gives strictness (use item 2 when both are high). Thus for sufficiently small \(\eta\), every moved pair remains strictly below 1. The 2-color side is now closed and strictly away from height zero; split by \(s\le1\) and \(s\ge1\), allowing both at the boundary and using the support test in item 4. Each color can be chosen closed, with a positive bound on its assigned anchor deficit whenever it contains an anchor. Compactness now gives a strict diameter gap in all classes. No such step is asserted when removal of the anchors leaves a noncompact set.

## Replay and archival inputs

The four-site palette step was independently enumerated on all 602 ordered nonempty pairs of high-support families with no cross-disjoint edges, and all 21,070 extensions by permitted singleton-support sets. A valid choice of the duplicate/site labels exists in each. This is a combinatorial check, not a numerical replacement for the metric inequalities.

* [June's graph sign-cut dictionary](https://github.com/eliottcassidy2000/math/commit/2f8fe1c4d55a313a21a59138cce90ac6734719b7) prompted trying unequal palettes on the two signs rather than changing the mass constant.
* [July's failed compactness bypass](https://github.com/eliottcassidy2000/math/commit/8d29460533aaebd8fc332369354cae95e1303a08) made the distinction between pointwise and uniform separation explicit. The isolated-anchor hypothesis is what makes the punctured set compact here.
* [October's tournament palette correction](https://github.com/eliottcassidy2000/math/commit/447812773bf22352b9c98ae56dc6dece52662ee0) suggested duplicating an actual labeled color rather than charging a separate palette for every sign or mass regime.

The palette starts from Euler's high-mass sign split. Its extra ingredient is using the low singleton constraint to choose which anchor is omitted on the larger palette, so the duplicated color on the other side can be left unanchored and absorb all its low points.
