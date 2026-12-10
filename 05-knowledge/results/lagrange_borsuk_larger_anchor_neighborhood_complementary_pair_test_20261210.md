# Two-contact Borsuk: both exterior hemispheres stay small through mass 1.233

In the [two-contact tetrahedral setup](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d), let \(X\subset\mathbb R^4\) have diameter one and contain the four anchors \(v_i\) of a unit regular tetrahedron. Every point has unit distance to at least two anchors. Write \(\delta_i=1-|x-v_i|^2\), \(s=\sum_i\delta_i\), and \(z\) for height over the anchor span. There is a cover by five sets of squared diameter **at most \(999/1000\)** if
\[
             s\le 1233/1000
     \quad\text{outside the four open radius-}39/200
                         \text{ neighborhoods of the anchors}.
\]
There is no mass restriction inside those neighborhoods and no near-apex assumption. The [concurrent full two-contact proof](https://github.com/eliottcassidy2000/math/commit/5820b60e) covers arbitrary masses with squared gap \(1/5000\); this supplies a larger explicit gap on a substantial mass strip via a different cover. It substantially exceeds the [earlier \(49/48\) support-ratio strip](https://github.com/eliottcassidy2000/math/commit/b563d102): on the larger strip there is no need to prove that one sheet has intersecting supports. In fact **both sheets** outside the neighborhoods have small diameter, even when they contain opposite supports.

## Moving an anchor neighborhood into its anchor color

Set \(A=5/9,\ r=39/200,\ r'=1951/10000,\ B=1-r^2\). Work in the compact closure, using radius \(r'>r\) for the coloring so the mass hypothesis persists at all closed exterior points. If the closure has a point of mass at most \(A\), the [sharp one-sided-cap theorem](https://github.com/eliottcassidy2000/math/commit/d71bb936) already gives the claimed \(999/1000\) bound. Assume every mass is larger than \(A\).

If \(x\), of mass \(s\), is assigned anchor \(i\) by its largest deficit, and \(y\), of mass \(t\), is within \(r'\) of that anchor, then
\(\delta_i\ge s/2,\ \varepsilon_i\ge B'=1-(r')^2,\ t\ge B',\ |w|\le r'\).
The exact distance identities give
\[
 |x-y|^2-1\le(1-s)(1-t)/4-sB'/2+2U(s)r',
                  \qquad U(s)^2=(5-2s-s^2)/8.
\]
For \(A\le s\le1\) the right side is at most \((1-A)(r')^2/4-AB'/2+2U(A)r'<-1/1000\): use the exact rational upper bound \(U(A)<67/100\), giving a value less than \(-0.00154\).
For \(s\ge1\), use \(s,t\le\sqrt6-1<3/2\), \(U(s)\le1/2\); the bound is at most \(1/16-B'/2+r'<-1/5\). The ball itself has diameter at most \(2r'\). Thus each whole neighborhood may be absorbed into its anchor color with the claimed gap, independent of which side its points occupy.

## No complementary-pair exclusion is needed on this strip

Each exterior point has all deficits at most \(B\). Write \(R=r^2\), and for an exterior high point let \(s=1+h\), \(0\le h\le233/1000\). Its two nonzero deficits obey \(uv\ge B(h+R)\), so the exact height identity gives
\[
                         z^2=uv-h-3h^2/8\ \ge\ BR-Rh-3h^2/8.
\]
The decreasing lower bound at the top of the strip is \(0.007360899375\) exactly. In particular every high exterior point has height squared bigger than \(7/1000\). For low exterior points, if \(s\le1-R/2\), the ordinary lower bound \(L(s)^2=(1-s)(5+3s)/8\) exceeds \(7/1000\). If \(1-R/2<s\le1\), both deficits are positive because \(s>B\); their product is at least \((1-R/2)R/4>7/1000\), and then \(z^2\ge uv\). All exterior heights are therefore bounded away from zero.

Now take two points of the **same sign** outside the balls. Ignoring their nonnegative deficit dot product, the only possible adverse term in the squared-distance formula is \((1-s)(1-t)/4\).
- If both masses are high, the normal product exceeds that term by at least
\[
          2(0.007360899375)-(233/1000)^2/4
                      =0.00114954875>1/1000.
\]
  This does not even require an overlap of their supports.
- If the masses straddle 1, the adverse term is nonpositive and \(2|zw|>14/1000\).
- If both are low, \(L(s)\ge\sqrt{5/8}(1-s)\), so the normal product beats the adverse term by at least \((8/5)|zw|>(8/5)(7/1000)>1/1000\).

Use either exterior sign as the fifth piece and color the other exterior sign by a largest deficit. Add each ball to its own anchor color. The site subsets of the second exterior sign already satisfy the same \(999/1000\) bound even ignoring their assigned sites, and the ball comparisons prove the bound for the enlarged subsets. This gives the claimed cover, including nonclosed input sets.

## Heavier outliers: test only opposed support pairs

One can also allow heavy exterior points without a single global mass cutoff, at the price of a qualitative gap. Use the same anchor routing, assume no zero height in the **closed** exterior region, and use complementary pairs as in the earlier strip. For each of the three complementary support partitions \(P\) and sign \(\sigma\), let \(m_\sigma(P)\) be the infimum of the product of the two values \(z^2/(uv)\) over high exterior points of sign \(\sigma\) realizing the two supports of \(P\). Ignore missing partitions. The cover works whenever \(m_+(P)m_-(Q)>1/16\) for all realized distinct \(P,Q\). Indeed, if both sheets have a complementary pair, those partitions cannot be equal: disjoint cross-sheet supports with masses at least 1 and nonzero heights have distance greater than 1. For distinct partitions all four cross pairs have one shared coordinate; the four diameter bounds multiply to \(\prod uv\ge16\prod z^2\), contradicting the stated test. This hypothesis checks only high points with an actual complementary partner, not every heavy exterior point. Put the sheet with intersecting high supports in the fifth color: high pairs sharing a site have deficit dot product at least \((s-1)(t-1)\), while low and mixed pairs use the ordinary same-sign height estimates. All pairs in this compact fifth piece are strictly below distance one. The remaining sheet's site-colored pairs have a uniform gap by the largest-deficit estimate \(1-(s+t-1)/4\) if \(s+t\ge1+A/2\), or by the same-sign low-mass bound otherwise. The anchor routing proved above still applies to every site color.
