# Two-contact Borsuk: a larger witness-free strip and a complementary-pair test

In the [two-contact tetrahedral setup](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d), let \(X\subset\mathbb R^4\) have diameter one and contain the four anchors \(v_i\) of a unit regular tetrahedron. Every point has unit distance to at least two anchors. Write \(\delta_i=1-|x-v_i|^2\), \(s=\sum_i\delta_i\), and \(z\) for height over the anchor span. There is a cover by five sets of uniformly smaller diameter if
\[
        s\le 207/200=1.035\quad\text{outside the four open radius-}197/1000
                     \text{ neighborhoods of the anchors}.
\]
There is no lower- or upper-mass condition inside those neighborhoods, and no assumption that a near-apex witness exists. This extends the [\(49/48\) strip with radius \(3/20\)](https://github.com/eliottcassidy2000/math/commit/b563d102). It is not a result for unrestricted Borsuk. The gain is to attach an anchor neighborhood using the exact signed distance formula rather than the triangle inequality.

## Points routed to an anchor can absorb a larger neighborhood

Pass to the compact closure. If any witness has mass at most \(A=279/500=0.558\), use the [sharp one-sided-cap theorem](https://github.com/eliottcassidy2000/math/commit/d71bb936), since \(A<0.5589029\ldots\). One may use a fixed gap for this fixed input threshold. Otherwise the mass of every point exceeds \(A\).

Set \(r=197/1000,\ B=1-r^2\), and let \(x\) be a point of mass \(s\) assigned to anchor \(i\) because \(\delta_i\) is largest. For any \(y\) in anchor \(i\)'s radius-\(r\) neighborhood write its deficits \(\varepsilon\), mass \(t\), and height \(w\). Then \(\delta_i\ge s/2,\ \varepsilon_i\ge B,\ t\ge B,\ |w|\le r\). The exact identities give
\[
 |x-y|^2-1\le (1-s)(1-t)/4-sB/2+2U(s)r,\qquad
 U(s)^2=(5-2s-s^2)/8,
\]
and \(s,t\le\sqrt6-1<3/2\). For \(A\le s\le1\), this is at most
\[
          (1-A)r^2/4-AB/2+2U(A)r< -1/2000 .
\]
For an entirely rational comparison \(U(A)^2=0.4465795<0.6683^2\); using \(0.6683\) gives the exact upper value \(-0.0005736945\). If \(s\ge1\), bound the product term by \(1/16\), the dot contribution below by \(B/2\), and \(U(s)\le1/2\); the upper bound is \(1/16-B/2+r<-1/5\). Thus the **whole** ball may join that anchor color with a strict gap, regardless of signs. Pairs inside the ball have distance at most \(2r\).

## Complementary pairs and the fifth piece

For any exterior point of mass \(s=1+h\ge1\), its two positive deficits \(u,v\) are both at most \(B\). Hence \(uv\ge B(h+r^2)\), while the exact height relation is \(z^2=uv-h-3h^2/8\). On \(0\le h\le 7/200\),
\[
                    B(h+r^2)-2h-3h^2/4>0 .
\]
The polynomial decreases and its endpoint value is the exact decimal \(0.000025796519\). Thus every high exterior point satisfies \(z^2>uv/2\) and has nonzero height. Exterior points with \(s<1\) also have nonzero height, by \(z^2\ge(1-s)(5+3s)/8\).

The complementary-support argument of the earlier strip now applies at the larger radius. If both signs have complementary two-coordinate supports among their high points, choose one such pair in each sign. A cross-sign disjoint support is impossible because \(s,t\ge1\) and both heights are nonzero, so the two partitions of the anchors into two pairs are different. Each of the four cross pairs shares exactly one coordinate. Its deficit product on that coordinate is at least twice the product of the height magnitudes, by the diameter constraint. Multiplying gives \(\prod uv\ge16\prod z^2\), contradicted by the strict ratios above. Hence one sign's high supports are pairwise intersecting.

Use that sign outside the balls as the fifth piece. It is compact, since there is no exterior zero height. All its pair distances are strictly below one: for two masses below one use the coupled same-sign cap bound \(1-\sqrt{(1-s)(1-t)}\) on squared distance; for a strictly low and strictly high mass use the negative mass product in the distance identity; for a low point and a threshold point use their nonzero same-sign heights. For two high masses with intersecting supports, each positive deficit is at least its mass minus one, so the dot product wins over \((s-1)(t-1)/4\) when both masses exceed one. At unit mass a shared positive deficit still gives strictness (and heights also contribute). Compactness gives a uniform gap on this fifth piece.

Color the other exterior sign by largest deficit, and give each of the balls its anchor color. For two exterior points in the same anchor color their dot product is at least \(st/4\). If \(s+t\ge1+A/2\), the same-sign squared distance is at most \(1-A/8\). Otherwise \(s,t\le1-A/2\) and the coupled cap bound is at most \(1-A/2\). These gaps and the ball-to-color calculation complete the cover.

## A condition involving only the actually opposed supports

More generally, suppose there is no exterior zero height, but do not impose an exterior mass ceiling. For each of the three complementary support partitions \(P\) and each sign \(\sigma\), let \(m_\sigma(P)\) be the infimum, over all pairs of high exterior points of sign \(\sigma\) realizing \(P\), of the product of their two ratios \(z^2/(uv)\); ignore missing partitions. The same cover applies if
\[
           m_+(P)\,m_-(Q)>1/16
           \quad\text{whenever both configurations exist and }P\ne Q.
\]
The preceding four-pair multiplication proves it directly, while equal partitions are already excluded by a disjoint cross pair. This only tests high points that actually have a complementary partner on their sheet: isolated heavy support types need no individual pointwise ratio bound. Thus the criterion is stronger than imposing a lower ratio on every high point of each sign.
