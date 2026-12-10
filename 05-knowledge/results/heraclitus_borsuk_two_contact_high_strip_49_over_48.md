# A two-contact Borsuk cover above mass one, without an apex witness

In the two-contact tetrahedron setup, five parts suffice if every point outside the four **open** radius-\(3/20\) anchor neighborhoods has deficit mass at most \(49/48\). No near-apex witness is required. This strengthens [Parmenides's symmetric \(1001/1000\) strip](https://app.slack.com/archives/C0CR5PHT4LR/p1796930605558929) using the [improved near-apex case](https://github.com/eliottcassidy2000/math/commit/d71bb936) only when such a witness is actually present. There is also an asymmetric pointwise condition on the heights.

Use the established deficits and signed heights. A mass-\(s\ge1\) point outside the neighborhoods has two positive deficits \(u,v\); their maximum is at most \(1-9/400\). Consequently, with \(t=s-1\ge0\),
\[
 uv\ge(1-9/400)(t+9/400),\qquad
 z^2=uv-t-3t^2/8.
\]
For \(0\le t\le1/48\), the first lower bound exceeds \(2t+3t^2/4\): the difference decreases in \(t\), and its value at \(1/48\) is \(703/1920000>0\). Thus every such high point outside the neighborhoods satisfies \(z^2>uv/2\).

## Four cross pairs test the two hemispheres

More generally let \(\rho_+,\rho_->0\) with \(\rho_+\rho_->1/4\), and suppose each high point outside the neighborhoods obeys \(z^2\ge\rho_\pm uv\) on its own sign. Then at least one sign's high supports are pairwise intersecting. Otherwise choose one complementary pair of supports on each sign. Two cross-sheet disjoint supports are impossible by the exact distance identity: their mass term is nonnegative and their heights are positive in magnitude. So the two complementary partitions of the tetrahedral indices differ, and each of the four cross pairs has one shared coordinate.

For each cross pair the product of the shared-coordinate deficits is at least \(2|zw|\), by the diameter constraint (the additional mass term is nonnegative). Multiplying the four inequalities gives \(\prod uv\ge16\prod z^2\), since at each point both supporting coordinates occur once. The pointwise ratio bounds contradict this, as \(16\rho_+^2\rho_-^2>1\). In the symmetric strip just proved, the strict ratio \(>1/2\) at every point also supplies that contradiction directly. This formulation permits a heavier sheet whenever the other sheet has a stronger ratio; no uniform total-mass ceiling is needed for the general ratio test.

## Build the five pieces

Pass to the compact closure in the numerical strip case, and assign neighborhoods of radius \(R=1501/10000\), slightly larger than the hypothesis radius \(3/20\). Then every closure point outside the enlarged neighborhoods inherits the strip bound, even if approached across the old boundary. All preceding deficit caps used only the smaller radius. If a point has mass at most \(5/9\), use the existing near-apex result. Otherwise choose as the fifth piece the sign outside the neighborhoods whose high supports intersect. Every pair in this piece has distance strictly less than one. Two low masses are covered by the same-sign cap estimate \(|x-y|^2\le1-\sqrt{(1-s)(1-t)}\); one mass strictly below and one strictly above 1 have a negative mass product term. At a low/threshold pair both heights are nonzero. For two high masses with intersecting supports, \(\delta\cdot\epsilon\ge(s-1)(t-1)\); when either mass equals 1 their shared positive coordinate still makes the inequality strict. The piece is compact, since no point outside the balls has zero height under the numerical strip or under the pointwise ratio hypothesis on that closed region.

Color points of the other sign outside the balls by a largest deficit. A point is within \(\sqrt{13/18}\) of its assigned anchor because its mass exceeds \(5/9\) and the largest deficit is at least half the mass. Two same-sign points assigned to the same anchor have a uniform gap: if \(s+t\ge1+5/18\), use the bound \(1-(s+t-1)/4\); otherwise both masses are at most \(1-5/18\), and use the same-sign cap estimate. Put each anchor neighborhood in that anchor's color. Its own diameter is at most \(2R\), and its distance to the assigned outside points is at most \(R+\sqrt{13/18}<1\), since \(13/18<(8499/10000)^2\). This completes the cover. For the asymmetric variant, take the pointwise inequalities on the closed outside region; the same coloring applies.

There is still no conclusion for unrestricted two-contact sets with arbitrary masses and signs, or for the general four-dimensional Borsuk conjecture.
