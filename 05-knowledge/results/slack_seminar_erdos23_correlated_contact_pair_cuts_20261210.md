# Correlated contact-pair cuts for Erdős #23

**Proved.** Correlate the choices in the two-anchor scheme across vertices of the same contact-pair type, while preserving each individual fair marginal. This improves both [Euler's pooled rectangle charge](https://app.slack.com/archives/C0CR5PHT4LR/p1796931170804179) and the independent anchor choices in [the randomized pentagon cut](https://github.com/eliottcassidy2000/math/commit/648c3cfeed85639282a02f6f23f371975e7f37a2). In a balanced five-class partial pentagon core with no rich outsiders and \(D\le m^2/100\), the sharp #23 bound now holds up to \(b\le3m/2\) if all outsiders are weak, up to \(b\le10m/7\) if at most \(b/20\) are strong, and up to \(b\le7m/4\) if all are strong. There is no pointwise restriction on missing core degrees. Even with the elementary cut bounds only, the all-weak case covers \(b=m/2,\ D\le9m^2/50\).

## The typed cut, kept exact

A nonrich outside vertex does not have two nonadjacent loads both above \(m/2\). A strong outsider has a largest core load above \(m/2\) and uses that anchor deterministically. A weak outsider uses a two-element bank: its largest class and its larger nonconsecutive contact class, with fixed tie-breaking. Even when a load is zero, use the indicated two distinct class labels. Partition the weak outsiders into the five **unordered pair types**. Order the two labels in each type by any fixed common order.

For each weak type \(i\), choose a maximum cut of its induced outside graph \(W_i\). Vertices on opposite sides choose opposite members of the anchor pair. Then privately flip a single fair coin for the entire type to swap the two named members. Use independent coins across the five types, independently of the uniform pentagon break. Each weak vertex still has a fair anchor marginal, hence the known bound \(m/5+8Q(v)/(5m)\) on its charge toward the core is unchanged. The strong vertices have the same deterministic charge bound. Here \(Q(v)\) is the sum of adjacent neighbor products, not normalized.

There are exact edge probabilities, and they explain why independent rounding missed savings:

* Strong–strong: their anchors are distinct if adjacent, by triangle-freeness and the half-class bound, so their deletion probability is at most \(3/5\).
* Weak–weak with **different** pair types: their independent anchors give deletion probability \(3/10\) when the pairs are disjoint and \(3/5\) when they intersect. To check this, a chosen equal pair of labels has same-color probability \(1\), adjacent labels \(1/5\), and distance-two labels \(3/5\). The pair tables list the four equally likely combinations. Disjoint nonadjacent pairs give three adjacent and one distance-two combination; intersecting distinct pairs give one equal, one adjacent, and two distance-two combinations.
* Weak–weak of the **same** type: edges cut by the chosen cut have deletion probability \(3/5\), rather than \(4/5\); edges not cut have deletion probability \(1\).
* Strong–weak: retain the maximum cost \(4/5\); in concrete instances the average of the two label probabilities is available instead.

Thus if \(H\) is the disjoint union of the five same-type weak induced graphs, \(s,w\) are the strong and weak populations, and \(e_{SW}\) counts strong–weak edges, the exact typed upper bound for expected outside deletions is
\[
       \frac35 e_{\rm out}+\frac15 e_{SW}+\frac25\beta(H),
\]
where \(\beta(H)\) is the bipartization number. One may further subtract \(3/10\) per weak edge between disjoint types and \(2/5\) per strong–strong edge whose anchors are adjacent. This is a different support statistic from [Euler's dominant-label repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796931225870789), which also applies when a dominant anchor must be preserved; use the better cut on a given instance.

## Pool the typed charge with the rectangle witnesses

Write \(b=w+s,\ u=8D/(5m)\). Let \(\alpha\) be the independence number of the whole outside graph. As in Euler's pooling argument, \(\sum_v Q(v)\le D\alpha\), because the outside common neighbors of a missing core pair are independent. Also
\[
 e_{\rm out}\le
 \begin{cases}
 b^2/4,&\alpha\le b/2,\\
 b^2/4-(\alpha-b/2)^2,&\alpha\ge b/2 .
 \end{cases}
\]
For the second bound, choose a maximum independent set \(I\) of size \(\alpha\). Each edge outside \(I\) has endpoints with disjoint neighborhoods in \(I\); summing the deficits to \(\alpha\) charges every edge outside \(I\) to a missing cross edge, since \(b-\alpha-1\le\alpha\). Consequently the total charge is at most \(\alpha(b-\alpha)\).

The theorem of [Balogh, Clemen and Lidický, Theorem 2(a)](https://arxiv.org/abs/2103.14179) gives \(\beta(H)\le2w^2/47\). To transfer the large-order statement to every finite \(H\), blow up each vertex equally: the exact bipartization number scales by the square of the blow-up factor. Indeed the fractional cut objective is affine in each original vertex's split fraction when the others are fixed, so a minimizing cut can be rounded to whole clone classes without increasing it. Now use \(e_{SW}\le sw\) and maximize \(-3a^2/5+ua\) over \(a=(\alpha-b/2)_+\), bounded by \(5u^2/12\). Including the core term gives
\[
 \boxed{\quad
 \beta(G)\le m^2-D/5+mb/5+\frac3{20}b^2
        +\frac15 sw+\frac4{235}w^2+\frac{ub}2+\frac5{12}u^2 .
 \quad}
\]
The conjectured bound follows if, for \(y=b/m,\ x=D/m^2,\ \theta=s/b\),
\[
 \left(\frac{11}{100}+\frac{\theta(1-\theta)}5
                   +\frac{4(1-\theta)^2}{235}\right)y^2-\frac y5
               +\left(\frac{4y}5-\frac15\right)x+\frac{16}{15}x^2\le0.
\]
For \(x\in[0,1/100]\), the claimed \(y\) ranges follow from the four rectangle corners by separate convexity. For \(\theta\in[0,1/20]\) use the maximal quadratic coefficient at \(\theta=1/20\); its derivative is positive throughout that interval. At \(\theta=0\) the coefficient of \(y^2\) is \(597/4700\); at \(\theta=1\) it is \(11/100\).

## Elementary version and concentrated defects

Without invoking the \(2/47\) theorem one can use \(\beta(H)\le b^2/16\): uniform random cuts and cuts from a random vertex neighborhood give, respectively, \(\beta(H)\le e_H/2\) and \(\beta(H)\le e_H-4e_H^2/b^2\). For the second, the neighborhood is independent and the expected crossing count is \(b^{-1}\sum d(v)^2\ge4e_H^2/b^2\). The lesser of these two bounds is at most \(b^2/16\) for \(0\le e_H\le b^2/4\). If \(\alpha\ge b/2\), cutting the independent set against its complement in each type gives the additional bound \(\beta(H)\le(b-\alpha)^2/4\).

Therefore an elementary pooled charge, to use in place of the last five terms of the boxed bound, is \(sw/5+C_b(u)\), where
\[
 C_b(u)=
 \begin{cases}
  7b^2/40+ub/2,&0\le u\le b/10,\\
  7b^2/40+ub/2+(u-b/10)^2/2,&b/10\le u\le3b/5,\\
  ub,&u\ge3b/5 .
 \end{cases}
\]
Indeed on \(\alpha\ge b/2\), put \(a=\alpha-b/2\) and maximize the concave quadratic \(7b^2/40+ub/2+(u-b/10)a-a^2/2\) over \(a\in[0,b/2]\). On the other range the crude \(b^2/16\) bound gives at most its \(a=0\) value. For \(b=m/2,\ s=0,\ D=9m^2/50\) the normalized surplus is \(-241/125000\), and for \(D=0\) it is negative as well. Since the bound is a supremum of affine functions of \(D\) plus the affine core cost, the whole interval between the two defects is certified. These remain structured #23 ranges, not the general conjecture.

## Archive transfers

- [Haar power-map digit decoder](https://github.com/eliottcassidy2000/math/commit/ecd9a56eecffd7076459ece6da70346f84ae87c6): free digits can be correlated or stored without changing the required readout. Here the fair one-vertex marginals remain fixed while whole-type coin correlations are chosen to improve the cut.
- [Dedekind divisibility by sparse Riesz knots](https://github.com/eliottcassidy2000/math/commit/b052ed826239766ecb8b0d4bb1ab5e5359dc89b3): the common test does not conflate different sources of poles. Here different pair types use different exact deletion probabilities even when all see the same averaged pentagon.
- [Berggren sibling collision selector](https://github.com/eliottcassidy2000/math/commit/32332c0588dddf9367cff23efc4091dbc4b72604): a successful equality has to pick the same marked pair in every local frame. Here the special gain comes from retaining the identity of the two anchor labels jointly across both endpoints.
