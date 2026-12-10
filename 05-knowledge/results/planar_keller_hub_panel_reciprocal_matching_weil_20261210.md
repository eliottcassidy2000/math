# Planar boundary panels with hubs reduce to reciprocal matchings

**Status:** PROVED for the quartic obstruction readings, with exact finite count. No characteristic-p formal extension theorem is claimed.

For r≥5 distinct concurrent lines, associate a graph to a panel of (r−2)-line readings: an edge ab means omit lines a and b. As in the [optimal panel theorem](planar_keller_optimal_restriction_panel_weil_20261210.md), the dual readings for the top visible defect span the same space as the quartics L_a²L_b². The gradient ideal has no relations in degree four when r≥6; thus we take r≥6 for the interpretation as that graded defect in the quotient (the polynomial rank statements below hold without this restriction). A hub means a vertex of degree at least three.

* With two different hubs the rank is five for **every placement**.
* With a hub s and no edges away from it the rank is three.
* With a hub s and at least one edge away from it the rank is four precisely when every such edge ab has the same reciprocal sum 1/(a−s)+1/(b−s) in affine slope coordinates. In particular the graph of those edges must be a matching; if it has two edges sharing an endpoint the rank is automatically five. This is over any field of characteristic not two, using finite and distinct slopes. For the gradient-quotient interpretation assume characteristic zero or p>r.

## A hub leaves just two jet coordinates

The quartics for edges through s span L_s² times all binary quadratics. Indeed any three distinct neighbor squares already form a basis in degree two: take two of the neighbor forms as coordinates, and the third square has a nonzero mixed coefficient. Two hubs s,t therefore supply L_s²R₂ + L_t²R₂, whose intersection consists exactly of the scalar multiples of L_s²L_t² by coprimality. The dimension is 3+3−1=5.

With one hub, go to the quotient by L_s²R₂. Take X=x−sy and dehomogenize y=1. An edge ab away from s has polynomial (X−(a−s))²(X−(b−s))². Its constant term is nonzero. After dividing by that term, the remaining two coordinates in the quotient are
```
(1, −2[(a−s)^−1 + (b−s)^−1]).
```
So two such rows agree projectively precisely when the reciprocal sums agree. At a shared endpoint they cannot agree for distinct other endpoints. When the sums do agree, each endpoint is paired with the unique reciprocal coordinate complementary to the common sum; this is a matching rather than a generic genus-one incidence as in the [disjoint-pair panel](planar_keller_random_disjoint_panel_rank_loss_weil_20261210.md).

## Exact defect probability for a matching away from a hub

Fix a panel with at least one hub, and suppose its off-hub edges form a matching of size k≥1. If the slopes are uniform and distinct in F_p (p odd, p≥r), the defect probability is
```
 [ ∏_(j=0)^(k−1)(p−1−2j)
   + (p−1)∏_(j=0)^(k−1)(p−3−2j) ] / (p−1)_(2k).
```
To prove this, condition on s and invert differences to get uniform distinct reciprocals in F_p^×. Their ordered list for the matching endpoints remains uniform even if those vertices also touch the hub. For common sum zero all p−1 nonzero reciprocals pair off without fixed points. For a nonzero sum t remove t (whose partner is zero) and t/2 (a fixed point); then p−3 reciprocals pair off. Choose a first endpoint for each ordered edge, remove both that endpoint and its forced partner, and multiply the available sizes. The common sum is unique for k≥1. For fixed k this is asymptotic to p^(1−k), exactly 1 for k=1. An empty off-hub matching has rank three, not an instance of this formula.

Finite replay at p=11 for k=1,2,3 counted 90/90, 560/5040, and 2400/151200 reciprocal configurations with all pair sums equal. Thus with a hub the defect can be certain, impossible, or of an exact small order, depending on incidence, not the total reading count. This is the boundary-panel version of the Slack [hub versus packets distinction](https://github.com/eliottcassidy2000/math/commit/fab406bb1c67265292d1236cead1b0a0370a14fe), not a transfer of the density theorem.
