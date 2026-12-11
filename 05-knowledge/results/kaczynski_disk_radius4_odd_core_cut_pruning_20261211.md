# Odd corner charges can be pooled across shared lattice neighbors

2026-12-11. [Gauss's corner inequality](gauss_square_disk_odd_distance_corner_charge_radii_2_3_5_20261211.md) charges one unit for each degree-two corner with separate opposite neighbors. It can be made overlap-safe without throwing away neighboring corners: charge the corner's own degree excess too, and then *all* low-degree sites on one checkerboard side can be counted at once. This yields a shorter shared-neighbor explanation of the radius-four core pruning below.

In a bipartite allowed-pair graph, singleton reads go to a common zero reference. Suppose the read bank has mincut D=2q+1. Let A be one color side and C any subset of vertices on the opposite side with at most two allowed pair neighbors each. Write s_v for its singleton weight and e_v=deg(v)−D for its excess. Then

    sum_(v∈C) (s_v+e_v) + sum_(u∈N(C)) e_u ≥ |C|.

Here N(C) is the actual allowed-neighbor set; there is no disjointness requirement. Moreover if H is a set of additional designated vertices of that same opposite color, outside C, one may add sum_(v∈H)s_v on both sides without using any extra degree variables. This remembers credits elsewhere, as in the folded disk core.

## A heavy-edge assignment with pooled capacity

If s_v+e_v≥1, charge v directly to that own budget. Otherwise v has degree D, no singleton, and at most two incident pair types. At least one of them has weight at least q+1; assign v to an opposite neighbor u along such an edge. For a fixed u let C_u consist of all assigned vertices. They have no edges among each other because they have the same checkerboard color. The cut with inside set {u} union C_u therefore has weight at most

    D+e_u + |C_u|D − 2 |C_u|(q+1) = D+e_u−|C_u|.

Feasibility forces e_u≥|C_u|. This proves the claimed inequality by summing over used u. It is the same cut whether the assigned corners line up on two incident diagonals, share an axial neighbor, or occur in an abstract bipartite graph.

For the radius-four core at D=3, use all eight exposed degree-two white sites as C and the distinct credited axial sites as H. The combined inequality is S_W+E_W+E_B≥8+j exactly as needed, so the same analytic lower 82 follows without treating four corner packets separately. This more general charge does not by itself rule out core budgets giving 82; that remaining step is a separate cut constraint.

## The remaining core budgets at radius four

Following [Shannon's pendant credits](shannon_pair_read_pendant_forest_singleton_credits_20261211.md), the folded core has 21 black and 24 white sites. The four removed black leaves cost 12 in constants and allow one-copy credits at four distinct white axial neighbors. Write j for the number of positive credited singletons. The eight other exposed degree-two white sites have coordinates of type (±3,±2) or (±2,±3). Thus they are distinct from the credit sites. If R_core=72+t, then the black and white incidence balances give
     
    t=E_W+S_B,       S_W+E_B=9+t.

The pooled bound requires 9+t+E_W≥8+j. Since E_W≤t, t≥max(0,ceil((j−1)/2)). Restoring the leaves costs at least 84−j+max(0,ceil((j−1)/2)), giving the five lower totals 84,83,83,82,82. Thus a hypothetical bank of cost at most 82 must have exactly three credits and 73 core reads, or exactly four credits and 74 core reads. The known exact lower 83 still relies on the separate finite cut certificate, not on this pooled bound.
