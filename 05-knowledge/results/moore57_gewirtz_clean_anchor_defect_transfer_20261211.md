# Clean singleton anchors force a weighted defect transfer in the Moore-57 switch model

2026-12-11. This is a pruning theorem for the **conditional Gewirtz family-exchange matching-bank model**, extending the commutator obstruction in the [four-high census](moore57_gewirtz_289_four_high_obstruction_20261211.md). It applies also to the two remaining 289-switch profiles. It leaves configurations without the necessary clean anchors, and it does not settle either remaining profile or Moore-57.

Call a low vertex clean when its defect row has no low entries. Suppose every high vertex i has a clean singleton anchor, a low vertex seeing i and no other high. Let C_i be the number of all clean low vertices adjacent to high i, including non-singletons. Then:

1. There is a symmetric nonnegative integer matrix T on the high vertices, with zero diagonal and T1=a (the high-defect vector). No configuration with these anchors has zero total low–low defect.
2. Every unclean low vertex x has a nonnegative integer transfer vector δ_x, of mass ell_x (its low–low defect row sum), supported on the nonzero coordinates of P_x T, where P_x records its high neighbors. Necessarily **Σ_i C_i δ_(x,i) ≤ 9 ell_x**. Thus each such x must be able to transfer at least one unit to a coordinate with C_i≤9. In particular, if all C_i≥10, the switch configuration is impossible.
3. Every clean low vertex x with defect weight t_x=Σ_(i in its high type) a_i has at least t_x units of unordered low–low defect among its low neighbors. This yields a sum test even when some C_i are small.

## Matrix proof

Order high before low and use blocks

    B = [ H   Pᵀ ; P   L ],      Z = [ Z_H  Rᵀ ; R   F ].

P records high neighbors of lows, L is low adjacency, R is the rectangular high/low defect, and F is the low defect matrix. Write ell=F1 and let Y have one coordinate column for a fixed choice of clean singleton anchor at every high. Then YᵀP=I and FY=0. Our identities are

    Z=(B²+2B−8I−2J)/3,   Z1=12a+Ba,   [B,Z]=2(1aᵀ−a1ᵀ),

with a extended by zero on lows where appropriate. In particular R1+ell=P a.

Set T=YᵀR. The low-low commutator between two anchors says T is symmetric. Its diagonal is zero: a clean singleton anchor at i cannot have a low neighbor also seeing i (the edge would share a high neighbor and create a low defect). The defining formula for its rectangular entry at high i therefore gives 3T_ii=0. Clean row sums give T1=a, and nonnegativity and integrality are inherited from Z.

Define D=P T−R. The low-low commutator against the anchors gives

    D=F L Y,

so D is nonnegative, and it is zero at clean vertices. Its rows sum to ell. More generally against any clean low vertex y, the same commutator gives `F L e_y = D P_yᵀ`. Sum its x-entry over all clean y. The right side is Σ_i C_i D_(x,i). Any low vertex w paired with x by a nonzero entry of F is unclean, so has at least one high neighbor: ell_w>0 implies (P a)_w>0. Its low degree is at most nine. The left side is therefore at most 9 ell_x. This proves the weighted transfer rule, with δ_x=D_x.

Use the low/high block of the defining quadratic identity, `L P = 3R−P H−2P+2J`. Inserting R=P T−D into the low/high commutator then gives

    P G = 3D T + L D − D H + F P,
    G = Z_H + 3T² − H T − T H − 2T.

At the anchors this reduces to `G=Yᵀ L F L Y`. In particular G is entrywise nonnegative. Its diagonal satisfies

    G_ii = a_i + 3 Σ_j T_ij² − 2 Σ_j H_ij T_ij ≥ 2a_i,

using the zero diagonal of T, H_ij≤1, and T_ij²≥T_ij for nonnegative integer entries. This rules out F=0. For every clean low y the row of the same block identity gives `P_y G=e_yᵀ L D`; the other clean commutator identity then gives

    P_y G P_yᵀ = e_yᵀ L F L e_y ≥ 2 P_y a.

The middle expression counts twice the unordered defect among y's low neighbors, proving claim 3.

## Aggregate versions and a check on the previous census

Let s=Σ_(x<y) F_xy. Summing claim 3 over clean y and bounding the available common low neighbors of an F-positive pair gives

    Σ_i a_i C_i
       ≤ Σ_(x<y) F_xy [2 + 3F_xy − 2L_xy − |P_x ∩ P_y|]
       ≤ (2+3b) s,       b=max_(x<y) F_xy.

Here the first bracket is exactly the total common low-neighbor count from the quadratic identity, so it bounds the count of clean common low neighbors. A bound b≤max ell_x is always available from local cap propagation. If the high subgraph H is empty, G_ii≥4a_i instead, and the sum test has (2Σ_i a_i C_i) on the left. Also s≥max a_i under the anchor hypothesis, since a single anchor neighborhood cannot read more than s; if H is empty, s≥2 max a_i.

In the last four-high census pattern, all 24 unit-high singleton lows and all six unit-high pair lows are clean. Eight of the 16 lows seeing only high 0 are clean and eight are unclean. The zero-diagonal integer T with row sums (3,1,1,1) is forced to be a unit-weight star at 0. Therefore for every unclean x (all of type {0}), δ_x is supported on the three unit-high coordinates where C_i=12. The transfer inequality would give 12ell_x≤9ell_x, recovering the exclusion without identifying a defect mate.

For either remaining 289-switch profile, these tests apply before finding the full low graph: if singleton counts and caps guarantee a clean anchor at each high, candidate clean-incidence totals, transfer supports, and the total low defect budget are already constrained.
