# Degree-57 cap beyond the half-degree boundary: outside-low commutator

2026-12-22. Extends [the analytic half-degree cap and unique completion](https://github.com/eliottcassidy2000/math/blob/78a5f5269e01071732137a9f050573936c1d73e5/research/gauss-moore-half-degree-gap-analytic-dual-star-demand.md) and [Hardy's dual-star numerical refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797954467830539). On n=3250 vertices and girth at least five, let r=92625−|E|. **For every r<=31 the maximum degree is at most 57. For 32<=r<=36 the only possible violation consists of exactly one degree-58 vertex.** This is a degree-cap extension, NOT the full unique-completion theorem at r>=29. The known universal completion threshold remains r<=28. In particular it does not independently raise the conditional lower bound of 5,187,029 Clifford reads.

## 1. Common high center forces an entire outside low set

Use q=57, low deficit b_u=q−deg(u)>0, high excess a_v=deg(v)−q>0, P=sum b, Q=sum a, P=Q+2r. The distance-two Moore bound around each high v gives sum_(u low neighbor v) b_u >=q a_v, dropping high-neighbor excess terms.

Suppose P<2q and Q>=2. All highs then have a_v=1, and their number is Q. Every pair of highs must share a low of weight b>=2q−P, as each high's low-neighbor weight is >=q. The shared low is unique by no four-cycles. If floor(P/(2q−P))<Q, the pairwise balanced incidence design on the highs has fewer blocks than points. The usual incidence Gram proof (all off-diagonal entries one, diagonal counts >=2 unless a block is universal) forces a universal low u meeting all Q highs. This is precisely Hardy's pair-design step, without its earlier deficit endpoint.

Write b for its deficit, d=q−b=deg(u), R=P−b. All highs are independent by the triangle condition. Since no pair of them can share any additional low, their residual low-neighbor masses, each at least d, are disjoint, so Qd<=R=d+P−q. Since d>=Q this gives

    Q(Q−2) <= 2r−q.

There is a second stronger constraint. Fix any high v. Besides u, its q other neighbors are regular or low. Every regular neighbor w has a high neighbor contributing deficit −1, and its distance-two hole count is nonnegative, so it needs at least one low neighbor. This low cannot belong to N(v), since that would make a triangle, and cannot equal u. Moreover each outside low can be assigned to at most one regular neighbor of v, since two would make a four-cycle. Thus the low neighbors other than u, together with these disjoint outside assignments, give q DISTINCT low vertices other than u. Consequently R>=q. As b>=2q−P, also R<=2(P−q). Hence

    P >= 3q/2.

This dual regular-neighbor constraint is stronger than merely allowing the universal low to have enough degree. Both inequalities are necessary.

## 2. Single high: a commutator bound on outside-low holes

Now Q=1, unique high v of degree q+1. Put s=P−q=2r+1−q. Split the low vertices into A=L∩N(v), with cardinality a, and B=L minus A. Let W=sum_(u∈B)b_u. The number z of missing distance-two pairs at v is s−W>=0 by the exact Moore row identity. In particular |B|<=W<=s.

Use the missing-pair matrix H (pairs at distance >2), and the actual [adjacency commutator identity](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md):
    [A_graph,H]_(i,j)=(delta_j−delta_i)(1−A_graph_(i,j)).
Here delta_v=−1. For any u∈B, v,u are nonadjacent, so
    sum_(w∈N(v)) H_(w,u) = b_u+1 + sum_(w:H_(v,w)=1) A_graph_(w,u)
                           <= b_u+1+z.
Every pair of lows in A shares v, so no missing pair lies entirely in A. Therefore the number e_LL of unordered missing pairs of low vertices satisfies
    e_LL <= W+|B|(1+z)+binom(|B|,2)
          <= W(s+3/2)−W²/2 <= s(s+3)/2.

A separate lower bound comes from the exact same H row degrees, not a local independence assumption. Write S2=sum b_u². The sum H_L of missing degrees at all low vertices is >=qP−a, as the sole high contributes −1 only to its low neighbors. The total missing degree is H_tot=4qr−S2−1 (sum q delta_v + neighbor delta sums). The low-to-nonlow incidences cannot exceed the sum of nonlow missing degrees, hence
    2 H_L <= H_tot+2e_LL.
Thus
    e_LL >= qP−a−(4qr−S2−1)/2
         = q−a+(S2+1)/2 >= (P−1)/2 = r.
Here a<=q+1 and S2>=P. Combining gives the necessary inequality
    r <= s(s+3)/2.
At q57,r=29,30,31, s=2,4,6, and the right sides are 5,14,27 respectively, strictly less than r. This eliminates the sole high in all three new deficits.

## 3. Exact small-integer exclusions

For the range r=29,...,36 use Hardy's dual square-demand inequality
    q²Q <= P²+(q−1)S2−S2²/P,
    P<=S2<=2qr,   (P+Q)²<=n·4qr.
For reference the first follows from squaring each high demand: each pair of distinct lows can jointly contribute to at most one high (no four-cycles), and the diagonal terms use t_u<=q−b_u. Cauchy gives S3>=S2²/P. The bound S2<=2qr follows by summing high demands and using the same t_u cap. The last inequality follows by Cauchy on absolute deviations and the total degree-square bound.

To test the first inequality, maximize its concave quadratic over S2: the upper maximizer S=min(2qr,(q−1)P/2) suffices even if it is outside the lower interval (in this range it is not). q=57 makes S integral. Test q²QP<=P³+(q−1)SP−S² and the vertex bound. For r=29,...,36 the surviving Q intervals before the pair-design constraints are respectively [1,20],[1,21],[1,22],[1,23],[1,24],[1,25],[1,26],[1,26]. All have P<114. For every Q>=2 satisfying floor(P/(114−P))<Q, eliminate when Q(Q−2)>2r−57 or 2(P−57)<57. This removes EVERY Q>=2 for these eight r. Finally Q=1 fails the commutator bound through r31 but not r32 upward.

The final result is consequently a degree cap at r29–31 (and the earlier cap for r<=28), and single-high-only at r32–36. It does not follow just by extending q>2r arithmetically, or by applying the private-neighbor completion beyond its proved hypotheses.

## 4. Historical mechanisms

* [Witt marked-overlap commutator digit loss](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/witt-marked-overlap-sharp-commutator-digit-loss_20261215.md): the global commutator reveals an exact local incompatibility invisible to orders. Here its signed outside-low row controls the total low-low missing pairs rather than merely their marginals.
* [Gilbreath logarithmic collar height decodes private-neighbor marks](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/gilbreath_logarithmic_collar_height_decodes_private_neighbor_marks_20261215.md): mark the actual neighbor rather than a coarse statistic. Each regular neighbor's distinct outside low assignment is the required marked witness in the high-star veto.
* [Dark-circle disjoint private branches](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/dark-circle-clean-plateau-disjoint-private-branches.md): varying sites cannot reuse a private branch across the admissible ledger. Here the same no-overlap argument is enforced by girth, giving q distinct residual lows when highs share their center.

Finite arithmetic stability improvement only. The Moore-57 existence problem is unsolved by this argument; unique completion for the new degree-capped defects remains a separate task.
