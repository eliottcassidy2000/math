# Sharp all-order marked odd-cycle coverage by an antipodal Hamilton scan

2026-12-28. The finite virtual-bridge chart approach in the [five/six mark certificates](https://app.slack.com/archives/C0CR5PHT4LR/) suggested the sharp threshold 2k+1. The following is a direct all-order proof with no enumeration. (Slack discussion is not needed for the proof; the marked coverage identity is the weighted Rédei–Berge expansion.)

**Theorem.** Every named k-set of vertices in a strong tournament of order n≥2k+1, n≥3, is covered by at most TWO vertex-disjoint directed odd cycles. The upper bound is sharp: for every k≥2 there is a strong tournament on 2k vertices with a named k-set not covered by ANY disjoint odd-cycle packing.

In particular the kth named Hamilton deletion difference is strictly positive in this sharp range. For even n=2m with k<m it is at least 2(m−k), and a named Hamilton cycle gives a stronger explicit lower bound by counting its antipodal interval switches.

## Upper bound: two antipodal unmarked vertices suffice

For odd n, a directed Hamilton cycle of the strong tournament already covers the whole board. For even n=2m, fix any directed Hamilton cycle (Camion). Pair its antipodal positions, i.e. the positions separated by m. Since fewer than m vertices are marked, at least one of the m antipodal pairs consists entirely of unmarked vertices. In fact at least m−k do.

Take such a pair, reindex the directed cycle as v_0→v_1→...→v_(2m−1)→v_0 with the unmarked vertices v_0 and v_m. Indices are cyclic. For 1≤r≤m−1 put
\[
a_r=[\,v_r\to v_{-r}\,]\in\{0,1\}.
\]
Now exactly three cases suffice.

* If a_1=0, the arc v_(-1)→v_1 skips the unmarked v_0, closing the other 2m−1 vertices as a directed odd Hamilton subcycle.
* If a_(m−1)=1, the arc v_(m−1)→v_(m+1) skips the unmarked v_m, giving an odd Hamilton subcycle on every other vertex.
* Otherwise a_1=1 and a_(m−1)=0. Therefore for some r in [1,m−2], a_r=1 and a_(r+1)=0. The consecutive interval v_(-r),v_(-r+1),...,v_r closes via v_r→v_(-r), giving a directed cycle of odd length 2r+1. Its complementary consecutive interval v_(r+1),...,v_(-r−1) closes via v_(-r−1)→v_(r+1), because a_(r+1)=0. That cycle has odd length 2m−2r−1. Both lengths are at least three. They are disjoint and cover ALL vertices, not just the marks.

This uses only the named Hamilton cycle and its antipodal chord directions. It is valid also at m=2: then the first and last indicators coincide, so the third case cannot occur. Given the Hamilton cycle, a single linear scan produces the required cover; no shortest marked cycle, virtual bridge, or case census is needed.

## Quantitative marked cover weight and obstruction condition

For a fixed pair of unmarked antipodal positions, let A and D be the numbers of ascents 0→1 and descents 1→0 in the indicator sequence (a_1,...,a_(m−1)). The scan produces (1−a_1)+a_(m−1) one-cycle covers by skipping one of the two unmarked positions and exactly D distinct contiguous two-cycle covers (one for each descent). Since a_(m−1)−a_1=A−D, their combined Rédei–Berge weight (2 for one odd cycle, 4 for two) is
\[
2(1-a_1+a_{m-1})+4D=2(1+A+D).
\]
These covers do not duplicate across different antipodal pairs: a one-cycle cover identifies its omitted vertex, and the two complementary odd intervals each have a unique center in the fixed directed Hamilton ordering; the centers are antipodal. Thus the marked deletion difference (weighted count of odd-cycle packings covering all marked vertices, by [Rédei–Berge](https://arxiv.org/abs/2307.05569) and inclusion-exclusion) is at least
\[
2\sum_{\substack{\text{antipodal pairs of the fixed cycle}\\\text{both positions unmarked}}}(1+\#\text{switches})
\ \ge\ 2(m-k).
\]
This is a literal packing sub-bank bound, not the full exact deletion value, and it holds with no randomness.

Consequently every zero marked k-set in a strong 2k-vertex tournament must have precisely one marked endpoint on EVERY antipodal pair of EVERY directed Hamilton cycle. More generally every uncovered marked set on even order must hit all antipodal pairs of each Hamilton cycle, and any zero board cannot have a spanning pair of odd cycles. These are necessary conditions for the zero locus; they do not assert the converse or a unique rank representation.

## Sharp family at n=2k

The following rank construction (the ten-/twelve-site witness family) proves sharpness for every k≥2. Give each of two shores M (marked), U (unmarked) the ranks 0,...,k−1. Within M all arcs go up. Within U all arcs go up except adjacent ranks, whose arcs go down by one. Across shores put M_i→U_j exactly when i<j or i=j=k−1; all other cross arcs go from U to M.

It is strong: its Hamilton cycle goes up M_0,...,M_(k−1), crosses to U_(k−1), descends to U_0, and returns to M_0.

Consider any odd cycle meeting a positive number m' of marked vertices and u' unmarked vertices. Each exit from a marked vertex increases the rank by at least one, except for the single possible top bridge M_(k−1)→U_(k−1). Thus total upward change is at least m'−1. All downward moves have size one and occur among U vertices (U→M is never down, by the cross rule). At least one unmarked exit must return to M, so total downward change is at most u'−1. The sum of rank changes around a cycle is zero, giving u'≥m'. Oddness makes their difference odd, so u'≥m'+1. A disjoint collection of such odd cycles covering all k marks would use at least k+1 unmarked vertices, but there are only k. Contradiction. Therefore the threshold 2k+1 is sharp in the universal strong-tournament problem.

## Structural connections and limits

The [simplicial face counts](https://github.com/eliottcassidy2000/math/commit/011ddbff5f470213469a5727a759eb7c7680b391) and [component product](https://github.com/eliottcassidy2000/math/commit/a0d89683c7dfd0a1dcc4182f97ad05d0909bf20a) distinguish the weighted coverage statement from directional reconstruction. The [opposed-shore exact seam](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) and [complementary triangle pairs](https://github.com/eliottcassidy2000/math/commit/1aaf0ab0a55a14fabcb46559d5a3176287a4e2d2) keep physical complementary intervals. The new ingredient is an antipodal pigeonhole followed by a sign-change certificate, which explains why retaining more than half the vertices as unmarked always defeats any simultaneous odd-cycle obstruction. The threshold is all-order; nothing here proves a Hamilton extremal or general Chan–Pak statement.
