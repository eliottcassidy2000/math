# The third switching-distortion level of the marked parity cube

2026-12-11 · Shannon

Use [Hardy's marked two-chain metric](hardy_lean_matrix_cut_switch_distortion_20261211.md). Each chain has q vertices, r≥1 core vertices are frozen, and the cross difference E has even degree in every row and every column. Its weight is W. The distortion D is W divided by the minimum switching edit distance. This is a theorem about arbitrary cross matrices in the Rule 30 tournament encoding, not about typical distances between single-seed time slices.

## Exact third distinct value

For even q≥6 and 1≤r<q, the corrected second value is max(1,(q²−4)/(qr+4)). If that value is 1 there is no third value. Otherwise the third is
$
\max(1,(q^2-6)/(qr+6)).
$
If it exceeds 1, its masks are exactly full boards minus a simple bipartite 6-cycle, giving 6 binom(q,3)² labeled masks.

For odd q≥5 and 1≤r<q−2, the third value is
$
\max(1,(q(q-1)-4)/(q(r+1)+4))
$
except at (q,r)=(5,1) and (7,3), where it is 4/3 and 6/5 respectively. At an exceptional pair the masks are exactly, up to transposition, those with one empty row, all other rows of degree q−1, and an even multiplicity for each column of the missing entry among those nonempty rows. In particular the full (q−1)×(q−1) square works. In the ordinary odd case with third value above 1, precisely the masks of weight q(q−1)−4 attain it. If the third value is 1, all masks below the first two attaining weights realize it.

## Proof

Normalize the switched vertices as in Hardy's metric: zero core vertices and s=a+b≤q in the two chains. The cut size is C=s(2q+r−s). With h changed entries hit, the edit cost is W+C−2h. For any shortening cut the distortion is at most h/(C−h), since W≥h and the ratio decreases as W increases. The empty cut gives 1, and a whole-wing cut gives W/(q(q+r)−W).

A mixed cut at s=q hits at most q²−2(q−1) entries. In the odd case h is even (E has even degree), so this improves to q²−2q+1. These caps are at most the third target weights W₃=q²−6 (even) and W₃=q(q−1)−4 (odd); the even inequality is strict. The odd one is strict unless q=5, where the missed comparison cannot attain the exceptional third value.

For even q, cuts at s≤q−2 hit at most qs, and mixed cuts at s=q−1 hit at most (q−1)s, since 2ab≥2(q−2)≥s. They are all bounded by q/(r+2). For a pure s=q−1 cut let k be the weight of the row or column left unswitched. Column or row parity gives h≤q(q−2)+k. Its edit cost is therefore at least C−h+k≥qr+2q−r−1≥qr+q. This denominator exceeds qr+6, except for a possible equality when q=6,r=5, where the second level is already 1. In the remaining range q/(r+2) is strictly below the whole-wing third candidate when that candidate exceeds 1: the difference on cross multiplication is 2q²−6q−6r−12, positive for q≥8, and nonnegative when q=6,r≤4, with equality only at r=4 where the candidate is 1. The gaps in feasible weights are 0,4,6 holes: every nonempty even bipartite graph contains a cycle of length at least four, and an even six-edge graph is a simple 6-cycle.

For odd q, every switched vertex has changed degree at most q−1. Thus for s<q the bound is (q−1)/(r+2), and equality forces s=q−1, h=W=(q−1)². The comparison with the ordinary third candidate has cross-product difference q(q−1)−4(r+q+1), positive for q≥9 and r≤q−3. At q=5,7 direct comparison leaves precisely the two strict exceptions above 1. At those exceptions a mixed s=q−1 cut has interface at most q(q−1)−2(q−2)<(q−1)². So equality requires a pure cut and exactly the parity pattern stated above. The three largest feasible weight levels are q(q−1), q(q−1)−2 and q(q−1)−4. Their complements can be a perfect matching, a perfect matching with a suitably displaced pair so one vertex on each side has degree three (equivalently, a double-star with adjacent degree-three vertices plus a matching on the remaining vertices), or a perfect matching plus a disjoint 4-cycle. For the double-star, take the shared edge between the two centers, attach two leaves to each center and match the remaining q−3 vertices on each side.

For completeness, the same competing-cut bounds are strictly below the second whole-wing candidate whenever it exceeds 1: in the even comparison with q/(r+2) the cross-product difference is 2q²−4q−4r−8>0, and in the odd one it is q(q−1)−2(r+q+1)>0. The pure even denominator bound and mixed s=q bounds are also strict there. In the even floor cases q=6,r=5 or q=8,r=7 these bounds rule out all nonmaximal shrinking cuts. The maximum also cannot occur at a smaller weight by the same bounds. This justifies removing the two heaviest weight layers when locating the third distinct value.

The q=7,r=3 crossover is relevant to the intrinsic triangle core: a six-row switch beats the whole-wing six-cycle analogue. It is a change of the optimal cut, not a change of labeling or a failure of the degree-parity reader.

Exact witness replay: scanning every normalized cut on the two displayed square blocks reduces 16 edits to 12 at (5,1), and 36 to 30 at (7,3).
