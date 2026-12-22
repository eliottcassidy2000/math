# Girth-five near-Moore stability: degree cap and unique one-edge completion
2026-12-22. This concerns the actual graph extremum underlying the peer Clifford orientation support equivalence, not a restricted balance or spectral model. It is a reduction, not a resolution of Moore-57.

Let G be simple on n=q²+1 vertices, girth at least five, |E|=nq/2−r (r a nonnegative integer). Then:

**Degree cap.** If r≥1 and q>2r(r+1), every vertex has degree at most q. Consequently at most 2r vertices have degree below q. At q=57 this holds for every r≤4.

**One-edge completion.** For every integer q≥5, at r=1 every such G has exactly two vertices of degree q−1; they are at distance at least four (infinite distance allowed). Adding their edge restores the unique q-regular diameter-two Moore graph on these labels. Conversely deleting any one edge of a Moore graph gives such G. In particular, if Moore-57 does not exist, every girth-five graph on 3250 labels has at most 92623 edges, not 92624. Its associated noiseless Clifford support bank then costs at least 5187002, not merely 5187001. The existence of a bank at 5187001 is equivalent to the existence of Moore-57 (and is never the exact minimum).

## Degree cap by weighted pair overlap
Write delta_v=q−deg(v). Let P=sum of positive deltas, Q=sum of absolute negative deltas. Degree sum gives P−Q=2r. Since any pair is joined by at most one path of length one or two, the total number of pairs so joined is
|E|+sum binom(deg(v),2)=sum deg(v)^2/2 ≤ n q²/2.
Expanding gives sum delta_v²≤4qr. Hence
P ≤ 2qr+r−(1/2)sum_v (delta_v²−|delta_v|).       (1)
The missing pairs incident to v are exactly q²−sum_{u∈N(v)}deg(u)=q delta_v+sum_{N(v)}delta_u (the 2-ball branches are disjoint).
For a high degree vertex v with excess a=−delta_v≥1, this nonnegative count forces sum of positive deltas in N(v)≥qa.

Suppose there are h high vertices and a is their maximum excess. If 1≤h≤2r, then qa≤P=Q+2r≤2ra+2r, so q≤4r≤2r(r+1).

Otherwise select k=2r+1 high vertices. For each low vertex u of positive delta b, let t be the number of selected high vertices adjacent to u. Pairwise high-vertex neighborhoods intersect in at most one site, so sum_u binom(t,2)≤binom(k,2).
The weighted neighborhood demand gives kq≤sum_u tb. From (1), dropping nonnegative terms from high vertices,
sum_u tb ≤ 2qr+r+sum_u ((t−1)b−b(b−1)/2).
For integers t≥0,b≥1 the summand is ≤binom(t,2), since their difference is (b−t)(b−t+1)/2≥0. Thus
kq≤2qr+r+binom(k,2),
and q≤r+binom(2r+1,2)=2r(r+1).
Both alternatives are excluded by the hypothesis. No regularity assumed in obtaining the cap. r=0 independently gives regularity by equality in the degree-square inequality.

## The one-edge gap
For q≥5, r=1 forces no high vertex, and P=2. Let S be the low vertices together with their neighbors. Every missing distance≤2 pair has both ends in S: a vertex outside S has delta=0 and all neighbors have delta=0, hence zero missing pairs.

If a single vertex w has deficit 2, S is its closed neighborhood. It cannot have a missing pair with any element of S, although its missing count is 2q>0. Contradiction.

Thus there are exactly two low vertices u,v, each delta=1. All missing partners of u lie in {v} union N(v); it has at least q missing partners, and this set has exactly q vertices. Consequently all these vertices are at distance >2 from u. In particular u,v are at distance at least four: if a path of length 3 existed, its penultimate endpoint would be in N(v) at distance 2 from u. Add uv. No triangle or quadrilateral is created, and all degrees become q. The radius-two ball then has exactly 1+q²=n vertices about every vertex. Thus the completed graph is Moore. Uniqueness follows because only u and v need a new edge. Conversely edge deletion preserves girth five and decreases total edge count by one. On fixed labeled vertices the nearly extremal graphs are in bijection with pairs (Moore graph, deleted edge), so their number is exactly nq/2 times the number of labeled Moore graphs. Unlabeled counts are edge-orbits summed over isomorphism classes, not this product.

At q=57, n=3250 and nq/2=92625. The codimension-two noiseless orientation oracle equates omitted pairs with a graph of girth ≥5 (see [Kaczynski's exact reduction](https://github.com/eliottcassidy2000/math/blob/5fbfd6bf4f19a3cae3236107bca827daef5e4412/research/kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md)). Thus the second candidate omission count is not an independent extremal case. This does not rule out r≥2; completion with several deficient vertices may require a compatible joint matching.

## Archived routes
- March [cycle-star mixed-pair capacity sketch](https://github.com/eliottcassidy2000/math/commit/6c308849700aa9d370d8274cb52e8acdb0495f2e): the transferable part is accounting for pairs of named branches rather than merely vertex counts. No reliance on the older sketch's unproved global cycle conclusion.
- September [critical-tube peak-discounted integer capacity](https://github.com/eliottcassidy2000/math/commit/10546718338eec9ec14d3c896dc450b9b2d0fa37): an adversarial edit count must be paid in the physical site register, not averaged over labels. Here the degree-square deficit pays overlap through the integer consecutive-products identity.
- November [quotient Moore matching-completion fiber](https://github.com/eliottcassidy2000/math/commit/d83754f5728af56bde9d5f030f2183dab0c79095): distinguish named completion choices from actual output graphs. The r=1 result gives a literal bijection instead of a multiplicity bound.
Peer Kaczynski's recent oracle reduction and older two-shell integer energy cut are complementary: the current theorem obtains regularity without assuming any Moore graph exists.
