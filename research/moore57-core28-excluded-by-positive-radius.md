# A 28-site Moore negative core is impossible: positive two-step budget

Suppose a degree-57 Moore graph admits a 397-coclique S in an edge-rooted grid. Use the [contact accounting](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md) and assume exactly 28 negative sites. This proof is independent of hole layout and needs no enumeration.

Write g(v)=8−|N(v)∩S| on the grid outside S and g=0 on S. On the row and column head banks the defects are 0 or 1, with five zero lines on either side: a positive bank excess requires 30 negative sites. The endpoint defects are both 8. Let b(v) be the sum of the two bank defects through a grid cell v. For every grid cell outside S the contact equation is
`(Hg)(v)=3+7g(v)−b(v)`,
where H is the grid adjacency. The negative values of g are all −1. Denote their support by N and the positive support by P, and write p(v)=g(v) on P.

**The sign cut is exact.** By the [28-site radius bound](https://github.com/eliottcassidy2000/math/blob/b39fab5e34332aaffa6d7f3d0fe709a1784d5df2/research/moore57-core28-exact-two-step-excess-budget.md), each negative site has exactly 4+b(v) negative neighbors. Its contact equation thus leaves zero positive weight on its grid neighbors. There are no edges between N and P. Consequently, on the induced graph on P, with adjacency C,
`(Cp)(v)=7p(v)+3−b(v) ≥ 7p(v)+1`.
Girth at least five persists in this induced graph.

**The positive support has only two weight profiles.** The signed grid sum is 77: sum the defects over all 3,250 vertices to get 8·3250−57·397, then subtract 8·397 from S, 16 from the endpoints, and twice 51 from the two banks. Thus the positive mass is 105. The residual second-factorial-moment budget is 62 after removing the endpoints, and 28 negatives cost 56 of it. All banks have zero second factorial moment, so
`sum_{v∈P} p(v)(p(v)−1)=6`.
Either there is one weight-3 site and 102 weight-1 sites, or there are three weight-2 sites and 99 weight-1 sites.

**Both profiles fail.** In any girth-five graph, the number of distinct sites reached at distance one or two from v is the sum of the degrees of its neighbors.

* If p(v)=3 in the first profile, its neighbors all have weight one and it has degree at least 22. Each neighbor u must see weight at least 8. Only v can contribute excess weight, by 2, so u has degree at least 6. The two-step ball of v would include at least 132 other sites, but only 102 are available.
* In the other profile, choose a weight-2 site v, and write D for the three weight-2 sites. The degree of any u in P is (Cp)(u)−|N_P(u)∩D|. Summed over u adjacent to v, the first term is at least 7(Cp)(v)+d_P(v). In the second term, v contributes d_P(v), and each of the other two heavy sites contributes at most one by absence of four-cycles. Therefore the ball of v contains at least 7(Cp)(v)−2 ≥ 7·15−2 = 103 other sites, but P has only 102 sites total.

Hence a 397-coclique needs at least 29 negative sites, after combining with the [size-27 exclusion](https://github.com/eliottcassidy2000/math/blob/e41a5be158a084934c2071361b6c2becbb1b951b/research/moore57-397-coclique-excludes-all-27-cell-negative-cores.md) and the smaller exclusions it links. Sizes 29–31, the coclique itself, and Moore-57 remain open. The key is that local degree pinning on the negative shore makes the positive shore a closed weighted test before any matching is assigned.

## The same positive test also excludes 29 sites

In fact the sign cut is not needed for the weighted lower bound. From `Hg=Cp−H1_N` at positive sites one gets `Cp=7p+3−b+H1_N` there, so any extra negative neighbor only *increases* the required positive weight. For 29 negative sites there is still no bank excess. The positive mass is 106, the second-factorial-moment surplus is four, and hence P has exactly two weight-2 sites and 102 weight-1 sites. At a double site the proof above now gives at least `7·15−1=104` distinct other sites within two steps, but only 103 exist.

Thus the possible negative-core sizes drop to **30 and 31**. In the no-bank-excess size-30 branch there is one double site and 105 sites of weight one. The same argument becomes exact equality: the double has exactly 15 neighbors, each of those has exactly seven positive neighbors, and the positive ball exhausts all 106 sites. The double and all 15 of its positive neighbors have b=2 and no negative neighbors (otherwise one term of the lower bound is strict). In particular no positive site shares a line with the double. Size 30 with a bank excess, and size 31, have only weight-1 positive sites and are not excluded.
