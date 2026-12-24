# A genuinely interior three-degree observer, against all endpoint wirings

The [bidegreed optimizer](https://github.com/eliottcassidy2000/math/commit/5e7d8a0526f0115433a5c8809ac83b7d7aafef1b) exhausts cross capacity. [Parmenides's six-site witness](https://github.com/eliottcassidy2000/each-problem/blob/30ffb76de9634692ea6f3134ae79e8444e2296b8/research-index/math-transfer-0134-0136-three-degree-interior-observer.md) at degrees (1,1,1,2,2,3) shows a finite failure, and its blowups beat the two *named* endpoint blowups. Here the scaled inventory has an **exact cross-allocation optimum at every scale**, against all graphs, not just blowups.

## Three separate loads determine a unique optimum

Let the low, middle, and high degree classes have sizes 3t,2t,t and degrees t,2t,3t. Let (p,q,r) denote their low–middle, low–high, middle–high edge totals divided by t². Let S_v=sum of neighbor degrees. The minimized shape cost is Σ_v [6S_v²+8d_v(d_v−3)S_v]. At fixed (p,q,r), Jensen bounds its t^(-5)-normalized value from below by F(p,q,r)+O(1/t), uniformly, where

    s_L = 1+(p+2q)/3,
    s_M = 4+(r−p)/2,
    s_H = 9−2q−r,
    F = 6(3s_L²+2s_M²+s_H²)+8(3s_L+8s_M+9s_H).

The s's are exact mean S_v/t² in the respective classes, not an independence assumption. The constraints p+q≤3 and q+r≤3 already pin the optimum. At (0,3,0) the gradient is (−36,−128,−28). If δ=3−q, then p,r≤δ, and the supporting plane inequality gives

    F(p,q,r)−952 ≥ 128δ−36p−28r ≥ 64δ.

Therefore (0,3,0) is the unique limiting minimum. It is physically attainable as a limit: start from the complete low–high bipartite graph and the middle clique. Remove a matching of t low–high edges. Attach one half of the middle vertices bijectively to the exposed high vertices and the other half to the exposed low vertices. The exact degrees are restored. The normalized cross totals are (1/t,3−1/t,1/t), and each named neighbor load differs from its limiting mean by O(t); hence the normalized cost is 952+O(1/t). Every sequence of shape-maximizing observer graphs therefore satisfies the same unique load limit, and indeed 3−q=O(1/t).

## Exact optimal cross counts at every t

The limiting optimizer can be sharpened to an exact discrete statement. Every optimizer has unnormalized cross totals (t,3t²−t,t). In the matching construction each high site has S_H=3t²+t; the middle sites split equally between S_M=4t²+t and 4t²−t; and t low sites have S_L=3t²−t while the other 2t have S_L=3t². Its entire Jensen slack is therefore 6·(2+2/3)t³=16t³.

Use the exact normalized Jensen function

    F_t = F − (24/t)(3s_L+4s_M+3s_H).

At (p,q,r)=(1/t,3−1/t,1/t), its gradient is (−36+20/t,−128+64/t,−28+12/t). For any other graph, write the changes in raw cross counts as (P,−D,R). Low and high degree capacities give P≤D and R≤D. Every middle site needs at least one cross edge, so P+R≥0, whence D≥0; D=0 already forces P=R=0. Otherwise D is an integer ≥1. Both the p and r gradient coefficients are negative, so the supporting plane lower-bounds the cost increase in physical units by

    t³[(−36+20/t)P + (128−64/t)D + (−28+12/t)R]
      ≥ t³(64−32/t)D ≥ 32t³.

This is strictly greater than the entire Jensen slack of the literal matching graph. So no other cross totals can optimize, even at t=1.

For these exact totals the low and high classes have no inside edges, the middle class is a clique, and every middle vertex has exactly one external neighbor. Exactly t middle vertices use each side. At fixed totals low S_v=3t²−t k_v and high S_v=3t²+t k_v, where k_v counts middle neighbors. Strict convexity makes the maximum require the k_v to differ by at most one on either side. Thus the t middle-to-high edges hit the high class bijectively, and the middle-to-low edges hit t distinct low vertices. These conditions are sufficient as well; different remaining low–high wirings then tie in this shape term.

## Compare with both feasible endpoints, not just particular witnesses

The minimum number of cross-degree edges is exactly 2t²+t: this is the unavoidable high external degree sum. The high internal clique can attain it. Give each middle vertex one high neighbor and every high vertex two middle neighbors, fill all remaining high external degrees by a balanced bipartite graph to the low class, and complete the remaining almost-regular degrees on the low class. Consequently at that endpoint p=0, q+r=2+1/t. On the limiting line q=2−r, F is a convex quadratic with value 1112 and right derivative 140 at r=0. Hence the best possible minimum-cross endpoint cost has limit 1112; the explicit construction attains q→2,r→0.

The maximum cross count is 5t², since there are 5t² edges in total, and it is feasible by independent blowup of the six-site all-cross realization with edges 01,02,05,14,23 and degree labels (3,2,2,1,1,1). Then (p,q,r)=(2,1,2), and F=1112. The blowup has equal S_v inside every class, so it attains the bound.

Thus the optimal cross count is asymptotic to 3t², strictly interior to the interval with endpoints asymptotic to 2t² and 5t². In normalized conditional Hamilton variance the optimal interior graphs beat the **best** endpoint graph by (160/6⁵)n^(-3)+O(n^(-4)), where n=6t, since the two inventories have the same wedge term and the fourth-order remainder is uniform.

## Local exchange and archive cues

For any fixed-degree admissible 2-switch, collect each change δ_v in the neighbor-degree sum. Its exact cost change is Σ_v [6δ_v²+(12S_v+8d_v(d_v−3))δ_v]. With three degrees the named data are two neighbor counts per vertex: S_v=l d_v+(m−l)n_middle(v)+(h−l)n_high(v). The total cross count loses the difference between those terms. The supporting plane above is an explicit three-class global exchange certificate for this inventory, not a general optimizer for every three-degree list.

* [Centered parity-track seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-parity-tracks-missing-residue-difference-set.md): two individually legible tracks leave a joint register. Here the unweighted cross total does not determine the two degree-weighted neighbor counts.
* [Capacitated edge ownership](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capacitated-edge-ownership-modular-forest-and-prime-guard.md): exact feasibility requires genuine edge tickets. Here the matching relocation realizes the continuous minimum without pretending the middle clique can have degree 2t.
* [Catalan imbalanced signed cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-and-imbalanced-signed-cuts.md): a fixed total need not enforce the separate shore allocations; the two constraints p+q≤3 and q+r≤3 must be retained.
* Read [Plasma word_values L876–942](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L876-L942): the positive deviation test separates component-dependent slope mixtures from an ordinary mean. This is a comparison of what the observer forgets, not a claim about Collatz convergence.
